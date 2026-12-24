// Additive patch preconditioner of the HDiv-MMM equation K + B^T G B on the device. A patch is a small set of degrees
// of freedom (those around a vertex, or those of a cell) given by the caller; its block of the whole operator, material
// and charge interaction together, is inverted and the patch solutions are added.
// The charge part is read from the packed H-matrix leaves before they are released, the material part from the sparse
// matrix of the current linearization. Only integer tables cross from the host.
#pragma once
#include <algorithm>
#include "hmatrix_resident.cuh"

namespace radia_hmatrix_cuda {
constexpr std::size_t patchWidthLimit = 512;
constexpr unsigned patchThreads = 128;

struct PatchLeaf { std::size_t row, column, rows, columns, rank, a, b; };
struct PatchCharges { std::size_t charges, rows, items, scratch; int count; };   // offsets into the tables below
struct PatchGramTables {
    const PatchLeaf* leaves;
    const std::size_t *coverAt, *permutation, *item;
    const int *cover, *charge, *rowAt, *local;
    const PatchCharges* patches;
    const double *coefficients, *scale, *values;
    int width;
};

// Normalized matrix entry at the leaf-order positions i <= j. The leaves cover the upper triangle.
__device__ inline double patchGramEntry(const PatchGramTables& t, std::size_t i, std::size_t j, bool& found)
{
    const std::size_t first = t.coverAt[i];
    std::size_t a = first, e = t.coverAt[i + 1];
    while (a < e) { const std::size_t c = (a + e)/2; if (t.leaves[t.cover[c]].column <= j) a = c + 1; else e = c; }
    if (a == first) { found = false; return 0.0; }
    const PatchLeaf& leaf = t.leaves[t.cover[a - 1]];
    const std::size_t r = i - leaf.row, s = j - leaf.column;
    if (s >= leaf.columns) { found = false; return 0.0; }
    if (!leaf.rank) return t.coefficients[leaf.a + r*leaf.columns + s];
    double v = 0.0;
    for (std::size_t q = 0; q < leaf.rank; ++q) v += t.coefficients[leaf.b + r + leaf.rows*q]*t.coefficients[leaf.a + s + leaf.columns*q];
    return v;
}

// One block of threads per patch: the charge block G, then W = B^T G, then W B.
__global__ void patchGramBlocks(PatchGramTables t, int first, double* scratch, double* out, int* invalid)
{
    const std::size_t patch = std::size_t(first) + blockIdx.x;
    const PatchCharges k = t.patches[patch];
    const std::size_t T = blockDim.x, c = k.count, m = t.width;
    const int *charge = t.charge + k.charges, *row = t.rowAt + k.rows, *local = t.local + k.items;
    const std::size_t* item = t.item + k.items;
    double *G = scratch + k.scratch, *W = G + c*c, *N = out + patch*m*m;
    bool found = true;
    for (std::size_t z = threadIdx.x; z < c*c; z += T) {
        const std::size_t i = z/c, j = z%c;   // charge is sorted, so i <= j reads the upper triangle
        if (i <= j) G[z] = patchGramEntry(t, charge[i], charge[j], found)*t.scale[t.permutation[charge[i]]]*t.scale[t.permutation[charge[j]]];
    }
    if (!found) atomicExch(invalid, 1);
    __syncthreads();
    for (std::size_t z = threadIdx.x; z < m*c; z += T) {
        const std::size_t i = z/c, j = z%c;
        double v = 0.0;
        for (int l = row[i]; l < row[i + 1]; ++l) { const std::size_t a = local[l]; v += t.values[item[l]]*(a <= j ? G[a*c + j] : G[j*c + a]); }
        W[z] = v;
    }
    __syncthreads();
    for (std::size_t z = threadIdx.x; z < m*m; z += T) {
        const std::size_t i = z/m, j = z%m;
        double v = 0.0;
        for (int l = row[j]; l < row[j + 1]; ++l) v += W[i*c + local[l]]*t.values[item[l]];
        N[z] = v;
        if (!isfinite(v)) atomicExch(invalid, 1);
    }
}

// Charge block plus materialScale times the material matrix; an unused slot is a unit row.
__global__ void patchOperator(std::size_t count, int m, const int* dofs, const std::size_t* offsets, const std::size_t* indices,
                              const double* material, double materialScale, const double* gram, double* block)
{
    const std::size_t q = std::size_t(blockIdx.x)*blockDim.x + threadIdx.x, mm = std::size_t(m)*m;
    if (q >= count*mm) return;
    const int* d = dofs + q/mm*m;
    const int i = int(q%mm)/m, j = int(q%mm)%m;
    if (d[i] < 0 || d[j] < 0) { block[q] = i == j ? 1.0 : 0.0; return; }
    std::size_t a = offsets[d[i]], e = offsets[d[i] + 1];
    while (a < e) { const std::size_t c = (a + e)/2; if (indices[c] < std::size_t(d[j])) a = c + 1; else e = c; }
    block[q] = gram[q] + (a < offsets[d[i] + 1] && indices[a] == std::size_t(d[j]) ? materialScale*material[a] : 0.0);
}

// Inverse of an SPD block in place by symmetric sweeps on its lower triangle, folded into a rectangle; m is even.
__global__ void patchInverse(int m, const int* dofs, double* blocks, int* invalid)
{
    const std::size_t patch = blockIdx.x;
    const int t = threadIdx.x, T = blockDim.x, entries = (m + 1)*(m/2);
    double* A = blocks + patch*m*m;
    const int* d = dofs + patch*m;
    __shared__ double column[patchWidthLimit];
    __shared__ double pivot;
    for (int k = 0; k < m; ++k) {
        if (d[k] < 0) continue;
        if (!t) { const double v = A[k*m + k]; pivot = v > 0.0 && isfinite(v) ? 1.0/v : 0.0; if (pivot == 0.0) atomicExch(invalid, 1); }
        for (int j = t; j < m; j += T) column[j] = j <= k ? A[k*m + j] : A[j*m + k];
        __syncthreads();
        for (int q = t; q < entries; q += T) {
            int i = q/(m/2), j = q%(m/2);
            if (i > j) --i; else { i = m - 1 - i; j = m - 1 - j; }
            double& v = A[i*m + j];
            if (i == k && j == k) v = -pivot;
            else if (i == k) v = column[j]*pivot;
            else if (j == k) v = column[i]*pivot;
            else v -= column[i]*column[j]*pivot;
        }
        __syncthreads();
    }
    for (int q = t; q < m*m; q += T) {
        const int i = q/m, j = q%m;
        if (j > i) continue;
        const double v = -A[q];
        A[q] = v;
        A[j*m + i] = v;
    }
}

// The blocks are symmetric: reading along the column keeps neighbouring threads on neighbouring values.
__global__ void patchSolve(std::size_t count, int m, const int* dofs, const double* inverse, const double* r, double* parts)
{
    const std::size_t q = std::size_t(blockIdx.x)*blockDim.x + threadIdx.x;
    if (q >= count*m) return;
    const std::size_t patch = q/m;
    const int* d = dofs + patch*m;
    const double* column = inverse + patch*m*m + q%m;
    double v = 0.0;
    if (d[q%m] >= 0) for (int j = 0; j < m; ++j) if (d[j] >= 0) v = fma(column[std::size_t(j)*m], r[d[j]], v);
    parts[q] = v;
}

__global__ void patchGather(std::size_t n, const int* offsets, const int* slots, const double* parts, double* z)
{
    const std::size_t i = std::size_t(blockIdx.x)*blockDim.x + threadIdx.x;
    if (i >= n) return;
    double v = 0.0;
    for (int k = offsets[i]; k < offsets[i + 1]; ++k) v += parts[slots[k]];
    z[i] = v;
}

class PatchPreconditioner {
    std::size_t n = 0, count = 0;
    int width = 0;
    Buffer<int> dofs, slotAt, slots, invalid;
    Buffer<double> gram, inverse, parts;
    static unsigned grid(std::size_t items, unsigned threads) { return unsigned((items + threads - 1)/threads); }
    void requireValid(const char* message, cudaStream_t stream)
    {
        int flag = 0;
        check(cudaMemcpyAsync(&flag, invalid.data, sizeof(int), cudaMemcpyDeviceToHost, stream));
        check(cudaStreamSynchronize(stream));
        if (flag) throw std::runtime_error(message);
    }
    template<class T> static HostVector<T> download(const T* data, std::size_t size, cudaStream_t stream)
    {
        HostVector<T> out(size);
        check(cudaMemcpyAsync(out.data(), data, size*sizeof(T), cudaMemcpyDeviceToHost, stream));
        check(cudaStreamSynchronize(stream));
        return out;
    }
public:
    std::size_t deviceBytes = 0, indexDownloadBytes = 0, indexUploadBytes = 0;
    std::size_t patches() const { return count; }

    // table: patches x width degrees of freedom, -1 in unused slots at the end; width is even.
    // transposedCharges: B^T by degree of freedom, resident on the device.
    PatchPreconditioner(const Plan& plan, const HostVector<int>& table, int patchWidth, const double* coefficients, const double* scale,
                        const DeviceMap& transposedCharges, cudaStream_t stream)
        : n(transposedCharges.rows), count(patchWidth > 0 ? table.size()/patchWidth : 0), width(patchWidth)
    {
        if (width < 2 || width%2 || std::size_t(width) > patchWidthLimit || !count || table.size() != count*width || !coefficients ||
            table.size() > std::size_t(std::numeric_limits<int>::max()) || plan.n > std::size_t(std::numeric_limits<int>::max()))
            throw std::invalid_argument("Invalid patch table");
        HostVector<HostVector<int>> slotsOf(n);
        for (std::size_t q = 0; q < table.size(); ++q) {
            const int d = table[q];
            if (d < -1 || (d >= 0 && std::size_t(d) >= n)) throw std::invalid_argument("Patch degree of freedom is out of range");
            if (d >= 0) slotsOf[d].push_back(int(q));
        }
        HostVector<int> slotOffset(1, 0), slot;
        for (const auto& list : slotsOf) {
            if (list.empty()) throw std::invalid_argument("A degree of freedom belongs to no patch");
            for (std::size_t k = 1; k < list.size(); ++k) if (list[k]/width == list[k - 1]/width) throw std::invalid_argument("A patch repeats a degree of freedom");
            slot.insert(slot.end(), list.begin(), list.end());
            slotOffset.push_back(int(slot.size()));
        }

        HostVector<PatchLeaf> leaves;
        for (const auto& d : plan.directions) if (!d.transpose) leaves.push_back({d.output, d.input, d.outputs, d.inputs, d.rank, d.a, d.b});
        std::sort(leaves.begin(), leaves.end(), [](const PatchLeaf& u, const PatchLeaf& v) { return u.column < v.column; });
        HostVector<std::size_t> coverAt(plan.n + 1, 0);
        for (const auto& leaf : leaves) for (std::size_t i = 0; i < leaf.rows; ++i) ++coverAt[leaf.row + i + 1];
        for (std::size_t i = 0; i < plan.n; ++i) coverAt[i + 1] += coverAt[i];
        HostVector<int> cover(coverAt[plan.n]);
        HostVector<std::size_t> next(coverAt.begin(), coverAt.end());
        for (std::size_t k = 0; k < leaves.size(); ++k) for (std::size_t i = 0; i < leaves[k].rows; ++i) cover[next[leaves[k].row + i]++] = int(k);
        HostVector<int> position(plan.n);
        for (std::size_t i = 0; i < plan.n; ++i) position[plan.permutation[i]] = int(i);

        const auto offsets = download(transposedCharges.offsets.data, n + 1, stream);
        const auto indices = download(transposedCharges.indices.data, transposedCharges.indices.size, stream);
        indexDownloadBytes = (offsets.size() + indices.size())*sizeof(std::size_t);

        const std::size_t scratchLimit = std::size_t(1) << 26;   // 512 MiB of FP64 values per launch
        HostVector<PatchCharges> blocks;
        HostVector<int> charge, rowAt, local, start(1, 0), index(plan.n, -1);
        HostVector<std::size_t> item;
        std::size_t used = 0, most = 0;
        for (std::size_t p = 0; p < count; ++p) {
            const int* d = table.data() + p*width;
            HostVector<int> own;
            for (int i = 0; i < width; ++i) if (d[i] >= 0) for (std::size_t k = offsets[d[i]]; k < offsets[d[i] + 1]; ++k) own.push_back(position.at(indices[k]));
            std::sort(own.begin(), own.end());
            own.erase(std::unique(own.begin(), own.end()), own.end());
            const std::size_t c = own.size(), need = c*(c + width);
            if (used && used + need > scratchLimit) { start.push_back(int(p)); used = 0; }
            for (std::size_t i = 0; i < c; ++i) index[own[i]] = int(i);
            blocks.push_back({charge.size(), rowAt.size(), item.size(), used, int(c)});
            used += need;
            most = std::max(most, used);
            charge.insert(charge.end(), own.begin(), own.end());
            const std::size_t base = item.size();
            rowAt.push_back(0);
            for (int i = 0; i < width; ++i) {
                if (d[i] >= 0) for (std::size_t k = offsets[d[i]]; k < offsets[d[i] + 1]; ++k) { item.push_back(k); local.push_back(index[position[indices[k]]]); }
                rowAt.push_back(int(item.size() - base));
            }
        }
        start.push_back(int(count));

        const std::size_t entries = checkedProduct(count, std::size_t(width)*width);
        deviceBytes = checkedProduct(checkedSum({checkedProduct(2, entries), table.size()}), sizeof(double))
            + (table.size() + slotOffset.size() + slot.size() + 1)*sizeof(int);
        const std::size_t transient = most*sizeof(double) + leaves.size()*sizeof(PatchLeaf) + blocks.size()*sizeof(PatchCharges)
            + (coverAt.size() + item.size() + plan.n)*sizeof(std::size_t) + (cover.size() + charge.size() + rowAt.size() + local.size())*sizeof(int);
        std::size_t free, total;
        check(cudaMemGetInfo(&free, &total));
        if (!fitsAboveReserve(free, total, checkedSum({deviceBytes, transient}))) throw std::runtime_error("The patch preconditioner would exceed the GPU reserve");
        dofs.upload(table); slotAt.upload(slotOffset); slots.upload(slot); invalid.upload(HostVector<int>{0});
        gram.allocate(entries); inverse.allocate(entries); parts.allocate(table.size());

        Buffer<PatchLeaf> deviceLeaves; Buffer<PatchCharges> deviceBlocks;
        Buffer<std::size_t> deviceCoverAt, devicePermutation, deviceItem;
        Buffer<int> deviceCover, deviceCharge, deviceRowAt, deviceLocal;
        Buffer<double> scratch;
        deviceLeaves.upload(leaves); deviceBlocks.upload(blocks); deviceCoverAt.upload(coverAt); devicePermutation.upload(plan.permutation);
        deviceItem.upload(item); deviceCover.upload(cover); deviceCharge.upload(charge); deviceRowAt.upload(rowAt); deviceLocal.upload(local);
        scratch.allocate(most);
        indexUploadBytes = transient - most*sizeof(double) + (table.size() + slotOffset.size() + slot.size() + 1)*sizeof(int);
        const PatchGramTables t{deviceLeaves.data, deviceCoverAt.data, devicePermutation.data, deviceItem.data, deviceCover.data, deviceCharge.data,
                                deviceRowAt.data, deviceLocal.data, deviceBlocks.data, coefficients, scale, transposedCharges.values.data, width};
        for (std::size_t i = 0; i + 1 < start.size(); ++i) {
            patchGramBlocks<<<unsigned(start[i + 1] - start[i]), patchThreads, 0, stream>>>(t, start[i], scratch.data, gram.data, invalid.data);
            check(cudaGetLastError());
        }
        requireValid("A patch block entry is outside the H-matrix leaves or not finite", stream);
    }

    // material: values on the CSR pattern of the material matrix, columns sorted.
    void factor(const DeviceMap& pattern, const double* material, double materialScale, cudaStream_t stream)
    {
        if (pattern.rows != n) throw std::invalid_argument("Patch material dimension mismatch");
        check(cudaMemsetAsync(invalid.data, 0, sizeof(int), stream));
        patchOperator<<<grid(count*width*width, 256), 256, 0, stream>>>(count, width, dofs.data, pattern.offsets.data, pattern.indices.data,
                                                                      material, materialScale, gram.data, inverse.data);
        check(cudaGetLastError());
        patchInverse<<<unsigned(count), patchThreads, 0, stream>>>(width, dofs.data, inverse.data, invalid.data);
        check(cudaGetLastError());
        requireValid("A patch block of the HDiv equation is not positive definite", stream);
    }

    void apply(const double* r, double* z, cudaStream_t stream)
    {
        patchSolve<<<grid(count*width, 256), 256, 0, stream>>>(count, width, dofs.data, inverse.data, r, parts.data);
        check(cudaGetLastError());
        patchGather<<<grid(n, 256), 256, 0, stream>>>(n, slotAt.data, slots.data, parts.data, z);
        check(cudaGetLastError());
    }
};

template<class Table> void Resident::preparePatches(const Plan& p, const Table& table, int width)
{
    valid();
    if (!dofs || patches || tiles || p.n != n || p.coefficientCount != coefficients.size) throw std::invalid_argument("Patches require the packed H-matrix and its charge map");
    patches = std::make_shared<PatchPreconditioner>(p, HostVector<int>(table.begin(), table.end()), width, coefficients.data, scale.data, chargeTranspose, stream);
    ownedBytes += patches->deviceBytes;
}
} // namespace radia_hmatrix_cuda
