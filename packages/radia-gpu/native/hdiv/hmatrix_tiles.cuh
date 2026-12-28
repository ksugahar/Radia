// Product with the packed leaves of an H-matrix as warp-sized tasks, with FP32 or FP64 coefficients and FP64 sums.
// Included by hmatrix_resident.cuh, which owns the plan, the vectors and the stream.
// Dense blocks are stored in tiles of 32 outputs, one warp-wide read per input. Dense blocks with the same output
// range are joined side by side and cut every tileColumns inputs. Tasks are sorted by length, so the warps of a
// launch finish together.
#pragma once
#include <algorithm>
#include <map>

namespace radia_hmatrix_cuda {
struct Tile { std::size_t a, x, out; unsigned inputs, outputs, stride, factor; };   // factor: x indexes the projected ranks
constexpr std::size_t tileColumns = 512;

// Exact FP32 -> FP64 by integer operations: the conversion instruction runs on the few FP64 units of consumer GPUs.
// Normal numbers are exact; a zero or subnormal (below 1.2e-38) becomes at most 2.4e-38.
__device__ __forceinline__ double widen(double v) { return v; }
__device__ __forceinline__ double widen(float v)
{
    const unsigned u = __float_as_uint(v);
    return __hiloint2double(int((u & 0x80000000u) | (((u & 0x7fffffffu) >> 3) + 0x38000000u)), int(u << 29));
}

__global__ void castFactorBatch(const double* source, float* target, std::size_t count)
{
    const auto i = std::size_t(blockIdx.x)*blockDim.x + threadIdx.x;
    if (i < count) target[i] = float(source[i]);
}

// Joined dense ranges use tmp for their column offset and partial for their width.
template<class Real>
__global__ void copyToTiles(const Direction* from, const Direction* to, const double* packed, Real* tiles, bool separate)
{
    const Direction d = from[blockIdx.x], e = to[blockIdx.x];
    if (d.rank) {
        if (separate || d.transpose) return;   // both directions of a low-rank leaf share the factors
        const std::size_t n = d.rank*(d.inputs + d.outputs);
        for (std::size_t i = threadIdx.x; i < n; i += 128) tiles[e.a + i] = Real(packed[d.a + i]);
        return;
    }
    for (std::size_t q = threadIdx.x; q < d.inputs*d.outputs; q += 128) {
        const std::size_t i = q%d.outputs, j = q/d.outputs;
        tiles[e.a + i/32*32*e.partial + 32*(e.tmp + j) + i%32] = Real(packed[d.a + (d.transpose ? j*d.outputs + i : i*d.inputs + j)]);
    }
}

// factor 2 carries the device address of a converted slice in a instead of
// an offset in c. Both forms use the same warp product and FP64 reduction.
template<class Real>
__device__ inline const Real* tileStart(const Tile& t, const Real* c)
{
    return t.factor == 2 ? reinterpret_cast<const Real*>(t.a) : c + t.a;
}

template<class Real>
__global__ void projectTiles(const Tile* tiles, std::size_t count, const Real* c, const double* input, double* tmp)
{
    const std::size_t w = std::size_t(blockIdx.x)*(blockDim.x/32) + threadIdx.x/32;
    if (w >= count) return;
    const Tile t = tiles[w];
    const unsigned lane = threadIdx.x%32;
    double v = 0.0;
    for (unsigned j = lane; j < t.inputs; j += 32) v = fma(widen(tileStart(t, c)[j]), input[t.x + j], v);
    for (int h = 16; h; h >>= 1) v += __shfl_down_sync(0xffffffffu, v, h);
    if (!lane) tmp[t.out] = v;
}

template<class Real>
__global__ void applyTiles(const Tile* tiles, std::size_t count, const Real* c, const unsigned* columns,
                           const double* input, const double* tmp, double* partial)
{
    const std::size_t w = std::size_t(blockIdx.x)*(blockDim.x/32) + threadIdx.x/32;
    if (w >= count) return;
    const Tile t = tiles[w];
    const unsigned lane = threadIdx.x%32;
    if (lane >= t.outputs) return;
    const Real* a = tileStart(t, c) + lane;
    double v = 0.0;
    if (t.factor) for (unsigned j = 0; j < t.inputs; ++j) v = fma(widen(a[std::size_t(j)*t.stride]), tmp[t.x + j], v);
    else for (unsigned j = 0; j < t.inputs; ++j) v = fma(widen(a[std::size_t(j)*32]), input[columns[t.x + j]], v);
    partial[t.out + lane] = v;
}

__global__ void reduceTiles(std::size_t n, const unsigned* offsets, const unsigned* slots, const std::size_t* permutation,
                            const double* scale, const double* partial, double* output)
{
    const std::size_t i = std::size_t(blockIdx.x)*blockDim.x + threadIdx.x;
    if (i >= n) return;
    CompensatedDeviceSum value;
    for (unsigned j = offsets[i]; j < offsets[i + 1]; ++j) value.add(partial[slots[j]]);
    output[permutation[i]] = scale[permutation[i]]*value.get();
}

// Diagnostic for a single dense leaf. Compare the actual tile bits, including signed zeros.
template<class Real>
__global__ void checkTileSymmetry(const Real* data, std::size_t n, int* mismatch)
{
    for (std::size_t e = blockIdx.x*blockDim.x + threadIdx.x; e < n*n; e += gridDim.x*blockDim.x) {
        const auto i = e/n, j = e%n;
        if (i >= j) continue;
        const Real a = data[i/32*32*n + 32*j + i%32], b = data[j/32*32*n + 32*i + j%32];
        if constexpr (sizeof(Real) == sizeof(float)) {
            if (__float_as_uint(a) != __float_as_uint(b)) atomicExch(mismatch, 1);
        } else if (__double_as_longlong(a) != __double_as_longlong(b)) atomicExch(mismatch, 1);
    }
}

class TiledLeaves {
    HostVector<HostUnique<Buffer<float>>> factors;
    std::size_t factorBytes = 0;
    Buffer<float> single;
    Buffer<double> wide;
    Buffer<Tile> projections, products;
    Buffer<unsigned> columns, rows, slots;
    std::size_t n = 0;
    static unsigned blocks(std::size_t tasks) { return unsigned((tasks + 3)/4); }
    template<class Real> void run(const Real* c, const double* input, double* tmp, double* partial, cudaStream_t stream)
    {
        if (projections.size) { projectTiles<<<blocks(projections.size), 128, 0, stream>>>(projections.data, projections.size, c, input, tmp); check(cudaGetLastError()); }
        applyTiles<<<blocks(products.size), 128, 0, stream>>>(products.data, products.size, c, columns.data, input, tmp, partial);
        check(cudaGetLastError());
    }
public:
    std::size_t coefficientBytes = 0, taskBytes = 0, copyBytes = 0, partialCount = 0;   // partialCount: output slots of all tiles
    explicit operator bool() const { return coefficientBytes != 0; }

    bool singleLeafSymmetric(cudaStream_t stream) const
    {
        Buffer<int> flag;
        flag.allocate(1);
        check(cudaMemsetAsync(flag.data, 0, sizeof(int), stream));
        if (single.data) checkTileSymmetry<<<128, 128, 0, stream>>>(single.data, n, flag.data);
        else checkTileSymmetry<<<128, 128, 0, stream>>>(wide.data, n, flag.data);
        check(cudaGetLastError());
        int mismatch;
        check(cudaMemcpyAsync(&mismatch, flag.data, sizeof(int), cudaMemcpyDeviceToHost, stream));
        check(cudaStreamSynchronize(stream));
        return mismatch == 0;
    }

    template<class Batches> void convertFactors(Batches& batches, cudaStream_t stream)
    {
        for (auto& batch : batches) {
            const auto bytes = checkedProduct(batch->size, sizeof(float));
            std::size_t free, total;
            check(cudaMemGetInfo(&free, &total));
            if (!fitsAboveReserve(free, total, bytes))
                throw std::runtime_error("ACA factor conversion would exceed the GPU reserve");
            auto dst = makeHostUnique<Buffer<float>>("tiles.factor-batch");
            dst->allocate(batch->size);
            castFactorBatch<<<unsigned((batch->size+255)/256), 256, 0, stream>>>(batch->data, dst->data, batch->size);
            check(cudaGetLastError());
            check(cudaStreamSynchronize(stream));
            batch->release();
            factors.push_back(std::move(dst));
            factorBytes = checkedSum({factorBytes, bytes});
        }
    }
    // False: FP64 tiles do not fit beside the packed FP64 coefficients, which then stay in use.
    bool build(const Plan& plan, bool fp32, const Direction* packedDirections, const double* packed, cudaStream_t stream)
    {
        if (coefficientBytes) throw std::logic_error("H-matrix tiles are already built");
        struct Range { std::size_t inputs = 0; HostVector<std::size_t> members; };
        n = plan.n;
        HostVector<Direction> to(plan.directions.begin(), plan.directions.end());
        std::map<std::pair<std::size_t, std::size_t>, Range> ranges;   // dense blocks by output range
        HostVector<Tile> projection, product;
        HostVector<std::pair<Tile, std::size_t>> work;                 // task and its first output
        HostVector<unsigned> column;
        const bool separate = !plan.sources.empty();
        if (separate && (!fp32 || factors.empty())) throw std::logic_error("Missing FP32 factor batches");
        std::size_t used = 0, a = 0, b = 0, factor = 0;
        for (std::size_t k = 0; k < to.size(); ++k) {
            Direction& d = to[k];
            if (!d.rank) { auto& range = ranges[{d.output, d.outputs}]; range.inputs += d.inputs; range.members.push_back(k); continue; }
            if (d.transpose) { d.a = a; d.b = b; }   // follows its forward direction in the plan
            else if (separate) {
                const auto& slice = plan.sources.at(factor++);
                const auto* base = factors.at(slice.batch)->data;
                a = d.a = reinterpret_cast<std::uintptr_t>(base + slice.v);
                b = d.b = reinterpret_cast<std::uintptr_t>(base + slice.u);
            } else {
                d.b = used + (d.b - d.a);
                d.a = used;
                used += (d.rank*(d.inputs + d.outputs) + 31)/32*32;
                a = d.a; b = d.b;
            }
            const unsigned kind = separate ? 2u : 1u;
            const std::size_t step = separate ? sizeof(float) : 1;
            for (std::size_t q = 0; q < d.rank; ++q) projection.push_back({(d.transpose ? d.b : d.a) + step*d.inputs*q, d.input, d.tmp + q, unsigned(d.inputs), 1u, 1u, kind});
            for (std::size_t i = 0; i < d.outputs; i += 32)
                work.push_back({Tile{(d.transpose ? d.a : d.b) + step*i, d.tmp, 0, unsigned(d.rank), unsigned(std::min<std::size_t>(32, d.outputs - i)), unsigned(d.outputs), kind}, d.output + i});
        }
        for (auto& [key, range] : ranges) {
            const std::size_t outputs = key.second, start = used, firstColumn = column.size();
            used += (outputs + 31)/32*32*range.inputs;
            std::sort(range.members.begin(), range.members.end(), [&](std::size_t u, std::size_t v) { return to[u].input < to[v].input; });
            std::size_t at = 0;
            for (std::size_t k : range.members) {
                Direction& d = to[k];
                d.a = start; d.tmp = at; d.partial = range.inputs;
                at += d.inputs;
                for (std::size_t j = 0; j < d.inputs; ++j) column.push_back(unsigned(d.input + j));
            }
            for (std::size_t i = 0; i < outputs; i += 32) for (std::size_t j = 0; j < range.inputs; j += tileColumns)
                work.push_back({Tile{start + i*range.inputs + 32*j, firstColumn + j, 0, unsigned(std::min(tileColumns, range.inputs - j)),
                                     unsigned(std::min<std::size_t>(32, outputs - i)), 32u, 0u}, key.first + i});
        }
        HostVector<HostVector<unsigned>> slotsOf(n);
        std::size_t slot = 0;
        for (auto& [task, output] : work) {
            task.out = slot;
            for (unsigned l = 0; l < task.outputs; ++l) slotsOf[output + l].push_back(unsigned(slot + l));
            slot += task.outputs;
            product.push_back(task);
        }
        if (slot > std::numeric_limits<unsigned>::max() || n > std::numeric_limits<unsigned>::max())
            throw std::overflow_error("H-matrix tile workspace overflow");
        HostVector<unsigned> row(1, 0u), index;
        for (const auto& list : slotsOf) { index.insert(index.end(), list.begin(), list.end()); row.push_back(unsigned(index.size())); }
        const auto longer = [](const Tile& u, const Tile& v) { return u.inputs > v.inputs; };
        std::stable_sort(projection.begin(), projection.end(), longer);
        std::stable_sort(product.begin(), product.end(), longer);
        const std::size_t bytes = checkedProduct(used, fp32 ? sizeof(float) : sizeof(double));
        const std::size_t tasks = (projection.size() + product.size())*sizeof(Tile) + (column.size() + row.size() + index.size())*sizeof(unsigned);
        // The direction table lives only during the copy; the partial sums may outgrow the packed ones.
        copyBytes = checkedProduct(to.size(), sizeof(Direction));
        const std::size_t needed = bytes + tasks + copyBytes + checkedProduct(slot, sizeof(double));
        std::size_t free, total;
        check(cudaMemGetInfo(&free, &total));
        const bool fits = fitsAboveReserve(free, total, needed);
        if (!fits && !fp32) return false;
        if (!fits) throw std::runtime_error("H-matrix tiles would exceed the GPU reserve: " +
            std::to_string(needed >> 20) + " MiB needed, " + std::to_string(free >> 20) + " of " + std::to_string(total >> 20) + " MiB free");
        columns.upload(column); rows.upload(row); slots.upload(index);
        if (!projection.empty()) projections.upload(projection);
        products.upload(product);
        Buffer<Direction> target;
        target.upload(to);
        const unsigned count = unsigned(to.size());
        if (fp32) { single.allocate(used); copyToTiles<<<count, 128, 0, stream>>>(packedDirections, target.data, packed, single.data, separate); }
        else { wide.allocate(used); copyToTiles<<<count, 128, 0, stream>>>(packedDirections, target.data, packed, wide.data, false); }
        check(cudaGetLastError());
        check(cudaStreamSynchronize(stream));
        partialCount = slot;
        coefficientBytes = checkedSum({bytes, factorBytes});
        taskBytes = tasks;
        return true;
    }
    // input: normalized vector in leaf order; output: in charge order.
    void apply(const double* input, double* tmp, double* partial, const std::size_t* permutation, const double* scale, double* output, cudaStream_t stream)
    {
        if (single.data || factorBytes) run(single.data, input, tmp, partial, stream); else run(wide.data, input, tmp, partial, stream);
        reduceTiles<<<unsigned((n + 255)/256), 256, 0, stream>>>(n, rows.data, slots.data, permutation, scale, partial, output);
        check(cudaGetLastError());
    }
};
} // namespace radia_hmatrix_cuda
