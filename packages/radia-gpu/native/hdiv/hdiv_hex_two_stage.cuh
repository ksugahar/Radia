// Compressed charge Gram of a pure HEX mesh on the device, on the leaf partition of the CPU route: BDM2, and BDM1 in FP32.
// Dense leaves take the pair kernel shared with the CPU (rad_hdiv_hex_pair.h). Far leaves take two stages:
// ACA+ on 1/r between the quadrature points of the hosts, images included, then projection on the
// charges, QR and a one-sided Jacobi SVD. Coefficients never leave the device: ranks and flags do.
#pragma once
#include <algorithm>
#include <atomic>
#include <chrono>
#include <exception>
#include <map>
#include <mutex>
#include <thread>
#include "hdiv_flat_aca.cuh"
#include "rad_hdiv_hex_split.h"

namespace radia_hmatrix_cuda {
namespace hex_two_stage {
// The Gram uses powers of (xi - 1/2) as charges; the interface and the field routes use powers of xi.
// Entry (a, c) of the change of basis of one host: xi^a = sum_c m(a, c; 1/2) (xi - 1/2)^c, and back with -1/2.
inline double recentre(const int* a, const int* c, double shift)
{
    double value = 1.0;
    for (int k = 0; k < 3; ++k) {
        if (c[k] > a[k]) return 0.0;
        value *= (a[k] == 2 && c[k] == 1 ? 2.0 : 1.0)*std::pow(shift, a[k] - c[k]);
    }
    return value;
}
struct Adjacency { int entity_dim, permT[3], flipT[3], permS[3], flipS[3]; };
// Sub-box of a host in dyadic reference coordinates: axis a covers [index, index + 1]/2^level.
struct Part { unsigned short index[3]; unsigned char level[3]; };
struct Pair { int target, source, leaf; Adjacency contact; Part part[2]; };   // source: host + image*hosts; leaf -1: self energy
__device__ inline void box(const Part& part, double* lo, double* len)
{
    for (int a = 0; a < 3; ++a) { len[a] = 1.0/double(1 << part.level[a]); lo[a] = part.index[a]*len[a]; }
}
// xi - 1/2 = shift + len*(t - 1/2) for the centred powers of a part.
__device__ inline void centredBox(const Part& part, double* shift, double* len)
{
    box(part, shift, len);
    for (int a = 0; a < 3; ++a) shift[a] += 0.5*len[a] - 0.5;
}
__device__ inline bool divided(const Part& part) { return part.level[0] || part.level[1] || part.level[2]; }
// Q2 lattice of a part, one reference axis after the other.
__device__ inline void partNodes(const double* host, int dim, const Part& part, double* out)
{
    const int count = dim == 3 ? 27 : 9, stride[3] = {1, 3, 9};
    for (int k = 0; k < 3*count; ++k) out[k] = host[k];
    double lo[3], len[3];
    box(part, lo, len);
    for (int a = 0; a < dim; ++a) {
        if (!part.level[a]) continue;
        for (int i = 0; i < count; ++i) {
            if ((i/stride[a])%3) continue;
            for (int c = 0; c < 3; ++c) {
                const double f0 = out[3*i + c], f1 = out[3*(i + stride[a]) + c], f2 = out[3*(i + 2*stride[a]) + c];
                for (int s = 0; s < 3; ++s) {
                    const double t = lo[a] + 0.5*s*len[a];
                    out[3*(i + s*stride[a]) + c] = (1.0 - t)*(1.0 - 2.0*t)*f0 + 4.0*t*(1.0 - t)*f1 + t*(2.0*t - 1.0)*f2;
                }
            }
        }
    }
}
struct Device {
    const double* nodes;                       // 81 per host and image
    const int *first, *exponents, *position;   // charges of a host; position of a charge in the leaf order
    const double *sign, *scale;                // per image; per position
    int hosts;
};
struct LeafSpan { long long row, column, rows, columns, offset; };

template<class Real, int E, int NT, int NS>
__global__ void prepare(Device d, const Pair* pairs, int count, Real* coefficients)
{
    for (std::size_t q = blockIdx.x*std::size_t(blockDim.x) + threadIdx.x; q < count; q += gridDim.x*std::size_t(blockDim.x)) {
        const Pair& p = pairs[q];
        double work[81], target[81], source[81];
        partNodes(d.nodes + 81*std::size_t(p.target), E + NT, p.part[0], target);
        partNodes(d.nodes + 81*std::size_t(p.source), E + NS, p.part[1], source);
        rad_hdiv::HexPairCoefficients(target, E + NT, p.contact.permT, p.contact.flipT, target, work);
        for (int k = 0; k < (E + NT == 3 ? 81 : 27); ++k) coefficients[162*q + k] = Real(work[k]);
        rad_hdiv::HexPairCoefficients(source, E + NS, p.contact.permS, p.contact.flipS, target, work);
        for (int k = 0; k < (E + NS == 3 ? 81 : 27); ++k) coefficients[162*q + 81 + k] = Real(work[k]);
    }
}

// One work item of the pair kernel per thread; the moments are always summed in FP64.
template<class Real, int E, int NT, int NS>
__global__ void integrate(const Real* coefficients, rad_hdiv::HexPairRule rule, bool cone, long long first, int count, double* moments)
{
    using Items = rad_hdiv::HexPairItems<Real, E, NT, NS>;
    const std::size_t t = blockIdx.x*std::size_t(blockDim.x) + threadIdx.x;
    if (t >= count) return;
    const int perPair = Items::Count(rule, cone), n = Items::Pair::Moments;
    const long long item = first + (long long)t;
    const std::size_t q = item/perPair;
    Real part[Items::Pair::Moments];
    const Real weight = Items::Evaluate(rule, cone, int(item%perPair), coefficients + 162*q, coefficients + 162*q + 81, part);
    for (int k = 0; k < n; ++k) atomicAdd(moments + q*n + k, double(weight*part[k]));
}

// Closed-form potential of the flat hosts: polynomial of every centred power (xi - 1/2)^e about the host centre.
constexpr int cellTable = 27*84, faceTable = 9*35, closedContact = -2;
struct Closed {
    double *tables, *centres;
    const double* maps;   // T of every image, as Far::map
    int cells;
    __device__ double* table(int h) const { return tables + (h < cells ? std::size_t(h)*cellTable : std::size_t(cells)*cellTable + std::size_t(h - cells)*faceTable); }
};
__global__ void closedTables(Device d, Closed z)
{
    for (int h = blockIdx.x*blockDim.x + threadIdx.x; h < d.hosts; h += gridDim.x*blockDim.x) {
        const double* nd = d.nodes + 81*std::size_t(h);
        const bool cell = h < z.cells;
        double lin[3][4], inverse = 0.0;
        if (!hexAffineForms(nd, cell, lin, inverse)) continue;
        hexCenterForms(nd, cell, lin, z.centres + 3*std::size_t(h));
        for (int a = 0; a < (cell ? 3 : 2); ++a) lin[a][0] -= 0.5;
        for (int k = 0; k < (cell ? 27 : 9); ++k) {
            const int e[3] = {k%3, (k/3)%3, k/9};
            hexMonomialCoeff(lin, inverse, cell, e, z.table(h) + std::size_t(k)*(cell ? 84 : 35));
        }
    }
}
// Mean of the two directed rules: a tensor rule on one host against the closed-form potential of the other.
template<int DT, int DS>
__global__ void closedPairs(Device d, Closed z, const Pair* pairs, const double* x, const double* w, int n, long long first, int count, double* moments)
{
    const std::size_t id = blockIdx.x*std::size_t(blockDim.x) + threadIdx.x;
    if (id >= count) return;
    constexpr int sizeT = DT == 3 ? 27 : 9, sizeS = DS == 3 ? 27 : 9;
    const int forward = DT == 3 ? n*n*n : n*n, both = forward + (DS == 3 ? n*n*n : n*n);
    const long long item = first + (long long)id;
    const std::size_t q = item/both;
    int k = int(item%both);
    const bool back = k >= forward;
    if (back) k -= forward;
    const Pair& p = pairs[q];
    const int outer = back ? p.source : p.target, inner = back ? p.target : p.source%d.hosts;
    const bool outerCell = (back ? DS : DT) == 3;
    const int sizeOuter = back ? sizeS : sizeT, sizeInner = back ? sizeT : sizeS;
    const double xi[3] = {x[k%n], x[(k/n)%n], outerCell ? x[k/(n*n)] : 0.5};
    const double weight = 0.5*w[k%n]*w[(k/n)%n]*(outerCell ? w[k/(n*n)] : 1.0);
    double X[3], at[3], potential[27];
    if (outerCell) hexMapX(d.nodes + 81*std::size_t(outer), xi, X); else quadMapX(d.nodes + 81*std::size_t(outer), xi, X);
    const double* t = z.maps + 9*std::size_t(back ? 0 : p.source/d.hosts);
    for (int a = 0; a < 3; ++a) at[a] = t[a]*X[0] + t[3 + a]*X[1] + t[6 + a]*X[2];
    for (int l = 0; l < sizeInner; ++l) potential[l] = 0.0;
    hexAffineInner(d.nodes + 81*std::size_t(inner), z.centres + 3*std::size_t(inner), sizeInner == 27, 2, at, sizeInner, potential, z.table(inner));
    for (int i = 0; i < sizeOuter; ++i) {
        const int e[3] = {i%3, (i/3)%3, i/9};
        double f = weight;
        for (int a = 0; a < 3; ++a) for (int r = 0; r < e[a]; ++r) f *= xi[a] - 0.5;
        for (int l = 0; l < sizeInner; ++l) atomicAdd(moments + q*sizeT*sizeS + (back ? l + sizeT*i : i + sizeT*l), f*potential[l]);
    }
}

template<int E, int NT, int NS>
__global__ void scatter(Device d, const Pair* pairs, int count, double* moments, const LeafSpan* leaves, double* out)
{
    using Integral = rad_hdiv::HexPairIntegral<E, NT, NS, double>;
    for (std::size_t q = blockIdx.x*std::size_t(blockDim.x) + threadIdx.x; q < count; q += gridDim.x*std::size_t(blockDim.x)) {
        const Pair& p = pairs[q];
        double* m = moments + q*Integral::Moments;
        int stepT[3] = {}, stepS[3] = {};
        if (p.contact.entity_dim == closedContact) {
            for (int a = 0, step = 1; a < E + NT; ++a, step *= 3) stepT[a] = step;
            for (int a = 0, step = rad_hdiv::IntPow(3, E + NT); a < E + NS; ++a, step *= 3) stepS[a] = step;
        }
        else rad_hdiv::HexPairReferenceMoments<E, NT, NS>(p.contact, m, stepT, stepS, true);
        double lo[3], len[3];
        if (divided(p.part[0])) { centredBox(p.part[0], lo, len); rad_hdiv::HexPartMoments(lo, len, E + NT, stepT, Integral::Moments, m); }
        if (divided(p.part[1])) { centredBox(p.part[1], lo, len); rad_hdiv::HexPartMoments(lo, len, E + NS, stepS, Integral::Moments, m); }
        const int t = p.target, s = p.source%d.hosts;
        const double factor = d.sign[p.source/d.hosts]*hexInvFourPi;
        for (int i = d.first[t]; i < d.first[t + 1]; ++i) for (int j = d.first[s]; j < d.first[s + 1]; ++j) {
            const int *x = d.exponents + 3*i, *y = d.exponents + 3*j;
            int k = 0;
            for (int c = 0; c < 3; ++c) k += x[c]*stepT[c] + y[c]*stepS[c];
            const long long a = d.position[i], b = d.position[j];
            if (p.leaf < 0) { if (i == j) atomicAdd(out + a, factor*m[k]); continue; }
            const LeafSpan& z = leaves[p.leaf];
            const double g = factor*m[k]/(d.scale[a]*d.scale[b]);
            if (a >= z.row && a < z.row + z.rows && b >= z.column && b < z.column + z.columns)
                atomicAdd(out + z.offset + (a - z.row)*z.columns + (b - z.column), g);
            if (t != s && b >= z.row && b < z.row + z.rows && a >= z.column && a < z.column + z.columns)
                atomicAdd(out + z.offset + (b - z.row)*z.columns + (a - z.column), g);
        }
    }
}

// ---- far leaves: one leaf per block of threads
constexpr int threads = 128, rankCap = 160, farRules = rad_hdiv::HexPairClasses - rad_hdiv::HexPairFarClass;
enum Status : int { unfinished = 0, approximated = 1, finished = 2, capped = -1, nonfinite = -2, notConverged = -3 };
struct Job {
    int m, n, rows, columns, cap, rowHosts, columnHosts;
    long long row, column, rowUse, columnUse, slot, x, y, u, w, residualRow, residualColumn, f0, f1, core;
    int rank, pointRank, status;
};
struct HostUse { int host, rule, point; };
struct Far {
    const double* points; const double* weights[2];   // weights[dim - 2]: point*27 + exponent triple
    const int *ruleStart, *dimension, *exponent;       // ruleStart[3*(dim-2)+rule], then the point counts from 6 on
    const double *scale, *map, *sign;                  // map: 3x3 row by row, T of every image; |x - T y| = |T^t x - y|
    int images, pointsPerHost;
};

__device__ inline double total(double value, double* shared)
{
    shared[threadIdx.x] = value;
    __syncthreads();
    for (int h = threads/2; h; h >>= 1) { if (threadIdx.x < h) shared[threadIdx.x] += shared[threadIdx.x + h]; __syncthreads(); }
    value = shared[0];
    __syncthreads();
    return value;
}
__device__ inline int largest(const double* a, int n, double* shared, int* index, double& best)
{
    double value = -1.0;
    int at = 0;
    for (int j = threadIdx.x; j < n; j += threads) if (fabs(a[j]) > value) { value = fabs(a[j]); at = j; }
    shared[threadIdx.x] = value; index[threadIdx.x] = at;
    __syncthreads();
    for (int h = threads/2; h; h >>= 1) {
        if (threadIdx.x < h) {
            const double other = shared[threadIdx.x + h];
            const int q = index[threadIdx.x + h];
            if (other > shared[threadIdx.x] || (other == shared[threadIdx.x] && q < index[threadIdx.x])) { shared[threadIdx.x] = other; index[threadIdx.x] = q; }
        }
        __syncthreads();
    }
    best = shared[0]; at = index[0];
    __syncthreads();
    return at;
}
__device__ inline double dot(const double* a, const double* b, int n, double* shared)
{
    double v = 0.0;
    for (int i = threadIdx.x; i < n; i += threads) v += a[i]*b[i];
    return total(v, shared);
}
__device__ inline void axpy(double f, const double* a, double* b, int n)
{
    for (int i = threadIdx.x; i < n; i += threads) b[i] += f*a[i];
    __syncthreads();
}

// Same steps and fixed seed as rad_hdiv::PointAcaPlus on the CPU.
__global__ void pointAca(Far f, Job* jobs, const HostUse* use, double* work, double eps)
{
    __shared__ double shared[threads];
    __shared__ int index[threads];
    const Job j = jobs[blockIdx.x];
    const int m = j.m, n = j.n;
    double *X = work + j.x, *Y = work + j.y, *U = work + j.u, *W = work + j.w, *rr = work + j.residualRow, *rc = work + j.residualColumn;
    for (int side = 0; side < 2; ++side) {
        double* x = side ? Y : X;
        const int count = side ? n : m;
        for (int h = 0; h < (side ? j.columnHosts : j.rowHosts); ++h) {
            const HostUse u = use[(side ? j.columnUse : j.rowUse) + h];
            const int slot = 3*(f.dimension[u.host] - 2) + u.rule, np = f.ruleStart[6 + slot];
            const double* p = f.points + 3*(std::size_t(u.host)*f.pointsPerHost + f.ruleStart[slot]);
            for (int i = threadIdx.x; i < np; i += threads) for (int k = 0; k < 3; ++k) x[std::size_t(k)*count + u.point + i] = p[3*i + k];
        }
    }
    __syncthreads();
    // Residual of point i of P against all points of Q; inverse: Q holds the sources.
    auto line = [&](const double* P, int np, int i, const double* Q, int nq, const double* A, const double* B, int k, bool inverse, double* out) {
        const double p[3] = {P[i], P[std::size_t(np) + i], P[2*std::size_t(np) + i]};
        for (int q = threadIdx.x; q < nq; q += threads) {
            double v = 0.0;
            for (int g = 0; g <= f.images; ++g) {
                const double* t = f.map + 9*g;
                double r2 = 0.0;
                for (int a = 0; a < 3; ++a) {
                    const double mapped = inverse ? t[a]*p[0] + t[3 + a]*p[1] + t[6 + a]*p[2] : t[3*a]*p[0] + t[3*a + 1]*p[1] + t[3*a + 2]*p[2];
                    const double d = mapped - Q[std::size_t(a)*nq + q];
                    r2 += d*d;
                }
                v += f.sign[g]*rsqrt(r2);
            }
            for (int l = 0; l < k; ++l) v -= A[std::size_t(l)*np + i]*B[std::size_t(l)*nq + q];
            out[q] = v;
        }
        __syncthreads();
    };
    unsigned long long state = 0x9E3779B97F4A7C15ull;
    auto next = [&](int bound) { state ^= state << 13; state ^= state >> 7; state ^= state << 17; return int(state%(unsigned long long)bound); };
    int refRow = next(m), refColumn = next(n), quiet = 0, stalls = 0, k = 0, status = capped;
    double norm2 = 0.0, best;
    line(X, m, refRow, Y, n, U, W, 0, true, rr);
    line(Y, n, refColumn, X, m, W, U, 0, false, rc);
    auto accepted = [&]() {
        for (int probe = 0; probe < 3; ++probe) {
            const int i = next(m), q = next(n);
            line(X, m, i, Y, n, U, W, k, true, rr);
            line(Y, n, q, X, m, W, U, k, false, rc);
            const double e = fmax(m*dot(rr, rr, n, shared), n*dot(rc, rc, m, shared));
            if (!(e <= 4.0*eps*eps*norm2) && !(k == 0 && e == 0.0)) { refRow = i; refColumn = q; return false; }
        }
        return true;
    };
    while (k < j.cap) {
        double *a = U + std::size_t(k)*m, *b = W + std::size_t(k)*n, rowBest, columnBest;
        int i, q;
        const int jr = largest(rr, n, shared, index, rowBest), ic = largest(rc, m, shared, index, columnBest);
        if (rowBest > columnBest) { q = jr; line(Y, n, q, X, m, W, U, k, false, a); i = largest(a, m, shared, index, best); line(X, m, i, Y, n, U, W, k, true, b); }
        else { i = ic; line(X, m, i, Y, n, U, W, k, true, b); q = largest(b, n, shared, index, best); line(Y, n, q, X, m, W, U, k, false, a); }
        const double pivot = a[i];
        __syncthreads();
        if (!isfinite(pivot)) { status = nonfinite; break; }
        if (pivot == 0.0) {
            if (accepted()) { status = approximated; break; }
            if (++stalls > 8) break;
            continue;
        }
        for (int z = threadIdx.x; z < m; z += threads) a[z] /= pivot;
        __syncthreads();
        const double fr = a[refRow], fc = b[refColumn];
        __syncthreads();
        axpy(-fr, b, rr, n);
        axpy(-fc, a, rc, m);
        const double t2 = dot(a, a, m, shared)*dot(b, b, n, shared);
        for (int l = 0; l < k; ++l) norm2 += 2.0*dot(U + std::size_t(l)*m, a, m, shared)*dot(W + std::size_t(l)*n, b, n, shared);
        norm2 += t2;
        quiet = t2 <= eps*eps*norm2 ? quiet + 1 : 0;
        ++k;
        if (quiet >= 2) {
            if (accepted()) { status = approximated; break; }
            quiet = 0;
            continue;
        }
        if (i == refRow) { refRow = next(m); line(X, m, refRow, Y, n, U, W, k, true, rr); }
        if (q == refColumn) { refColumn = next(n); line(Y, n, refColumn, X, m, W, U, k, false, rc); }
    }
    if (!threadIdx.x) { jobs[blockIdx.x].pointRank = k; jobs[blockIdx.x].status = k ? status : (status == nonfinite ? nonfinite : capped); }
}

// Classical Gram-Schmidt, twice; Q R is the input.
__device__ inline void orthonormal(double* Q, int n, int k, double* R, double* shared)
{
    for (int c = 0; c < k; ++c) {
        double* v = Q + std::size_t(c)*n;
        const double before = sqrt(dot(v, v, n, shared));
        if (!threadIdx.x) for (int l = 0; l < k; ++l) R[std::size_t(c)*k + l] = 0.0;
        __syncthreads();
        for (int pass = 0; pass < 2; ++pass) for (int l = 0; l < c; ++l) {
            const double* q = Q + std::size_t(l)*n;
            const double h = dot(q, v, n, shared);
            axpy(-h, q, v, n);
            if (!threadIdx.x) R[std::size_t(c)*k + l] += h;
        }
        double z = sqrt(dot(v, v, n, shared));
        if (!(z > 1e-14*before)) z = 0.0;
        for (int i = threadIdx.x; i < n; i += threads) v[i] = z > 0.0 ? v[i]/z : 0.0;
        if (!threadIdx.x) R[std::size_t(c)*k + c] = z;
        __syncthreads();
    }
}

__global__ void recompress(Far f, Job* jobs, const HostUse* use, const int* slots, double* work, double eps)
{
    __shared__ double shared[threads];
    __shared__ int index[rankCap];
    __shared__ int moved;
    const Job j = jobs[blockIdx.x];
    if (j.status != approximated) return;
    const int k = j.pointRank;
    double *F[2] = {work + j.f0, work + j.f1}, *O[2] = {work + j.u, work + j.w};
    const std::size_t square = std::size_t(j.cap)*j.cap;
    double *A = work + j.core, *V = A + square, *R0 = V + square, *R1 = R0 + square;
    for (int side = 0; side < 2; ++side) {   // projection on the normalized charges
        const int n = side ? j.columns : j.rows, m = side ? j.n : j.m;
        const long long p0 = side ? j.column : j.row, h0 = side ? j.columnUse : j.rowUse, s0 = j.slot + (side ? j.rows : 0);
        const double factor = side ? 1.0 : hexInvFourPi;
        for (std::size_t z = threadIdx.x; z < std::size_t(n)*k; z += threads) {
            const int i = z%n, l = z/n;
            const HostUse u = use[h0 + slots[s0 + i]];
            const int dim = f.dimension[u.host] - 2, slot = 3*dim + u.rule, np = f.ruleStart[6 + slot];
            const double* w = f.weights[dim] + std::size_t(27)*f.ruleStart[slot] + f.exponent[p0 + i];
            const double* g = O[side] + std::size_t(l)*m + u.point;
            double v = 0.0;
            for (int p = 0; p < np; ++p) v += w[27*p]*g[p];
            F[side][z] = factor*v/f.scale[p0 + i];
        }
        __syncthreads();
    }
    orthonormal(F[0], j.rows, k, R0, shared);
    orthonormal(F[1], j.columns, k, R1, shared);
    for (int z = threadIdx.x; z < k*k; z += threads) {
        const int i = z%k, c = z/k;
        double v = 0.0;
        for (int l = (i > c ? i : c); l < k; ++l) v += R0[std::size_t(l)*k + i]*R1[std::size_t(l)*k + c];
        A[z] = v; V[z] = i == c;
    }
    __syncthreads();
    const int even = k + (k & 1);
    bool done = k < 2;
    for (int sweep = 0; sweep < 30 && !done; ++sweep) {   // one-sided Jacobi, round-robin column pairs
        if (!threadIdx.x) moved = 0;
        __syncthreads();
        for (int round = 0; round < even - 1; ++round) {
            const int t = threadIdx.x;
            if (t < even/2) {
                int a = t ? 1 + (t - 1 + round)%(even - 1) : 0, b = 1 + (even - 2 - t + round)%(even - 1);
                if (a > b) { const int z = a; a = b; b = z; }
                if (b < k) {
                    double *x = A + std::size_t(a)*k, *y = A + std::size_t(b)*k, aa = 0.0, bb = 0.0, ab = 0.0;
                    for (int i = 0; i < k; ++i) { aa += x[i]*x[i]; bb += y[i]*y[i]; ab += x[i]*y[i]; }
                    if (fabs(ab) > 1e-14*sqrt(aa*bb) && fabs(ab) > 1e-300) {
                        moved = 1;
                        const double theta = (bb - aa)/(2.0*ab), tangent = (theta >= 0.0 ? 1.0 : -1.0)/(fabs(theta) + sqrt(1.0 + theta*theta));
                        const double co = 1.0/sqrt(1.0 + tangent*tangent), si = co*tangent;
                        for (int pass = 0; pass < 2; ++pass) {
                            for (int i = 0; i < k; ++i) { const double p = x[i], q = y[i]; x[i] = co*p - si*q; y[i] = si*p + co*q; }
                            x = V + std::size_t(a)*k; y = V + std::size_t(b)*k;
                        }
                    }
                }
            }
            __syncthreads();
        }
        done = !moved;
        __syncthreads();
    }
    for (int c = threadIdx.x; c < k; c += threads) {
        double v = 0.0;
        for (int i = 0; i < k; ++i) v += A[std::size_t(c)*k + i]*A[std::size_t(c)*k + i];
        R0[c] = v;
    }
    __syncthreads();
    if (!threadIdx.x) {
        for (int c = 0; c < k; ++c) index[c] = c;
        for (int a = 0; a < k; ++a) {
            int b = a;
            for (int c = a + 1; c < k; ++c) if (R0[index[c]] > R0[index[b]]) b = c;
            const int z = index[a]; index[a] = index[b]; index[b] = z;
        }
    }
    __syncthreads();
    double all = 0.0, tail = 0.0;
    for (int c = 0; c < k; ++c) all += R0[c];
    int rank = k;
    while (rank > 1 && tail + R0[index[rank - 1]] <= 0.49*eps*eps*all) { tail += R0[index[rank - 1]]; --rank; }
    for (int side = 0; side < 2; ++side) {
        const int n = side ? j.columns : j.rows;
        const double* M = side ? V : A;
        for (std::size_t z = threadIdx.x; z < std::size_t(n)*rank; z += threads) {
            const int i = z%n, l = index[z/n];
            double v = 0.0;
            for (int p = 0; p < k; ++p) v += F[side][std::size_t(p)*n + i]*M[std::size_t(l)*k + p];
            O[side][z] = v;
        }
    }
    __syncthreads();
    if (!threadIdx.x) { jobs[blockIdx.x].rank = rank; jobs[blockIdx.x].status = !isfinite(all) || !(all > 0.0) ? nonfinite : done ? finished : notConverged; }
}

struct Move { long long from, to, count; };
__global__ void gather(const Move* moves, const double* from, double* to)
{
    const Move q = moves[blockIdx.x];
    for (long long i = threadIdx.x; i < q.count; i += threads) to[q.to + i] = from[q.from + i];
}
__global__ void rootEnergy(long long n, double* energy, int* invalid)
{
    const long long i = blockIdx.x*(long long)blockDim.x + threadIdx.x;
    if (i >= n) return;
    if (!(energy[i] > 0.0) || !isfinite(energy[i])) atomicExch(invalid, 1);
    energy[i] = sqrt(energy[i]);
}
__global__ void toChargeOrder(long long n, const int* position, const double* scale, double* out)
{
    const long long i = blockIdx.x*(long long)blockDim.x + threadIdx.x;
    if (i < n) out[i] = scale[position[i]];
}
__global__ void findNonfinite(long long n, const double* a, int* invalid)
{
    for (long long i = blockIdx.x*(long long)blockDim.x + threadIdx.x; i < n; i += (long long)gridDim.x*blockDim.x)
        if (!isfinite(a[i])) *invalid = 1;
}
} // namespace hex_two_stage

// Has the interface of FlatAcaOracle: compress() fixes the ranks before the plan exists, fillDense()
// writes the coefficients on the stream of the resident matrix.
class HexTwoStageOracle {
    using Pair = hex_two_stage::Pair;
    using LeafSpan = hex_two_stage::LeafSpan;
    static constexpr int classes = rad_hdiv::HexPairClasses, closedGroups = classes*16, groups = closedGroups + 4, pairBatch = 60000;
    const FlatBlock& block;
    FlatAcaOptions options;
    FlatAcaPartition partition;
    cudaStream_t stream = nullptr;
    int hosts = 0, images = 0;
    HostVector<int> first, position, hostAt;            // hostAt: host at a leaf position
    HostVector<double> nodes, centre, radius, maps, signs, ruleX[classes], ruleW[classes];
    HostVector<char> flat;
    bool elongated = false;                             // near pairs of flat hosts take the closed form
    int order = 1;
    Buffer<double> deviceNodes, scale, deviceSigns, deviceRules, moments, closedTables, closedCentres, closedMaps;
    Buffer<int> deviceFirst, deviceExponents, devicePosition, invalid;
    Buffer<Pair> devicePairs;
    Buffer<char> coefficients;
    struct Kept { std::size_t block, rank, chunk, u, v; };
    HostVector<Kept> kept;
    HostVector<HostUnique<Buffer<double>>> chunks;
    HostVector<std::size_t> rankOf;
    bool compressed = false;
    std::size_t live = 0;

    template<class T, class V> void upload(Buffer<T>& buffer, const V& values, const char* payload)
    {
        flatReserve(checkedProduct(values.size(), sizeof(T)), "HEX two-stage Gram GPU reserve would be exceeded");
        buffer.upload(values);
        record(payload, "H2D", checkedProduct(values.size(), sizeof(T)));
    }
    template<class T> void reserve(Buffer<T>& buffer, std::size_t count)
    {
        flatReserve(checkedProduct(count, sizeof(T)), "HEX two-stage Gram GPU reserve would be exceeded");
        buffer.allocate(count);
    }
    void launched() { check(cudaGetLastError()); ++launches; }
    void clearFlag() { check(cudaMemsetAsync(invalid.data, 0, sizeof(int), stream)); }
    int readFlag(const char* payload)
    {
        int value = 0;
        check(cudaMemcpyAsync(&value, invalid.data, sizeof(int), cudaMemcpyDeviceToHost, stream));
        check(cudaStreamSynchronize(stream));
        record(payload, "D2H", sizeof(int));
        return value;
    }
    int dimension(int host) const { return std::size_t(host) < block.cellCount() ? 3 : 2; }
    int nodeCount(int host) const { return dimension(host) == 3 ? 27 : 9; }
    double ratio(int target, int source) const
    {
        const double* a = &centre[3*std::size_t(target)];
        const double* b = &centre[3*std::size_t(source)];
        return std::sqrt((a[0]-b[0])*(a[0]-b[0]) + (a[1]-b[1])*(a[1]-b[1]) + (a[2]-b[2])*(a[2]-b[2]))/(radius[target] + radius[source]);
    }
    // Adds a pair, divided where the CPU divides it, to the lists by class, shared entity and dimensions.
    template<class Lists> void enlist(Pair pair, Lists&& at) const
    {
        const int s = pair.source%hosts, dT = dimension(pair.target), dS = dimension(s);
        const auto put = [&](int separation, const radia_hdiv_typed::HexAdjacency& found) {
            pair.contact.entity_dim = found.entity_dim;
            std::copy_n(found.permT, 3, pair.contact.permT); std::copy_n(found.flipT, 3, pair.contact.flipT);
            std::copy_n(found.permS, 3, pair.contact.permS); std::copy_n(found.flipS, 3, pair.contact.flipS);
            at((separation*4 + std::max(0, found.entity_dim))*4 + (dT - 2)*2 + dS - 2).push_back(pair);
        };
        pair.part[0] = pair.part[1] = hex_two_stage::Part{};
        const int whole = rad_hdiv::HexPairClass(ratio(pair.target, pair.source));
        if (whole >= rad_hdiv::HexPairFarClass) { put(whole, {-1, {0, 1, 2}, {0, 0, 0}, {0, 1, 2}, {0, 0, 0}}); return; }
        // The CPU integrates a BDM1 pair that would be divided, or take the closed form, with another rule: the results would differ.
        const bool undivided = order == 1, bothFlat = !undivided && flat[pair.target] && flat[s];
        const auto closed = [&] {
            pair.part[0] = pair.part[1] = hex_two_stage::Part{};
            pair.contact = {hex_two_stage::closedContact, {0, 1, 2}, {0, 0, 0}, {0, 1, 2}, {0, 0, 0}};
            at(closedGroups + (dT - 2)*2 + dS - 2).push_back(pair);
        };
        if (bothFlat && elongated) { closed(); return; }
        const rad_hdiv::HexPart target(&nodes[81*std::size_t(pair.target)], dT), source(&nodes[81*std::size_t(pair.source)], dS);
        const auto store = [](const rad_hdiv::HexPart& from, hex_two_stage::Part& to) {
            for (int a = 0; a < 3; ++a) {
                to.level[a] = (unsigned char)std::lround(-std::log2(from.len[a]));
                to.index[a] = (unsigned short)std::lround(from.lo[a]/from.len[a]);
            }
        };
        if (bothFlat) {
            const auto count = [](const rad_hdiv::HexPart&, const rad_hdiv::HexPart&, int, const radia_hdiv_typed::HexAdjacency&) {};
            if (!rad_hdiv::HexDividePair(target, source, count, rad_hdiv::HexSplitMaxFlatParts)) { closed(); return; }
        }
        if (!rad_hdiv::HexDividePair(target, source, [&](const rad_hdiv::HexPart& a, const rad_hdiv::HexPart& b, int separation, const radia_hdiv_typed::HexAdjacency& contact) {
                store(a, pair.part[0]);
                store(b, pair.part[1]);
                put(separation, contact);
            }, undivided ? 1 : rad_hdiv::HexSplitMaxDeviceParts)) {
            if (undivided)
                throw std::invalid_argument("BDM1 HEX with Precision='fp32' takes no elements or gaps beyond a length ratio of 5 and no contact over a part of a face (hosts "
                    + std::to_string(pair.target) + " and " + std::to_string(s) + ", image " + std::to_string(pair.source/hosts) + "): use Precision='fp64' or order=2");
            throw std::invalid_argument("The device HEX pair kernel cannot divide a pair of curved or distorted hosts that is too thin, too close or not conforming: refine the long directions of the elements there, or line up the meshes on both sides");
        }
    }
    hex_two_stage::Device device() const
    {
        return {deviceNodes.data, deviceFirst.data, deviceExponents.data, devicePosition.data, deviceSigns.data, scale.data, hosts};
    }
    template<class Real, int E, int NT, int NS>
    void run(const HostVector<Pair>& pairs, int separation, const LeafSpan* leaves, double* out)
    {
        using Items = rad_hdiv::HexPairItems<Real, E, NT, NS>;
        constexpr int count = Items::Pair::Moments;
        const rad_hdiv::HexPairRule rule{rad_hdiv::HexPairOrders[separation], deviceRules.data + 32*separation, deviceRules.data + 32*separation + 16};
        const bool cone = separation == 0;
        Real* work = reinterpret_cast<Real*>(coefficients.data);
        for (std::size_t begin = 0; begin < pairs.size(); begin += pairBatch) {
            const int here = int(std::min<std::size_t>(pairBatch, pairs.size() - begin));
            check(cudaMemcpyAsync(devicePairs.data, pairs.data() + begin, here*sizeof(Pair), cudaMemcpyHostToDevice, stream));
            check(cudaMemsetAsync(moments.data, 0, std::size_t(here)*count*sizeof(double), stream));
            hex_two_stage::prepare<Real, E, NT, NS><<<64, 64, 0, stream>>>(device(), devicePairs.data, here, work);
            launched();
            // Bounded launches keep each kernel short on display-attached GPUs.
            const long long all = (long long)here*Items::Count(rule, cone);
            constexpr long long step = 1 << 20;
            for (long long start = 0; start < all; start += step) {
                const int items = int(std::min(step, all - start));
                hex_two_stage::integrate<Real, E, NT, NS><<<unsigned((items + 63)/64), 64, 0, stream>>>(work, rule, cone, start, items, moments.data);
                launched();
            }
            hex_two_stage::scatter<E, NT, NS><<<256, 64, 0, stream>>>(device(), devicePairs.data, here, moments.data, leaves, out);
            launched();
            check(cudaStreamSynchronize(stream));   // the pair list is pageable and reused
            pairBytes += here*sizeof(Pair);
            pairCounts[0] += here;
        }
    }
    void prepareClosed()
    {
        if (closedTables.size) return;
        const std::size_t cells = block.cellCount();
        reserve(closedTables, cells*hex_two_stage::cellTable + (hosts - cells)*hex_two_stage::faceTable);
        reserve(closedCentres, 3*std::size_t(hosts));
        upload(closedMaps, maps, "closed_form_maps");
        live += (closedTables.size + closedCentres.size + closedMaps.size)*sizeof(double);
        ownedBytes = std::max(ownedBytes, live);
        hex_two_stage::closedTables<<<64, 64, 0, stream>>>(device(), closedData());
        launched();
    }
    hex_two_stage::Closed closedData() const { return {closedTables.data, closedCentres.data, closedMaps.data, int(block.cellCount())}; }
    template<int DT, int DS>
    void runClosed(HostVector<Pair>& pairs, const LeafSpan* leaves, double* out)
    {
        if (pairs.empty()) return;
        prepareClosed();
        const int n = int(block.ruleOut.size());
        const long long both = (DT == 3 ? n*n*n : n*n) + (DS == 3 ? n*n*n : n*n);
        const double* rule = deviceRules.data + 32*classes;
        for (std::size_t begin = 0; begin < pairs.size(); begin += pairBatch) {
            const int here = int(std::min<std::size_t>(pairBatch, pairs.size() - begin));
            check(cudaMemcpyAsync(devicePairs.data, pairs.data() + begin, here*sizeof(Pair), cudaMemcpyHostToDevice, stream));
            check(cudaMemsetAsync(moments.data, 0, std::size_t(here)*(DT == 3 ? 27 : 9)*(DS == 3 ? 27 : 9)*sizeof(double), stream));
            constexpr long long step = 1 << 18;
            for (long long start = 0; start < here*both; start += step) {
                const int items = int(std::min(step, here*both - start));
                hex_two_stage::closedPairs<DT, DS><<<unsigned((items + 63)/64), 64, 0, stream>>>(device(), closedData(), devicePairs.data, rule, rule + 16, n, start, items, moments.data);
                launched();
            }
            hex_two_stage::scatter<0, DT, DS><<<256, 64, 0, stream>>>(device(), devicePairs.data, here, moments.data, leaves, out);
            launched();
            check(cudaStreamSynchronize(stream));   // the pair list is pageable and reused
            pairBytes += here*sizeof(Pair);
            pairCounts[1] += here;
        }
        pairs.clear();
    }
    void integrateGroups(HostVector<HostVector<Pair>>& all, const LeafSpan* leaves, double* out)
    {
        for (int q = 0; q < classes; ++q) {
            const auto go = [&](auto e, auto dT, auto dS) {
                constexpr int E = decltype(e)::value, NT = decltype(dT)::value - E, NS = decltype(dS)::value - E;
                auto& pairs = all[(q*4 + E)*4 + (NT + E - 2)*2 + NS + E - 2];
                if (pairs.empty()) return;
                if (block.fp32Pairs) run<float, E, NT, NS>(pairs, q, leaves, out);
                else run<double, E, NT, NS>(pairs, q, leaves, out);
                pairs.clear();
            };
            #define RADIA_HEX_GROUP(E, A, B) go(std::integral_constant<int, E>{}, std::integral_constant<int, A>{}, std::integral_constant<int, B>{});
            RADIA_HEX_GROUP(0,3,3) RADIA_HEX_GROUP(0,3,2) RADIA_HEX_GROUP(0,2,3) RADIA_HEX_GROUP(0,2,2)
            if (q) continue;
            RADIA_HEX_GROUP(1,3,3) RADIA_HEX_GROUP(1,3,2) RADIA_HEX_GROUP(1,2,3) RADIA_HEX_GROUP(1,2,2)
            RADIA_HEX_GROUP(2,3,3) RADIA_HEX_GROUP(2,3,2) RADIA_HEX_GROUP(2,2,3) RADIA_HEX_GROUP(2,2,2)
            RADIA_HEX_GROUP(3,3,3)
            #undef RADIA_HEX_GROUP
        }
        runClosed<2, 2>(all[closedGroups], leaves, out); runClosed<2, 3>(all[closedGroups + 1], leaves, out);
        runClosed<3, 2>(all[closedGroups + 2], leaves, out); runClosed<3, 3>(all[closedGroups + 3], leaves, out);
    }
    // Run work(worker, item) for item = 0..count-1 on a few host threads; the first error is rethrown.
    template<class Work> static void parallel(std::size_t count, Work work)
    {
        std::atomic<std::size_t> next{0};
        std::exception_ptr error;
        std::mutex guard;
        const auto body = [&](int id) {
            try { for (std::size_t i; (i = next++) < count;) work(id, i); }
            catch (...) { std::lock_guard<std::mutex> lock(guard); if (!error) error = std::current_exception(); next = count; }
        };
        std::vector<std::thread> pool;
        for (int id = 1; id < workers(); ++id) pool.emplace_back(body, id);
        body(0);
        for (auto& t : pool) t.join();
        if (error) std::rethrow_exception(error);
    }
    static int workers() { return int(std::min(8u, std::max(1u, std::thread::hardware_concurrency()))); }
    static void gauss(int n, HostVector<double>& x, HostVector<double>& w)   // on [0,1]
    {
        x.assign(16, 1.0); w.assign(16, 0.0);
        for (int i = 0; i < n; ++i) {
            double z = std::cos(3.14159265358979323846*(i + 0.75)/(n + 0.5)), slope = 1.0;
            for (int step = 0; step < 100; ++step) {
                double p0 = 1.0, p1 = z;
                for (int k = 2; k <= n; ++k) { const double p2 = ((2*k - 1)*z*p1 - (k - 1)*p0)/k; p0 = p1; p1 = p2; }
                slope = n*(z*p1 - p0)/(z*z - 1.0);
                const double move = p1/slope;
                z -= move;
                if (std::fabs(move) < 1e-15) break;
            }
            x[n - 1 - i] = 0.5*(1.0 + z);
            w[n - 1 - i] = 1.0/((1.0 - z*z)*slope*slope);
        }
    }
public:
    HostVector<FlatTransfer> transfers{HostFaultAllocator<FlatTransfer>("aca.transfers")};
    std::size_t ownedBytes = 0, launches = 0, pairBytes = 0;
    int invalidCode = 0;
    std::array<unsigned long long, 2> pairCounts{};
    FlatAcaStats stats;

    // One ledger row per payload; the batches of a payload add up.
    void record(const char* payload, const char* direction, std::size_t bytes)
    {
        for (auto& t : transfers) if (std::string(t.payload) == payload && std::string(t.direction) == direction) { t.bytes += bytes; return; }
        transfers.push_back({payload, direction, bytes});
    }
    static bool supports(const FlatBlock& b)
    {
        return b.hex && b.hostTypes.empty() && (b.fp32Pairs || std::any_of(b.expo.begin(), b.expo.end(), [](int e) { return e == 2; }));
    }
    HexTwoStageOracle(const FlatBlock& b, FlatAcaOptions o, FlatAcaPartition p) : block(b), options(o), partition(std::move(p))
    {
        block.validate();
        options.validate();
        if (options.expansionOrder) throw std::invalid_argument("The two-stage HEX Gram takes no kernel expansion order");
        check(cudaStreamCreateWithFlags(&stream, cudaStreamNonBlocking));
    }
    HexTwoStageOracle(const HexTwoStageOracle&) = delete;
    HexTwoStageOracle& operator=(const HexTwoStageOracle&) = delete;
    ~HexTwoStageOracle() { if (stream) { cudaStreamSynchronize(stream); cudaStreamDestroy(stream); } }

    const HostVector<std::size_t>& permutation() const { return partition.permutation; }

    void compress(bool nearOnly = false)
    {
        if (compressed || nearOnly) throw std::invalid_argument("The two-stage HEX Gram is compressed once and as a whole");
        prepareHosts();
        selfEnergy();
        rankOf.assign(partition.blocks.size(), 0);
        const auto started = std::chrono::steady_clock::now();
        approximateFar();
        stats.acaMicroseconds = elapsed(started);
        std::sort(kept.begin(), kept.end(), [](const Kept& a, const Kept& b) { return a.block < b.block; });
        stats.elements = hosts;
        stats.lowrankLeaves = kept.size();
        stats.denseLeaves = partition.blocks.size() - kept.size();
        for (std::size_t b = 0; b < partition.blocks.size(); ++b)
            if (!rankOf[b]) stats.denseCoefficients += partition.blocks[b].rows*partition.blocks[b].columns;
        compressed = true;
    }
    template<class LeafType> HostVector<LeafType> leaves() const
    {
        if (!compressed) throw std::logic_error("The two-stage HEX Gram is not compressed");
        HostVector<LeafType> result;
        for (std::size_t b = 0; b < partition.blocks.size(); ++b) {
            const auto& s = partition.blocks[b];
            LeafType leaf{};
            leaf.row = s.row; leaf.column = s.column; leaf.rows = s.rows; leaf.columns = s.columns;
            leaf.rank = rankOf[b]; leaf.deferred = true;
            result.push_back(std::move(leaf));
        }
        return result;
    }
    void fillDense(const Plan& p, double* out, const std::size_t*, double* residentScale, cudaStream_t residentStream)
    {
        const std::size_t n = block.charges();
        if (!compressed || p.n != n || p.deferredLowrank.size() != kept.size() ||
            p.deferredDense.size() + kept.size() != partition.blocks.size() || !p.uploads.empty())
            throw std::invalid_argument("The plan does not match the two-stage HEX partition");
        for (std::size_t i = 0; i < n; ++i) if (p.permutation[i] != partition.permutation[i]) throw std::invalid_argument("The plan permutation differs from the two-stage HEX partition");
        check(cudaStreamSynchronize(residentStream));
        check(cudaMemsetAsync(out, 0, checkedProduct(p.coefficientCount, sizeof(double)), stream));
        for (std::size_t k = 0; k < kept.size(); ++k) {
            const auto& span = p.deferredLowrank[k];
            const auto& b = partition.blocks[kept[k].block];
            if (span.row != b.row || span.column != b.column || span.rank != kept[k].rank) throw std::invalid_argument("Two-stage low-rank span mismatch");
            const double* from = chunks[kept[k].chunk]->data;
            check(cudaMemcpyAsync(out + span.a, from + kept[k].v, span.columns*span.rank*sizeof(double), cudaMemcpyDeviceToDevice, stream));
            check(cudaMemcpyAsync(out + span.b, from + kept[k].u, span.rows*span.rank*sizeof(double), cudaMemcpyDeviceToDevice, stream));
        }
        check(cudaStreamSynchronize(stream));
        chunks.clear();
        const auto started = std::chrono::steady_clock::now();
        fillNear(p, out);
        hex_two_stage::toChargeOrder<<<unsigned((n + 255)/256), 256, 0, stream>>>((long long)n, devicePosition.data, scale.data, residentScale);
        launched();
        clearFlag();
        hex_two_stage::findNonfinite<<<256, 256, 0, stream>>>((long long)p.coefficientCount, out, invalid.data);
        launched();
        if ((invalidCode = readFlag("dense_flag"))) throw std::runtime_error("The two-stage HEX Gram produced a nonfinite entry");
        record("host_pairs", "H2D", pairBytes);
        stats.denseMicroseconds = elapsed(started);
        devicePairs.release(); coefficients.release(); moments.release(); closedTables.release(); closedCentres.release();   // room for the tiles of the matrix
    }
private:
    static std::size_t elapsed(std::chrono::steady_clock::time_point from)
    {
        return std::size_t(std::chrono::duration<double, std::micro>(std::chrono::steady_clock::now() - from).count());
    }
    void prepareHosts()
    {
        const std::size_t n = block.charges(), cells = block.cellCount();
        HostVector<int> count, global;
        HexPrepared::layout(block, first, count, global, order);
        hosts = int(first.size());
        images = int(block.images.size());
        for (int h = hosts - 1, end = int(n); h >= 0; --h) { if (!count[h]) first[h] = end; end = first[h]; }
        first.push_back(int(n));
        position.assign(n, 0);
        hostAt.assign(n, 0);
        for (std::size_t i = 0; i < n; ++i) { position[partition.permutation[i]] = int(i); hostAt[i] = global[partition.permutation[i]]; }
        maps.assign(9*std::size_t(images + 1), 0.0);
        signs.assign(std::size_t(images + 1), 1.0);
        maps[0] = maps[4] = maps[8] = 1.0;
        for (int g = 1; g <= images; ++g) {   // rotation about z, then the mirror flips
            const HexImage& image = block.images[g - 1];
            const double c = image.rotated != 0.0 ? image.c : 1.0, s = image.rotated != 0.0 ? image.s : 0.0;
            const double rotation[9] = {c, -s, 0.0, s, c, 0.0, 0.0, 0.0, 1.0};
            for (int a = 0; a < 3; ++a) for (int b = 0; b < 3; ++b) maps[9*std::size_t(g) + 3*a + b] = image.flip[a]*rotation[3*a + b];
            signs[g] = image.sign;
        }
        const std::size_t entities = std::size_t(hosts)*(images + 1);
        if (entities > std::size_t(INT_MAX)) throw std::invalid_argument("Too many HEX hosts and images");
        nodes.assign(81*entities, 0.0); centre.assign(3*entities, 0.0); radius.assign(entities, 0.0);
        for (std::size_t e = 0; e < entities; ++e) {
            const int h = int(e%hosts), g = int(e/hosts), points = nodeCount(h);
            const double* from = std::size_t(h) < cells ? &block.cells[81*std::size_t(h)] : &block.faces[27*(h - cells)];
            double* to = &nodes[81*e];
            for (int i = 0; i < points; ++i) for (int a = 0; a < 3; ++a) {
                if (g) for (int b = 0; b < 3; ++b) to[3*i + a] += maps[9*std::size_t(g) + 3*a + b]*from[3*i + b];
                else to[3*i + a] = from[3*i + a];
                centre[3*e + a] += to[3*i + a]/points;
            }
            for (int i = 0; i < points; ++i)
                radius[e] = std::max(radius[e], std::hypot(to[3*i] - centre[3*e], to[3*i + 1] - centre[3*e + 1], to[3*i + 2] - centre[3*e + 2]));
        }
        for (int h = 0; h < hosts; ++h) flat.push_back(char(rad_hdiv::HexFlat(rad_hdiv::HexPart(&nodes[81*std::size_t(h)], dimension(h)))));
        elongated = rad_hdiv::HexFlatMeshElongated(nodes.data(), cells);
        HostVector<double> rules(32*(classes + 1), 0.0);   // the last one is the outer rule of the closed form
        if (block.ruleOut.size() > 16) throw std::invalid_argument("The outer HEX rule takes at most 16 points per direction");
        std::copy(block.ruleOut.begin(), block.ruleOut.end(), rules.begin() + 32*classes);
        std::copy(block.ruleOutW.begin(), block.ruleOutW.end(), rules.begin() + 32*classes + 16);
        for (int q = 0; q < classes; ++q) {
            gauss(rad_hdiv::HexPairOrders[q], ruleX[q], ruleW[q]);
            std::copy(ruleX[q].begin(), ruleX[q].end(), rules.begin() + 32*q);
            std::copy(ruleW[q].begin(), ruleW[q].end(), rules.begin() + 32*q + 16);
        }
        upload(deviceNodes, nodes, "host_nodes");
        upload(deviceSigns, signs, "image_signs");
        upload(deviceRules, rules, "quadrature");
        upload(deviceFirst, first, "charge_first");
        upload(deviceExponents, block.expo, "charge_exponents");
        upload(devicePosition, position, "charge_positions");
        reserve(scale, n); reserve(invalid, 1); reserve(devicePairs, pairBatch);
        reserve(coefficients, std::size_t(162)*pairBatch*(block.fp32Pairs ? sizeof(float) : sizeof(double)));
        reserve(moments, std::size_t(729)*pairBatch);
        live = (nodes.size() + signs.size() + rules.size() + n + moments.size)*sizeof(double) + (first.size() + 4*n + 1)*sizeof(int)
            + pairBatch*sizeof(Pair) + coefficients.size;
        ownedBytes = live;
    }
    // Normalization by the self energy of the charge itself, without its images: positive in every symmetry.
    void selfEnergy()
    {
        HostVector<HostVector<Pair>> all(groups);
        for (int h = 0; h < hosts; ++h) if (first[h] < first[h + 1]) enlist(Pair{h, h, -1, {}, {}}, [&](int group) -> auto& { return all[group]; });
        check(cudaMemsetAsync(scale.data, 0, std::size_t(block.charges())*sizeof(double), stream));   // the parts of a host add up
        integrateGroups(all, nullptr, scale.data);
        clearFlag();
        hex_two_stage::rootEnergy<<<unsigned((block.charges() + 255)/256), 256, 0, stream>>>((long long)block.charges(), scale.data, invalid.data);
        launched();
        if ((invalidCode = readFlag("energy_flag"))) throw std::runtime_error("The two-stage HEX Gram has a nonpositive self energy");
    }
    struct FarLeaf { std::size_t block; HostVector<hex_two_stage::HostUse> use[2]; HostVector<int> slot[2]; int points[2]; bool separated; };
    void approximateFar()
    {
        using namespace hex_two_stage;
        HostVector<int> starts(12, 0);
        int perHost = 0;
        for (int d = 0; d < 2; ++d) {
            int at = 0;
            for (int o = 0; o < farRules; ++o) {
                const int m = rad_hdiv::HexPairOrders[rad_hdiv::HexPairFarClass + o], points = d ? m*m*m : m*m;
                starts[3*d + o] = at; starts[6 + 3*d + o] = points; at += points;
            }
            perHost = std::max(perHost, at);
        }
        static_assert(farRules == 3, "rule table layout");
        HostVector<double> points(3*std::size_t(hosts)*perHost, 0.0), weights[2];
        const auto lagrange = [](double t, int a) { return a == 0 ? (1.0 - t)*(1.0 - 2.0*t) : a == 1 ? 4.0*t*(1.0 - t) : t*(2.0*t - 1.0); };
        const auto each = [&](int d, auto body) {
            for (int o = 0; o < farRules; ++o) {
                const int q = rad_hdiv::HexPairFarClass + o, m = rad_hdiv::HexPairOrders[q];
                for (int k = 0; k < (d ? m : 1); ++k) for (int j = 0; j < m; ++j) for (int i = 0; i < m; ++i) body(q, i, j, k);
            }
        };
        for (int d = 0; d < 2; ++d) each(d, [&](int q, int i, int j, int k) {
            const double *x = ruleX[q].data(), *w = ruleW[q].data();
            for (int e = 0; e < 27; ++e)
                weights[d].push_back(!d && e >= 9 ? 0.0 : w[i]*w[j]*(d ? w[k] : 1.0)*std::pow(x[i] - 0.5, e%3)*std::pow(x[j] - 0.5, e/3%3)*(d ? std::pow(x[k] - 0.5, e/9) : 1.0));
        });
        for (int h = 0; h < hosts; ++h) {
            const int d = dimension(h) - 2;
            double* p = &points[3*std::size_t(h)*perHost];
            each(d, [&](int q, int i, int j, int k) {
                const double* x = ruleX[q].data();
                for (int a = 0; a < nodeCount(h); ++a) {
                    const double s = lagrange(x[i], a%3)*lagrange(x[j], a/3%3)*(d ? lagrange(x[k], a/9) : 1.0);
                    for (int c = 0; c < 3; ++c) p[c] += s*nodes[81*std::size_t(h) + 3*a + c];
                }
                p += 3;
            });
        }
        HostVector<FarLeaf> distant;
        for (std::size_t b = 0; b < partition.blocks.size(); ++b) if (partition.blocks[b].admissible) { distant.push_back({}); distant.back().block = b; }
        stats.admissibleBlocks = distant.size();
        if (distant.empty()) return;
        HostVector<int> exponent(block.charges(), 0), dimensions(hosts, 0);
        for (std::size_t i = 0; i < block.charges(); ++i) exponent[position[i]] = block.expo[3*i] + 3*block.expo[3*i + 1] + 9*block.expo[3*i + 2];
        for (int h = 0; h < hosts; ++h) dimensions[h] = dimension(h);
        Buffer<double> devicePoints, deviceWeights[2], deviceMaps;
        Buffer<int> deviceStarts, deviceDimensions, deviceExponent;
        upload(devicePoints, points, "far_points"); upload(deviceWeights[0], weights[0], "far_weights"); upload(deviceWeights[1], weights[1], "far_weights");
        upload(deviceMaps, maps, "far_images"); upload(deviceStarts, starts, "far_rules"); upload(deviceDimensions, dimensions, "host_dimensions");
        upload(deviceExponent, exponent, "leaf_exponents");
        const Far table{devicePoints.data, {deviceWeights[0].data, deviceWeights[1].data}, deviceStarts.data, deviceDimensions.data,
            deviceExponent.data, scale.data, deviceMaps.data, deviceSigns.data, images, perHost};
        parallel(distant.size(), [&](int, std::size_t z) {
            FarLeaf& leaf = distant[z];
            const auto& b = partition.blocks[leaf.block];
            HostVector<double> closest[2];
            for (int side = 0; side < 2; ++side) {
                std::map<int, int> seen;
                const std::size_t begin = side ? b.column : b.row, count = side ? b.columns : b.rows;
                for (std::size_t i = 0; i < count; ++i) {
                    const int h = hostAt[begin + i];
                    const auto it = seen.emplace(h, int(leaf.use[side].size()));
                    if (it.second) leaf.use[side].push_back({h, 0, 0});
                    leaf.slot[side].push_back(it.first->second);
                }
                closest[side].assign(leaf.use[side].size(), 1e300);
            }
            for (std::size_t i = 0; i < closest[0].size(); ++i) for (std::size_t j = 0; j < closest[1].size(); ++j) for (int g = 0; g <= images; ++g) {
                const double r = ratio(leaf.use[0][i].host, leaf.use[1][j].host + g*hosts);
                closest[0][i] = std::min(closest[0][i], r);
                closest[1][j] = std::min(closest[1][j], r);
            }
            leaf.separated = true;
            for (int side = 0; side < 2; ++side) {
                int at = 0;
                for (std::size_t i = 0; i < closest[side].size(); ++i) {
                    const int separation = rad_hdiv::HexPairClass(closest[side][i]);
                    if (separation < rad_hdiv::HexPairFarClass) { leaf.separated = false; break; }
                    auto& u = leaf.use[side][i];
                    u.rule = separation - rad_hdiv::HexPairFarClass;
                    u.point = at;
                    at += starts[6 + 3*(dimension(u.host) - 2) + u.rule];
                }
                leaf.points[side] = at;
            }
        });
        // Leaves with a pair below the far classes are stored dense.
        distant.erase(std::remove_if(distant.begin(), distant.end(), [](const FarLeaf& l) { return !l.separated; }), distant.end());
        std::sort(distant.begin(), distant.end(), [](const FarLeaf& a, const FarLeaf& b) { return a.points[0] + a.points[1] > b.points[0] + b.points[1]; });
        for (std::size_t z = 0; z < distant.size();) {
            std::size_t freeBytes, totalBytes;
            check(cudaMemGetInfo(&freeBytes, &totalBytes));
            const long long limit = (long long)(std::min<std::size_t>(std::size_t(3) << 30, freeBytes/3)/sizeof(double));
            HostVector<Job> jobs;
            HostVector<std::size_t> owner;
            HostVector<int> slots;
            HostVector<HostUse> use;
            long long at = 0;
            for (; z < distant.size(); ++z) {
                const FarLeaf& leaf = distant[z];
                const auto& b = partition.blocks[leaf.block];
                Job j{};
                j.m = leaf.points[0]; j.n = leaf.points[1]; j.rows = int(b.rows); j.columns = int(b.columns);
                j.row = (long long)b.row; j.column = (long long)b.column;
                j.cap = std::min({rankCap, j.rows, j.columns, int(options.maxRank)});
                j.rowHosts = int(leaf.use[0].size()); j.columnHosts = int(leaf.use[1].size());
                const long long k = j.cap, need = k*(j.m + j.n + j.rows + j.columns) + 4ll*(j.m + j.n) + 4*k*k;
                if (!jobs.empty() && at + need > limit) break;
                j.rowUse = (long long)use.size(); use.insert(use.end(), leaf.use[0].begin(), leaf.use[0].end());
                j.columnUse = (long long)use.size(); use.insert(use.end(), leaf.use[1].begin(), leaf.use[1].end());
                j.slot = (long long)slots.size();
                for (const auto& s : leaf.slot) slots.insert(slots.end(), s.begin(), s.end());
                const auto take = [&](long long count) { const long long begin = at; at += count; return begin; };
                j.x = take(3ll*j.m); j.y = take(3ll*j.n); j.residualRow = take(j.n); j.residualColumn = take(j.m);
                j.u = take(k*j.m); j.w = take(k*j.n); j.f0 = take(k*j.rows); j.f1 = take(k*j.columns); j.core = take(4*k*k);
                jobs.push_back(j);
                owner.push_back(leaf.block);
            }
            Buffer<double> work; Buffer<Job> deviceJobs; Buffer<HostUse> deviceUse; Buffer<int> deviceSlots;
            reserve(work, std::size_t(at));
            upload(deviceJobs, jobs, "far_leaves"); upload(deviceUse, use, "far_leaf_hosts"); upload(deviceSlots, slots, "far_leaf_charges");
            ownedBytes = std::max(ownedBytes, live + std::size_t(at)*sizeof(double));
            pointAca<<<unsigned(jobs.size()), threads, 0, stream>>>(table, deviceJobs.data, deviceUse.data, work.data, 0.3*options.eps);
            launched();
            recompress<<<unsigned(jobs.size()), threads, 0, stream>>>(table, deviceJobs.data, deviceUse.data, deviceSlots.data, work.data, options.eps);
            launched();
            check(cudaMemcpyAsync(jobs.data(), deviceJobs.data, jobs.size()*sizeof(Job), cudaMemcpyDeviceToHost, stream));
            check(cudaStreamSynchronize(stream));
            record("aca_rank_status", "D2H", jobs.size()*sizeof(Job));
            ++stats.batches;
            HostVector<Move> moves;
            long long used = 0;
            for (std::size_t i = 0; i < jobs.size(); ++i) {
                const Job& j = jobs[i];
                if (j.status == nonfinite) throw std::runtime_error("Two-stage ACA produced a nonfinite value");
                if (j.status == notConverged) throw std::runtime_error("The SVD of a two-stage ACA leaf did not converge");
                if (j.status != finished) {
                    if (!options.rankCapDense) throw std::runtime_error("ACA leaf reached max_rank without converging");
                    ++stats.rankCapPromotions;
                    continue;
                }
                if ((long long)j.rank*(j.rows + j.columns) >= (long long)j.rows*j.columns) { ++stats.storagePromotions; continue; }
                const long long u = (long long)j.rank*j.rows, v = (long long)j.rank*j.columns;
                kept.push_back({owner[i], std::size_t(j.rank), chunks.size(), std::size_t(used), std::size_t(used + u)});
                moves.push_back({j.u, used, u}); moves.push_back({j.w, used + u, v});
                used += u + v;
                rankOf[owner[i]] = std::size_t(j.rank);
                stats.rankSum += j.rank; stats.kernelRankSum += j.pointRank; stats.maxRank = std::max(stats.maxRank, std::size_t(j.rank));
                stats.factorCoefficients += std::size_t(u + v);
            }
            if (!used) continue;
            auto chunk = makeHostUnique<Buffer<double>>("aca.chunk");
            reserve(*chunk, std::size_t(used));
            Buffer<Move> deviceMoves;
            upload(deviceMoves, moves, "aca_factor_moves");
            gather<<<unsigned(moves.size()), threads, 0, stream>>>(deviceMoves.data, work.data, chunk->data);
            launched();
            check(cudaStreamSynchronize(stream));
            chunks.push_back(std::move(chunk));
            live += std::size_t(used)*sizeof(double);
            ownedBytes = std::max(ownedBytes, live + std::size_t(at)*sizeof(double));
        }
    }
    void fillNear(const Plan& p, double* out)
    {
        HostVector<LeafSpan> spans;
        for (const auto& s : p.deferredDense) spans.push_back({(long long)s.row, (long long)s.column, (long long)s.rows, (long long)s.columns, (long long)s.offset});
        if (spans.empty()) return;
        Buffer<LeafSpan> deviceSpans;
        upload(deviceSpans, spans, "dense_spans");
        const int lanes = workers();
        HostVector<HostVector<Pair>> all(std::size_t(lanes)*groups), merged(groups);
        constexpr std::size_t batch = 4000;
        for (std::size_t begin = 0; begin < spans.size(); begin += batch) {
            parallel(std::min(batch, spans.size() - begin), [&](int id, std::size_t z) {
                const LeafSpan& s = spans[begin + z];
                const auto hostsOf = [&](long long from, long long count) {
                    std::vector<int> h(hostAt.begin() + from, hostAt.begin() + from + count);
                    std::sort(h.begin(), h.end());
                    h.erase(std::unique(h.begin(), h.end()), h.end());
                    return h;
                };
                std::vector<std::pair<int, int>> list;
                for (int a : hostsOf(s.row, s.rows)) for (int b : hostsOf(s.column, s.columns)) list.push_back(std::minmax(a, b));
                std::sort(list.begin(), list.end());
                list.erase(std::unique(list.begin(), list.end()), list.end());
                for (const auto& q : list) for (int g = 0; g <= images; ++g) {
                    enlist(Pair{q.first, q.second + g*hosts, int(begin + z), {}, {}}, [&](int group) -> auto& { return all[std::size_t(id)*groups + group]; });
                }
            });
            for (std::size_t i = 0; i < all.size(); ++i) { auto& to = merged[i%groups]; to.insert(to.end(), all[i].begin(), all[i].end()); all[i].clear(); }
            integrateGroups(merged, deviceSpans.data, out);
        }
    }
};
} // namespace radia_hmatrix_cuda
