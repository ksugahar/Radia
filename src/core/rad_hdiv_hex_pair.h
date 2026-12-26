#pragma once
// Pair integral of tensor monomials (degree <= 2 per axis) over two Q2 HEX/QUAD hosts that share a
// vertex, edge, face or the whole host, by the pair-domain Duffy rule with sum factorization.
// No point tables: each loop contracts one axis of the geometry polynomials on the way in and
// expands one axis of the moments on the way out. Plain loops over fixed arrays, usable on CPU and GPU.
#include <cmath>
#ifdef __CUDACC__
#define RAD_HEX_PAIR_HD __host__ __device__
#else
#define RAD_HEX_PAIR_HD
#endif

namespace rad_hdiv {

constexpr int HexPairMaxOrder = 16;

// Gauss orders by separation class: touching hosts (pair-domain Duffy), then centre distance over the sum
// of the host radii (largest node distance from the node mean) below 0.7, 1.25, 3 and 6, and beyond.
constexpr int HexPairClasses = 6;
constexpr int HexPairOrders[HexPairClasses] = {8, 12, 8, 6, 4, 3};
RAD_HEX_PAIR_HD inline int HexPairClass(double ratio)
{
    return ratio < 0.7 ? 1 : ratio < 1.25 ? 2 : ratio < 3.0 ? 3 : ratio < 6.0 ? 4 : 5;
}
// First class of the two-stage far leaves; its rules place the points of the low-rank approximation.
constexpr int HexPairFarClass = 3;
// Largest length-scale ratio (edges of a host, or edge over gap of separate hosts) the kernel is verified for.
// One limit for BDM1 and BDM2 on both backends; the margin gives congruent elements of ratio 5 the same rule.
constexpr double HexPairMaxAnisotropy = 5.0*(1.0 + 1e-9);

RAD_HEX_PAIR_HD constexpr int IntPow(int base, int n) { return n == 0 ? 1 : base*IntPow(base, n - 1); }

template<class Real> struct PackSize { static constexpr int value = 1; };
RAD_HEX_PAIR_HD inline void LoadPack(const double* from, double& to) { to = *from; }
RAD_HEX_PAIR_HD inline double SumPack(double value) { return value; }
RAD_HEX_PAIR_HD inline void LoadPack(const double* from, float& to) { to = float(*from); }
RAD_HEX_PAIR_HD inline double SumPack(float value) { return value; }

// x and w are padded to a multiple of 8 entries with x = 1 and w = 0, so a pack may read past n.
struct HexPairRule { int n; const double* x; const double* w; };

// E shared axes, NT / NS remaining axes of the target / source host.
RAD_HEX_PAIR_HD inline double InverseSqrt(double v) { return 1.0/std::sqrt(v); }
RAD_HEX_PAIR_HD inline float InverseSqrt(float v) { return 1.0f/sqrtf(v); }

// Real is double, or a pack of radial nodes evaluated together.
// P: coefficients per axis of the geometry, 3 for a Q2 map and 2 where the squares vanish (straight edges).
template<int E, int NT, int NS, class Real, int P = 3> struct HexPairIntegral {
    static constexpr int Shared = IntPow(P, E);
    static constexpr int FreeMoments = IntPow(5, E);
    static constexpr int PairMoments = IntPow(9, E);
    static constexpr int SourceMoments = PairMoments*IntPow(3, NS);
    static constexpr int Moments = SourceMoments*IntPow(3, NT);
    static constexpr int Cone = E + NT + NS;

    HexPairRule rule;
    int dominant;
    Real sign[3];
    Real w, scale, lo[3], len[3];
    bool negative[3];

    RAD_HEX_PAIR_HD int Count(int axis) const { return axis == dominant ? 1 : rule.n; }
    RAD_HEX_PAIR_HD Real Node(int axis, int i) const { return axis == dominant ? w : scale*Real(rule.x[i]); }
    RAD_HEX_PAIR_HD Real Weight(int axis, int i) const { return axis == dominant ? Real(1.0) : Real(rule.w[i]); }

    template<int Size> RAD_HEX_PAIR_HD static void Contract(const Real* in, Real z, Real* out)
    {
        if constexpr (P == 2) for (int k = 0; k < Size; ++k) out[k] = in[k] + z*in[Size + k];
        else for (int k = 0; k < Size; ++k) out[k] = in[k] + z*(in[Size + k] + z*in[2*Size + k]);
    }

    // Innermost line: distance quadratic in the free coordinate, moments 0..Degree of 1/r.
    template<int Degree> RAD_HEX_PAIR_HD void Line(const Real* dx, const Real* dy, const Real* dz,
        int n, const Real* z, const Real* wz, Real* moments) const
    {
        Real sum[Degree + 1];
        for (int k = 0; k <= Degree; ++k) sum[k] = Real(0.0);
        const Real x0 = dx[0], x1 = dx[1], y0 = dy[0], y1 = dy[1], v0 = dz[0], v1 = dz[1];
        for (int q = 0; q < n; ++q) {
            const Real zq = z[q];
            Real x, y, v;
            if constexpr (P == 2) { x = x0 + zq*x1; y = y0 + zq*y1; v = v0 + zq*v1; }
            else { x = x0 + zq*(x1 + zq*dx[2]); y = y0 + zq*(y1 + zq*dy[2]); v = v0 + zq*(v1 + zq*dz[2]); }
            Real f = wz[q]*InverseSqrt(x*x + y*y + v*v);
            sum[0] += f;
            if constexpr (Degree >= 1) { f *= zq; sum[1] += f; }
            if constexpr (Degree >= 2) { f *= zq; sum[2] += f; }
            if constexpr (Degree >= 3) { f *= zq; sum[3] += f; }
            if constexpr (Degree >= 4) { f *= zq; sum[4] += f; }
        }
        for (int k = 0; k <= Degree; ++k) moments[k] = sum[k];
    }

    // Free coordinate of shared axis A; D holds 3 components of 3^(A+1) coefficients.
    template<int A> RAD_HEX_PAIR_HD void Free(const Real* D, Real* moments) const
    {
        constexpr int size = IntPow(P, A), child = IntPow(5, A);
        if constexpr (A == 0) {
            Real z[HexPairMaxOrder], wz[HexPairMaxOrder];
            for (int q = 0; q < rule.n; ++q) { z[q] = lo[0] + len[0]*Real(rule.x[q]) - Real(0.5); wz[q] = len[0]*Real(rule.w[q]); }
            Line<4>(D, D + P, D + 2*P, rule.n, z, wz, moments);
        } else {
            for (int k = 0; k < 5*child; ++k) moments[k] = Real(0.0);
            for (int i = 0; i < rule.n; ++i) {
                const Real z = lo[A] + len[A]*Real(rule.x[i]) - Real(0.5);
                Real inner[3*size], m[child];
                for (int c = 0; c < 3; ++c) Contract<size>(D + P*size*c, z, inner + size*c);
                Free<A - 1>(inner, m);
                Real p = len[A]*Real(rule.w[i]);
                for (int a = 0; a < 5; ++a) {
                    for (int k = 0; k < child; ++k) moments[a*child + k] += p*m[k];
                    p *= z;
                }
            }
        }
    }

    // Relative coordinate u of shared axis A: source z_S = z_T + u.
    template<int A> RAD_HEX_PAIR_HD void Relative(const Real* T, const Real* S, Real* out)
    {
        constexpr int post = IntPow(9, A), pre = IntPow(5, E - 1 - A), stride = IntPow(P, A);
        for (int k = 0; k < pre*9*post; ++k) out[k] = Real(0.0);
        for (int i = 0; i < Count(A); ++i) {
            const Real distance = Node(A, i), u = sign[A]*distance;
            const Real weight = Weight(A, i);
            lo[A] = negative[A] ? distance : Real(0.0);
            len[A] = Real(1.0) - distance;
            Real shifted[3*Shared], child[pre*5*post];
            for (int k = 0; k < 3*Shared; ++k) {
                const int digit = (k/stride)%P;
                shifted[k] = S[k];
                if constexpr (P == 2) { if (digit == 0) shifted[k] += u*S[k + stride]; }
                else {
                    if (digit == 0) shifted[k] += u*(S[k + stride] + u*S[k + 2*stride]);
                    if (digit == 1) shifted[k] += Real(2.0)*u*S[k + stride];
                }
            }
            if constexpr (A > 0) Relative<A - 1>(T, shifted, child);
            else {
                for (int k = 0; k < 3*Shared; ++k) shifted[k] = T[k] - shifted[k];
                Free<E - 1>(shifted, child);
            }
            // z_T^a (z_T + u)^b from the moments z_T^(a+c).
            const Real shift[3][3] = {{Real(1.0), Real(0.0), Real(0.0)}, {u, Real(1.0), Real(0.0)}, {u*u, Real(2.0)*u, Real(1.0)}};
            for (int p = 0; p < pre; ++p)
                for (int a = 0; a < 3; ++a) for (int b = 0; b < 3; ++b) {
                    Real* dst = out + (p*9 + 3*a + b)*post;
                    for (int c = 0; c <= b; ++c) {
                        const Real* src = child + (p*5 + a + c)*post;
                        const Real f = weight*shift[b][c];
                        for (int k = 0; k < post; ++k) dst[k] += f*src[k];
                    }
                }
        }
    }

    // Remaining source axes, highest first.
    template<int L> RAD_HEX_PAIR_HD void Source(const Real* T, const Real* S, Real* out)
    {
        if constexpr (L == 0) {
            if constexpr (E > 0) Relative<E - 1>(T, S, out);
        } else {
            constexpr int size = Shared*IntPow(P, L - 1), child = PairMoments*IntPow(3, L - 1);
            const int axis = E + NT + L - 1;
            if constexpr (E == 0 && L == 1) {
                Real D[3*P], z[HexPairMaxOrder], wz[HexPairMaxOrder];
                for (int c = 0; c < 3; ++c) {
                    D[P*c] = T[c] - S[P*c];
                    for (int k = 1; k < P; ++k) D[P*c + k] = -S[P*c + k];
                }
                const int n = Count(axis);
                for (int q = 0; q < n; ++q) { z[q] = Node(axis, q) - Real(0.5); wz[q] = Weight(axis, q); }
                Line<2>(D, D + P, D + 2*P, n, z, wz, out);
            } else {
                for (int k = 0; k < 3*child; ++k) out[k] = Real(0.0);
                for (int i = 0; i < Count(axis); ++i) {
                    const Real z = Node(axis, i) - Real(0.5);
                    Real inner[3*size], m[child];
                    for (int c = 0; c < 3; ++c) Contract<size>(S + P*size*c, z, inner + size*c);
                    Source<L - 1>(T, inner, m);
                    Real p = Weight(axis, i);
                    for (int a = 0; a < 3; ++a) {
                        for (int k = 0; k < child; ++k) out[a*child + k] += p*m[k];
                        p *= z;
                    }
                }
            }
        }
    }

    // Remaining target axes, highest first; the shared entity lies at coordinate 1 of these axes.
    template<int L> RAD_HEX_PAIR_HD void Target(const Real* T, const Real* S, Real* out)
    {
        if constexpr (L == 0) Source<NS>(T, S, out);
        else {
            constexpr int size = Shared*IntPow(P, L - 1), child = SourceMoments*IntPow(3, L - 1);
            const int axis = E + L - 1;
            for (int k = 0; k < 3*child; ++k) out[k] = Real(0.0);
            for (int i = 0; i < Count(axis); ++i) {
                const Real z = Real(0.5) - Node(axis, i);
                Real inner[3*size], m[child];
                for (int c = 0; c < 3; ++c) Contract<size>(T + P*size*c, z, inner + size*c);
                Target<L - 1>(inner, S, m);
                Real p = Weight(axis, i);
                for (int a = 0; a < 3; ++a) {
                    for (int k = 0; k < child; ++k) out[a*child + k] += p*m[k];
                    p *= z;
                }
            }
        }
    }
};

// Q2 nodes -> 3 components of coefficients of powers of (zeta - 1/2) in the canonical axes of the pair.
// Centred powers keep the rounding of the moments small enough for a single-precision integrand.
RAD_HEX_PAIR_HD inline void HexPairCoefficients(const double* nodes, int dim, const int* perm,
    const int* flip, const double* origin, double* coefficient)
{
    const int count = dim == 3 ? 27 : 9;
    const int stride[3] = {1, 3, 9};
    for (int k = 0; k < count; ++k) {
        int from = 0;
        for (int a = 0; a < dim; ++a) {
            const int digit = (k/stride[a])%3;
            from += stride[perm[a]]*(flip[a] ? 2 - digit : digit);
        }
        for (int c = 0; c < 3; ++c) coefficient[count*c + k] = nodes[3*from + c] - origin[c];
    }
    for (int a = 0; a < dim; ++a)
        for (int k = 0; k < 3*count; ++k) {
            if ((k%count/stride[a])%3) continue;
            const double f0 = coefficient[k], f1 = coefficient[k + stride[a]], f2 = coefficient[k + 2*stride[a]];
            coefficient[k] = f1;
            coefficient[k + stride[a]] = f2 - f0;
            coefficient[k + 2*stride[a]] = 2.0*f0 - 4.0*f1 + 2.0*f2;
        }
}

// Work items of a pair: subdomains (dominant axis, sign pattern) times packs of radial nodes. They are
// independent; the pair's moments are the sum over all items. A disjoint pair (E = 0, cone = false)
// takes the plain product rule: one subdomain, no cone.
template<class Real, int E, int NT, int NS, int P = 3> struct HexPairItems {
    using Pair = HexPairIntegral<E, NT, NS, Real, P>;
    static constexpr int Patterns = 1 << E;
    RAD_HEX_PAIR_HD static int Packs(const HexPairRule& rule)
    {
        return (rule.n + PackSize<Real>::value - 1)/PackSize<Real>::value;
    }
    RAD_HEX_PAIR_HD static int Count(const HexPairRule& rule, bool cone)
    {
        return (cone ? Pair::Cone*Patterns : 1)*Packs(rule);
    }
    // Moments of one item in the canonical axes; the return value is their common weight.
    RAD_HEX_PAIR_HD static Real Evaluate(const HexPairRule& rule, bool cone, int item,
        const Real* target, const Real* source, Real* part)
    {
        Pair pair;
        pair.rule = rule;
        const int pack = item%Packs(rule), subdomain = item/Packs(rule);
        pair.dominant = subdomain/Patterns;
        for (int k = 0; k < E; ++k) {
            pair.negative[k] = ((subdomain%Patterns) >> k) & 1;
            pair.sign[k] = pair.negative[k] ? Real(-1.0) : Real(1.0);
        }
        Real weight;
        LoadPack(rule.x + pack*PackSize<Real>::value, pair.w);
        LoadPack(rule.w + pack*PackSize<Real>::value, weight);
        pair.scale = Real(1.0);
        if (cone) {
            pair.scale = pair.w;
            for (int k = 1; k < Pair::Cone; ++k) weight *= pair.w;
        }
        pair.template Target<NT>(target, source, part);
        return weight;
    }
};

// Canonical axes -> the hosts' own reference axes (without 1/(4 pi)).
// strideT[a] / strideS[a]: step of the exponent of reference axis a in moments.
// centred: powers of (xi - 1/2), which survive storage in single precision; otherwise powers of xi.
template<int E, int NT, int NS, class Adjacency>
RAD_HEX_PAIR_HD void HexPairReferenceMoments(const Adjacency& adj, double* moments, int* strideT, int* strideS, bool centred = false)
{
    using Pair = HexPairIntegral<E, NT, NS, double>;
    // Powers of (zeta - 1/2) -> powers of xi = zeta or 1 - zeta.
    auto toReference = [&](int stride, int flip) {
        for (int k = 0; k < Pair::Moments; ++k) {
            if ((k/stride)%3) continue;
            const double m0 = moments[k], m2 = moments[k + 2*stride];
            const double m1 = flip ? -moments[k + stride] : moments[k + stride];
            moments[k + stride] = centred ? m1 : m1 + 0.5*m0;
            if (!centred) moments[k + 2*stride] = m2 + m1 + 0.25*m0;
        }
    };
    for (int k = 0; k < E + NT; ++k) {
        const int stride = k < E ? 3*IntPow(9, k) : Pair::SourceMoments*IntPow(3, k - E);
        strideT[adj.permT[k]] = stride;
        toReference(stride, adj.flipT[k]);
    }
    for (int k = 0; k < E + NS; ++k) {
        const int stride = k < E ? IntPow(9, k) : Pair::PairMoments*IntPow(3, k - E);
        strideS[adj.permS[k]] = stride;
        toReference(stride, adj.flipS[k]);
    }
}

// Squares up to this fraction of the largest linear coefficient are left out: the geometry moves by no more than that.
constexpr double HexPairStraightTolerance = 1e-12;

RAD_HEX_PAIR_HD inline bool HexPairIsStraight(const double* coefficient, int dim)
{
    const int count = dim == 3 ? 27 : 9;
    double square = 0.0, linear = 0.0;
    for (int k = 0; k < 3*count; ++k) {
        const int i = k%count;
        const double size = std::fabs(coefficient[k]);
        if (i%3 == 2 || (i/3)%3 == 2 || i/9 == 2) { if (size > square) square = size; }
        else if (i && size > linear) linear = size;
    }
    return square <= HexPairStraightTolerance*linear;
}
// In place: 3^dim -> 2^dim coefficients per component.
RAD_HEX_PAIR_HD inline void HexPairDropSquares(double* coefficient, int dim)
{
    const int count = dim == 3 ? 27 : 9;
    int to = 0;
    for (int k = 0; k < 3*count; ++k) {
        const int i = k%count;
        if (i%3 < 2 && (i/3)%3 < 2 && i/9 < 2) coefficient[to++] = coefficient[k];
    }
}

template<class Real, int E, int NT, int NS, int P, class Workspace>
RAD_HEX_PAIR_HD void HexPairSumItems(const HexPairRule& rule, bool cone, Workspace& work)
{
    using Items = HexPairItems<Real, E, NT, NS, P>;
    for (int k = 0; k < Items::Pair::Moments; ++k) work.moments[k] = 0.0;
    for (int item = 0; item < Items::Count(rule, cone); ++item) {
        const Real weight = Items::Evaluate(rule, cone, item, work.target, work.source, work.part);
        for (int k = 0; k < Items::Pair::Moments; ++k) work.moments[k] += SumPack(weight*work.part[k]);
    }
}

template<class Real, int E, int NT, int NS, class Adjacency, class Workspace>
RAD_HEX_PAIR_HD void HexPairDuffyMoments(const double* target, const double* source, const Adjacency& adj,
    HexPairRule rule, Workspace& work, int* strideT, int* strideS)
{
    double coefficient[2][81];
    HexPairCoefficients(target, E + NT, adj.permT, adj.flipT, target, coefficient[0]);
    HexPairCoefficients(source, E + NS, adj.permS, adj.flipS, target, coefficient[1]);
    const bool straight = HexPairIsStraight(coefficient[0], E + NT) && HexPairIsStraight(coefficient[1], E + NS);
    if (straight) { HexPairDropSquares(coefficient[0], E + NT); HexPairDropSquares(coefficient[1], E + NS); }
    for (int k = 0; k < 81; ++k) { work.target[k] = Real(coefficient[0][k]); work.source[k] = Real(coefficient[1][k]); }
    if (straight) HexPairSumItems<Real, E, NT, NS, 2>(rule, adj.entity_dim >= 0, work);
    else HexPairSumItems<Real, E, NT, NS, 3>(rule, adj.entity_dim >= 0, work);
    HexPairReferenceMoments<E, NT, NS>(adj, work.moments, strideT, strideS);
}

template<class Real> struct HexPairWorkspace {
    double moments[729] = {};
    Real target[81], source[81], part[729];
};

} // namespace rad_hdiv
