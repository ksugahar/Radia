#pragma once
// Two-stage low-rank block of a Galerkin Laplace matrix. Stage 1: ACA+ on 1/|x-y| between quadrature
// points. Stage 2 (caller): project on the charges, then recompress by QR and SVD. A pivot therefore
// costs one row and one column of 1/r values instead of pair integrals.
#include <immintrin.h>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <vector>

namespace rad_hdiv {

struct PointCloud {
    std::vector<double> x, y, z;
    int size() const { return (int)x.size(); }
    void add(const double* p) { x.push_back(p[0]); y.push_back(p[1]); z.push_back(p[2]); }
};

struct AcaImage { double map[9]; double sign; };   // orthogonal map of the source points, row by row

inline void AcaMap(const AcaImage& g, bool inverse, const double* v, double* o)
{
    for (int a = 0; a < 3; ++a) {
        o[a] = 0.0;
        for (int b = 0; b < 3; ++b) o[a] += g.map[inverse ? 3*b + a : 3*a + b]*v[b];
    }
}

inline void AddInverseDistance(const PointCloud& c, double px, double py, double pz, double sign, double* out)
{
    const int n = c.size();
    const __m256d ax = _mm256_set1_pd(px), ay = _mm256_set1_pd(py), az = _mm256_set1_pd(pz), s = _mm256_set1_pd(sign);
    int i = 0;
    for (; i + 4 <= n; i += 4) {
        const __m256d dx = _mm256_sub_pd(_mm256_loadu_pd(&c.x[i]), ax), dy = _mm256_sub_pd(_mm256_loadu_pd(&c.y[i]), ay), dz = _mm256_sub_pd(_mm256_loadu_pd(&c.z[i]), az);
        const __m256d r = _mm256_sqrt_pd(_mm256_add_pd(_mm256_add_pd(_mm256_mul_pd(dx, dx), _mm256_mul_pd(dy, dy)), _mm256_mul_pd(dz, dz)));
        _mm256_storeu_pd(out + i, _mm256_add_pd(_mm256_loadu_pd(out + i), _mm256_div_pd(s, r)));
    }
    for (; i < n; ++i) out[i] += sign/std::sqrt((c.x[i]-px)*(c.x[i]-px) + (c.y[i]-py)*(c.y[i]-py) + (c.z[i]-pz)*(c.z[i]-pz));
}

inline double AcaDot(const double* a, const double* b, int n)
{
    __m256d s = _mm256_setzero_pd(), t = s;
    int i = 0;
    for (; i + 8 <= n; i += 8) {
        s = _mm256_add_pd(s, _mm256_mul_pd(_mm256_loadu_pd(a + i), _mm256_loadu_pd(b + i)));
        t = _mm256_add_pd(t, _mm256_mul_pd(_mm256_loadu_pd(a + i + 4), _mm256_loadu_pd(b + i + 4)));
    }
    double v[4];
    _mm256_storeu_pd(v, _mm256_add_pd(s, t));
    double sum = v[0] + v[1] + v[2] + v[3];
    for (; i < n; ++i) sum += a[i]*b[i];
    return sum;
}

inline void AcaAxpy(double f, const double* x, double* y, int n)
{
    const __m256d g = _mm256_set1_pd(f);
    int i = 0;
    for (; i + 4 <= n; i += 4) _mm256_storeu_pd(y + i, _mm256_add_pd(_mm256_loadu_pd(y + i), _mm256_mul_pd(g, _mm256_loadu_pd(x + i))));
    for (; i < n; ++i) y[i] += f*x[i];
}

inline int AcaArgMax(const std::vector<double>& v)
{
    int best = 0;
    for (int i = 1; i < (int)v.size(); ++i) if (std::fabs(v[i]) > std::fabs(v[best])) best = i;
    return best;
}

// Kernel ~ U W^T, columns stored one after another. Returns the rank, or -1 when kmax is not enough.
inline int PointAcaPlus(const PointCloud& X, const PointCloud& Y, const std::vector<AcaImage>& images, double eps, int kmax,
                        std::vector<double>& U, std::vector<double>& W)
{
    const int m = X.size(), n = Y.size();
    U.clear(); W.clear();
    auto row = [&](int i, std::vector<double>& out) {
        out.assign(n, 0.0);
        AddInverseDistance(Y, X.x[i], X.y[i], X.z[i], 1.0, out.data());
        for (const auto& g : images) { const double p[3] = {X.x[i], X.y[i], X.z[i]}; double q[3]; AcaMap(g, true, p, q); AddInverseDistance(Y, q[0], q[1], q[2], g.sign, out.data()); }
        for (size_t k = 0; k*n < W.size(); ++k) AcaAxpy(-U[k*m + i], &W[k*n], out.data(), n);
    };
    auto column = [&](int j, std::vector<double>& out) {
        out.assign(m, 0.0);
        AddInverseDistance(X, Y.x[j], Y.y[j], Y.z[j], 1.0, out.data());
        for (const auto& g : images) { const double p[3] = {Y.x[j], Y.y[j], Y.z[j]}; double q[3]; AcaMap(g, false, p, q); AddInverseDistance(X, q[0], q[1], q[2], g.sign, out.data()); }
        for (size_t k = 0; k*m < U.size(); ++k) AcaAxpy(-W[k*n + j], &U[k*m], out.data(), m);
    };
    std::uint64_t state = 0x9E3779B97F4A7C15ull;   // fixed seed: the same block always gives the same factors
    auto next = [&](int bound) { state ^= state << 13; state ^= state >> 7; state ^= state << 17; return (int)(state % (std::uint64_t)bound); };
    int refRow = next(m), refCol = next(n), quiet = 0, stalls = 0;
    std::vector<double> rr, rc, a, b;
    row(refRow, rr); column(refCol, rc);
    double norm2 = 0.0;
    // The reference slices can vanish while the block does not (odd images, clustered pairs): accept only
    // when unused random rows and columns are small as well, otherwise go on from the largest of them.
    auto accepted = [&](int rank) {
        for (int probe = 0; probe < 3; ++probe) {
            const int i = next(m), j = next(n);
            row(i, rr); column(j, rc);
            const double e = std::max(m*AcaDot(rr.data(), rr.data(), n), n*AcaDot(rc.data(), rc.data(), m));
            if (!(e <= 4.0*eps*eps*norm2) && !(rank == 0 && e == 0.0)) { refRow = i; refCol = j; return false; }
        }
        return true;
    };
    for (int k = 0; k < kmax;) {
        int i, j;
        const int jr = AcaArgMax(rr), ic = AcaArgMax(rc);
        if (std::fabs(rr[jr]) > std::fabs(rc[ic])) { j = jr; column(j, a); i = AcaArgMax(a); row(i, b); }
        else { i = ic; row(i, b); j = AcaArgMax(b); column(j, a); }
        const double pivot = a[i];
        if (!std::isfinite(pivot)) return -1;
        if (pivot == 0.0) { if (accepted(k) || ++stalls > 8) return stalls > 8 ? -1 : k; continue; }
        for (double& v : a) v /= pivot;
        AcaAxpy(-a[refRow], b.data(), rr.data(), n);
        AcaAxpy(-b[refCol], a.data(), rc.data(), m);
        const double t2 = AcaDot(a.data(), a.data(), m)*AcaDot(b.data(), b.data(), n);
        for (int l = 0; l < k; ++l) norm2 += 2.0*AcaDot(&U[(size_t)l*m], a.data(), m)*AcaDot(&W[(size_t)l*n], b.data(), n);
        norm2 += t2;
        U.insert(U.end(), a.begin(), a.end());
        W.insert(W.end(), b.begin(), b.end());
        quiet = t2 <= eps*eps*norm2 ? quiet + 1 : 0;
        ++k;
        if (quiet >= 2) { if (accepted(k)) return k; quiet = 0; continue; }
        if (i == refRow) { refRow = next(m); row(refRow, rr); }
        if (j == refCol) { refCol = next(n); column(refCol, rc); }
    }
    return -1;
}
}
