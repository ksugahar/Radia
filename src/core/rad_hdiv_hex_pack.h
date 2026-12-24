#pragma once
#include <immintrin.h>
namespace rad_hdiv {
// Eight radial nodes in two AVX2 registers.
struct Pack8 {
    __m256d a, b;
    Pack8() = default;
    Pack8(double v) : a(_mm256_set1_pd(v)), b(a) {}
    Pack8(__m256d p, __m256d q) : a(p), b(q) {}
    Pack8& operator+=(const Pack8& o) { a = _mm256_add_pd(a, o.a); b = _mm256_add_pd(b, o.b); return *this; }
    Pack8& operator*=(const Pack8& o) { a = _mm256_mul_pd(a, o.a); b = _mm256_mul_pd(b, o.b); return *this; }
};
inline Pack8 operator+(Pack8 x, const Pack8& y) { return x += y; }
inline Pack8 operator*(Pack8 x, const Pack8& y) { return x *= y; }
inline Pack8 operator-(const Pack8& x, const Pack8& y) { return {_mm256_sub_pd(x.a, y.a), _mm256_sub_pd(x.b, y.b)}; }
inline Pack8 operator-(const Pack8& x) { return Pack8(0.0) - x; }
inline Pack8 InverseSqrt(const Pack8& x)
{
    const __m256d one = _mm256_set1_pd(1.0);
    return {_mm256_div_pd(one, _mm256_sqrt_pd(x.a)), _mm256_div_pd(one, _mm256_sqrt_pd(x.b))};
}
template<class Real> struct PackSize;
template<> struct PackSize<Pack8> { static constexpr int value = 8; };
inline void LoadPack(const double* from, Pack8& to) { to = {_mm256_loadu_pd(from), _mm256_loadu_pd(from + 4)}; }
inline double SumPack(const Pack8& x)
{
    double v[4];
    _mm256_storeu_pd(v, _mm256_add_pd(x.a, x.b));
    return v[0] + v[1] + v[2] + v[3];
}
}
