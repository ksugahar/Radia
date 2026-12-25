#pragma once
// Four doubles: one AVX register, or two SSE2 registers where the compiler targets baseline x86-64.
// The target stays per compiler default: raising it for one file would change the NGSolve SIMD layout.
#include <immintrin.h>

namespace rad_hdiv {

#if defined(__AVX__) || (defined(_MSC_VER) && defined(_M_X64) && !defined(RAD_QUAD_SSE2))
struct Quad { __m256d v; };
inline Quad QuadSet(double x) { return {_mm256_set1_pd(x)}; }
inline Quad QuadLoad(const double* p) { return {_mm256_loadu_pd(p)}; }
inline void QuadStore(double* p, const Quad& x) { _mm256_storeu_pd(p, x.v); }
inline Quad operator+(const Quad& x, const Quad& y) { return {_mm256_add_pd(x.v, y.v)}; }
inline Quad operator-(const Quad& x, const Quad& y) { return {_mm256_sub_pd(x.v, y.v)}; }
inline Quad operator*(const Quad& x, const Quad& y) { return {_mm256_mul_pd(x.v, y.v)}; }
inline Quad operator/(const Quad& x, const Quad& y) { return {_mm256_div_pd(x.v, y.v)}; }
inline Quad QuadSqrt(const Quad& x) { return {_mm256_sqrt_pd(x.v)}; }
#else
struct Quad { __m128d a, b; };
inline Quad QuadSet(double x) { return {_mm_set1_pd(x), _mm_set1_pd(x)}; }
inline Quad QuadLoad(const double* p) { return {_mm_loadu_pd(p), _mm_loadu_pd(p + 2)}; }
inline void QuadStore(double* p, const Quad& x) { _mm_storeu_pd(p, x.a); _mm_storeu_pd(p + 2, x.b); }
inline Quad operator+(const Quad& x, const Quad& y) { return {_mm_add_pd(x.a, y.a), _mm_add_pd(x.b, y.b)}; }
inline Quad operator-(const Quad& x, const Quad& y) { return {_mm_sub_pd(x.a, y.a), _mm_sub_pd(x.b, y.b)}; }
inline Quad operator*(const Quad& x, const Quad& y) { return {_mm_mul_pd(x.a, y.a), _mm_mul_pd(x.b, y.b)}; }
inline Quad operator/(const Quad& x, const Quad& y) { return {_mm_div_pd(x.a, y.a), _mm_div_pd(x.b, y.b)}; }
inline Quad QuadSqrt(const Quad& x) { return {_mm_sqrt_pd(x.a), _mm_sqrt_pd(x.b)}; }
#endif

}
