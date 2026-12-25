#pragma once
#include "rad_quad_pack.h"
namespace rad_hdiv {
// Eight radial nodes.
struct Pack8 {
    Quad a, b;
    Pack8() = default;
    Pack8(double v) : a(QuadSet(v)), b(a) {}
    Pack8(const Quad& p, const Quad& q) : a(p), b(q) {}
    Pack8& operator+=(const Pack8& o) { a = a + o.a; b = b + o.b; return *this; }
    Pack8& operator*=(const Pack8& o) { a = a*o.a; b = b*o.b; return *this; }
};
inline Pack8 operator+(Pack8 x, const Pack8& y) { return x += y; }
inline Pack8 operator*(Pack8 x, const Pack8& y) { return x *= y; }
inline Pack8 operator-(const Pack8& x, const Pack8& y) { return {x.a - y.a, x.b - y.b}; }
inline Pack8 operator-(const Pack8& x) { return Pack8(0.0) - x; }
inline Pack8 InverseSqrt(const Pack8& x)
{
    const Quad one = QuadSet(1.0);
    return {one/QuadSqrt(x.a), one/QuadSqrt(x.b)};
}
template<class Real> struct PackSize;
template<> struct PackSize<Pack8> { static constexpr int value = 8; };
inline void LoadPack(const double* from, Pack8& to) { to = {QuadLoad(from), QuadLoad(from + 4)}; }
inline double SumPack(const Pack8& x)
{
    double v[4];
    QuadStore(v, x.a + x.b);
    return v[0] + v[1] + v[2] + v[3];
}
}
