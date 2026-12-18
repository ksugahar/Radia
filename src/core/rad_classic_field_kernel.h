#ifndef RAD_CLASSIC_FIELD_INCLUDED
#define RAD_CLASSIC_FIELD_INCLUDED
#include <cmath>
#define RAD_CLASSIC_FIELD_BODY
#include "rad_classic_field_kernel.h"
#if defined(__CUDACC__)
#define RAD_CLASSIC_DEVICE_FLOAT
#include "rad_classic_field_kernel.h"
#undef RAD_CLASSIC_DEVICE_FLOAT
#endif
#undef RAD_CLASSIC_FIELD_BODY
#elif defined(RAD_CLASSIC_FIELD_BODY)
#if defined(RAD_CLASSIC_DEVICE_FLOAT)
#define RAD_CLASSIC_NAMESPACE rad_classic_field_float
#define RAD_CLASSIC_REAL float
#define RAD_CLASSIC_FIELD_HD __device__
#elif defined(__CUDACC__)
#define RAD_CLASSIC_NAMESPACE rad_classic_field
#define RAD_CLASSIC_REAL double
#define RAD_CLASSIC_FIELD_HD __host__ __device__
#else
#define RAD_CLASSIC_NAMESPACE rad_classic_field
#define RAD_CLASSIC_REAL double
#define RAD_CLASSIC_FIELD_HD
#endif
#define RAD_CLASSIC_VALUE(value) static_cast<RAD_CLASSIC_REAL>(value)

namespace RAD_CLASSIC_NAMESPACE {

struct Vec3 {
    RAD_CLASSIC_REAL x, y, z;

    RAD_CLASSIC_FIELD_HD Vec3 operator-(const Vec3& right) const
    {
        return {x-right.x, y-right.y, z-right.z};
    }

    RAD_CLASSIC_FIELD_HD Vec3& operator+=(const Vec3& right)
    {
        x += right.x;
        y += right.y;
        z += right.z;
        return *this;
    }
};


// The short difference Rj+Rk-L is poorly conditioned near the edge.
RAD_CLASSIC_FIELD_HD inline RAD_CLASSIC_REAL TriangleEdgeLog(
    RAD_CLASSIC_REAL x0, RAD_CLASSIC_REAL y0, RAD_CLASSIC_REAL x1, RAD_CLASSIC_REAL y1, RAD_CLASSIC_REAL z2,
    RAD_CLASSIC_REAL r0, RAD_CLASSIC_REAL r1, RAD_CLASSIC_REAL length, RAD_CLASSIC_REAL edge_x, RAD_CLASSIC_REAL edge_y)
{
    constexpr RAD_CLASSIC_REAL minimum_ratio = RAD_CLASSIC_VALUE(1.e-20);
    const RAD_CLASSIC_REAL sum = r0 + r1 + length;
    const RAD_CLASSIC_REAL u = -RAD_CLASSIC_VALUE(2.) * length / sum;
    if(u > -RAD_CLASSIC_VALUE(.5)) return std::log1p(u);

    const RAD_CLASSIC_REAL product = r0 * r1;
    const RAD_CLASSIC_REAL dot = x0*x1 + y0*y1 + z2;
    RAD_CLASSIC_REAL numerator = product + dot;
    if(dot < RAD_CLASSIC_VALUE(0.)) {
        const RAD_CLASSIC_REAL perpendicular = x0*edge_y - y0*edge_x;
        numerator = (length*length*z2 + perpendicular*perpendicular) / (product - dot);
    }
    const RAD_CLASSIC_REAL ratio = RAD_CLASSIC_VALUE(2.) * numerator / (sum * sum);
    return std::log(ratio > minimum_ratio ? ratio : minimum_ratio);
}

RAD_CLASSIC_FIELD_HD inline RAD_CLASSIC_REAL EdgeFootAngle(RAD_CLASSIC_REAL t, RAD_CLASSIC_REAL p, RAD_CLASSIC_REAL z, RAD_CLASSIC_REAL r)
{
    const RAD_CLASSIC_REAL p2 = p*p, t2 = t*t;
    if(p == RAD_CLASSIC_VALUE(0.)) return RAD_CLASSIC_VALUE(0.);
    return std::atan((t*p*(p2+t2)) / ((r+z)*(p2*r+t2*z)));
}

// Positive on the positive-Z side, regardless of the vertex winding.
template<class LocalVertex>
RAD_CLASSIC_FIELD_HD inline RAD_CLASSIC_REAL TriangleNormalAngle(
    const LocalVertex (&v)[3], const RAD_CLASSIC_REAL* x, const RAD_CLASSIC_REAL* y, const RAD_CLASSIC_REAL* r,
    RAD_CLASSIC_REAL z, RAD_CLASSIC_REAL longest_edge)
{
    const RAD_CLASSIC_REAL area = (v[1].x-v[0].x)*(v[2].y-v[0].y)
                      - (v[1].y-v[0].y)*(v[2].x-v[0].x);
    if(r[0] >= longest_edge && r[1] >= longest_edge && r[2] >= longest_edge) {
        const RAD_CLASSIC_REAL z2 = z*z;
        const RAD_CLASSIC_REAL den = r[0]*r[1]*r[2]
            + (x[0]*x[1]+y[0]*y[1]+z2)*r[2]
            + (x[0]*x[2]+y[0]*y[2]+z2)*r[1]
            + (x[1]*x[2]+y[1]*y[2]+z2)*r[0];
        return RAD_CLASSIC_VALUE(2.)*std::atan2(z*std::fabs(area), den);
    }

    // Split each oriented edge at the perpendicular foot to avoid
    // cancellation in the triangle solid-angle denominator near the face.
    RAD_CLASSIC_REAL omega = RAD_CLASSIC_VALUE(0.);
    const RAD_CLASSIC_REAL az = std::fabs(z);
    for(int j=0; j<3; ++j) {
        const int k = (j+1)%3;
        const RAD_CLASSIC_REAL dx = v[k].x-v[j].x, dy = v[k].y-v[j].y;
        const RAD_CLASSIC_REAL inverse_length = RAD_CLASSIC_VALUE(1.) / std::sqrt(dx*dx+dy*dy);
        const RAD_CLASSIC_REAL ex = dx*inverse_length, ey = dy*inverse_length;
        const RAD_CLASSIC_REAL p = x[j]*ey-y[j]*ex;
        const RAD_CLASSIC_REAL t0 = -x[j]*ex-y[j]*ey;
        const RAD_CLASSIC_REAL t1 = -x[k]*ex-y[k]*ey;
        omega += EdgeFootAngle(t1,p,az,r[k])-EdgeFootAngle(t0,p,az,r[j]);
    }
    return (area*z > RAD_CLASSIC_VALUE(0.) ? -omega : omega);
}

struct FilamentDistances {
    RAD_CLASSIC_REAL x0, y, z, x1;
    RAD_CLASSIC_REAL transverse_squared, start_distance, end_distance;
};

inline constexpr RAD_CLASSIC_REAL FilamentAxisOffset = RAD_CLASSIC_VALUE(1.e-23);

// Offsets are relative to the probe in the segment's native +x frame.
RAD_CLASSIC_FIELD_HD inline FilamentDistances FilamentGeometry(
    RAD_CLASSIC_REAL x0, RAD_CLASSIC_REAL y, RAD_CLASSIC_REAL z, RAD_CLASSIC_REAL x1)
{
    RAD_CLASSIC_REAL transverse_squared = y*y + z*z;
    if(transverse_squared == RAD_CLASSIC_VALUE(0.)) transverse_squared = FilamentAxisOffset;
    return {x0, y, z, x1, transverse_squared,
            std::sqrt(x0*x0 + transverse_squared),
            std::sqrt(x1*x1 + transverse_squared)};
}

// Both H and B/mu_0 are expressed in A/m in the segment frame.
RAD_CLASSIC_FIELD_HD inline Vec3 FilamentField(const FilamentDistances& d, RAD_CLASSIC_REAL current)
{
    constexpr RAD_CLASSIC_REAL inv_four_pi = RAD_CLASSIC_VALUE(1.0) / (RAD_CLASSIC_VALUE(4.0) * RAD_CLASSIC_VALUE(3.141592653589793238));
    const RAD_CLASSIC_REAL geom = (d.x0/d.start_distance - d.x1/d.end_distance) / d.transverse_squared;
    const RAD_CLASSIC_REAL scale = inv_four_pi * current * geom;
    return {RAD_CLASSIC_VALUE(0.), -scale*d.z, scale*d.y};
}

} // namespace RAD_CLASSIC_NAMESPACE

#undef RAD_CLASSIC_VALUE
#undef RAD_CLASSIC_REAL
#undef RAD_CLASSIC_NAMESPACE
#undef RAD_CLASSIC_FIELD_HD
#endif
