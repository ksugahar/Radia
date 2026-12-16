#pragma once

#include <cmath>

#ifdef __CUDACC__
#define RAD_CLASSIC_FIELD_HD __host__ __device__
#else
#define RAD_CLASSIC_FIELD_HD
#endif

namespace rad_classic_field {

struct Vec3 {
    double x, y, z;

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
RAD_CLASSIC_FIELD_HD inline double TriangleEdgeLog(
    double x0, double y0, double x1, double y1, double z2,
    double r0, double r1, double length, double edge_x, double edge_y)
{
    constexpr double minimum_ratio = 1.e-20;
    const double sum = r0 + r1 + length;
    const double u = -2. * length / sum;
    if(u > -.5) return std::log1p(u);

    const double product = r0 * r1;
    const double dot = x0*x1 + y0*y1 + z2;
    double numerator = product + dot;
    if(dot < 0.) {
        const double perpendicular = x0*edge_y - y0*edge_x;
        numerator = (length*length*z2 + perpendicular*perpendicular) / (product - dot);
    }
    const double ratio = 2. * numerator / (sum * sum);
    return std::log(ratio > minimum_ratio ? ratio : minimum_ratio);
}

RAD_CLASSIC_FIELD_HD inline double EdgeFootAngle(double t, double p, double z, double r)
{
    const double p2 = p*p, t2 = t*t;
    if(p == 0.) return 0.;
    return std::atan((t*p*(p2+t2)) / ((r+z)*(p2*r+t2*z)));
}

// Positive on the positive-Z side, regardless of the vertex winding.
template<class LocalVertex>
RAD_CLASSIC_FIELD_HD inline double TriangleNormalAngle(
    const LocalVertex (&v)[3], const double* x, const double* y, const double* r,
    double z, double longest_edge)
{
    const double area = (v[1].x-v[0].x)*(v[2].y-v[0].y)
                      - (v[1].y-v[0].y)*(v[2].x-v[0].x);
    if(r[0] >= longest_edge && r[1] >= longest_edge && r[2] >= longest_edge) {
        const double z2 = z*z;
        const double den = r[0]*r[1]*r[2]
            + (x[0]*x[1]+y[0]*y[1]+z2)*r[2]
            + (x[0]*x[2]+y[0]*y[2]+z2)*r[1]
            + (x[1]*x[2]+y[1]*y[2]+z2)*r[0];
        return 2.*std::atan2(z*std::fabs(area), den);
    }

    // Split each oriented edge at the perpendicular foot to avoid
    // cancellation in the triangle solid-angle denominator near the face.
    double omega = 0.;
    const double az = std::fabs(z);
    for(int j=0; j<3; ++j) {
        const int k = (j+1)%3;
        const double dx = v[k].x-v[j].x, dy = v[k].y-v[j].y;
        const double inverse_length = 1. / std::sqrt(dx*dx+dy*dy);
        const double ex = dx*inverse_length, ey = dy*inverse_length;
        const double p = x[j]*ey-y[j]*ex;
        const double t0 = -x[j]*ex-y[j]*ey;
        const double t1 = -x[k]*ex-y[k]*ey;
        omega += EdgeFootAngle(t1,p,az,r[k])-EdgeFootAngle(t0,p,az,r[j]);
    }
    return (area*z > 0. ? -omega : omega);
}

struct FilamentDistances {
    double x0, y, z, x1;
    double transverse_squared, start_distance, end_distance;
};

inline constexpr double FilamentAxisOffset = 1.e-23;

// Offsets are relative to the probe in the segment's native +x frame.
RAD_CLASSIC_FIELD_HD inline FilamentDistances FilamentGeometry(
    double x0, double y, double z, double x1)
{
    double transverse_squared = y*y + z*z;
    if(transverse_squared == 0.) transverse_squared = FilamentAxisOffset;
    return {x0, y, z, x1, transverse_squared,
            std::sqrt(x0*x0 + transverse_squared),
            std::sqrt(x1*x1 + transverse_squared)};
}

// Both H and B/mu_0 are expressed in A/m in the segment frame.
RAD_CLASSIC_FIELD_HD inline Vec3 FilamentField(const FilamentDistances& d, double current)
{
    constexpr double inv_four_pi = 1.0 / (4.0 * 3.141592653589793238);
    const double geom = (d.x0/d.start_distance - d.x1/d.end_distance) / d.transverse_squared;
    const double scale = inv_four_pi * current * geom;
    return {0., -scale*d.z, scale*d.y};
}

} // namespace rad_classic_field

#undef RAD_CLASSIC_FIELD_HD
