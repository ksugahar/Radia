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
