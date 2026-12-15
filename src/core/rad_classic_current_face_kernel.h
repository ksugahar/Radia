#pragma once

#include "rad_classic_hexahedron_kernel.h"

#ifdef __CUDACC__
#define RAD_CLASSIC_CURRENT_HD __host__ __device__
#else
#define RAD_CLASSIC_CURRENT_HD
#endif

namespace rad_classic_field {

struct CurrentFaceIntegral {
    double potential = 0.;
    double moment_x = 0.;
    double moment_y = 0.;
    double second_moment = 0.;
};

// Integrate 1/r and the edge moments on a planar face expressed in its
// outward-oriented frame. The solid angle of the whole face stays continuous
// through a projected edge or vertex, where the individual edge angles in
// the regular formula can select inconsistent branches.
template <class Point>
RAD_CLASSIC_CURRENT_HD inline CurrentFaceIntegral CurrentFaceAtProjection(
    const Point* vertices, int count, double x, double y, double height)
{
    CurrentFaceIntegral result;
    for(int i = 0; i < count; ++i) {
        const Point& start = vertices[i];
        const Point& end = vertices[(i + 1) % count];
        const double dx = end.x - start.x;
        const double dy = end.y - start.y;
        const double length = std::hypot(dx, dy);
        const double tx = dx / length;
        const double ty = dy / length;
        const double nx = ty;
        const double ny = -tx;
        const double sx = start.x - x;
        const double sy = start.y - y;
        const double h = sx*nx + sy*ny;
        const double s0 = sx*tx + sy*ty;
        const double s1 = s0 + length;
        const double rho = std::hypot(height, h);
        const double r0 = std::hypot(s0, rho);
        const double r1 = std::hypot(s1, rho);
        double edge_moment = s1*r1 - s0*r0;
        if(rho != 0.) {
            const double log_ratio = std::asinh(s1/rho) - std::asinh(s0/rho);
            result.potential += h*log_ratio;
            edge_moment += rho*rho*log_ratio;
        }
        edge_moment *= 0.5;
        result.moment_x += edge_moment*nx;
        result.moment_y += edge_moment*ny;
        result.second_moment += edge_moment*h;
    }
    if(height != 0.) {
        const Vec3 probe{x, y, -height};
        const Vec3 first{vertices[0].x, vertices[0].y, 0.};
        double angle = 0.;
        for(int i = 1; i + 1 < count; ++i) {
            const Vec3 second{vertices[i].x, vertices[i].y, 0.};
            const Vec3 third{vertices[i+1].x, vertices[i+1].y, 0.};
            angle += SolidAngle(probe, first, second, third);
        }
        result.potential -= height*angle;
    }
    return result;
}

}  // namespace rad_classic_field

#undef RAD_CLASSIC_CURRENT_HD
