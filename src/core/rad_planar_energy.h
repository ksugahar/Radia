#ifndef RAD_PLANAR_ENERGY_H
#define RAD_PLANAR_ENERGY_H

#include <cfloat>
#include <cmath>
#include <limits>
#include "rad_hdiv_quadrature.h"

#ifdef __CUDACC__
#define RAD_PLANAR_ENERGY_HD __host__ __device__
#else
#define RAD_PLANAR_ENERGY_HD
#endif

namespace radia_planar_energy {

constexpr double InfiniteRadialTangent = std::numeric_limits<double>::infinity();

RAD_PLANAR_ENERGY_HD inline int KnotInterval(const double* knots, int intervals, double value)
{
    int first = 0, count = intervals;
    while (count != 0) {
        const int step = count / 2;
        const int middle = first + step;
        if (!(value < knots[middle])) {
            first = middle + 1;
            count -= step + 1;
        } else {
            count = step;
        }
    }
    return first - 1;
}

RAD_PLANAR_ENERGY_HD inline void InverseMaterial(const double* knots, const double* magnetization_knots,
                            int intervals, const double* polynomial,
                            const double* integral, double cap, double x, double y,
                            double* force, double* tensor, double& density)
{
    const double radius = std::hypot(x, y);
    const double maximum = knots[intervals];
    double lower = 0., upper = maximum;
    double field = maximum * (cap < radius ? cap : radius) / cap;
    int bracket = -1;
    if (radius < cap) {
        if (magnetization_knots) {
            bracket = KnotInterval(magnetization_knots, intervals, radius);
            if (bracket < 0) bracket = 0;
            lower = knots[bracket];
            upper = knots[bracket+1];
            const double m0 = magnetization_knots[bracket];
            const double m1 = magnetization_knots[bracket+1];
            field = lower + (upper - lower) * rad_hdiv::ClampReference((radius - m0) / (m1 - m0));
        }
        for (int iteration = 0; iteration < 60; ++iteration) {
            const int i = bracket < 0 ? KnotInterval(knots, intervals, field) : bracket;
            const double t = field - knots[i];
            const double* c = polynomial + 4 * i;
            const double error = ((c[0] * t + c[1]) * t + c[2]) * t + c[3] - radius;
            if (std::fabs(error) <= 4 * DBL_EPSILON * cap)
                break;
            if (error < 0.) lower = field;
            if (error > 0.) upper = field;
            const double slope = (3 * c[0] * t + 2 * c[1]) * t + c[2];
            const double next = slope > 0. ? field - error / slope : lower;
            field = slope > 0. && next >= lower && next <= upper ? next : (lower + upper) * .5;
        }
    } else {
        field = maximum;
    }
    const int i = KnotInterval(knots, intervals, field);
    const double t = field - knots[i];
    const double* c = polynomial + 4 * i;
    const double slope = (3 * c[0] * t + 2 * c[1]) * t + c[2];
    const double radial = radius >= cap ? 0. :
        (slope > 0. ? 1. / slope : InfiniteRadialTangent);
    const double secant = radius > 0. ? field / radius : radial;
    const double ux = radius > 0. ? x / radius : 0.;
    const double uy = radius > 0. ? y / radius : 0.;
    const double difference = radial - secant;
    force[0] = field * ux;
    force[1] = field * uy;
    tensor[0] = secant + difference * ux * ux;
    tensor[1] = tensor[2] = difference * ux * uy;
    tensor[3] = secant + difference * uy * uy;
    const double* a = integral + 5 * i;
    density = field * radius - ((((a[0] * t + a[1]) * t + a[2]) * t + a[3]) * t + a[4]);
}

RAD_PLANAR_ENERGY_HD inline double ConeSlack(double x, double y, double cap)
{
    x /= cap;
    y /= cap;
    return 1. - (x * x + y * y);
}

RAD_PLANAR_ENERGY_HD inline void Cone(double x, double y, double cap, double slack, double barrier,
                 double* force, double* tensor, double& density)
{
    const double diagonal = 2. * (barrier / slack) / (cap * cap);
    force[0] = diagonal * x;
    force[1] = diagonal * y;
    x /= cap;
    y /= cap;
    const double rank_one = 2. / slack;
    tensor[0] = diagonal * (1. + rank_one * x * x);
    tensor[1] = tensor[2] = diagonal * rank_one * x * y;
    tensor[3] = diagonal * (1. + rank_one * y * y);
    density = -barrier * std::log(slack);
}

// Three-dimensional cone response evaluated at a line-search slack.
RAD_PLANAR_ENERGY_HD inline double HDivConePoint(
    const double* value, double cap, double slack, double barrier,
    double* tensor, double& logSlack)
{
    const double factor = (2. * barrier / slack) / (cap * cap);
    const double rankOne = 2. / slack;
    const double unit[3] = {value[0] / cap, value[1] / cap, value[2] / cap};
    for (int row = 0; row < 3; ++row) {
        for (int column = 0; column < 3; ++column) {
            const double diagonal = row == column ? 1. : 0.;
            tensor[3 * row + column] =
                factor * (diagonal + rankOne * unit[row] * unit[column]);
        }
    }
    logSlack = std::log(slack);
    return factor;
}

} // namespace radia_planar_energy

#undef RAD_PLANAR_ENERGY_HD

#endif
