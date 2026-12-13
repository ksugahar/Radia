#ifndef RAD_PLANAR_ENERGY_H
#define RAD_PLANAR_ENERGY_H

#include <algorithm>
#include <cmath>
#include <limits>

namespace radia_planar_energy {

inline void InverseMaterial(const double* knots, const double* magnetization_knots,
                            int intervals, const double* polynomial,
                            const double* integral, double cap, double x, double y,
                            double* force, double* tensor, double& density)
{
    const double radius = std::hypot(x, y);
    const double maximum = knots[intervals];
    double lower = 0., upper = maximum;
    double field = maximum * std::min(radius, cap) / cap;
    int bracket = -1;
    const auto interval = [&](double h) {
        return std::min(intervals - 1, static_cast<int>(
            std::upper_bound(knots, knots + intervals + 1, h) - knots) - 1);
    };
    if (radius < cap) {
        if (magnetization_knots) {
            bracket = std::clamp(static_cast<int>(std::upper_bound(
                magnetization_knots, magnetization_knots + intervals + 1, radius)
                - magnetization_knots) - 1, 0, intervals - 1);
            lower = knots[bracket];
            upper = knots[bracket+1];
            const double m0 = magnetization_knots[bracket];
            const double m1 = magnetization_knots[bracket+1];
            field = lower + (upper - lower) * std::clamp((radius - m0) / (m1 - m0), 0., 1.);
        }
        for (int iteration = 0; iteration < 60; ++iteration) {
            const int i = bracket < 0 ? interval(field) : bracket;
            const double t = field - knots[i];
            const double* c = polynomial + 4 * i;
            const double error = ((c[0] * t + c[1]) * t + c[2]) * t + c[3] - radius;
            if (std::abs(error) <= 4 * std::numeric_limits<double>::epsilon() * cap)
                break;
            if (error < 0.) lower = field;
            if (error > 0.) upper = field;
            const double slope = (3 * c[0] * t + 2 * c[1]) * t + c[2];
            const double next = slope > 0. ? field - error / slope :
                std::numeric_limits<double>::infinity();
            field = next >= lower && next <= upper ? next : (lower + upper) * .5;
        }
    } else {
        field = maximum;
    }
    const int i = interval(field);
    const double t = field - knots[i];
    const double* c = polynomial + 4 * i;
    const double slope = (3 * c[0] * t + 2 * c[1]) * t + c[2];
    const double radial = radius >= cap ? 0. :
        (slope > 0. ? 1. / slope : std::numeric_limits<double>::infinity());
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

inline double ConeSlack(double x, double y, double cap)
{
    x /= cap;
    y /= cap;
    return 1. - (x * x + y * y);
}

inline void Cone(double x, double y, double cap, double slack, double barrier,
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

} // namespace radia_planar_energy

#endif
