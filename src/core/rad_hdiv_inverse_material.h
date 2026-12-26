#pragma once

#include <cstddef>

#ifdef __CUDACC__
#define RAD_HDIV_MATERIAL_HD __host__ __device__
#else
#define RAD_HDIV_MATERIAL_HD
#endif

namespace radia::hdiv {

struct MaterialPoint {
    double field;
    double secant;
    double differential;
    double energy;
};

struct InverseMaterialLaw {
    const double* knots;
    const double* coefficients;
    const double* integral_base;
    std::size_t knot_count;
    double cap;
    double barrier;
    double cap_field;
    double initial;

    RAD_HDIV_MATERIAL_HD MaterialPoint Evaluate(double amplitude) const {
        const double clipped = cap < amplitude ? cap : amplitude;
        std::size_t first = 0, count = knot_count - 1;
        while (count != 0) {
            const std::size_t step = count / 2;
            const std::size_t middle = first + step;
            if (!(clipped < knots[middle])) {
                first = middle + 1;
                count -= step + 1;
            } else {
                count = step;
            }
        }
        const std::size_t interval = first - 1;
        const double offset = clipped - knots[interval];
        const double* c = coefficients + 4 * interval;
        double field = ((c[0] * offset + c[1]) * offset + c[2]) * offset + c[3];
        double tangent = ((3 * c[0] * offset) + 2 * c[1]) * offset + c[2];
        double energy = integral_base[interval]
            + (((c[0] * offset / 4 + c[1] / 3) * offset + c[2] / 2)
               * offset + c[3]) * offset;
        if (amplitude > cap) {
            const double extra = amplitude - cap;
            field = cap_field + barrier * extra;
            tangent = barrier;
            energy += (cap_field + 0.5 * barrier * extra) * extra;
        }
        return {field, amplitude > 0 ? field / amplitude : initial, tangent, energy};
    }
};

// Response of a capped radial law to the shifted value v = M + multiplier/penalty:
// the proximal point p of the law carries the field penalty*(|v| - p) along v.
// `over` is |v| - limit, carried by the caller without cancellation. A null law
// leaves the cap alone. Returns the field and energy at |v| (energy of p plus
// field^2/(2 penalty)), with the secant and tangent of the response.
RAD_HDIV_MATERIAL_HD inline MaterialPoint ProximalResponse(
    const InverseMaterialLaw* law, double size, double over, double limit, double penalty)
{
    MaterialPoint top{0., 0., 0., 0.};
    if (law) top = law->Evaluate(limit);
    if (penalty * over >= top.field) {
        const double field = penalty * over;
        return {field, size > 0. ? field / size : penalty, penalty,
                top.energy + field * field / (2. * penalty)};
    }
    if (!law) return top;
    constexpr double epsilon = 2.220446049250313e-16;
    double low = 0., high = size < limit ? size : limit, value = high;
    for (int iteration = 0; iteration < 100; ++iteration) {
        const MaterialPoint point = law->Evaluate(value);
        const double error = value + point.field / penalty - size;
        if (error <= 0.) low = value;
        if (error >= 0.) high = value;
        double trial = value - error / (1. + point.differential / penalty);
        if (!(trial > low && trial < high)) trial = .5 * (low + high);
        const double moved = trial > value ? trial - value : value - trial;
        value = trial;
        if (moved <= 2. * epsilon * limit) break;
    }
    const MaterialPoint point = law->Evaluate(value);
    const double tangent = point.differential * penalty / (point.differential + penalty);
    return {point.field, size > 0. ? point.field / size : tangent, tangent,
            point.energy + point.field * point.field / (2. * penalty)};
}

}  // namespace radia::hdiv

#undef RAD_HDIV_MATERIAL_HD
