#pragma once

#include <algorithm>
#include <cstddef>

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

    MaterialPoint Evaluate(double amplitude) const {
        const double clipped = std::min(amplitude, cap);
        const auto* upper = std::upper_bound(knots, knots + knot_count - 1, clipped);
        const auto interval = static_cast<std::size_t>(upper - knots - 1);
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

}  // namespace radia::hdiv
