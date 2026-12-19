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

}  // namespace radia::hdiv

#undef RAD_HDIV_MATERIAL_HD
