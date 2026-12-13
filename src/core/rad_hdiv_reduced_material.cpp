#include "rad_hdiv_reduced_material.h"

#include <cmath>
#include <vector>

namespace radia::hdiv {

void AssembleReducedMaterial(
    const double* basis, const double* coordinates, const double* weights,
    const std::size_t* regions, const InverseMaterialLaw* laws,
    std::size_t point_count, std::size_t rank, double& energy,
    double* residual, double* tangent)
{
    std::vector<double> projected_direction(tangent ? rank : 0);
    for (std::size_t point = 0; point < point_count; ++point) {
        const double weight = weights[point];
        if (weight == 0)
            continue;
        const double* x = basis + 3 * point * rank;
        const double* y = x + rank;
        const double* z = y + rank;
        double mx = 0, my = 0, mz = 0;
        for (std::size_t i = 0; i < rank; ++i) {
            mx += x[i] * coordinates[i];
            my += y[i] * coordinates[i];
            mz += z[i] * coordinates[i];
        }
        const double amplitude = std::hypot(mx, my, mz);
        const auto law = laws[regions[point]].Evaluate(amplitude);
        energy += weight * law.energy;
        const double inverse = amplitude > 0 ? 1 / amplitude : 0;
        const double ux = mx * inverse, uy = my * inverse, uz = mz * inverse;
        for (std::size_t i = 0; i < rank; ++i) {
            residual[i] += weight * law.secant * (x[i] * mx + y[i] * my + z[i] * mz);
            if (tangent)
                projected_direction[i] = x[i] * ux + y[i] * uy + z[i] * uz;
        }
        if (!tangent)
            continue;
        const double isotropic = weight * law.secant;
        const double directional = weight * (law.differential - law.secant);
        for (std::size_t i = 0; i < rank; ++i) {
            for (std::size_t j = i; j < rank; ++j) {
                const double value = isotropic * (x[i] * x[j] + y[i] * y[j] + z[i] * z[j])
                    + directional * projected_direction[i] * projected_direction[j];
                tangent[i * rank + j] += value;
                if (i != j)
                    tangent[j * rank + i] += value;
            }
        }
    }
}

}  // namespace radia::hdiv
