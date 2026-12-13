#pragma once

#include "rad_hdiv_inverse_material.h"

namespace radia::hdiv {

// basis stores three consecutive rows per rule point, each of length rank.
// All outputs accumulate into caller-owned, initially zeroed buffers.
// A null tangent requests only energy and residual.
void AssembleReducedMaterial(
    const double* basis, const double* coordinates, const double* weights,
    const std::size_t* regions, const InverseMaterialLaw* laws,
    std::size_t point_count, std::size_t rank, double& energy,
    double* residual, double* tangent);

}  // namespace radia::hdiv
