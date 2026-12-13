#pragma once

#include <cfloat>
#include <cmath>

namespace radia_hdiv {

#if defined(__CUDACC__)
#define RADIA_CUTOFF_FUNCTION __host__ __device__ inline
#else
#define RADIA_CUTOFF_FUNCTION inline
#endif

RADIA_CUTOFF_FUNCTION double CartesianPitch(const double* nodes, int dimension,
                                              double tolerance)
{
    double pitch = 0.0;
    unsigned axes = 0;
    for (int edge = 0, stride = 2; edge < dimension; ++edge, stride *= 3) {
        int axis = -1;
        double length = 0.0;
        for (int k = 0; k < 3; ++k) {
            const double delta = fabs(nodes[3 * stride + k] - nodes[k]);
            if (delta <= tolerance) continue;
            if (axis >= 0) return 0.0;
            axis = k;
            length = delta;
        }
        if (axis < 0 || (axes & (1u << axis)) || length <= 1024.0 * tolerance)
            return 0.0;
        axes |= 1u << axis;
        if (edge == 0) pitch = length;
        else if (fabs(length - pitch) > tolerance) return 0.0;
    }
    return pitch;
}

// The caller supplies affine Cartesian candidates only for the direct HEX
// term. A tie selects the closed near band, including rounding in the stored
// coordinates, centroid subtraction, and Euclidean norm.
RADIA_CUTOFF_FUNCTION bool InHexNearBand(
    double separation, double limit, const double* target, int targetDimension,
    const double* source, int sourceDimension)
{
    if (separation <= limit) return true;
    if (!target || !source || !(limit > 0.0)) return false;

    double scale = limit;
    const int lastTarget = targetDimension == 3 ? 26 : 8;
    const int lastSource = sourceDimension == 3 ? 26 : 8;
    for (int k = 0; k < 3; ++k) {
        scale = fmax(scale, fabs(target[k]));
        scale = fmax(scale, fabs(target[3 * lastTarget + k]));
        scale = fmax(scale, fabs(source[k]));
        scale = fmax(scale, fabs(source[3 * lastSource + k]));
    }
    const double uncertainty = 32.0 * DBL_EPSILON * scale;
    if (separation - limit > uncertainty) return false;
    const double a = CartesianPitch(target, targetDimension, uncertainty);
    const double b = CartesianPitch(source, sourceDimension, uncertainty);
    return a > 0.0 && b > 0.0 && fabs(a - b) <= uncertainty;
}

#undef RADIA_CUTOFF_FUNCTION
} // namespace radia_hdiv
