#pragma once
// Exterior and interior field of one mapped HEX cell or QUAD face with polynomial reference charges: tensor Gauss rules
// of rising order until two steps agree. Shared by the CPU evaluator and the device kernel.
#include <cmath>
#include "rad_hdiv_quadrature.h"

#ifdef __CUDACC__
#define RAD_HDIV_MAPPED_HD __host__ __device__
#else
#define RAD_HDIV_MAPPED_HD
#endif

namespace rad_hdiv {

constexpr int mappedFieldLevels = 13;
constexpr int mappedFieldOrders[mappedFieldLevels] = {4, 6, 8, 10, 12, 14, 16, 20, 24, 28, 32, 40, 48};
RAD_HDIV_MAPPED_HD constexpr int MappedFieldOrder(int level)   // the table is not visible in device code
{
    return level < 7 ? 4 + 2*level : level < 11 ? 4*(level - 2) : 8*(level - 6);
}
static_assert([] {
    for (int level = 0; level < mappedFieldLevels; ++level)
        if (MappedFieldOrder(level) != mappedFieldOrders[level]) return false;
    return true;
}(), "MappedFieldOrder disagrees with mappedFieldOrders");

// Bounds of the whole host: the Bernstein control points of the Q2 lattice enclose the map.
template<class Controls>
inline void MappedHostBounds(const double* nodes, int dimension, double low[3], double high[3], Controls& controls)
{
    const int count = dimension == 3 ? 27 : 9;
    controls.assign(nodes, nodes + 3*count);
    for (int stride = 1; stride < count; stride *= 3)
        for (int i = 0; i < count; ++i)
            if ((i/stride)%3 == 1)
                for (int axis = 0; axis < 3; ++axis)
                    controls[3*i+axis] = 2*controls[3*i+axis] -
                        0.5*(controls[3*(i-stride)+axis]+controls[3*(i+stride)+axis]);
    for (int axis = 0; axis < 3; ++axis) {
        low[axis] = high[axis] = controls[axis];
        for (int i = 1; i < count; ++i) {
            low[axis] = std::fmin(low[axis], controls[3*i+axis]);
            high[axis] = std::fmax(high[axis], controls[3*i+axis]);
        }
    }
}

// Calls evaluate(xi, weight) on the tensor rule; an anchor splits the cell there into boxes of three Duffy pyramids.
template<class Evaluate>
RAD_HDIV_MAPPED_HD inline void MappedHostRule(
    const double* points, const double* weights, int count, int dimension, const double* anchor, Evaluate evaluate)
{
    const int depth = dimension == 3 ? count : 1;
    for (int k = 0; k < depth; ++k)
        for (int j = 0; j < count; ++j)
            for (int i = 0; i < count; ++i) {
                const double u = points[i], v = points[j];
                const double w = dimension == 3 ? points[k] : 0.0;
                const double weight = weights[i]*weights[j]*(dimension == 3 ? weights[k] : 1.0);
                if (!anchor) {
                    const double xi[3] = {u, v, w};
                    evaluate(xi, weight);
                    continue;
                }
                for (int corner = 0; corner < 8; ++corner) {
                    const double extent[3] = {(corner&1 ? 1.0 : 0.0)-anchor[0],
                                              (corner&2 ? 1.0 : 0.0)-anchor[1],
                                              (corner&4 ? 1.0 : 0.0)-anchor[2]};
                    const double measure = std::fabs(extent[0]*extent[1]*extent[2]);
                    if (measure == 0.0) continue;
                    for (int lead = 0; lead < 3; ++lead) {
                        double xi[3] = {anchor[0], anchor[1], anchor[2]};
                        xi[lead] += extent[lead]*u;
                        xi[(lead+1)%3] += extent[(lead+1)%3]*u*v;
                        xi[(lead+2)%3] += extent[(lead+2)%3]*u*w;
                        evaluate(xi, weight*measure*u*u);
                    }
                }
            }
}

// Reference point of a target inside the cell, where the volume integral is singular.
template<class Map>
RAD_HDIV_MAPPED_HD inline bool MappedHostAnchor(
    const double* nodes, const double* low, const double* high, const double* target, double reference[3], Map map)
{
    for (int axis = 0; axis < 3; ++axis)
        if (!(target[axis] >= low[axis] && target[axis] <= high[axis])) return false;
    if (!HexInverse(nodes, target, reference, map)) return false;
    for (int axis = 0; axis < 3; ++axis)
        if (!(reference[axis] >= 0 && reference[axis] <= 1)) return false;
    return true;
}

// Adds the field, or its derivative along `direction`, to `out`. integrate(level, accumulate) calls accumulate(x, q)
// for every charge point of a level. False: the rules did not converge, and `out` is unchanged.
template<class Integrate>
RAD_HDIV_MAPPED_HD inline bool MappedHostField(
    const double* target, const double* direction, double* out, Integrate integrate)
{
    double previous[3] = {0.0, 0.0, 0.0};
    int stable = 0;
    for (int level = 0; level < mappedFieldLevels; ++level) {
        double value[3] = {0.0, 0.0, 0.0}, scale = 0.0;
        integrate(level, [&](const double* x, double q) {
            const double dx = target[0]-x[0], dy = target[1]-x[1], dz = target[2]-x[2];
            const double r2 = dx*dx+dy*dy+dz*dz;
            const double weight = q/(r2*std::sqrt(r2));
            if (direction) {
                const double radial = 3*(dx*direction[0]+dy*direction[1]+dz*direction[2])/r2;
                value[0] += weight*(direction[0]-radial*dx);
                value[1] += weight*(direction[1]-radial*dy);
                value[2] += weight*(direction[2]-radial*dz);
                scale += std::fabs(weight)*std::sqrt(direction[0]*direction[0]+direction[1]*direction[1]
                                                     +direction[2]*direction[2]);
            } else {
                value[0] += weight*dx;
                value[1] += weight*dy;
                value[2] += weight*dz;
                scale += std::fabs(q)/r2;
            }
        });
        const double change[3] = {value[0]-previous[0], value[1]-previous[1], value[2]-previous[2]};
        const double error = std::sqrt(change[0]*change[0]+change[1]*change[1]+change[2]*change[2]);
        // The unsigned host field keeps the estimate meaningful when signed charges nearly cancel.
        if (level && ReferenceFinite(scale) && error <= 1e-7*scale) ++stable;
        else stable = 0;
        for (int axis = 0; axis < 3; ++axis) previous[axis] = value[axis];
        if (stable == 2) {
            for (int axis = 0; axis < 3; ++axis) out[axis] += value[axis];
            return true;
        }
    }
    return false;
}

} // namespace rad_hdiv

#undef RAD_HDIV_MAPPED_HD
