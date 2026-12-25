#pragma once
// Exterior and interior field of one mapped HEX cell or QUAD face with polynomial reference charges: tensor Gauss rules
// of rising order until two steps agree; for a target too near for that, the host is bisected towards the target.
// Shared by the CPU evaluator and the device kernel.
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

// Box [lo, lo + len] of the reference host.
struct MappedBox { double lo[3] = {0.0, 0.0, 0.0}, len[3] = {1.0, 1.0, 1.0}; };

// Calls evaluate(xi, weight) on the tensor rule of a box; an anchor, in box coordinates, splits a cell box there into
// boxes of three Duffy pyramids.
template<class Evaluate>
RAD_HDIV_MAPPED_HD inline void MappedHostRule(
    const double* points, const double* weights, int count, int dimension, const MappedBox& box, const double* anchor, Evaluate evaluate)
{
    const double volume = box.len[0]*box.len[1]*(dimension == 3 ? box.len[2] : 1.0);
    const auto place = [&](const double* local, double weight) {
        const double xi[3] = {box.lo[0] + box.len[0]*local[0], box.lo[1] + box.len[1]*local[1], box.lo[2] + box.len[2]*local[2]};
        evaluate(xi, weight*volume);
    };
    const int depth = dimension == 3 ? count : 1;
    for (int k = 0; k < depth; ++k)
        for (int j = 0; j < count; ++j)
            for (int i = 0; i < count; ++i) {
                const double u = points[i], v = points[j];
                const double w = dimension == 3 ? points[k] : 0.0;
                const double weight = weights[i]*weights[j]*(dimension == 3 ? weights[k] : 1.0);
                if (!anchor) {
                    const double xi[3] = {u, v, w};
                    place(xi, weight);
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
                        place(xi, weight*measure*u*u);
                    }
                }
            }
}

// Reference point of a target inside the cell or on its boundary, where the volume integral is singular. Roundoff puts a target on a
// face shared by two cells just outside either of them, so a target within 1e-9 of the cell is moved onto it.
template<class Map>
RAD_HDIV_MAPPED_HD inline bool MappedHostAnchor(
    const double* nodes, const double* low, const double* high, const double* target, double reference[3], Map map)
{
    constexpr double slack = 1e-9;
    const double margin = slack*std::fmax(high[0]-low[0], std::fmax(high[1]-low[1], high[2]-low[2]));
    for (int axis = 0; axis < 3; ++axis)
        if (!(target[axis] >= low[axis]-margin && target[axis] <= high[axis]+margin)) return false;
    if (!HexInverse(nodes, target, reference, map)) return false;
    for (int axis = 0; axis < 3; ++axis) {
        if (!(reference[axis] >= -slack && reference[axis] <= 1.0+slack)) return false;
        reference[axis] = reference[axis] < 0.0 ? 0.0 : reference[axis] > 1.0 ? 1.0 : reference[axis];
    }
    return true;
}

// Field sum, or its derivative along `direction`, of charge points, with the sum of magnitudes.
struct MappedFieldSum {
    double value[3] = {0.0, 0.0, 0.0}, scale = 0.0;
    RAD_HDIV_MAPPED_HD void add(const double* target, const double* direction, const double* x, double q)
    {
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
    }
};

constexpr int mappedBoxDepth = 96;       // pending halves; a target on the surface of the host runs out of them
constexpr int mappedBoxLimit = 20000;    // boxes of one host

// The field of a host near the target: bisects the longest axis until every box is farther from the target than twice
// its radius, or holds the anchor with even distances to its sides. Two rules per box give the error estimate.
template<class Point, class Integrate>
RAD_HDIV_MAPPED_HD inline bool MappedHostNearField(
    const double* target, const double* direction, int dimension, const double* anchor, double* out, Point point, Integrate integrate)
{
    MappedBox pending[mappedBoxDepth];
    int count = 1;
    double total[3] = {0.0, 0.0, 0.0}, scale = 0.0, error = 0.0;
    for (int visited = 0; count > 0; ++visited) {
        if (visited == mappedBoxLimit) return false;
        const MappedBox box = pending[--count];
        double centre[3], middle[3] = {0.0, 0.0, 0.0}, length[3] = {0.0, 0.0, 0.0}, radius = 0.0;
        for (int a = 0; a < dimension; ++a) middle[a] = box.lo[a] + 0.5*box.len[a];
        point(middle, centre);
        for (int corner = 0; corner < (dimension == 3 ? 8 : 4); ++corner) {
            double xi[3] = {0.0, 0.0, 0.0}, x[3];
            for (int a = 0; a < dimension; ++a) xi[a] = box.lo[a] + (corner >> a & 1)*box.len[a];
            point(xi, x);
            radius = std::fmax(radius, std::sqrt((x[0]-centre[0])*(x[0]-centre[0]) + (x[1]-centre[1])*(x[1]-centre[1])
                                                 + (x[2]-centre[2])*(x[2]-centre[2])));
        }
        int axis = 0;
        for (int a = 0; a < dimension; ++a) {
            double low[3] = {middle[0], middle[1], middle[2]}, high[3] = {middle[0], middle[1], middle[2]}, p[3], q[3];
            low[a] = box.lo[a];
            high[a] = box.lo[a] + box.len[a];
            point(low, p);
            point(high, q);
            length[a] = std::sqrt((q[0]-p[0])*(q[0]-p[0]) + (q[1]-p[1])*(q[1]-p[1]) + (q[2]-p[2])*(q[2]-p[2]));
            if (length[a] > length[axis]*(1.0 + 1e-9)) axis = a;
        }
        double local[3] = {0.0, 0.0, 0.0};
        bool holds = anchor != nullptr;
        for (int a = 0; a < dimension && holds; ++a) {
            local[a] = (anchor[a] - box.lo[a])/box.len[a];
            holds = local[a] >= -1e-9 && local[a] <= 1.0 + 1e-9;
            local[a] = local[a] < 1e-9 ? 0.0 : local[a] > 1.0 - 1e-9 ? 1.0 : local[a];
        }
        bool ready;
        if (holds) {
            double shortest = 0.0, longest = 0.0;
            for (int a = 0; a < dimension; ++a)
                for (int side = 0; side < 2; ++side) {
                    const double extent = (side ? 1.0 - local[a] : local[a])*length[a];
                    if (extent == 0.0) continue;
                    if (shortest == 0.0 || extent < shortest) shortest = extent;
                    if (extent > longest) { longest = extent; axis = a; }
                }
            ready = longest <= 4.0*shortest;
        } else {
            const double d[3] = {target[0]-centre[0], target[1]-centre[1], target[2]-centre[2]};
            ready = std::sqrt(d[0]*d[0] + d[1]*d[1] + d[2]*d[2]) > 2.0*radius;
        }
        if (!ready) {
            if (count + 2 > mappedBoxDepth) return false;
            for (int side = 0; side < 2; ++side) {
                MappedBox half = box;
                half.len[axis] *= 0.5;
                half.lo[axis] += side*half.len[axis];
                if (half.lo[axis] + 0.5*half.len[axis] == half.lo[axis]) return false;
                pending[count++] = half;
            }
            continue;
        }
        MappedFieldSum coarse, fine;
        integrate(holds ? 4 : 2, box, holds ? local : nullptr, [&](const double* x, double q) { coarse.add(target, direction, x, q); });
        integrate(holds ? 6 : 4, box, holds ? local : nullptr, [&](const double* x, double q) { fine.add(target, direction, x, q); });
        double change = 0.0;
        for (int a = 0; a < 3; ++a) {
            total[a] += fine.value[a];
            change += (fine.value[a]-coarse.value[a])*(fine.value[a]-coarse.value[a]);
        }
        scale += fine.scale;
        error += std::sqrt(change);
    }
    if (!(ReferenceFinite(scale) && error <= 1e-7*scale)) return false;
    for (int a = 0; a < 3; ++a) out[a] += total[a];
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
        MappedFieldSum sum;
        integrate(level, [&](const double* x, double q) { sum.add(target, direction, x, q); });
        const double (&value)[3] = sum.value;
        const double scale = sum.scale;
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
