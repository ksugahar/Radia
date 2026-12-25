#pragma once
// Exterior and interior field of one mapped cell or face with polynomial reference charges: tensor Gauss rules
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

constexpr int mappedFieldLevels = 8;
constexpr int mappedFieldOrders[mappedFieldLevels] = {4, 6, 8, 10, 12, 14, 16, 20};
constexpr int mappedWholeLevels = 4;     // rules tried on the whole host; bisection is cheaper than higher ones
RAD_HDIV_MAPPED_HD constexpr int MappedFieldOrder(int level)   // the table is not visible in device code
{
    return level < 7 ? 4 + 2*level : 20;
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
    // HexInverse also returns points that have not converged, and its tolerance is coarse for a thin cell: go on with Newton steps as
    // long as they halve the distance to the target.
    double best = 0.0, trial[3] = {reference[0], reference[1], reference[2]};
    for (int step = 0; step < 40; ++step) {
        double x[3], j[3][3];
        map(nodes, trial, x, j);
        const double r[3] = {x[0]-target[0], x[1]-target[1], x[2]-target[2]};
        const double distance = std::sqrt(r[0]*r[0] + r[1]*r[1] + r[2]*r[2]);
        if (!ReferenceFinite(distance) || (step > 0 && !(distance < 0.5*best))) break;
        best = distance;
        for (int axis = 0; axis < 3; ++axis) reference[axis] = trial[axis];
        const double minor[3] = {j[1][1]*j[2][2]-j[1][2]*j[2][1], j[1][2]*j[2][0]-j[1][0]*j[2][2], j[1][0]*j[2][1]-j[1][1]*j[2][0]};
        const double determinant = j[0][0]*minor[0] + j[0][1]*minor[1] + j[0][2]*minor[2];
        if (best == 0.0 || determinant == 0.0) break;
        trial[0] -= (minor[0]*r[0] + (j[0][2]*j[2][1]-j[0][1]*j[2][2])*r[1] + (j[0][1]*j[1][2]-j[0][2]*j[1][1])*r[2])/determinant;
        trial[1] -= (minor[1]*r[0] + (j[0][0]*j[2][2]-j[0][2]*j[2][0])*r[1] + (j[0][2]*j[1][0]-j[0][0]*j[1][2])*r[2])/determinant;
        trial[2] -= (minor[2]*r[0] + (j[0][1]*j[2][0]-j[0][0]*j[2][1])*r[1] + (j[0][0]*j[1][1]-j[0][1]*j[1][0])*r[2])/determinant;
    }
    if (!(best <= margin)) return false;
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

RAD_HDIV_MAPPED_HD inline double MappedChange(const double* a, const double* b)
{
    return std::sqrt((a[0]-b[0])*(a[0]-b[0]) + (a[1]-b[1])*(a[1]-b[1]) + (a[2]-b[2])*(a[2]-b[2]));
}
// Error of the last of three rules of rising order, from its change and the change before: the changes fall geometrically.
RAD_HDIV_MAPPED_HD inline double MappedRuleError(double change, double before)
{
    return change < before ? change*(change/before) : change;
}

constexpr int mappedBoxDepth = 96;       // pending halves; a target on the surface of the host runs out of them
constexpr int mappedBoxLimit = 20000;    // boxes of one host

// The field of a host near the target: bisects the longest axis until every box is farther from the target than 1.5
// times its radius, or holds the anchor with even distances to its sides. The changes between rules of rising order
// estimate the error.
// If their sum is too large, a second pass also bisects every box whose own estimate is large against the box and the host:
// in a sheared box around the anchor it never becomes small against the box, but the box itself does against the host.
template<class Point, class Integrate>
RAD_HDIV_MAPPED_HD inline bool MappedHostNearField(
    const double* target, const double* direction, int dimension, const double* anchor, double* out, Point point, Integrate integrate)
{
    double whole = 0.0;   // magnitude of the host field, from the first pass
    for (int pass = 0; pass < 2; ++pass) {
        MappedBox pending[mappedBoxDepth];
        int count = 1;
        double total[3] = {0.0, 0.0, 0.0}, scale = 0.0, error = 0.0;
        for (int visited = 0; count > 0; ++visited) {
            if (visited == mappedBoxLimit) return false;
            const MappedBox box = pending[--count];
            // The image of the box from its 3 x 3 (x 3) lattice: corners alone miss the bulge of a curved box.
            double lattice[27][3], length[3] = {0.0, 0.0, 0.0}, radius = 0.0;
            const int nodes = dimension == 3 ? 27 : 9, middle = nodes/2;
            for (int m = 0; m < nodes; ++m) {
                const double xi[3] = {box.lo[0] + 0.5*(m%3)*box.len[0], box.lo[1] + 0.5*(m/3%3)*box.len[1],
                                      dimension == 3 ? box.lo[2] + 0.5*(m/9)*box.len[2] : 0.0};
                point(xi, lattice[m]);
            }
            const double* centre = lattice[middle];
            const auto apart = [&](int m, int n) {
                return std::sqrt((lattice[m][0]-lattice[n][0])*(lattice[m][0]-lattice[n][0])
                                 + (lattice[m][1]-lattice[n][1])*(lattice[m][1]-lattice[n][1])
                                 + (lattice[m][2]-lattice[n][2])*(lattice[m][2]-lattice[n][2]));
            };
            for (int m = 0; m < nodes; ++m) radius = std::fmax(radius, apart(m, middle));
            int axis = 0;
            for (int a = 0, step = 1; a < dimension; ++a, step *= 3) {
                length[a] = apart(middle+step, middle-step);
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
                ready = std::sqrt(d[0]*d[0] + d[1]*d[1] + d[2]*d[2]) > 1.5*radius;
            }
            if (ready) {
                // Rules of rising order until the estimate is small. The last one is accepted in the first pass: the sum decides.
                const int first = holds ? 1 : 0, last = holds ? 6 : 4;
                MappedFieldSum fine;
                double change = 0.0, before = 0.0;
                bool agree = false;
                for (int level = first; level <= last && !agree; ++level) {
                    MappedFieldSum next;
                    integrate(level, box, holds ? local : nullptr, [&](const double* x, double q) { next.add(target, direction, x, q); });
                    const double step = MappedChange(next.value, fine.value);
                    fine = next;
                    if (level == first) continue;
                    change = MappedRuleError(step, level == first+1 ? 0.0 : before);
                    before = step;
                    agree = change <= 1e-8*fine.scale || change <= 1e-10*whole;
                }
                if (pass == 0 || agree) {
                    for (int a = 0; a < 3; ++a) total[a] += fine.value[a];
                    scale += fine.scale;
                    error += change;
                    continue;
                }
            }
            if (count + 2 > mappedBoxDepth) return false;
            for (int side = 0; side < 2; ++side) {
                MappedBox half = box;
                half.len[axis] *= 0.5;
                half.lo[axis] += side*half.len[axis];
                if (half.lo[axis] + 0.5*half.len[axis] == half.lo[axis]) return false;
                // On a face, or nearer to it than about 1e-9 of its size, the jump of the field is lost in roundoff.
                if (dimension == 2 && half.len[axis] < 1e-9) return false;
                pending[count++] = half;
            }
        }
        if (ReferenceFinite(scale) && error <= 2e-7*scale) {
            for (int a = 0; a < 3; ++a) out[a] += total[a];
            return true;
        }
        whole = scale;
    }
    return false;
}

// Whether the target is so near the host that only the bisection is safe: on a face, or at a tiny distance from its middle, the
// rules of the whole host can agree by symmetry although they miss the jump of the field. On a face the bisection does not end.
RAD_HDIV_MAPPED_HD inline bool MappedHostClose(const double* target, const double* low, const double* high)
{
    const double margin = 0.1*std::fmax(high[0]-low[0], std::fmax(high[1]-low[1], high[2]-low[2]));
    for (int axis = 0; axis < 3; ++axis)
        if (!(target[axis] >= low[axis]-margin && target[axis] <= high[axis]+margin)) return false;
    return true;
}

// Adds the field, or its derivative along `direction`, to `out`. integrate(level, accumulate) calls accumulate(x, q)
// for every charge point of a level. False: the rules did not converge, and `out` is unchanged.
template<class Integrate>
RAD_HDIV_MAPPED_HD inline bool MappedHostField(
    const double* target, const double* direction, double* out, Integrate integrate)
{
    MappedFieldSum last;
    double before = 0.0;
    for (int level = 0; level < mappedWholeLevels; ++level) {
        MappedFieldSum sum;
        integrate(level, [&](const double* x, double q) { sum.add(target, direction, x, q); });
        const double change = MappedChange(sum.value, last.value);
        last = sum;
        if (!ReferenceFinite(sum.scale)) return false;
        if (level == 0) continue;
        if (level == 1) {
            if (!(change <= 1e-3*sum.scale)) return false;   // the higher rules would not agree either
        } else {
            // The unsigned host field keeps the estimate meaningful when signed charges nearly cancel.
            const double error = MappedRuleError(change, before);
            if (error <= 1e-8*sum.scale) {
                for (int axis = 0; axis < 3; ++axis) out[axis] += sum.value[axis];
                return true;
            }
            if (!(change < before) || error*(change/before)*(change/before) > 1e-8*sum.scale) return false;
        }
        before = change;
    }
    return false;
}

} // namespace rad_hdiv

#undef RAD_HDIV_MAPPED_HD
