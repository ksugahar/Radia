#pragma once
// Division of a Q2 HEX/QUAD host pair into parts that the pair kernel resolves. A long or thin host, and hosts that
// are close compared with their size, are bisected in the reference coordinates; the map of a part is exact because
// the Q2 lattice of a sub-box reproduces the host map. Shared by the CPU and the device pair lists.
// Include after hdiv_typed_host_math.inc, whose contact and length functions it uses.
#include <algorithm>
#include <cmath>
#include <cstddef>
#include "rad_hdiv_hex_pair.h"

namespace rad_hdiv {

struct HexPart {
    double nodes[81];
    double lo[3] = {0.0, 0.0, 0.0}, len[3] = {1.0, 1.0, 1.0};
    double centre[3], radius;
    int dim;

    HexPart(const double* from, int dimension) : dim(dimension) { std::copy_n(from, dim == 3 ? 81 : 27, nodes); measure(); }
    int count() const { return dim == 3 ? 27 : 9; }
    void measure()
    {
        for (int c = 0; c < 3; ++c) { centre[c] = 0.0; for (int i = 0; i < count(); ++i) centre[c] += nodes[3*i + c]/count(); }
        radius = 0.0;
        for (int i = 0; i < count(); ++i)
            radius = std::max(radius, std::hypot(nodes[3*i] - centre[0], nodes[3*i + 1] - centre[1], nodes[3*i + 2] - centre[2]));
    }
    // Longest reference axis by the polyline through the three lattice points, and the length on it.
    int longest(double& length) const
    {
        const int stride[3] = {1, 3, 9};
        int best = 0;
        length = -1.0;
        for (int a = 0; a < dim; ++a) {
            double sum = 0.0;
            for (int s = 0; s < 2; ++s) {
                const double *p = nodes + 3*s*stride[a], *q = p + 3*stride[a];
                sum += std::hypot(q[0] - p[0], q[1] - p[1], q[2] - p[2]);
            }
            if (sum > length*(1.0 + 1e-9)) { length = sum; best = a; }
        }
        return best;
    }
    HexPart half(int axis, int side) const
    {
        HexPart part = *this;
        const int stride = axis == 0 ? 1 : axis == 1 ? 3 : 9;
        for (int i = 0; i < count(); ++i) {
            if ((i/stride)%3) continue;
            for (int c = 0; c < 3; ++c) {
                const double a = nodes[3*i + c], b = nodes[3*(i + stride) + c], d = nodes[3*(i + 2*stride) + c];
                part.nodes[3*i + c] = side ? b : a;
                part.nodes[3*(i + stride) + c] = side ? -0.125*a + 0.75*b + 0.375*d : 0.375*a + 0.75*b - 0.125*d;
                part.nodes[3*(i + 2*stride) + c] = side ? d : b;
            }
        }
        part.len[axis] = 0.5*len[axis];
        part.lo[axis] = lo[axis] + side*part.len[axis];
        part.measure();
        return part;
    }
};

// Whether the axes of one host differ by more than the pair kernel resolves.
inline bool HexElongated(const HexPart& part)
{
    double shortest, longest;
    radia_hdiv_typed::HexAxisLengths(part.nodes, part.dim, shortest, longest);
    return longest > HexPairMaxAnisotropy*shortest;
}

// Greatest number of parts of one host pair on the CPU and on the device; a pair that needs more is not resolved.
// A pair of flat hosts has a closed-form source potential to fall back on, which is cheaper than many parts.
constexpr int HexSplitMaxParts = 2048, HexSplitMaxDeviceParts = 65536, HexSplitMaxFlatParts = 8;

// Whether the lattice of a host is flat: straight edges and parallel sides, the hosts with a closed-form potential.
inline bool HexFlat(const HexPart& part)
{
    const double* p = part.nodes;
    double scale = 0.0, error = 0.0;
    const int corner[3] = {2, 6, 18};
    for (int a = 0; a < part.dim; ++a)
        scale = std::max(scale, std::hypot(p[3*corner[a]] - p[0], p[3*corner[a] + 1] - p[1], p[3*corner[a] + 2] - p[2]));
    for (int i = 0; i < part.count(); ++i) {
        double d[3];
        for (int c = 0; c < 3; ++c) {
            d[c] = p[3*i + c] - p[c];
            for (int a = 0, step = 1; a < part.dim; ++a, step *= 3) d[c] -= 0.5*((i/step)%3)*(p[3*corner[a] + c] - p[c]);
        }
        error = std::max(error, std::hypot(d[0], d[1], d[2]));
    }
    return error <= 1e-10*scale + 1e-12;
}

// One elongated flat cell sends every near pair of flat hosts of the mesh to the closed form: divided neighbours of
// closed-form pairs make the equation indefinite.
inline bool HexFlatMeshElongated(const double* cells, size_t count)
{
    for (size_t c = 0; c < count; ++c) {
        const HexPart cell(cells + 81*c, 3);
        if (HexElongated(cell) && HexFlat(cell)) return true;
    }
    return false;
}

// emit(target part, source part, separation class, contact) for every part, or false when the pair does not resolve:
// a contact that no bisection makes conforming, or too many parts. A pair within the shape limit is one part.
template<class Emit> class HexPairDivider {
    Emit& emit;
    int maxParts, parts = 0, visits = 0;
    enum Action { ready, divideTarget, divideSource, divideBoth };

    static Action decide(const HexPart& t, const HexPart& s, int& separation, radia_hdiv_typed::HexAdjacency& contact)
    {
        contact = {-1, {0, 1, 2}, {0, 0, 0}, {0, 1, 2}, {0, 0, 0}};
        const double distance = std::hypot(t.centre[0] - s.centre[0], t.centre[1] - s.centre[1], t.centre[2] - s.centre[2]);
        separation = HexPairClass(distance/(t.radius + s.radius));
        if (separation >= HexPairFarClass) return ready;
        const auto same = [](const double* in, double* out) { std::copy_n(in, 3, out); };
        contact = radia_hdiv_typed::FindHexAdjacency(t.nodes, t.dim, s.nodes, s.dim, t.radius + s.radius, same);
        double lengthT, lengthS;
        t.longest(lengthT);
        s.longest(lengthS);
        const Action larger = lengthS > lengthT*(1.0 + 1e-6) ? divideSource : lengthT > lengthS*(1.0 + 1e-6) ? divideTarget : divideBoth;
        if (contact.entity_dim < -1) return larger;
        if (contact.entity_dim >= 0) separation = 0;
        if (radia_hdiv_typed::HexPairAnisotropy(t.nodes, t.dim, s.nodes, s.dim, contact.entity_dim >= 0, HexPairMaxAnisotropy, same) <= HexPairMaxAnisotropy)
            return ready;
        const bool longT = HexElongated(t), longS = HexElongated(s);
        return longT && longS ? divideBoth : longT ? divideTarget : longS ? divideSource : larger;
    }
    bool visit(const HexPart& t, const HexPart& s)
    {
        radia_hdiv_typed::HexAdjacency contact;
        int separation;
        const Action action = decide(t, s, separation, contact);
        if (action == ready) {
            if (++parts > maxParts) return false;
            emit(t, s, separation, contact);
            return true;
        }
        if (++visits > maxParts) return false;
        double length;
        const bool divideT = action != divideSource, divideS = action != divideTarget;
        const int axisT = t.longest(length), axisS = s.longest(length);
        for (int i = 0; i < (divideT ? 2 : 1); ++i) {
            const HexPart a = divideT ? t.half(axisT, i) : t;
            for (int j = 0; j < (divideS ? 2 : 1); ++j)
                if (!visit(a, divideS ? s.half(axisS, j) : s)) return false;
        }
        return true;
    }
public:
    HexPairDivider(Emit& to, int limit) : emit(to), maxParts(limit) {}
    bool run(const HexPart& target, const HexPart& source) { return visit(target, source); }
};

template<class Emit> bool HexDividePair(const HexPart& target, const HexPart& source, Emit emit, int maxParts = HexSplitMaxParts)
{
    return HexPairDivider<Emit>(emit, maxParts).run(target, source);
}

// Moments of powers of the part coordinate t, xi = lo + len*t, to powers of xi in the host's reference measure.
RAD_HEX_PAIR_HD inline void HexPartMoments(const double* lo, const double* len, int dim, const int* step, int size, double* moments)
{
    for (int a = 0; a < dim; ++a)
        for (int k = 0; k < size; ++k) {
            if ((k/step[a])%3) continue;
            const double m0 = moments[k], m1 = moments[k + step[a]], m2 = moments[k + 2*step[a]];
            moments[k] = len[a]*m0;
            moments[k + step[a]] = len[a]*(lo[a]*m0 + len[a]*m1);
            moments[k + 2*step[a]] = len[a]*(lo[a]*lo[a]*m0 + len[a]*(2.0*lo[a]*m1 + len[a]*m2));
        }
}

} // namespace rad_hdiv
