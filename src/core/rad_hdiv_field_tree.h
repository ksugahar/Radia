// Tree of the multipole expansions of source hosts, shared by the CPU and CUDA field evaluations.
// A leaf is one host. A probe takes the expansion of every node that is far enough and hands the hosts left over to the caller.
#ifndef RAD_HDIV_FIELD_TREE_H
#define RAD_HDIV_FIELD_TREE_H

#include "rad_hdiv_vim.h"
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <numeric>
#include <vector>

#ifdef __CUDACC__
#define RADIA_FIELD_TREE_FUNCTION __host__ __device__ inline
#else
#define RADIA_FIELD_TREE_FUNCTION inline
#endif

namespace rad_hdiv {

// Distance from the centre, in radii, from which an expansion of order field_multipole_order replaces the sources. A cluster needs
// more than a host: far away everything comes from a few clusters whose charges cancel, so their error is not diluted.
constexpr double field_host_ratio = 2.75;
constexpr double field_cluster_ratio = 4.0;

struct FieldTreeNode {
    FieldMultipole expansion;
    int begin, end;      // range in the host order; a leaf holds one host
    int left, right;     // -1 in a leaf
    int escape;          // next node in preorder when the subtree is done, -1 at the end
};

// Adds the moments of `from` to `to`, about the centre and in units of the radius of `to`.
RADIA_FIELD_TREE_FUNCTION void AddShiftedFieldMoments(const FieldMultipole& from, FieldMultipole& to) {
    constexpr int order = field_multipole_order;
    if (!(from.radius2 > 0 && to.radius2 > 0)) return;
    const double unit = 1/std::sqrt(to.radius2), scale = std::sqrt(from.radius2)*unit;
    double shift[3][order+1][order+1];   // (offset + scale t)^n = sum_k shift[n][k] t^k
    for (int axis = 0; axis < 3; ++axis) {
        const double offset = (from.center[axis]-to.center[axis])*unit;
        shift[axis][0][0] = 1;
        for (int n = 1; n <= order; ++n)
            for (int k = 0; k <= n; ++k)
                shift[axis][n][k] = (k < n ? offset*shift[axis][n-1][k] : 0) + (k > 0 ? scale*shift[axis][n-1][k-1] : 0);
    }
    // One axis at a time: z, then y, then x. A moment needs none of a higher degree, so descending degrees work in place.
    double work[field_multipole_terms];
    for (int n = order; n >= 0; --n)
        for (int x = 0; x <= n; ++x)
            for (int y = 0; y <= n-x; ++y) {
                double sum = 0;
                for (int k = 0; k <= n-x-y; ++k) sum += shift[2][n-x-y][k]*from.moments[FieldMomentIndex(x+y+k, x, y)];
                work[FieldMomentIndex(n, x, y)] = sum;
            }
    for (int n = order; n >= 0; --n)
        for (int x = 0; x <= n; ++x)
            for (int y = n-x; y >= 0; --y) {
                double sum = 0;
                for (int k = 0; k <= y; ++k) sum += shift[1][y][k]*work[FieldMomentIndex(n-y+k, x, k)];
                work[FieldMomentIndex(n, x, y)] = sum;
            }
    for (int n = 0; n <= order; ++n)
        for (int x = 0; x <= n; ++x)
            for (int y = 0; y <= n-x; ++y)
                for (int k = 0; k <= x; ++k)
                    to.moments[FieldMomentIndex(n, x, y)] += shift[0][x][k]*work[FieldMomentIndex(n-x+k, k, y)];
}

// expansion(node) adds the expansion of a node; exact(position) takes the host at a position of the host order.
// `margin` widens both ratios, for high derivatives.
template<class Far, class Near>
RADIA_FIELD_TREE_FUNCTION void WalkFieldTree(const FieldTreeNode* nodes, const double* probe, Far&& expansion, Near&& exact, double margin = 1.0) {
    for (int at = nodes ? 0 : -1; at >= 0;) {
        const FieldTreeNode& node = nodes[at];
        const bool leaf = node.left < 0;
        const double ratio = margin*(leaf ? field_host_ratio : field_cluster_ratio);
        if (node.expansion.radius2 > 0 && FieldSquaredDistance(probe, node.expansion.center) >= ratio*ratio*node.expansion.radius2) expansion(node);
        else if (leaf) exact(node.begin);
        else { at = node.left; continue; }
        at = node.escape;
    }
}

// Centre and radius of a straight host from its vertices.
template<class Vertex> inline void FieldVertexBall(FieldMultipole& host, int count, Vertex&& vertex) {
    for (int axis = 0; axis < 3; ++axis) {
        host.center[axis] = 0;
        for (int i = 0; i < count; ++i) host.center[axis] += vertex(i)[axis]/count;
    }
    host.radius2 = 0;
    for (int i = 0; i < count; ++i) host.radius2 = std::max(host.radius2, FieldSquaredDistance(vertex(i), host.center));
}

struct FieldTree {
    std::vector<int> order;
    std::vector<FieldTreeNode> nodes;   // preorder: children follow their parent
};

// Nodes with centres and radii; moments stay zero. The balls of the hosts are given by centre and radius2.
inline FieldTree BuildFieldTree(const std::vector<FieldMultipole>& hosts) {
    FieldTree tree;
    if (hosts.empty()) return tree;
    tree.order.resize(hosts.size());
    std::iota(tree.order.begin(), tree.order.end(), 0);
    tree.nodes.reserve(2*hosts.size());
    const auto build = [&](auto&& self, int begin, int end, int escape) -> int {
        const int index = static_cast<int>(tree.nodes.size());
        tree.nodes.push_back({{}, begin, end, -1, -1, escape});
        if (end-begin == 1) {
            const FieldMultipole& host = hosts[static_cast<std::size_t>(tree.order[begin])];
            for (int axis = 0; axis < 3; ++axis) tree.nodes[index].expansion.center[axis] = host.center[axis];
            tree.nodes[index].expansion.radius2 = host.radius2;
            return index;
        }
        double low[3], high[3], first[3], last[3];
        for (int i = begin; i < end; ++i) {
            const FieldMultipole& host = hosts[static_cast<std::size_t>(tree.order[i])];
            const double radius = std::sqrt(host.radius2);
            for (int axis = 0; axis < 3; ++axis) {
                const double x = host.center[axis];
                low[axis] = i == begin ? x-radius : std::min(low[axis], x-radius);
                high[axis] = i == begin ? x+radius : std::max(high[axis], x+radius);
                first[axis] = i == begin ? x : std::min(first[axis], x);
                last[axis] = i == begin ? x : std::max(last[axis], x);
            }
        }
        FieldMultipole ball{};
        for (int axis = 0; axis < 3; ++axis) ball.center[axis] = 0.5*(low[axis]+high[axis]);
        double radius = 0;
        for (int i = begin; i < end; ++i) {
            const FieldMultipole& host = hosts[static_cast<std::size_t>(tree.order[i])];
            radius = std::max(radius, std::sqrt(FieldSquaredDistance(host.center, ball.center))+std::sqrt(host.radius2));
        }
        ball.radius2 = radius*radius;
        tree.nodes[index].expansion = ball;
        int axis = 0;
        for (int k = 1; k < 3; ++k) if (last[k]-first[k] > last[axis]-first[axis]) axis = k;
        const int middle = begin+(end-begin)/2;
        std::nth_element(tree.order.begin()+begin, tree.order.begin()+middle, tree.order.begin()+end, [&](int a, int b) {
            const double x = hosts[static_cast<std::size_t>(a)].center[axis], y = hosts[static_cast<std::size_t>(b)].center[axis];
            return x < y || (x == y && a < b);
        });
        const int left = self(self, begin, middle, -1);
        const int right = self(self, middle, end, escape);
        tree.nodes[index].left = left;
        tree.nodes[index].right = right;
        // The left subtree was built before the index of its sibling was known.
        for (int i = left; i < right; ++i) if (tree.nodes[i].escape < 0) tree.nodes[i].escape = right;
        return index;
    };
    build(build, 0, static_cast<int>(hosts.size()), -1);
    return tree;
}

inline void SumFieldTreeMoments(const std::vector<FieldMultipole>& hosts, FieldTree& tree) {
    for (std::size_t i = tree.nodes.size(); i-- > 0;) {
        FieldTreeNode& node = tree.nodes[i];
        if (node.left < 0) { node.expansion = hosts[static_cast<std::size_t>(tree.order[node.begin])]; continue; }
        AddShiftedFieldMoments(tree.nodes[node.left].expansion, node.expansion);
        AddShiftedFieldMoments(tree.nodes[node.right].expansion, node.expansion);
    }
}

} // namespace rad_hdiv

#undef RADIA_FIELD_TREE_FUNCTION

#endif
