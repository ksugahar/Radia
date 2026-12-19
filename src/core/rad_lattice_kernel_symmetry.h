#pragma once

#include <algorithm>
#include <array>
#include <vector>

namespace radia_lattice {

inline constexpr int first_channel[] = {0, 8, 12, 16, 20};

struct PolynomialTerm {
    int channel;
    double sign;
};

struct AxisMap {
    std::array<int, 3> permutation;
    int reflected;
    std::array<int, 4> family;
    std::array<std::vector<PolynomialTerm>, 20> terms;
};

inline std::vector<int> HostAxes(int family)
{
    std::vector<int> axes;
    for (int axis = 0; axis < 3; ++axis)
        if (axis + 1 != family) axes.push_back(axis);
    return axes;
}

inline std::vector<AxisMap> CubeTransforms()
{
    std::vector<AxisMap> maps;
    std::array<int, 3> p{0, 1, 2};
    do {
        for (int reflected = 0; reflected < 8; ++reflected) {
            AxisMap map{p, reflected, {0, p[0] + 1, p[1] + 1, p[2] + 1}, {}};
            for (int f = 0; f < 4; ++f) {
                const auto axes = HostAxes(f);
                const auto transformed_axes = HostAxes(map.family[f]);
                for (int channel = first_channel[f]; channel < first_channel[f + 1]; ++channel) {
                    auto& terms = map.terms[channel];
                    terms.push_back({first_channel[map.family[f]], 1.0});
                    for (size_t j = 0; j < axes.size(); ++j) {
                        if (!((channel - first_channel[f]) & (1 << j))) continue;
                        const int k = axes[j];
                        const int bit = 1 << (std::find(transformed_axes.begin(),
                            transformed_axes.end(), p[k]) - transformed_axes.begin());
                        if (reflected & (1 << k)) {
                            const size_t count = terms.size();
                            for (size_t term = 0; term < count; ++term)
                                terms.push_back({terms[term].channel + bit, -terms[term].sign});
                        } else {
                            for (auto& term : terms) term.channel += bit;
                        }
                    }
                }
            }
            maps.push_back(std::move(map));
        }
    } while (std::next_permutation(p.begin(), p.end()));
    return maps;
}

inline int HostPair(int a, int b)
{
    return a * (9 - a) / 2 + b - a;
}

struct OrbitMember {
    size_t representative;
    int transform;
    bool transposed;
};

inline OrbitMember CanonicalMember(
    int fa, int fb, int width, int offset, const std::array<int, 3>& shape,
    const std::vector<AxisMap>& maps)
{
    std::array<int, 3> delta{offset / shape[2] / shape[1],
                            (offset / shape[2]) % shape[1], offset % shape[2]};
    for (int k = 0; k < 3; ++k)
        if (delta[k] > shape[k] / 2) delta[k] -= shape[k];
    OrbitMember best{static_cast<size_t>(HostPair(fa, fb)) * width + offset, 0, false};
    // Keep close blocks in their original coordinates. Polynomial reflection
    // mixes moments by subtraction and can amplify rounding at close offsets.
    int center_distance = 0;
    for (int k = 0; k < 3; ++k) {
        const int doubled = 2 * delta[k] + (fa != k + 1) - (fb != k + 1);
        center_distance = std::max(center_distance, doubled < 0 ? -doubled : doubled);
    }
    if (center_distance <= 6) return best;
    for (int i = 1; i < static_cast<int>(maps.size()); ++i) {
        const auto& map = maps[i];
        const int a = map.family[fa], b = map.family[fb];
        // Pair reciprocity swaps the hosts and reverses displacement.
        const bool transpose = a > b;
        std::array<int, 3> wrapped{};
        for (int k = 0; k < 3; ++k) {
            int d = delta[k];
            if (map.reflected & (1 << k)) {
                // Reflected unit intervals shift their lower anchor by one.
                d = -d + (fb != k + 1) - (fa != k + 1);
            }
            if (transpose) d = -d;
            const int j = map.permutation[k];
            if (d < -shape[j] / 2 || d > shape[j] / 2) {
                wrapped[0] = -1;
                break;
            }
            wrapped[j] = d < 0 ? d + shape[j] : d;
        }
        if (wrapped[0] < 0) continue;
        const int index = (wrapped[0] * shape[1] + wrapped[1]) * shape[2] + wrapped[2];
        const size_t rep = static_cast<size_t>(HostPair(std::min(a, b), std::max(a, b))) * width + index;
        if (rep < best.representative) best = {rep, i, transpose};
    }
    return best;
}
}  // namespace radia_lattice