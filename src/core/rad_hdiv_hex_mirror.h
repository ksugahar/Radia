#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <utility>
#include <vector>

namespace radia_hex_mirror {

using Point = std::array<double, 3>;
using Exponent = std::array<int, 3>;

struct Term {
    int row, col, value;
};
struct Map {
    int host = -1;
    std::vector<Term> terms;
};
struct HostMaps {
    std::array<Map, 8> byMask;
};

inline Point Reflect(Point point, const Point& center, int mask)
{
    for (int k = 0; k < 3; ++k)
        if (mask & (1 << k)) point[k] = center[k] - (point[k] - center[k]);
    return point;
}

inline double DistanceSquared(const Point& a, const Point& b)
{
    const double x = a[0]-b[0], y = a[1]-b[1], z = a[2]-b[2];
    return x*x + y*y + z*z;
}

// Expand original reference monomials in the representative coordinates.
// A reversed coordinate contributes (1-u)^p, with p <= 2 for BDM2.
inline std::vector<Term> Pullback(const std::vector<Exponent>& original,
                                  const std::vector<Exponent>& representative,
                                  const Exponent& axes, int flips, int dim)
{
    if (original.size() != representative.size()) return {};
    std::vector<Term> result;
    for (int col = 0; col < static_cast<int>(original.size()); ++col) {
        const auto& powers = original[col];
        for (int i = 0; i <= powers[0]; ++i)
            for (int j = 0; j <= powers[1]; ++j)
                for (int k = 0; k <= powers[2]; ++k) {
                    const Exponent expanded{i,j,k};
                    Exponent exponent{};
                    int coefficient = 1;
                    // Original axis axes[d] is representative axis d (reversed by flip bit d).
                    for (int d = 0; d < dim; ++d) {
                        const int a = axes[d];
                        exponent[d] = expanded[a];
                        if (flips & (1 << d)) {
                            if (expanded[a] % 2) coefficient = -coefficient;
                            if (powers[a] == 2 && expanded[a] == 1) coefficient *= 2;
                        } else if (expanded[a] != powers[a]) coefficient = 0;
                    }
                    if (coefficient == 0) continue;
                    const auto row = std::find(representative.begin(), representative.end(), exponent);
                    if (row == representative.end()) return {};
                    result.push_back({static_cast<int>(row-representative.begin()), col, coefficient});
                }
    }
    return result;
}

inline std::vector<HostMaps> Detect(const std::vector<double>& cellNodes,
                                    const std::vector<double>& faceNodes,
                                    const std::vector<double>& centers,
                                    const std::vector<std::vector<Exponent>>& bases,
                                    int cells)
{
    Point low, high;
    low.fill(std::numeric_limits<double>::infinity());
    high.fill(-std::numeric_limits<double>::infinity());
    for (const auto* nodes : {&cellNodes, &faceNodes})
        for (size_t i = 0; i < nodes->size(); ++i) {
            low[i%3] = std::min(low[i%3], (*nodes)[i]);
            high[i%3] = std::max(high[i%3], (*nodes)[i]);
        }
    Point center;
    double extent = 0.0;
    for (int k = 0; k < 3; ++k) {
        center[k] = low[k] + 0.5*(high[k]-low[k]);
        extent = std::max(extent, high[k]-low[k]);
    }
    if (!(extent > 0.0) || !std::isfinite(extent)) return {};
    const double tol = 1e-10*extent, tol2 = tol*tol;
    const auto point = [](const double* p) { return Point{p[0],p[1],p[2]}; };
    const int hosts = static_cast<int>(bases.size());
    std::vector<HostMaps> maps(hosts);
    for (int dim : {3, 2}) {
        const int first = dim == 3 ? 0 : cells;
        const int end = dim == 3 ? cells : hosts;
        const int count = dim == 3 ? 27 : 9;
        const auto& nodes = dim == 3 ? cellNodes : faceNodes;
        std::vector<int> sorted;
        for (int h = first; h < end; ++h)
            if (!bases[h].empty()) sorted.push_back(h);
        auto x = [&](int h) { return centers[3*h]; };
        std::sort(sorted.begin(), sorted.end(), [&](int a, int b) { return x(a) < x(b); });
        for (int h : sorted)
            for (int mask = 1; mask < 8; ++mask) {
                const Point wanted = Reflect(point(&centers[3*h]), center, mask);
                const auto start = std::lower_bound(sorted.begin(), sorted.end(), wanted[0]-tol,
                    [&](int candidate, double bound) { return x(candidate) < bound; });
                auto& map = maps[h].byMask[mask];
                for (auto it = start; it != sorted.end() && x(*it) <= wanted[0]+tol; ++it) {
                    const int other = *it;
                    if (DistanceSquared(wanted, point(&centers[3*other])) > tol2) continue;
                    Exponent axes{0,1,2};
                    do {
                        for (int flips = 0; flips < (1 << dim) && map.host < 0; ++flips) {
                            bool matches = true;
                            for (int i = 0; i < count && matches; ++i) {
                                const int digit[] = {i%3, (i/3)%3, i/9};
                                const int stride[] = {1,3,9};
                                int j = 0;
                                for (int d = 0; d < dim; ++d) {
                                    const int n = digit[axes[d]];
                                    j += stride[d]*((flips & (1 << d)) ? 2-n : n);
                                }
                                const auto p = Reflect(point(&nodes[3*((h-first)*count+i)]), center, mask);
                                matches = DistanceSquared(p, point(&nodes[3*((other-first)*count+j)])) <= tol2;
                            }
                            if (!matches) continue;
                            auto terms = Pullback(bases[h], bases[other], axes, flips, dim);
                            if (!terms.empty()) map = {other-first, std::move(terms)};
                        }
                    } while (map.host < 0 && std::next_permutation(axes.begin(), axes.begin()+dim));
                    if (map.host >= 0) break;
                }
            }
    }
    // Ambiguous coincident hosts must never redirect a pair to a non-invertible match.
    auto verified = maps;
    for (int h = 0; h < hosts; ++h)
        for (int mask = 1; mask < 8; ++mask) {
            auto& map = verified[h].byMask[mask];
            const int offset = h < cells ? 0 : cells;
            if (map.host >= 0 && maps[map.host+offset].byMask[mask].host != h-offset) map = {};
        }
    return verified;
}

inline std::vector<double> Transform(const std::vector<double>& block, const Map& target,
                                      const Map& source, size_t nt, size_t ns)
{
    std::vector<double> work(nt*ns), result(nt*ns);
    for (const auto& t : target.terms)
        for (size_t j = 0; j < ns; ++j)
            work[t.col*ns+j] += t.value*block[t.row*ns+j];
    for (const auto& s : source.terms)
        for (size_t i = 0; i < nt; ++i)
            result[i*ns+s.col] += s.value*work[i*ns+s.row];
    return result;
}

} // namespace radia_hex_mirror
