#include <mkl.h>
#ifdef _MSC_VER
#include <intrin.h>
#endif
#include "subdomain.hpp"

#include "graph.hpp"

#include <algorithm>
#include <chrono>
#include <numeric>
#include <iterator>
#include <limits>
#include <map>
#include <stdexcept>
#include <unordered_map>

namespace radia::hddm::detail {

static int popcount(std::uint64_t bits)
{
#ifdef _MSC_VER
    return static_cast<int>(__popcnt64(bits));
#else
    return __builtin_popcountll(bits);
#endif
}

static int first_bit(std::uint64_t bits)
{
#ifdef _MSC_VER
    unsigned long bit;
    _BitScanForward64(&bit, bits);
    return static_cast<int>(bit);
#else
    return __builtin_ctzll(bits);
#endif
}

static const std::vector<int>& bitset_minimum_degree(const Graph& graph, AssemblyScratch& scratch,
                                                     const std::vector<int>& weights = {})
{
    const int n = static_cast<int>(graph.offsets.size() - 1);
    const int stride = (n + 63) / 64;
    auto& bits = scratch.ordering_bits;
    auto& degree = scratch.ordering_degree;
    auto& order = scratch.order;
    std::map<int, std::vector<std::uint64_t>> weight_masks;
    for (int vertex = 0; vertex < static_cast<int>(weights.size()); ++vertex) {
        auto& mask = weight_masks[weights[vertex]];
        mask.resize(stride);
        mask[vertex / 64] |= std::uint64_t{1} << (vertex % 64);
    }
    bits.assign(std::size_t(n) * stride, 0);
    degree.resize(n);
    order.clear();
    order.reserve(n);
    for (int vertex = 0; vertex < n; ++vertex) {
        auto* row = bits.data() + std::size_t(vertex) * stride;
        degree[vertex] = 0;
        for (int i = graph.offsets[vertex]; i < graph.offsets[vertex + 1]; ++i) {
            const int neighbor = graph.neighbors[i];
            degree[vertex] += weights.empty() ? 1 : weights[neighbor];
            row[neighbor / 64] |= std::uint64_t{1} << (neighbor % 64);
        }
    }
    for (int step = 0; step < n; ++step) {
        const int pivot = static_cast<int>(std::min_element(degree.begin(), degree.end()) - degree.begin());
        degree[pivot] = std::numeric_limits<int>::max();
        order.push_back(pivot);
        const auto* neighbors = bits.data() + std::size_t(pivot) * stride;
        for (int word = 0; word < stride; ++word) {
            for (auto pending = neighbors[word]; pending; pending &= pending - 1) {
                const int vertex = 64 * word + first_bit(pending);
                auto* row = bits.data() + std::size_t(vertex) * stride;
                int count = 0;
                for (int i = 0; i < stride; ++i) {
                    row[i] |= neighbors[i];
                }
                row[pivot / 64] &= ~(std::uint64_t{1} << (pivot % 64));
                row[word] &= ~(std::uint64_t{1} << (vertex % 64));
                if (weights.empty()) {
                    for (int i = 0; i < stride; ++i) {
                        count += popcount(row[i]);
                    }
                } else {
                    for (const auto& [weight, mask] : weight_masks) {
                        for (int i = 0; i < stride; ++i) {
                            count += weight * popcount(row[i] & mask[i]);
                        }
                    }
                }
                degree[vertex] = count;
            }
        }
    }
    return order;
}

// Eliminate the lowest-degree active vertex and connect its remaining neighbors.
static const std::vector<int>& minimum_degree(const Graph& graph, AssemblyScratch& scratch,
                                              const std::vector<int>& weights)
{
    const int n = static_cast<int>(graph.offsets.size() - 1);
    auto& rows = scratch.ordering_rows;
    auto& merged = scratch.ordering_merge;
    auto& queue = scratch.ordering_queue;
    auto& order = scratch.order;
    if (rows.size() < static_cast<std::size_t>(n)) {
        rows.resize(n);
    }
    auto& degree = scratch.ordering_degree;
    degree.resize(n);
    queue.clear();
    order.clear();
    order.reserve(n);
    for (int vertex = 0; vertex < n; ++vertex) {
        rows[vertex].assign(graph.neighbors.begin() + graph.offsets[vertex],
                            graph.neighbors.begin() + graph.offsets[vertex + 1]);
        degree[vertex] = 0;
        for (int neighbor : rows[vertex]) {
            degree[vertex] += weights[neighbor];
        }
        queue.emplace(degree[vertex], vertex);
    }
    while (!queue.empty()) {
        const int pivot = queue.begin()->second;
        queue.erase(queue.begin());
        order.push_back(pivot);
        const auto& neighbors = rows[pivot];
        for (int vertex : neighbors) {
            auto& row = rows[vertex];
            queue.erase({degree[vertex], vertex});
            merged.clear();
            std::set_union(row.begin(), row.end(), neighbors.begin(), neighbors.end(),
                           std::back_inserter(merged));
            // Both vertices occur in the union and must leave the active row.
            merged.erase(std::lower_bound(merged.begin(), merged.end(), pivot));
            merged.erase(std::lower_bound(merged.begin(), merged.end(), vertex));
            row.swap(merged);
            degree[vertex] = 0;
            for (int neighbor : row) {
                degree[vertex] += weights[neighbor];
            }
            queue.emplace(degree[vertex], vertex);
        }
        rows[pivot].clear();
    }
    return order;
}

// Vertices with identical closed neighborhoods form a clique and have
// identical external neighbors. Hash only selects candidates for exact matching.
static std::vector<int> grouped_minimum_degree(const Graph& graph, AssemblyScratch& scratch)
{
    const int n = static_cast<int>(graph.offsets.size() - 1);
    std::unordered_multimap<std::uint64_t, int> candidates;
    candidates.reserve(n);
    std::vector<int> groups(n), weights;
    std::vector<std::vector<int>> members, neighborhoods;
    std::vector<int> closed;
    for (int vertex = 0; vertex < n; ++vertex) {
        closed.assign(graph.neighbors.begin() + graph.offsets[vertex],
                      graph.neighbors.begin() + graph.offsets[vertex + 1]);
        closed.insert(std::lower_bound(closed.begin(), closed.end(), vertex), vertex);
        std::uint64_t hash = 14695981039346656037ull;
        for (int neighbor : closed) {
            hash = (hash ^ static_cast<std::uint64_t>(neighbor)) * 1099511628211ull;
        }
        const auto range = candidates.equal_range(hash);
        auto match = range.first;
        while (match != range.second && neighborhoods[match->second] != closed) {
            ++match;
        }
        if (match == range.second) {
            const int group = static_cast<int>(members.size());
            candidates.emplace(hash, group);
            neighborhoods.push_back(closed);
            members.emplace_back();
            weights.push_back(0);
            groups[vertex] = group;
        } else {
            groups[vertex] = match->second;
        }
        members[groups[vertex]].push_back(vertex);
        ++weights[groups[vertex]];
    }
    Graph compressed{{0}, {}};
    for (std::size_t group = 0; group < members.size(); ++group) {
        closed.clear();
        for (int neighbor : neighborhoods[group]) {
            if (groups[neighbor] != static_cast<int>(group)) {
                closed.push_back(groups[neighbor]);
            }
        }
        std::sort(closed.begin(), closed.end());
        compressed.neighbors.insert(compressed.neighbors.end(), closed.begin(),
                                    std::unique(closed.begin(), closed.end()));
        compressed.offsets.push_back(static_cast<int>(compressed.neighbors.size()));
    }
    std::vector<int> expanded;
    expanded.reserve(n);
    const auto& order = weights.size() <= 4096 ? bitset_minimum_degree(compressed, scratch, weights)
                                               : minimum_degree(compressed, scratch, weights);
    for (int group : order) {
        expanded.insert(expanded.end(), members[group].begin(), members[group].end());
    }
    return expanded;
}

Subdomain describe_subdomain(const Topology& topology, int part)
{
    Subdomain sub;
    std::map<int, std::vector<int>> face_edges;
    std::vector<int> primal;
    for (int edge : topology.local_edges[part]) {
        switch (topology.kind[edge]) {
        case EdgeKind::interior:
            sub.interior.push_back(edge);
            break;
        case EdgeKind::face: {
            const int neighbor = topology.first_part[edge] == part
                ? topology.second_part[edge] : topology.first_part[edge];
            face_edges[neighbor].push_back(edge);
            break;
        }
        case EdgeKind::primal:
            primal.push_back(edge);
            break;
        case EdgeKind::absent:
            throw std::logic_error("absent edge in subdomain");
        }
    }
    for (const auto& [neighbor, edges] : face_edges) {
        sub.faces.push_back({neighbor, static_cast<int>(sub.boundary.size()),
                             static_cast<int>(edges.size()), {}});
        sub.boundary.insert(sub.boundary.end(), edges.begin(), edges.end());
    }
    sub.face_size = static_cast<int>(sub.boundary.size());
    sub.boundary.insert(sub.boundary.end(), primal.begin(), primal.end());

    return sub;
}

Subdomain assemble_subdomain(const ElementProblem& p,
                             const std::vector<std::size_t>& matrix_offsets,
                             const std::vector<int>& elements,
                             const Topology& topology, int part, AssemblyScratch& scratch,
                             std::array<double, 4>& timings)
{
    using Clock = std::chrono::steady_clock;
    auto start = Clock::now();
    auto lap = [&] {
        const auto now = Clock::now();
        const double seconds = std::chrono::duration<double>(now - start).count();
        start = now;
        return seconds;
    };
    auto sub = describe_subdomain(topology, part);
    const int interior = static_cast<int>(sub.interior.size());
    const int count = interior + static_cast<int>(sub.boundary.size());
    std::unordered_map<int, int> local;
    local.reserve(count);
    for (int i = 0; i < interior; ++i) {
        local.emplace(sub.interior[i], i);
    }
    for (int i = interior; i < count; ++i) {
        local.emplace(sub.boundary[i - interior], i);
    }
    auto& entries = scratch.entries;
    entries.clear();
    auto& indices = scratch.indices;
    bool higher_order = false;
    for (int e : elements) {
        const auto begin = p.unknown_offsets[e];
        const auto width = p.unknown_offsets[e + 1] - begin;
        const auto vertices = p.vertex_offsets[e + 1] - p.vertex_offsets[e];
        higher_order |= width > vertices * (vertices - 1) / 2;
        indices.assign(width, -1);
        for (std::size_t i = 0; i < width; ++i) {
            const int edge = p.unknowns[begin + i];
            if (p.free_flags[edge]) {
                indices[i] = local.at(edge);
            }
        }
        for (std::size_t j = 0; j < width; ++j) {
            if (indices[j] < 0) {
                continue;
            }
            for (std::size_t i = 0; i < width; ++i) {
                if (indices[i] >= indices[j]) {
                    entries.push_back({indices[j], indices[i],
                        p.matrices[matrix_offsets[e] + i * width + j]});
                }
            }
        }
    }

    timings[0] += lap();
    auto& offsets = scratch.adjacency_offsets;
    offsets.assign(std::size_t(interior) + 1, 0);
    for (const auto& [column, row, value] : entries) {
        if (column < row && row < interior) {
            ++offsets[column + 1];
            ++offsets[row + 1];
        }
    }
    std::partial_sum(offsets.begin(), offsets.end(), offsets.begin());
    auto& adjacency = scratch.adjacency;
    adjacency.resize(offsets.back());
    scratch.cursor = offsets;
    for (const auto& [column, row, value] : entries) {
        if (column < row && row < interior) {
            adjacency[scratch.cursor[column]++] = row;
            adjacency[scratch.cursor[row]++] = column;
        }
    }
    Graph graph{std::vector<int>(std::size_t(interior) + 1), {}};
    graph.neighbors.reserve(adjacency.size());
    for (int row = 0; row < interior; ++row) {
        const auto begin = adjacency.begin() + offsets[row];
        const auto end = adjacency.begin() + offsets[row + 1];
        std::sort(begin, end);
        const auto unique_end = std::unique(begin, end);
        graph.neighbors.insert(graph.neighbors.end(), begin, unique_end);
        if (graph.neighbors.size() > static_cast<std::size_t>(std::numeric_limits<int>::max())) {
            throw std::length_error("interior graph exceeds supported index range");
        }
        graph.offsets[row + 1] = static_cast<int>(graph.neighbors.size());
    }
    std::vector<int> expanded_order;
    const std::vector<int>* order;
    if (higher_order) {
        expanded_order = grouped_minimum_degree(graph, scratch);
        order = &expanded_order;
    } else if (interior <= 4096) {
        order = &bitset_minimum_degree(graph, scratch);
    } else {
        order = &minimum_degree(graph, scratch, std::vector<int>(interior, 1));
    }
    timings[1] += lap();
    auto& inverse = scratch.inverse;
    inverse.resize(interior);
    std::vector<int> ordered_edges(interior);
    for (int i = 0; i < interior; ++i) {
        inverse[(*order)[i]] = i;
        ordered_edges[i] = sub.interior[(*order)[i]];
    }
    sub.interior.swap(ordered_edges);
    auto& ordered_columns = scratch.columns;
    ordered_columns.offsets.assign(std::size_t(count) + 1, 0);
    for (auto& [column, row, value] : entries) {
        column = column < interior ? inverse[column] : column;
        row = row < interior ? inverse[row] : row;
        if (column > row) {
            std::swap(column, row);
        }
        ++ordered_columns.offsets[column + 1];
    }
    std::partial_sum(ordered_columns.offsets.begin(), ordered_columns.offsets.end(),
                     ordered_columns.offsets.begin());
    auto& cursor = scratch.cursor;
    cursor = ordered_columns.offsets;
    ordered_columns.entries.resize(entries.size());
    for (const auto& [column, row, value] : entries) {
        ordered_columns.entries[cursor[column]++] = {row, value};
    }
    sub.coupling_offsets.push_back(0);
    for (int j = 0; j < interior; ++j) {
        for (const auto& [i, value] : ordered_columns[j]) {
            if (i >= interior) {
                sub.coupling_rows.push_back(i - interior);
                sub.coupling_values.push_back(value);
            }
        }
        sub.coupling_offsets.push_back(sub.coupling_rows.size());
    }
    std::vector<std::vector<std::pair<int, Complex>>> boundary_rows(sub.boundary.size());
    for (int j = interior; j < count; ++j) {
        for (const auto& [i, value] : ordered_columns[j]) {
            boundary_rows[i - interior].emplace_back(j - interior, value);
            if (i != j) {
                boundary_rows[j - interior].emplace_back(i - interior, value);
            }
        }
    }
    sub.boundary_offsets.push_back(0);
    for (auto& row : boundary_rows) {
        std::stable_sort(row.begin(), row.end(), [](const auto& a, const auto& b) {
            return a.first < b.first;
        });
        for (std::size_t first = 0; first < row.size();) {
            const int column = row[first].first;
            Complex value{};
            do {
                value += row[first++].second;
            } while (first < row.size() && row[first].first == column);
            sub.boundary_columns.push_back(column);
            sub.boundary_values.push_back(value);
        }
        sub.boundary_offsets.push_back(sub.boundary_values.size());
    }
    timings[0] += lap();
    sub.factor = std::make_unique<InteriorFactor>(
        ordered_columns, interior, sub.schur, scratch.frontal_panel);
    timings[2] += lap();
    sub.face_factor = std::make_unique<FaceElimination>(
        sub.schur, sub.face_size, static_cast<int>((sub.boundary.size() - sub.face_size)));
    timings[3] += lap();
    return sub;
}

void Subdomain::condense(const Vector& full_rhs, Vector& interior_rhs, Vector& contribution) const
{
    for (std::size_t i = 0; i < interior.size(); ++i) {
        interior_rhs[i] = full_rhs[interior[i]];
    }
    factor->solve(interior_rhs.data());
    std::fill(contribution.begin(), contribution.end(), Complex{});
    for (std::size_t i = 0; i < interior.size(); ++i) {
        for (auto k = coupling_offsets[i]; k < coupling_offsets[i + 1]; ++k) {
            contribution[coupling_rows[k]] -= coupling_values[k] * interior_rhs[i];
        }
    }
}

void Subdomain::expand(const Vector& full_rhs, Vector& solution, Vector& rhs) const
{
    for (std::size_t i = 0; i < interior.size(); ++i) {
        rhs[i] = full_rhs[interior[i]];
        for (auto k = coupling_offsets[i]; k < coupling_offsets[i + 1]; ++k) {
            rhs[i] -= coupling_values[k] * solution[boundary[coupling_rows[k]]];
        }
    }
    factor->solve(rhs.data());
    for (std::size_t i = 0; i < interior.size(); ++i) {
        solution[interior[i]] = rhs[i];
    }
}

void Subdomain::apply(const Vector& input, Vector& contribution, Vector& interior_rhs) const
{
    for (std::size_t i = 0; i < boundary.size(); ++i) {
        Complex value{};
        for (auto k = boundary_offsets[i]; k < boundary_offsets[i + 1]; ++k) {
            value += boundary_values[k] * input[boundary_columns[k]];
        }
        contribution[i] = value;
    }
    for (std::size_t i = 0; i < interior.size(); ++i) {
        Complex value{};
        for (auto k = coupling_offsets[i]; k < coupling_offsets[i + 1]; ++k) {
            value += coupling_values[k] * input[coupling_rows[k]];
        }
        interior_rhs[i] = value;
    }
    factor->solve(interior_rhs.data());
    for (std::size_t i = 0; i < interior.size(); ++i) {
        for (auto k = coupling_offsets[i]; k < coupling_offsets[i + 1]; ++k) {
            contribution[coupling_rows[k]] -= coupling_values[k] * interior_rhs[i];
        }
    }
}

} // namespace radia::hddm::detail
