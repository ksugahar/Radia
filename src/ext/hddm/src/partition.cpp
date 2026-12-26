#include "partition.hpp"
#include "collective_phase.hpp"
#include "graph.hpp"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <limits>
#include <numeric>
#include <stdexcept>

namespace radia::hddm::detail {
namespace {
using Clock = std::chrono::steady_clock;

double elapsed(Clock::time_point start)
{
    return std::chrono::duration<double>(Clock::now() - start).count();
}
}

std::vector<std::vector<int>> partition(const ElementProblem& p, const Options& options,
                                        const Executor& executor, const Communicator& communicator,
                                        std::vector<int>& owners, Result& result)
{
    const int count = static_cast<int>(p.unknown_offsets.size - 1);
    const auto free_count = std::count(p.free_flags.data, p.free_flags.data + p.free_flags.size, 1);
    const int parts = std::min(count, std::max(1, static_cast<int>(
        std::lround(double(free_count) / options.edges_per_subdomain))));
    if (parts == 1) {
        std::vector<std::vector<int>> groups;
        collective_phase(communicator, [&] {
            owners.assign(1, 0);
            groups.resize(1);
            groups[0].resize(count);
            std::iota(groups[0].begin(), groups[0].end(), 0);
        });
        return groups;
    }

    std::vector<int> weights;
    std::vector<std::size_t> vertex_offsets;
    std::vector<int> incidence;
    collective_phase(communicator, [&] {
        const auto incidence_start = Clock::now();
        weights.resize(count);
        // Count and scatter by vertex, then restore element order within each row.
        vertex_offsets.resize(p.coordinates.size + 1);
        incidence.resize(p.vertices.size);
        {
            std::vector<std::atomic<std::size_t>> cursor(p.coordinates.size);
            executor.for_each_range(cursor.size(), 512, [&](auto first, auto end, auto) {
                for (auto v = first; v < end; ++v) {
                    std::atomic_init(&cursor[v], std::size_t{0});
                }
            });
            executor.for_each_range(p.vertices.size, 512, [&](auto first, auto end, auto) {
                for (auto i = first; i < end; ++i) {
                    cursor[p.vertices[i]].fetch_add(1, std::memory_order_relaxed);
                }
            });
            for (std::size_t v = 0; v < cursor.size(); ++v) {
                vertex_offsets[v + 1] = vertex_offsets[v] + cursor[v].load(std::memory_order_relaxed);
            }
            executor.for_each_range(cursor.size(), 512, [&](auto first, auto end, auto) {
                for (auto v = first; v < end; ++v) {
                    cursor[v].store(vertex_offsets[v], std::memory_order_relaxed);
                }
            });
            executor.for_each_range(count, 512, [&](auto first, auto end, auto) {
                for (auto e = first; e < end; ++e) {
                    for (auto i = p.vertex_offsets[e]; i < p.vertex_offsets[e + 1]; ++i) {
                        const auto slot = cursor[p.vertices[i]].fetch_add(1, std::memory_order_relaxed);
                        incidence[slot] = static_cast<int>(e);
                    }
                }
            });
            // Row construction relies on repeated incidences being adjacent.
            executor.for_each_range(cursor.size(), 512, [&](auto first, auto end, auto) {
                for (auto v = first; v < end; ++v) {
                    std::sort(incidence.begin() + vertex_offsets[v],
                              incidence.begin() + vertex_offsets[v + 1]);
                }
            });
        }

        result.graph_incidence_seconds = elapsed(incidence_start);
        result.graph_seconds = result.graph_incidence_seconds;
        executor.for_each_range(count, 512, [&](auto first, auto end, auto) {
            for (auto e = first; e < end; ++e) {
                weights[e] = std::max(1, static_cast<int>(p.vertex_offsets[e + 1] - p.vertex_offsets[e]) - 3);
            }
        });
    });
    const BuildRows build = [&](const std::vector<int>& owner, int first_owner, int end_owner, const Graph* previous) {
        const auto start = Clock::now();
        Graph graph;
        const auto rows_start = Clock::now();
        // Each block emits sorted CSR rows with a reusable candidate buffer.
        constexpr std::size_t grain = 256;
        const auto blocks = (std::size_t(count) + grain - 1) / grain;
        std::vector<std::vector<int>> block_neighbors(blocks);
        struct RowCounts {
            std::uint64_t rows = 0, candidates = 0, accepted = 0, reused = 0;
        };
        std::vector<RowCounts> counts(blocks);
        graph.offsets.resize(std::size_t(count) + 1);
        executor.for_each(blocks, [&](std::size_t block, std::size_t) {
            struct Candidate {
                int element = -1;
                unsigned char hits = 0;
            };
            std::vector<Candidate> candidates;
            std::vector<std::size_t> touched;
            auto& stats = counts[block];
            auto& neighbors = block_neighbors[block];
            const auto last = std::min(std::size_t(count), (block + 1) * grain);
            for (auto e = block * grain; e < last; ++e) {
                if (owner[e] < first_owner || owner[e] >= end_owner) {
                    continue;
                }
                const auto before = neighbors.size();
                if (previous && previous->offsets[e] != previous->offsets[e + 1]) {
                    neighbors.insert(neighbors.end(),
                        previous->neighbors.begin() + previous->offsets[e],
                        previous->neighbors.begin() + previous->offsets[e + 1]);
                    graph.offsets[e + 1] = static_cast<int>(neighbors.size() - before);
                    ++stats.reused;
                    continue;
                }
                ++stats.rows;
                std::size_t visits = 0;
                for (auto i = p.vertex_offsets[e]; i < p.vertex_offsets[e + 1]; ++i) {
                    const auto vertex = p.vertices[i];
                    visits += vertex_offsets[vertex + 1] - vertex_offsets[vertex];
                }
                const auto distinct_bound = std::min(visits, std::size_t(count));
                if (candidates.empty() || candidates.size() / 2 < distinct_bound) {
                    std::size_t capacity = 1;
                    while (capacity / 2 < distinct_bound) {
                        capacity *= 2;
                    }
                    candidates.resize(capacity);
                }
                const auto mask = candidates.size() - 1;
                for (auto i = p.vertex_offsets[e]; i < p.vertex_offsets[e + 1]; ++i) {
                    const auto vertex = p.vertices[i];
                    int previous = -1;
                    for (auto j = vertex_offsets[vertex]; j < vertex_offsets[vertex + 1]; ++j) {
                        const int other = incidence[j];
                        if (other != previous && other != static_cast<int>(e)) {
                            ++stats.candidates;
                            auto slot = (std::uint32_t(other) * 2654435761u) & mask;
                            while (candidates[slot].element != -1 &&
                                   candidates[slot].element != other) {
                                slot = (slot + 1) & mask;
                            }
                            auto& candidate = candidates[slot];
                            if (candidate.element == -1) {
                                touched.push_back(slot);
                                candidate.element = other;
                            }
                            auto& hits = candidate.hits;
                            if (hits < 3 && ++hits == 3) {
                                neighbors.push_back(other);
                            }
                        }
                        previous = other;
                    }
                }
                for (const auto slot : touched) {
                    candidates[slot] = Candidate{};
                }
                touched.clear();
                std::sort(neighbors.begin() + before, neighbors.end());
                stats.accepted += neighbors.size() - before;
                graph.offsets[e + 1] = static_cast<int>(neighbors.size() - before);
            }
        });
        for (const auto& stats : counts) {
            result.graph_counted_rows += stats.rows;
            result.graph_candidate_visits += stats.candidates;
            result.graph_accepted_neighbors += stats.accepted;
            result.graph_reused_rows += stats.reused;
        }
        result.graph_rows_seconds += elapsed(rows_start);
        const auto pack_start = Clock::now();
        std::vector<std::size_t> block_offsets(blocks + 1);
        for (std::size_t block = 0; block < blocks; ++block) {
            block_offsets[block + 1] = block_offsets[block] + block_neighbors[block].size();
            if (block_offsets[block + 1] > static_cast<std::size_t>(std::numeric_limits<int>::max())) {
                throw std::length_error("partition graph exceeds supported index range");
            }
        }
        graph.neighbors.resize(block_offsets.back());
        executor.for_each(blocks, [&](std::size_t block, std::size_t) {
            auto offset = static_cast<int>(block_offsets[block]);
            const auto last = std::min(std::size_t(count), (block + 1) * grain);
            for (auto e = block * grain; e < last; ++e) {
                offset += graph.offsets[e + 1];
                graph.offsets[e + 1] = offset;
            }
            const auto& neighbors = block_neighbors[block];
            std::copy(neighbors.begin(), neighbors.end(),
                      graph.neighbors.begin() + block_offsets[block]);
        });
        result.graph_pack_seconds += elapsed(pack_start);
        result.graph_seconds += elapsed(start);
        return graph;
    };
    const auto labels = spatial_partition(p, build, weights, parts, executor, communicator, owners, result);
    const auto class_start = Clock::now();
    std::vector<std::vector<int>> groups;
    collective_phase(communicator, [&] {
        groups.resize(owners.size());
        const auto chunks = std::min<std::size_t>(executor.workers(), count);
        std::vector<std::vector<std::vector<int>>> bins(chunks, std::vector<std::vector<int>>(groups.size()));
        executor.for_each(chunks, [&](std::size_t chunk, std::size_t) {
            for (auto e = std::size_t(count) * chunk / chunks; e < std::size_t(count) * (chunk + 1) / chunks; ++e) {
                bins[chunk][labels[e]].push_back(static_cast<int>(e));
            }
        });
        executor.for_each(groups.size(), [&](std::size_t part, std::size_t) {
            for (auto& chunk : bins) {
                groups[part].insert(groups[part].end(), chunk[part].begin(), chunk[part].end());
            }
        });
    });
    result.classification_seconds = elapsed(class_start);
    return groups;
}

} // namespace radia::hddm::detail
