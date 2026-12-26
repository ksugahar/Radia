#include "graph.hpp"
#include "collective_phase.hpp"
#include "hddm/solver.hpp"

#include <algorithm>
#include <map>
#include <utility>

namespace radia::hddm::detail {

void refine_partition(Graph& graph, std::vector<int>& labels, int parts,
                      int smoothing_passes, int component_passes, const Executor* executor,
                      const Communicator* communicator, const BuildRows* build)
{
    const SerialCommunicator serial_comm;
    const auto& comm = communicator ? *communicator : serial_comm;
    const bool distributed = comm.size() > 1;
    const int pieces_per_rank = std::max(1, parts / comm.size());
    const int first_piece = comm.rank() * pieces_per_rank;
    const int end_piece = std::max(first_piece, std::min(parts, first_piece + pieces_per_rank));
    using Move = std::pair<int, int>;
    const auto gather_moves = [&](const std::vector<std::vector<Move>>& batches) {
        std::vector<Move> moves;
        Communicator::RankBuffers outgoing;
        collective_phase(comm, [&] {
            for (const auto& batch : batches) {
                moves.insert(moves.end(), batch.begin(), batch.end());
            }
            if (distributed) {
                std::vector<Complex> encoded;
                encoded.reserve(moves.size());
                for (const auto& [element, target] : moves) {
                    encoded.emplace_back(element, target);
                }
                outgoing.assign(comm.size(), encoded);
                outgoing[comm.rank()].clear();
            }
        });
        if (distributed) {
            const auto incoming = comm.exchange(outgoing);
            collective_phase(comm, [&] {
                for (const auto& batch : incoming) {
                    for (const auto& move : batch) {
                        moves.emplace_back(static_cast<int>(move.real()), static_cast<int>(move.imag()));
                    }
                }
            });
        }
        return moves;
    };
    std::vector<int> sizes;
    std::vector<int> local_elements;
    collective_phase(comm, [&] {
        sizes.resize(parts);
        for (std::size_t e = 0; e < labels.size(); ++e) {
            ++sizes[labels[e]];
            if (labels[e] >= first_piece && labels[e] < end_piece) {
                local_elements.push_back(static_cast<int>(e));
            }
        }
    });
    bool graph_dirty = false;
    const auto record_move = [&](int e, int target) {
        graph_dirty |= distributed && labels[e] / pieces_per_rank != target / pieces_per_rank;
        labels[e] = target;
    };
    const auto refresh_graph = [&] {
        if (graph_dirty) {
            collective_phase(comm, [&] { graph = (*build)(labels, first_piece, end_piece, &graph); });
            graph_dirty = false;
        }
    };
    const int count = static_cast<int>(labels.size());
    const SerialExecutor serial;
    const Executor& workers = executor ? *executor : serial;
    const auto blocks = std::min<std::size_t>(workers.workers(), local_elements.size());

    std::vector<std::vector<int>> frequencies;
    collective_phase(comm, [&] { frequencies.resize(workers.workers()); });
    for (int pass = 0; pass < smoothing_passes; ++pass) {
        const bool upward = pass % 2 == 0;
        std::vector<std::vector<Move>> proposed;
        collective_phase(comm, [&] {
            proposed.resize(blocks);
            workers.for_each(blocks, [&](std::size_t block, std::size_t worker) {
                auto& adjacent = frequencies[worker];
                adjacent.resize(parts);
                const auto begin = local_elements.size() * block / blocks;
                const auto end = local_elements.size() * (block + 1) / blocks;
                for (auto index = begin; index < end; ++index) {
                    const int i = local_elements[index];
                    for (int j = graph.offsets[i]; j < graph.offsets[i + 1]; ++j) {
                        ++adjacent[labels[graph.neighbors[j]]];
                    }
                    int target = labels[i];
                    int best = adjacent[target];
                    for (int j = graph.offsets[i]; j < graph.offsets[i + 1]; ++j) {
                        const int label = labels[graph.neighbors[j]];
                        if (adjacent[label] > best) {
                            target = label;
                            best = adjacent[label];
                        }
                        adjacent[label] = 0;
                    }
                    if (target != labels[i] && (target > labels[i]) == upward) {
                        proposed[block].emplace_back(i, target);
                    }
                }
            });
        });
        auto moves = gather_moves(proposed);
        // The nonempty-part guard observes earlier moves in element order.
        if (distributed) {
            std::sort(moves.begin(), moves.end());
        }
        for (const auto& [e, target] : moves) {
            if (sizes[labels[e]] > 1) {
                --sizes[labels[e]];
                ++sizes[target];
                record_move(e, target);
            }
        }
    }

    for (int round = 0; round < component_passes; ++round) {
        refresh_graph();
        std::vector<std::vector<Move>> part_moves;
        collective_phase(comm, [&] {
            std::vector<unsigned char> seen(count);
            std::vector<std::vector<int>> seeds(parts);
            for (int i = 0; i < count; ++i) {
                if (labels[i] >= first_piece && labels[i] < end_piece) {
                    seeds[labels[i]].push_back(i);
                }
            }
            part_moves.resize(parts);
            workers.for_each(end_piece - first_piece, [&](std::size_t part_id, std::size_t) {
                const int part = first_piece + static_cast<int>(part_id);
                auto& moves = part_moves[part];
                std::vector<std::vector<int>> regions;
                for (const int seed : seeds[part]) {
                    if (seen[seed]) {
                        continue;
                    }
                    auto& region = regions.emplace_back(1, seed);
                    seen[seed] = true;
                    for (std::size_t i = 0; i < region.size(); ++i) {
                        const int e = region[i];
                        for (int j = graph.offsets[e]; j < graph.offsets[e + 1]; ++j) {
                            const int neighbor = graph.neighbors[j];
                            if (labels[neighbor] == part && !seen[neighbor]) {
                                seen[neighbor] = true;
                                region.push_back(neighbor);
                            }
                        }
                    }
                }
                const auto largest = std::max_element(regions.begin(), regions.end(),
                    [](const auto& a, const auto& b) { return a.size() < b.size(); });
                for (auto region = regions.begin(); region != regions.end(); ++region) {
                    if (region == largest) {
                        continue;
                    }
                    std::map<int, int> edges;
                    for (const int e : *region) {
                        for (int j = graph.offsets[e]; j < graph.offsets[e + 1]; ++j) {
                            const int target = labels[graph.neighbors[j]];
                            if (target != part) {
                                ++edges[target];
                            }
                        }
                    }
                    int best = 0;
                    int target = -1;
                    for (const auto& [label, frequency] : edges) {
                        if (frequency > best) {
                            best = frequency;
                            target = label;
                        }
                    }
                    if (target >= 0) {
                        for (const int e : *region) {
                            moves.emplace_back(e, target);
                        }
                    }
                }
            });
        });
        const auto moves = gather_moves(part_moves);
        if (moves.empty()) {
            break;
        }
        for (const auto& [e, target] : moves) {
            record_move(e, target);
        }
    }
    refresh_graph();
}

} // namespace radia::hddm::detail
