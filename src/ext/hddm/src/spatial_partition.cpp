#include "graph.hpp"
#include "collective_phase.hpp"
#include "hddm/solver.hpp"

#include <algorithm>
#include <cmath>
#include <chrono>
#include <cstdint>
#include <numeric>
#include <limits>
#include <stdexcept>

namespace radia::hddm::detail {
namespace {

using Point = std::array<double, 3>;

struct BlockRange {
    int begin, end, first, blocks;
};

std::array<BlockRange, 2> bisect(const std::vector<Point>& centers, std::vector<int>& order,
                                BlockRange range)
{
    const auto [begin, end, first, blocks] = range;
    Point low = centers[order[begin]], high = low;
    for (int i = begin + 1; i < end; ++i) {
        for (int axis = 0; axis < 3; ++axis) {
            low[axis] = std::min(low[axis], centers[order[i]][axis]);
            high[axis] = std::max(high[axis], centers[order[i]][axis]);
        }
    }
    int axis = 0;
    for (int q = 1; q < 3; ++q) {
        if (high[q] - low[q] > high[axis] - low[axis]) {
            axis = q;
        }
    }
    const int left = blocks / 2;
    const int middle = begin + static_cast<int>(std::int64_t(end - begin) * left / blocks);
    std::nth_element(order.begin() + begin, order.begin() + middle, order.begin() + end,
        [&](int a, int b) {
            const double x = centers[a][axis], y = centers[b][axis];
            return x == y ? a < b : x < y;
        });
    return {{{begin, middle, first, left},
             {middle, end, first + left, blocks - left}}};
}

void split_blocks(const std::vector<Point>& centers, std::vector<int>& order,
                  BlockRange range, std::vector<int>& label)
{
    if (range.blocks == 1) {
        for (int i = range.begin; i < range.end; ++i) {
            label[order[i]] = range.first;
        }
        return;
    }
    for (auto half : bisect(centers, order, range)) {
        split_blocks(centers, order, half, label);
    }
}

} // namespace

std::vector<int> cap_partition_targets(const std::vector<int>& offsets,
                                       const std::vector<int>& capacities)
{
    const int pieces = static_cast<int>(capacities.size());
    const int parts = offsets.back();
    std::vector<int> targets(pieces);
    int unassigned = parts;
    for (int group = 0; group < pieces; ++group) {
        targets[group] = std::min(offsets[group + 1] - offsets[group],
                                  capacities[group]);
        unassigned -= targets[group];
    }
    for (int group = 0; group < pieces && unassigned > 0; ++group) {
        const int additional = std::min(unassigned,
            capacities[group] - targets[group]);
        targets[group] += additional;
        unassigned -= additional;
    }
    return targets;
}

std::vector<int> spatial_partition(const ElementProblem& p, const BuildRows& build,
                                   const std::vector<int>& weights, int parts,
                                   const Executor& executor, const Communicator& communicator,
                                   std::vector<int>& owners, Result& result)
{
    using Clock = std::chrono::steady_clock;
    const auto coarse_start = Clock::now();
    const int count = static_cast<int>(weights.size());
    const int ranks = communicator.size();
    std::vector<int> labels;
    const int requested_per_rank = 1 + (std::max(ranks, 16) - 1) / ranks;
    const int pieces_per_rank = parts >= ranks
        ? std::min(requested_per_rank, parts / ranks) : 1;
    int pieces = std::min(parts, pieces_per_rank * ranks);
    const int blocks = std::max(pieces, std::min(count / 12, 32000));
    const int rank = communicator.rank();
    std::vector<int> piece, block;
    collective_phase(communicator, [&] {
        labels.resize(count);
        piece.resize(count);
        block.resize(count);
        if (rank != 0) {
            return;
        }
        std::vector<Point> centers(count);
        executor.for_each_range(count, 512, [&](std::size_t range_first, std::size_t range_end, std::size_t) {
            for (auto e = range_first; e < range_end; ++e) {
                const auto begin = p.vertex_offsets[e], end = p.vertex_offsets[e + 1];
                for (auto j = begin; j < end; ++j) {
                    for (int axis = 0; axis < 3; ++axis) {
                        centers[e][axis] += p.coordinates[p.vertices[j]][axis] / double(end - begin);
                    }
                }
            }
        });
        std::vector<int> order(count);
        std::iota(order.begin(), order.end(), 0);
        std::vector<BlockRange> ranges{{0, count, 0, blocks}};
        while (ranges.size() < executor.workers() && ranges.size() < static_cast<std::size_t>(blocks)) {
            std::vector<std::array<BlockRange, 2>> splits(ranges.size());
            executor.for_each(ranges.size(), [&](std::size_t i, std::size_t) {
                const auto range = ranges[i];
                if (range.blocks == 1) {
                    splits[i][0] = range;
                } else {
                    splits[i] = bisect(centers, order, range);
                }
            });
            std::vector<BlockRange> next;
            for (const auto& split : splits) {
                for (const auto& half : split) {
                    if (half.blocks != 0) {
                        next.push_back(half);
                    }
                }
            }
            ranges.swap(next);
        }
        executor.for_each(ranges.size(), [&](std::size_t i, std::size_t) {
            split_blocks(centers, order, ranges[i], block);
        });

    });
    communicator.broadcast_from_leader(block);
    const auto graph_start = Clock::now();
    result.center_split_seconds = std::chrono::duration<double>(graph_start - coarse_start).count();

    // Each rank owns a contiguous interval of source block rows. Bin its
    // elements once, then build independent rows through the executor.
    const int first = static_cast<int>(std::int64_t(blocks) * rank / ranks);
    const int last = static_cast<int>(std::int64_t(blocks) * (rank + 1) / ranks);
    Graph graph;
    std::vector<int> block_weights, degrees, payload, piece_by_block;
    std::vector<std::vector<std::pair<int, int>>> rows;
    collective_phase(communicator, [&] {
        graph = build(block, first, last, nullptr);
        block_weights.resize(blocks);
        degrees.resize(blocks);
        piece_by_block.resize(blocks);
        rows.resize(last - first);
        std::vector<std::vector<int>> members(last - first);
        for (int e = 0; e < count; ++e) {
            const int b = block[e];
            if (b >= first && b < last) {
                members[b - first].push_back(e);
            }
        }
        std::vector<std::vector<int>> scratch(executor.workers());
        executor.for_each_range(rows.size(), 32, [&](std::size_t range_first, std::size_t range_end, std::size_t worker) {
            for (auto row = range_first; row < range_end; ++row) {
                const int b = first + static_cast<int>(row);
                auto& neighbors = scratch[worker];
                neighbors.clear();
                for (int e : members[row]) {
                    block_weights[b] += weights[e];
                    for (int j = graph.offsets[e]; j < graph.offsets[e + 1]; ++j) {
                        const int other = block[graph.neighbors[j]];
                        if (other != b) {
                            neighbors.push_back(other);
                        }
                    }
                }
                std::sort(neighbors.begin(), neighbors.end());
                for (int other : neighbors) {
                    auto& entries = rows[row];
                    if (entries.empty() || entries.back().first != other) {
                        entries.emplace_back(other, 1);
                    } else {
                        ++entries.back().second;
                    }
                }
                degrees[b] = static_cast<int>(rows[row].size());
            }
        });
    });
    communicator.sum(block_weights);
    communicator.sum(degrees);
    Graph coarse;
    std::vector<int> edge_weights;
    collective_phase(communicator, [&] {
        const auto edge_count = std::accumulate(degrees.begin(), degrees.end(), std::int64_t{});
        if (edge_count > std::numeric_limits<int>::max()) {
            throw std::length_error("block graph exceeds supported index range");
        }
        coarse.offsets.resize(std::size_t(blocks) + 1);
        std::partial_sum(degrees.begin(), degrees.end(), coarse.offsets.begin() + 1);
        payload.resize(2 * std::size_t(coarse.offsets.back()));
        executor.for_each_range(rows.size(), 32, [&](std::size_t range_first, std::size_t range_end, std::size_t) {
            for (auto row = range_first; row < range_end; ++row) {
                auto index = 2 * std::size_t(coarse.offsets[first + row]);
                for (const auto& [neighbor, weight] : rows[row]) {
                    payload[index++] = neighbor;
                    payload[index++] = weight;
                }
            }
        });
    });
    communicator.sum(payload);
    collective_phase(communicator, [&] {
        if (rank == 0) {
            coarse.neighbors.resize(payload.size() / 2);
            edge_weights.resize(payload.size() / 2);
            executor.for_each_range(edge_weights.size(), 512, [&](std::size_t range_first, std::size_t range_end, std::size_t) {
                for (auto i = range_first; i < range_end; ++i) {
                    coarse.neighbors[i] = payload[2 * i];
                    edge_weights[i] = payload[2 * i + 1];
                }
            });
        }
    });
    MetisTiming coarse_timing;
    const auto metis_start = Clock::now();
    result.block_graph_seconds = std::chrono::duration<double>(metis_start - graph_start).count();
    collective_phase(communicator, [&] {
        if (rank == 0) {
            piece_by_block = partition_graph(coarse, pieces, block_weights, 30, edge_weights, &coarse_timing);
        }
    });
    const auto refine_start = Clock::now();
    result.coarse_metis_seconds = std::chrono::duration<double>(refine_start - metis_start).count();
    communicator.broadcast_from_leader(piece_by_block);
    pieces = 1 + *std::max_element(piece_by_block.begin(), piece_by_block.end());
    collective_phase(communicator, [&] {
        executor.for_each_range(piece.size(), 512, [&](auto first_row, auto end_row, auto) {
            for (auto e = first_row; e < end_row; ++e) {
                piece[e] = piece_by_block[block[e]];
            }
        });
        if (ranks > 1) {
            graph = build(piece, rank * pieces_per_rank, (rank + 1) * pieces_per_rank, &graph);
        }
    });
    refine_partition(graph, piece, pieces, 8, 5, &executor, &communicator, &build);
    std::vector<int>().swap(block);
    std::vector<int>().swap(payload);
    std::vector<std::vector<std::pair<int, int>>>().swap(rows);
    result.coarse_refinement_seconds = std::chrono::duration<double>(Clock::now() - refine_start).count();
    result.coarse_partition_seconds = std::chrono::duration<double>(Clock::now() - coarse_start).count();
    const auto refinement_start = Clock::now();
    collective_phase(communicator, [&] {
        std::vector<std::vector<int>> members(pieces);
        std::vector<double> totals(pieces);
        std::vector<int> local(count);
        for (int e = 0; e < count; ++e) {
            auto& group = members[piece[e]];
            local[e] = static_cast<int>(group.size());
            group.push_back(e);
            totals[piece[e]] += weights[e];
        }

        double cumulative = 0;
        const double total = std::accumulate(totals.begin(), totals.end(), 0.0);
        std::vector<int> offsets(pieces + 1);
        for (int group = 0; group < pieces; ++group) {
            cumulative += totals[group];
            offsets[group + 1] = group + 1 == pieces ? parts :
                std::clamp(static_cast<int>(std::lround(parts * cumulative / total)),
                           offsets[group] + 1, parts - (pieces - group - 1));
        }
        std::vector<int> capacities(pieces);
        for (int group = 0; group < pieces; ++group) {
            capacities[group] = static_cast<int>(members[group].size());
        }
        const auto targets = cap_partition_targets(offsets, capacities);
        std::partial_sum(targets.begin(), targets.end(), offsets.begin() + 1);
        owners.resize(parts);
        std::vector<MetisTiming> timings(pieces);
        executor.for_each(pieces, [&](std::size_t group, std::size_t) {
            const int first = offsets[group], target = offsets[group + 1];
            std::fill(owners.begin() + first, owners.begin() + target, static_cast<int>(group) / pieces_per_rank);
            if (ranks > 1 && static_cast<int>(group) / pieces_per_rank != rank) {
                return;
            }
            Graph induced{{0}, {}};
            std::vector<int> local_weights;
            for (const int e : members[group]) {
                for (int j = graph.offsets[e]; j < graph.offsets[e + 1]; ++j) {
                    const int neighbor = graph.neighbors[j];
                    if (piece[neighbor] == group) {
                        induced.neighbors.push_back(local[neighbor]);
                    }
                }
                induced.offsets.push_back(static_cast<int>(induced.neighbors.size()));
                local_weights.push_back(weights[e]);
            }
            if (target == first) {
                return;
            }
            auto local_labels = partition_graph(induced, target - first, local_weights, 100, {}, &timings[group]);
            if (ranks > 1 && target - first > 1) {
                refine_partition(induced, local_labels, 1 + *std::max_element(local_labels.begin(), local_labels.end()));
            }
            for (std::size_t i = 0; i < local_labels.size(); ++i) {
                labels[members[group][i]] = first + local_labels[i];
            }
        });
        result.partition_metis_wait_seconds = coarse_timing.wait;
        result.partition_metis_work_seconds = coarse_timing.work;
        for (const auto& timing : timings) {
            result.partition_metis_wait_seconds += timing.wait;
            result.partition_metis_work_seconds += timing.work;
        }
        if (ranks == 1) {
            std::vector<int> remap(parts, -1);
            for (int label : labels) remap[label] = 0;
            int actual_parts = 0;
            for (auto& mapped : remap)
                if (mapped == 0) mapped = actual_parts++;
            for (auto& label : labels) label = remap[label];
            owners.resize(actual_parts);
            refine_partition(graph, labels, actual_parts, 4, 4, &executor);
        }
    });
    if (ranks > 1) {
        communicator.sum(labels);
    }
    result.refinement_seconds = std::chrono::duration<double>(Clock::now() - refinement_start).count();
    std::uint64_t hash = 14695981039346656037ull;
    for (int label : labels) {
        hash = (hash ^ static_cast<std::uint64_t>(label)) * 1099511628211ull;
    }
    result.partition_label_hash = hash;
    return labels;
}

} // namespace radia::hddm::detail
