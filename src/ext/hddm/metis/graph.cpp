#include "graph.hpp"

#include <metis.h>

#include <algorithm>
#include <chrono>
#include <mutex>
#include <stdexcept>

namespace radia::hddm::detail {
namespace {

// Some builds use process-wide GKlib state.
std::mutex metis_calls;

} // namespace

std::vector<int> partition_graph(const Graph& graph, int parts,
                                 const std::vector<int>& weights, int imbalance,
                                 const std::vector<int>& edge_weights, MetisTiming* timing)
{
    const auto count = graph.offsets.size() - 1;
    if (parts < 1 || static_cast<std::size_t>(parts) > count ||
        (!weights.empty() && weights.size() != count) ||
        (!edge_weights.empty() && edge_weights.size() != graph.neighbors.size())) {
        throw std::invalid_argument("invalid graph partition request");
    }
    if (parts == 1) {
        return std::vector<int>(count, 0);
    }
    std::vector<bool> visited(count);
    std::vector<int> queue{0};
    visited[0] = true;
    for (std::size_t i = 0; i < queue.size(); ++i) {
        const int node = queue[i];
        for (int j = graph.offsets[node]; j < graph.offsets[node + 1]; ++j) {
            const int next = graph.neighbors[j];
            if (!visited[next]) {
                visited[next] = true;
                queue.push_back(next);
            }
        }
    }

    std::vector<idx_t> offsets(graph.offsets.begin(), graph.offsets.end());
    std::vector<idx_t> neighbors(graph.neighbors.begin(), graph.neighbors.end());
    std::vector<idx_t> vertex_weights(weights.begin(), weights.end());
    std::vector<idx_t> labels(count);
    std::vector<idx_t> link_weights(edge_weights.begin(), edge_weights.end());
    idx_t size = static_cast<idx_t>(count);
    idx_t constraints = 1;
    idx_t part_count = parts;
    idx_t edge_cut = 0;
    idx_t options[METIS_NOPTIONS];
    using Clock = std::chrono::steady_clock;
    const auto start = Clock::now();
    std::unique_lock<std::mutex> lock(metis_calls);
    const auto acquired = Clock::now();
    METIS_SetDefaultOptions(options);
    options[METIS_OPTION_SEED] = 1;
    options[METIS_OPTION_CONTIG] = queue.size() == count;
    options[METIS_OPTION_UFACTOR] = imbalance;
    if (METIS_PartGraphKway(&size, &constraints, offsets.data(), neighbors.data(),
                           weights.empty() ? nullptr : vertex_weights.data(),
                           nullptr, link_weights.empty() ? nullptr : link_weights.data(),
                           &part_count, nullptr, nullptr,
                           options, &edge_cut, labels.data()) != METIS_OK) {
        throw std::runtime_error("graph partition failed");
    }
    const auto finished = Clock::now();
    lock.unlock();
    if (timing) {
        timing->wait += std::chrono::duration<double>(acquired - start).count();
        timing->work += std::chrono::duration<double>(finished - acquired).count();
    }
    std::vector<bool> occupied(parts);
    for (const auto label : labels) {
        if (label < 0 || label >= parts) {
            throw std::runtime_error("graph partition returned an invalid part number");
        }
        occupied[label] = true;
    }
    if (std::find(occupied.begin(), occupied.end(), false) != occupied.end()) {
        throw std::runtime_error("graph partition returned an empty part");
    }
    return {labels.begin(), labels.end()};
}

} // namespace radia::hddm::detail
