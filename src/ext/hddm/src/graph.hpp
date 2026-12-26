#pragma once

#include <vector>
#include <functional>

namespace radia::hddm { struct ElementProblem; struct Result; class Executor; class Communicator; }

namespace radia::hddm::detail {

struct Graph {
    std::vector<int> offsets;
    std::vector<int> neighbors;
};

using BuildRows = std::function<Graph(const std::vector<int>&, int, int, const Graph*)>;

struct MetisTiming { double wait = 0, work = 0; };

std::vector<int> partition_graph(const Graph& graph, int parts,
                                 const std::vector<int>& weights, int imbalance,
                                 const std::vector<int>& edge_weights = {},
                                 MetisTiming* timing = nullptr);

void refine_partition(Graph& graph, std::vector<int>& labels, int parts,
                      int smoothing_passes = 4, int component_passes = 4,
                      const Executor* executor = nullptr,
                      const Communicator* communicator = nullptr, const BuildRows* build = nullptr);
std::vector<int> cap_partition_targets(const std::vector<int>& offsets,
                                       const std::vector<int>& capacities);
std::vector<int> spatial_partition(const ElementProblem& problem, const BuildRows& build,
                                   const std::vector<int>& weights, int parts,
                                   const Executor& executor, const Communicator& communicator,
                                   std::vector<int>& owners, Result& result);

} // namespace radia::hddm::detail
