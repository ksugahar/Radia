#pragma once

#include "hddm/solver.hpp"

namespace radia::hddm::detail {

enum class EdgeKind : signed char { absent, interior, face, primal };

struct Topology {
    std::vector<std::vector<int>> local_edges;
    std::vector<EdgeKind> kind;
    std::vector<int> first_part;
    std::vector<int> second_part;
};

Topology classify(const ElementProblem& problem,
                  const std::vector<std::vector<int>>& elements,
                  const Executor& executor, const std::vector<int>& owners,
                  const Communicator& comm);

std::vector<int> subdomain_owners(const Topology& topology,
                                  const std::vector<std::vector<int>>& elements, int ranks);

void repair_primal(const ElementProblem& problem,
                   const std::vector<std::vector<int>>& elements,
                   const Executor& executor, Topology& topology,
                   const std::vector<int>& owners, const Communicator& comm);

} // namespace radia::hddm::detail
