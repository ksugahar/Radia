#pragma once

#include "hddm/solver.hpp"

namespace radia::hddm::detail {
std::vector<std::vector<int>> partition(const ElementProblem& p, const Options& options,
                                        const Executor& executor, const Communicator& communicator,
                                        std::vector<int>& owners, Result& result);
}
