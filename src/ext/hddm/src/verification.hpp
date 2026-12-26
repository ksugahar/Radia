#pragma once

#include "hddm/solver.hpp"

namespace radia::hddm::detail {

// Reassemble the residual and losses directly from validated input.
std::vector<Complex> verify_solution(const ElementProblem& problem,
                     Result& result, const std::vector<std::size_t>& owned_offsets = {},
                     const Communicator& communicator = SerialCommunicator{},
                     const Executor& executor = SerialExecutor{});

} // namespace radia::hddm::detail
