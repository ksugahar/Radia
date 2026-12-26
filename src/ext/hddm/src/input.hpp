#pragma once

#include "hddm/solver.hpp"

namespace radia::hddm::detail {

void validate(const ElementProblem& problem, const Options& options, const Executor& executor);
}
