#pragma once

#include "hddm/solver.hpp"

namespace radia::hddm::detail {
void validate_matrix(const Complex* matrix, std::size_t width, std::size_t element);

void validate(const ElementProblem& problem, const Options& options, const Executor& executor);
}
