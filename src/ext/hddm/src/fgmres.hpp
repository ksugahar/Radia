#pragma once

#include "hddm/solver.hpp"

namespace radia::hddm::detail {

using Vector = std::vector<Complex>;
using Apply = std::function<void(const Vector&, Vector&)>;
using InnerProduct = std::function<Complex(const Vector&, const Vector&)>;

using Projection = std::function<void(const std::vector<Vector>&, const Vector&, Vector&)>;
using IterationObserver = std::function<void(double, double)>;

// Solve the condensed system with right flexible preconditioning.
int fgmres(const Apply& op, const Apply& precondition, const InnerProduct& dot,
           const Vector& rhs, double target, int limit, Vector& solution,
           const Communicator& communicator = SerialCommunicator{},
           const Executor& executor = SerialExecutor{}, double* orthogonalization_seconds = nullptr,
           const Projection& project = {}, const IterationObserver& observe = {});

} // namespace radia::hddm::detail
