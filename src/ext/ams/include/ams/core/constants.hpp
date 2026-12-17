/* This Source Code Form is subject to the terms of the Mozilla Public
 * License, v. 2.0. If a copy of the MPL was not distributed with this
 * file, You can obtain one at http://mozilla.org/MPL/2.0/. */

/**
 * @file constants.hpp
 * @brief Named numeric constants for Radia AMS library
 *
 * Centralizes threshold values used internally by solvers and preconditioners.
 * SolverConfig default values (tolerance, max_iterations, etc.)
 * are NOT included here as they are part of the public API.
 */

#ifndef RADIA_AMS_CORE_CONSTANTS_HPP
#define RADIA_AMS_CORE_CONSTANTS_HPP

namespace ams {
namespace constants {

/// Minimum absolute diagonal value for safe inversion in preconditioners
/// (Jacobi, IC diagonal checks)
constexpr double MIN_DIAGONAL_TOLERANCE = 1e-15;

} // namespace constants
} // namespace ams

#endif // RADIA_AMS_CORE_CONSTANTS_HPP
