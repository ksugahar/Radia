/* This Source Code Form is subject to the terms of the Mozilla Public
 * License, v. 2.0. If a copy of the MPL was not distributed with this
 * file, You can obtain one at http://mozilla.org/MPL/2.0/. */

/**
 * @file solver_config.hpp
 * @brief Unified configuration for all Radia AMS solvers
 */

#ifndef RADIA_AMS_CORE_SOLVER_CONFIG_HPP
#define RADIA_AMS_CORE_SOLVER_CONFIG_HPP

#include "types.hpp"

namespace ams {

/**
 * @brief Configuration structure for iterative solvers
 *
 * This struct centralizes all solver parameters that were previously
 * scattered across multiple setter methods. Use this to configure
 * tolerance, iteration limits, preconditioning parameters, and
 * convergence behavior.
 *
 * Example:
 * @code
 * SolverConfig config;
 * config.tolerance = 1e-10;
 * config.max_iterations = 1000;
 * @endcode
 */
struct SolverConfig {
    //--------------------------------------------------
    // Convergence criteria
    //--------------------------------------------------

    /// Relative tolerance: stop when ||r|| / ||b|| < tolerance (strict), with
    /// the recursive residual of the (diagonally scaled, when enabled) system.
    /// Must be positive.
    double tolerance = 1e-8;

    /// Maximum number of iterations; 0 means 2 * n. Must not be negative.
    int max_iterations = 0;

    /// Solve the symmetrically scaled system S A S y = S b, x = S y, with
    /// S = diag(1/sqrt|a_ii|); the stopping test then uses the scaled system.
    bool diagonal_scaling = true;

    //--------------------------------------------------
    // Divergence detection
    //--------------------------------------------------

    /// Strategy for detecting divergence
    DivergenceCheck divergence_check = DivergenceCheck::StagnationCount;

    /// A residual below best * divergence_threshold resets the stagnation counter
    double divergence_threshold = 10.0;

    /// Stop when more than this many consecutive iterations neither improve
    /// the best residual nor stay below best * divergence_threshold
    int divergence_count = 10;

    //--------------------------------------------------
    // Result saving options
    //--------------------------------------------------

    /// Return the iterate with the smallest residual (the initial guess
    /// included) instead of the last iterate
    bool save_best_result = true;

    /// Save residual history for analysis/debugging
    bool save_residual_history = false;

    //--------------------------------------------------
    // Complex inner product
    //--------------------------------------------------

    /// Use conjugated products for Hermitian positive-definite systems.
    /// Default false uses unconjugated (a^T * b) for complex-symmetric systems.
    /// Also enables structural/positive-curvature checks; COCR rejects true.
    bool conjugate = false;

    /// Iteration limit for a system of size n (0 means 2 * n)
    int iteration_limit(index_t n) const {
        return max_iterations > 0 ? max_iterations : 2 * static_cast<int>(n);
    }

    /// Reject option values that have no defined meaning
    void validate() const {
        if (!(tolerance > 0.0) || !std::isfinite(tolerance))
            throw std::invalid_argument("Radia AMS: tolerance must be positive and finite");
        if (max_iterations < 0)
            throw std::invalid_argument("Radia AMS: max_iterations must be >= 0 (0 means 2*n)");
        if (!(divergence_threshold > 0.0) || divergence_count < 0)
            throw std::invalid_argument(
                "Radia AMS: divergence_threshold must be > 0 and divergence_count >= 0");
    }
};

} // namespace ams

#endif // RADIA_AMS_CORE_SOLVER_CONFIG_HPP
