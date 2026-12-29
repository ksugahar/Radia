/* This Source Code Form is subject to the terms of the Mozilla Public
 * License, v. 2.0. If a copy of the MPL was not distributed with this
 * file, You can obtain one at http://mozilla.org/MPL/2.0/. */

/// @file ams_solvers.hpp
/// @brief Radia AMS iterative solvers as NGSolve BaseMatrix wrappers
///
/// Separated from ams_precond.hpp for clarity of responsibility:
/// - ams_precond.hpp: sparse matrix adapters
/// - ams_solvers.hpp: iterative solvers (AMSSolver, COCRSolverNGS, GMRESSolverNGS)

#ifndef NGSOLVE_RADIA_AMS_SOLVERS_HPP
#define NGSOLVE_RADIA_AMS_SOLVERS_HPP

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>
#include <sstream>
#include "ams_precond.hpp"  // for GetVectorData, BuildSparseMatrixView

namespace ngla {

/// Exponent test on the bits: /fp:fast may remove std::isfinite.
inline bool FiniteValue(double value) {
    std::uint64_t bits;
    std::memcpy(&bits, &value, sizeof bits);
    return (bits & 0x7ff0000000000000ull) != 0x7ff0000000000000ull;
}

/// Free part of a right-hand side times a power of two, so that its largest
/// component is near one and no square under- or overflows. The factor only
/// moves exponents: iterates of a linear method are the same bits up to it.
/// The caller multiplies the solution by the returned factor.
template<typename SCAL>
double CopyScaledRhs(const SCAL* rhs, SCAL* copy, size_t n, const BitArray* free, const char* name) {
    const double infinity = std::numeric_limits<double>::infinity();
    const double largest = ParallelReduce(n, [&](size_t i) {
        if (free && !free->Test(i)) return 0.0;
        double size;
        if constexpr (std::is_same_v<SCAL, double>) size = std::abs(rhs[i]);
        else {
            if (!FiniteValue(rhs[i].real()) || !FiniteValue(rhs[i].imag())) return infinity;
            size = std::max(std::abs(rhs[i].real()), std::abs(rhs[i].imag()));
        }
        return FiniteValue(size) ? size : infinity;
    }, [](double a, double b) { return a > b ? a : b; }, 0.0);
    if (!FiniteValue(largest))
        throw Exception(std::string(name) + ": the right-hand side is not finite");
    const int exponent = largest > 0.0 ? std::clamp(std::ilogb(largest), -1000, 1000) : 0;
    const double factor = std::ldexp(1.0, -exponent);
    ParallelFor(n, [&](size_t i) { copy[i] = free && !free->Test(i) ? SCAL(0) : factor * rhs[i]; });
    return std::ldexp(1.0, exponent);
}

/// Multiply an accepted solution of the scaled system by the factor of
/// CopyScaledRhs. A component may leave the range of double there; accepted()
/// then judges the solution that is really returned, given in work in the
/// scale of the solve. Returns whether the solution stands.
template<typename SCAL, typename Accepted>
bool RestoreScale(BaseVector& sol, BaseVector& work, double unscale, Accepted&& accepted) {
    work = sol;
    sol *= unscale;
    const double scale = 1.0 / unscale;  // a power of two as well: exact
    const SCAL* x = GetVectorData<SCAL>(sol);
    SCAL* w = GetVectorData<SCAL>(work);
    const bool exact = ParallelReduce(sol.Size(), [&](size_t i) {
        const SCAL value = scale * x[i];
        const bool same = value == w[i];
        w[i] = value;
        return same;
    }, [](bool a, bool b) { return a && b; }, true);
    return exact || accepted(work);
}

/// Whether two vectors of n entries share memory
template<typename SCAL>
bool Overlap(const SCAL* a, const SCAL* b, size_t n) {
    const auto first = reinterpret_cast<std::uintptr_t>(a), second = reinterpret_cast<std::uintptr_t>(b);
    return first < second + n * sizeof(SCAL) && second < first + n * sizeof(SCAL);
}

/// Sizes of one Krylov solve, checked when it starts: a preconditioner may
/// get its matrix only when the form is assembled.
inline void CheckKrylovSizes(const char* name, const BaseMatrix& mat, const BaseMatrix* pre,
                             const BitArray* free, const BaseVector& rhs, const BaseVector& sol) {
    const size_t n = mat.Height();
    if (mat.Width() != n || (pre && (pre->Height() != n || pre->Width() != n)))
        throw Exception(std::string(name) + ": square matrix and preconditioner of one size required");
    if (rhs.Size() != n || sol.Size() != n)
        throw Exception(std::string(name) + ": vector size does not match the matrix");
    if (free && free->Size() != n)
        throw Exception(std::string(name) + ": freedofs size does not match the matrix");
}

// ============================================================================
// Solver Result (alias for ams::SolverResult)
// ============================================================================
using AMSSolverResult = ams::SolverResult;

// ============================================================================
// Radia AMS Iterative Solver
// ============================================================================

/// Unified iterative solver: CG or COCR.
/// Use as BaseMatrix (inv * rhs) or call .Solve() for detailed results.
///
/// For external preconditioner with COCR, use COCRSolverNGS instead.
/// The matrix must use full (non-symmetric) storage.
template<typename SCAL = double>
class AMSSolver : public BaseMatrix {
public:
    AMSSolver(shared_ptr<SparseMatrix<SCAL>> mat,
                      const string& method,
                      shared_ptr<BitArray> freedofs = nullptr,
                      double tol = 1e-8,
                      int maxiter = 0,
                      bool save_best_result = true,
                      bool save_residual_history = false,
                      bool printrates = false)
        : mat_(mat)
        , method_(method)
        , freedofs_(freedofs ? make_shared<BitArray>(*freedofs) : nullptr)
        , height_(static_cast<ams::index_t>(mat->Height()))
        , width_(static_cast<ams::index_t>(mat->Width()))
        , printrates_(printrates)
    {
        if (std::dynamic_pointer_cast<SparseMatrixSymmetric<SCAL>>(mat)) {
            throw std::invalid_argument(
                "AMSSolver: symmetric-storage matrices are not supported; "
                "assemble with symmetric=False");
        }
        if (height_ != width_)
            throw std::invalid_argument("AMSSolver: square matrix required");
        if (freedofs_ && freedofs_->Size() != static_cast<size_t>(height_)) {
            throw std::invalid_argument("AMSSolver: freedofs size does not match the matrix");
        }
        CheckMethod(method_);
        config_.tolerance = tol;
        config_.max_iterations = maxiter;
        config_.save_best_result = save_best_result;
        config_.save_residual_history = save_residual_history;
        config_.validate();
    }

    /// Solve Ax = b, x initialized to zero
    void Mult(const BaseVector& x, BaseVector& y) const override {
        if (Overlap(GetVectorData<SCAL>(x), GetVectorData<SCAL>(y), std::min(x.Size(), y.Size()))) {
            auto rhs = x.CreateVector();
            *rhs = x;
            y = 0.0;
            RequireConvergence(Solve(*rhs, y));
            return;
        }
        y = 0.0;
        RequireConvergence(Solve(x, y));
    }

    void MultAdd(double s, const BaseVector& x, BaseVector& y) const override {
        auto temp = y.CreateVector();
        temp = 0.0;
        RequireConvergence(Solve(x, *temp));
        y += s * *temp;
    }

    void MultAdd(Complex s, const BaseVector& x, BaseVector& y) const override {
        if constexpr (std::is_same_v<SCAL, Complex>) {
            auto temp = y.CreateVector();
            temp = 0.0;
            RequireConvergence(Solve(x, *temp));
            y += s * *temp;
        } else {
            BaseMatrix::MultAdd(s, x, y);
        }
    }

    /// Solve Ax = b on the free unknowns with initial guess sol. Constrained
    /// entries of sol are kept as given values: their columns go to the
    /// right-hand side, which is also the reference of the relative residual.
    AMSSolverResult Solve(const BaseVector& rhs, BaseVector& sol) const {
        if (rhs.Size() != static_cast<size_t>(height_) || sol.Size() != static_cast<size_t>(height_))
            throw std::invalid_argument("AMSSolver: vector size does not match the matrix");
        // Prepare matrix view (with FreeDofs handling)
        auto view = prepare_matrix();

        // Get vector data
        const SCAL* b = GetVectorData<SCAL>(rhs);
        SCAL* x = GetVectorData<SCAL>(sol);

        // For FreeDofs: work on copies with constrained DOFs zeroed
        std::vector<SCAL> b_mod;
        std::vector<SCAL> x_mod;
        const SCAL* b_ptr = b;
        SCAL* x_ptr = x;

        if (freedofs_) {
            b_mod.resize(height_);
            x_mod.resize(height_);
            ams::parallel_for(height_, [&](ams::index_t i) {
                if (freedofs_->Test(i)) {
                    SCAL value = b[i];
                    auto columns = mat_->GetRowIndices(i);
                    auto values = mat_->GetRowValues(i);
                    for (size_t k = 0; k < columns.Size(); ++k)
                        if (!freedofs_->Test(columns[k])) value -= values[k] * x[columns[k]];
                    b_mod[i] = value;
                    x_mod[i] = x[i];
                } else {
                    b_mod[i] = SCAL(0);
                    x_mod[i] = SCAL(0);
                }
            });
            b_ptr = b_mod.data();
            x_ptr = x_mod.data();
        } else if (Overlap(b, static_cast<const SCAL*>(x), height_)) {
            b_mod.assign(b, b + height_);
            b_ptr = b_mod.data();
        }

        // Configure solver
        ams::SolverConfig config = config_;
        if (printrates_) {
            config.save_residual_history = true;
        }

        // Dispatch to appropriate solver
        ams::SolverResult result;
        const string method = CheckMethod(method_);

        if (method == "CG") {
            result = ams::solve_cg(view, b_ptr, x_ptr, height_, config);
        } else {
            result = ams::solve_cocr_unpreconditioned(view, b_ptr, x_ptr, height_, config);
        }

        // Copy solution back (only free DOFs)
        if (freedofs_) {
            ams::parallel_for(height_, [&](ams::index_t i) {
                if (freedofs_->Test(i)) {
                    x[i] = x_ptr[i];
                }
            });
        }

        // Print convergence info if requested
        if (printrates_ && !result.residual_history.empty()) {
            for (size_t i = 0; i < result.residual_history.size(); ++i) {
                std::cout << method_ << " iteration " << i
                          << ", residual = " << result.residual_history[i]
                          << std::endl;
            }
            if (result.converged) {
                std::cout << method_ << " converged in "
                          << result.iterations << " iterations, residual = "
                          << result.final_residual << std::endl;
            } else {
                std::cout << method_ << " NOT converged after "
                          << result.iterations << " iterations, residual = "
                          << result.final_residual << std::endl;
            }
        }

        // Build and store result
        last_result_ = std::move(result);
        return last_result_;
    }

    bool IsComplex() const override { return mat_->IsComplex(); }
    int VHeight() const override { return static_cast<int>(height_); }
    int VWidth() const override { return static_cast<int>(width_); }
    VecFormat RowFormat() const override { return mat_->RowFormat(); }
    VecFormat ColFormat() const override { return mat_->ColFormat(); }
    AutoVector CreateRowVector() const override { return mat_->CreateRowVector(); }
    AutoVector CreateColVector() const override { return mat_->CreateColVector(); }

    // Property accessors
    const string& GetMethod() const { return method_; }
    void SetMethod(const string& method) { CheckMethod(method); method_ = method; }
    double GetTolerance() const { return config_.tolerance; }
    void SetTolerance(double tol) { config_.tolerance = tol; }
    int GetMaxIterations() const { return config_.max_iterations; }
    void SetMaxIterations(int maxiter) { config_.max_iterations = maxiter; }
    bool GetSaveBestResult() const { return config_.save_best_result; }
    void SetSaveBestResult(bool save) { config_.save_best_result = save; }
    bool GetSaveResidualHistory() const { return config_.save_residual_history; }
    void SetSaveResidualHistory(bool save) { config_.save_residual_history = save; }
    bool GetPrintRates() const { return printrates_; }
    void SetPrintRates(bool print) { printrates_ = print; }
    bool GetDiagonalScaling() const { return config_.diagonal_scaling; }
    void SetDiagonalScaling(bool enable) { config_.diagonal_scaling = enable; }

    // Complex inner product
    bool GetConjugate() const { return config_.conjugate; }
    void SetConjugate(bool enable) { config_.conjugate = enable; }

    // Divergence detection
    bool GetDivergenceCheck() const {
        return config_.divergence_check == ams::DivergenceCheck::StagnationCount;
    }
    void SetDivergenceCheck(bool enable) {
        config_.divergence_check = enable
            ? ams::DivergenceCheck::StagnationCount
            : ams::DivergenceCheck::None;
    }
    double GetDivergenceThreshold() const { return config_.divergence_threshold; }
    void SetDivergenceThreshold(double threshold) { config_.divergence_threshold = threshold; }
    int GetDivergenceCount() const { return config_.divergence_count; }
    void SetDivergenceCount(int count) { config_.divergence_count = count; }

    const AMSSolverResult& GetLastResult() const { return last_result_; }

private:
    void RequireConvergence(const AMSSolverResult& result) const {
        if (result.converged) return;
        std::ostringstream message;
        message.precision(std::numeric_limits<double>::max_digits10);
        message << "AMSSolver (" << method_ << ") did not converge after "
                << result.iterations << " iterations (true relative residual "
                << result.true_residual << ", requested tolerance " << config_.tolerance << ")";
        throw Exception(message.str());
    }


    /// Canonical method name ("CG" or "COCR").
    static string CheckMethod(const string& method) {
        if (method == "CG" || method == "cg") return "CG";
        if (method == "COCR" || method == "cocr") return "COCR";
        throw std::invalid_argument(
            "AMSSolver: Unknown method '" + method + "'. Available: CG, COCR");
    }

    ams::SparseMatrixView<SCAL> prepare_matrix() const {
        return BuildSparseMatrixView<SCAL>(
            *mat_, freedofs_.get(), height_, width_,
            row_ptr_, col_idx_, modified_values_);
    }

    shared_ptr<SparseMatrix<SCAL>> mat_;
    string method_;
    shared_ptr<BitArray> freedofs_;
    ams::SolverConfig config_;
    ams::index_t height_;
    ams::index_t width_;
    bool printrates_;

    // Mutable for use in const Mult/Solve methods
    mutable std::vector<ams::index_t> row_ptr_;
    mutable std::vector<ams::index_t> col_idx_;
    mutable std::vector<SCAL> modified_values_;
    mutable AMSSolverResult last_result_;
};

// ============================================================================
// COCR Solver with External Preconditioner
// ============================================================================

/// COCR solver as NGSolve BaseMatrix, accepting an external preconditioner.
///
/// Use this when you have a custom preconditioner (any BaseMatrix).
///
/// Returns only when ||rhs - A x|| / ||rhs||, computed with the given matrix
/// on the free unknowns, meets tol. When the recurrence residual meets it and
/// the computed one does not, the recurrence restarts from the computed one.
///
/// Usage: inv = COCRSolverNGS(mat, pre, maxiter, tol); gfu.vec = inv * rhs;
template<typename SCAL>
class COCRSolverNGS : public BaseMatrix {
public:
    COCRSolverNGS(shared_ptr<BaseMatrix> mat,
                  shared_ptr<BaseMatrix> pre,
                  shared_ptr<BitArray> freedofs = nullptr,
                  int maxiter = 500,
                  double tol = 1e-8,
                  bool printrates = false)
        : mat_(std::move(mat)), pre_(std::move(pre)),
          freedofs_(std::move(freedofs)),
          maxiter_(maxiter), tol_(tol), printrates_(printrates),
          iterations_(0) {}

    /// Solve: y = A^{-1} * x  (y initialized to zero)
    /// COCR is optimal for complex symmetric systems (A^T = A).
    /// Uses unconjugated inner products throughout.
    void Mult(const BaseVector& rhs, BaseVector& sol) const override {
        CheckKrylovSizes("COCRSolver", *mat_, pre_.get(), freedofs_.get(), rhs, sol);
        size_t n = rhs.Size();

        auto b = rhs.CreateVector();
        iterations_ = 0;
        const double unscale = CopyScaledRhs(GetVectorData<SCAL>(rhs), GetVectorData<SCAL>(*b), n,
                                             freedofs_.get(), "COCRSolver");
        sol = 0.0;
        auto r = rhs.CreateVector();
        auto rt = rhs.CreateVector();
        auto p = rhs.CreateVector();
        auto q = rhs.CreateVector();
        auto qt = rhs.CreateVector();
        auto t = rhs.CreateVector();

        // Raw pointers for fused operations (stable for lifetime of vectors)
        SCAL* sol_d = GetVectorData<SCAL>(sol);
        SCAL* r_d   = GetVectorData<SCAL>(*r);
        SCAL* rt_d  = GetVectorData<SCAL>(*rt);
        SCAL* p_d   = GetVectorData<SCAL>(*p);
        SCAL* q_d   = GetVectorData<SCAL>(*q);
        SCAL* qt_d  = GetVectorData<SCAL>(*qt);
        SCAL* t_d   = GetVectorData<SCAL>(*t);

        *r = *b;
        const double rhs_norm = std::sqrt(std::abs(InnerProduct<SCAL>(*r, *r, true)));
        if (rhs_norm == 0.0) return;

        // Only a plain scalar CSR matrix can use the fused row kernel.
        // Other operators retain their virtual Mult implementation.
        const SparseMatrix<Complex>* sparse = nullptr;
        if constexpr (std::is_same_v<SCAL, Complex>) {
            if (typeid(*mat_) == typeid(SparseMatrix<Complex>))
                sparse = static_cast<const SparseMatrix<Complex>*>(mat_.get());
        }

        auto multiply_and_dot = [&](const BaseVector& input, const SCAL* input_data,
                                    BaseVector& output, SCAL* output_data) -> SCAL {
            if constexpr (std::is_same_v<SCAL, Complex>) {
                if (sparse) {
                    return ParallelReduce(n, [&](size_t i) {
                        Complex value = 0.0;
                        if (!freedofs_ || freedofs_->Test(i)) {
                            auto columns = sparse->GetRowIndices(i);
                            auto values = sparse->GetRowValues(i);
                            for (int j = 0; j < columns.Size(); ++j)
                                value += values[j] * input_data[columns[j]];
                        }
                        output_data[i] = value;
                        return rt_d[i] * value;
                    }, std::plus<Complex>{}, Complex(0));
                }
                mat_->Mult(input, output);
                return ParallelReduce(n, [&](size_t i) {
                    if (freedofs_ && !freedofs_->Test(i)) output_data[i] = SCAL(0);
                    return rt_d[i] * output_data[i];
                }, std::plus<SCAL>{}, SCAL(0));
            } else {
                mat_->Mult(input, output);
                project(output_data, n);
                return InnerProduct<SCAL>(*rt, output, false);
            }
        };

        // rt = M^{-1} r, p = rt, q = A p,
        // rho = rt^T q (unconjugated: complex symmetric inner product)
        auto start_recurrence = [&] {
            *rt = *pre_ * *r;
            *p = *rt;
            return multiply_and_dot(*p, p_d, *q, q_d);
        };
        SCAL rho = start_recurrence();

        if (printrates_)
            std::cout << "COCR iter 0: res = 1" << std::endl;

        // Breakdown is tested without an absolute threshold: rho and mu scale
        // with the square of the right-hand side.
        double relative = 1.0;
        double confirmed = std::numeric_limits<double>::infinity();
        bool restored = false;
        // ||b - A x|| / ||b|| computed with the given matrix; leaves b - A x in r
        auto true_relative = [&](const BaseVector& x) {
            mat_->Mult(x, *t);
            *r = *b - *t;
            project(r_d, n);
            return std::sqrt(std::abs(InnerProduct<SCAL>(*r, *r, true))) / rhs_norm;
        };
        size_t moving_entry = 0;
        bool inspect_step = true;
        double breakdown_residual = 1.0;
        const char* reason = "iteration limit reached";
        for (int j = 0; j < maxiter_; ++j) {
            // qt = M^{-1} * q  (preconditioner apply - dominant cost)
            *qt = *pre_ * *q;

            // mu = qt^T * q (unconjugated)
            SCAL mu = InnerProduct<SCAL>(*qt, *q, false);

            const SCAL alpha = usable(mu) && usable(rho) ? rho / mu : SCAL(0);
            const bool breakdown = !usable(alpha);
            bool stalled = false;
            double res = 0.0;
            if (!breakdown) {
                const SCAL previous = sol_d[moving_entry];
                if (inspect_step) *t = sol;

                auto update = [=](size_t i) {
                    sol_d[i] += alpha * p_d[i];
                    r_d[i]   -= alpha * q_d[i];
                    rt_d[i]  -= alpha * qt_d[i];
                };
                // Compute the Hermitian residual norm while the updated value is hot.
                if constexpr (std::is_same_v<SCAL, Complex>) {
                    res = std::sqrt(ParallelReduce(n, [&](size_t i) {
                        update(i);
                        return std::norm(r_d[i]);
                    }, std::plus<double>{}, 0.0));
                } else {
                    ParallelFor(n, update);
                    res = std::sqrt(std::abs(InnerProduct<SCAL>(*r, *r, true)));
                }
                if (inspect_step) {
                    // Compare the stored iterate after the update kernel finishes.
                    size_t i = 0;
                    while (i < n && t_d[i] == sol_d[i]) ++i;
                    stalled = i == n;
                    if (!stalled) moving_entry = i;
                    inspect_step = stalled;
                } else {
                    // Confirm a quiet entry on the next step using the full iterate.
                    inspect_step = previous == sol_d[moving_entry];
                }
            }

            if (breakdown || stalled) {
                // Recompute the residual when the step cannot advance x.
                iterations_ = j + 1;
                relative = true_relative(sol);
                if (finite(relative) && relative <= tol_) {
                    if (RestoreScale<SCAL>(sol, *qt, unscale, [&](const BaseVector& x) {
                            relative = true_relative(x);
                            return finite(relative) && relative <= tol_;
                        })) return;
                    restored = true;
                    reason = "solution outside the range of double precision";
                    break;
                }
                if (!finite(relative) || relative >= breakdown_residual) {
                    reason = breakdown ? "breakdown" : "stalled without improvement in the true residual";
                    break;
                }
                breakdown_residual = relative;
                inspect_step = true;
                rho = start_recurrence();
                continue;
            }

            if (printrates_)
                std::cout << "COCR iter " << (j+1) << ": res = "
                          << res / rhs_norm << std::endl;

            relative = res / rhs_norm;
            iterations_ = j + 1;
            if (!finite(relative)) { reason = "residual is not finite"; break; }
            if (relative <= tol_) {
                relative = true_relative(sol);
                if (finite(relative) && relative <= tol_) {
                    if (RestoreScale<SCAL>(sol, *qt, unscale, [&](const BaseVector& x) {
                            relative = true_relative(x);
                            return finite(relative) && relative <= tol_;
                        })) return;
                    restored = true;
                    reason = "solution outside the range of double precision";
                    break;
                }
                if (!finite(relative)) { reason = "residual is not finite"; break; }
                if (relative > 0.5 * confirmed) { reason = "limit of the accuracy reached"; break; }
                confirmed = relative;
                rho = start_recurrence();
                continue;
            }

            // t = A * rt; rho_new = rt^T * t (unconjugated).
            // beta depends on the completed reduction before updating p and q.
            SCAL rho_new = multiply_and_dot(*rt, rt_d, *t, t_d);

            SCAL beta = rho_new / rho;
            rho = rho_new;

            // Fused: p = rt + beta*p, q = t + beta*q
            // (4 separate ops -> 1 pass)
            ParallelFor(n, [=](size_t i) {
                p_d[i] = rt_d[i] + beta * p_d[i];
                q_d[i] = t_d[i]  + beta * q_d[i];
            });
        }
        if (!restored) sol *= unscale;
        throw Exception(std::string("COCRSolver did not converge (") + reason + ") after "
                        + std::to_string(iterations_) + " iterations: relative residual "
                        + ToString(relative) + ", requested " + ToString(tol_)
                        + (freedofs_ ? "" : "; pass freedofs when the space has constrained degrees of freedom"));
    }

    int VHeight() const override { return mat_->VHeight(); }
    int VWidth() const override { return mat_->VWidth(); }
    VecFormat RowFormat() const override { return mat_->RowFormat(); }
    VecFormat ColFormat() const override { return mat_->ColFormat(); }
    AutoVector CreateRowVector() const override { return mat_->CreateRowVector(); }
    AutoVector CreateColVector() const override { return mat_->CreateColVector(); }
    bool IsComplex() const override { return mat_->IsComplex(); }

    int GetIterations() const { return iterations_; }

private:
    static bool usable(SCAL value) {
        const double size = std::abs(value);
        return finite(size) && size > 0.0;
    }

    static bool finite(double value) { return FiniteValue(value); }

    /// Zero constrained DOFs (parallel)
    void project(SCAL* data, size_t n) const {
        if (!freedofs_) return;
        const auto& fd = *freedofs_;
        ParallelFor(n, [&](size_t i) {
            if (!fd.Test(i)) data[i] = SCAL(0);
        });
    }

    shared_ptr<BaseMatrix> mat_;
    shared_ptr<BaseMatrix> pre_;
    shared_ptr<BitArray> freedofs_;
    int maxiter_;
    double tol_;
    bool printrates_;
    mutable int iterations_;
};

// ============================================================================
// GMRES Solver with External Preconditioner
// ============================================================================

/// Right-preconditioned GMRES as NGSolve BaseMatrix.
///
/// For non-symmetric systems with AMS preconditioner.
/// 1 SpMV + 1 preconditioner application per iteration.
/// Returns only when ||rhs - A x|| / ||rhs||, computed with the given matrix
/// on the free unknowns, meets tol; raises otherwise.
///
/// Usage: inv = GMRESSolverNGS(mat, pre, freedofs, maxiter, tol); gfu.vec = inv * rhs;
template<typename SCAL>
class GMRESSolverNGS : public BaseMatrix {
    static SCAL conj_(SCAL x) {
        if constexpr (std::is_same_v<SCAL, double>)
            return x;
        else
            return std::conj(x);
    }
public:
    GMRESSolverNGS(shared_ptr<BaseMatrix> mat,
                   shared_ptr<BaseMatrix> pre,
                   shared_ptr<BitArray> freedofs = nullptr,
                   int maxiter = 500,
                   double tol = 1e-8,
                   int restart = 0,
                   bool printrates = false)
        : mat_(std::move(mat)), pre_(std::move(pre)),
          freedofs_(std::move(freedofs)),
          maxiter_(maxiter), tol_(tol),
          restart_(restart > 0 ? restart : maxiter),
          printrates_(printrates), iterations_(0) {}

    void Mult(const BaseVector& rhs, BaseVector& sol) const override {
        static constexpr bool conjugate = !std::is_same_v<SCAL, double>;
        CheckKrylovSizes("GMRESSolver", *mat_, pre_.get(), freedofs_.get(), rhs, sol);

        auto b = rhs.CreateVector();
        iterations_ = 0;
        const double unscale = CopyScaledRhs(GetVectorData<SCAL>(rhs), GetVectorData<SCAL>(*b), rhs.Size(),
                                             freedofs_.get(), "GMRESSolver");
        sol = 0.0;
        auto w = rhs.CreateVector();
        auto r = rhs.CreateVector();
        *r = *b;
        const double rhs_norm = norm(*r, conjugate);
        if (rhs_norm == 0.0) return;

        double beta = rhs_norm;
        double confirmed = std::numeric_limits<double>::infinity();
        bool claimed = false, restored = false;
        // ||b - A x|| computed with the given matrix; leaves b - A x in r
        auto true_residual = [&](const BaseVector& x) {
            *r = *b - *mat_ * x;
            project(*r);
            return norm(*r, conjugate);
        };
        const char* reason = "iteration limit reached";

        if (printrates_)
            std::cout << "GMRES iter 0: res = 1" << std::endl;

        int m = std::min(maxiter_, restart_);
        int total_iter = 0;

        // Pre-allocate Arnoldi vectors (reused across restart cycles)
        std::vector<AutoVector> V, Z;
        V.reserve(m + 1);
        Z.reserve(m);
        for (int i = 0; i <= m; ++i)
            V.push_back(std::move(rhs.CreateVector()));
        for (int i = 0; i < m; ++i)
            Z.push_back(std::move(rhs.CreateVector()));

        for (int cycle = 0; ; ++cycle) {
            if (cycle > 0) {
                beta = true_residual(sol);
                iterations_ = total_iter;
                if (!FiniteValue(beta)) { reason = "residual is not finite"; break; }
                if (beta / rhs_norm <= tol_) {
                    if (RestoreScale<SCAL>(sol, *w, unscale, [&](const BaseVector& x) {
                            beta = true_residual(x);
                            return FiniteValue(beta) && beta / rhs_norm <= tol_;
                        })) return;
                    restored = true;
                    reason = "solution outside the range of double precision";
                    break;
                }
                if (claimed) {
                    if (beta > 0.5 * confirmed) { reason = "limit of the accuracy reached"; break; }
                    confirmed = beta;
                }
            }
            if (total_iter >= maxiter_) break;
            claimed = false;

            *V[0] = (1.0 / beta) * *r;

            std::vector<std::vector<SCAL>> H(m);
            std::vector<double> cs(m);
            std::vector<SCAL> sn(m);
            std::vector<SCAL> g(m + 1, SCAL(0));
            g[0] = SCAL(beta);

            int j;
            for (j = 0; j < m && total_iter < maxiter_; ++j, ++total_iter) {
                // z = M^{-1} * V[j]
                if (pre_)
                    *Z[j] = *pre_ * *V[j];
                else
                    *Z[j] = *V[j];

                // w = A * z
                *w = *mat_ * *Z[j];
                project(*w);

                // Modified Gram-Schmidt (numerically stable, sequential)
                H[j].resize(j + 2);
                for (int i = 0; i <= j; ++i) {
                    H[j][i] = InnerProduct<SCAL>(*V[i], *w, conjugate);
                    *w -= H[j][i] * *V[i];
                }
                double h_next = norm(*w, conjugate);
                H[j][j + 1] = SCAL(h_next);

                if (h_next > 1e-30)
                    *V[j + 1] = (1.0 / h_next) * *w;

                // Apply previous Givens rotations
                for (int i = 0; i < j; ++i) {
                    SCAL h_i   = H[j][i];
                    SCAL h_ip1 = H[j][i + 1];
                    H[j][i]     = cs[i] * h_i + sn[i] * h_ip1;
                    H[j][i + 1] = SCAL(-1) * conj_(sn[i]) * h_i + cs[i] * h_ip1;
                }

                // New Givens rotation
                compute_givens(H[j][j], H[j][j + 1], cs[j], sn[j]);
                H[j][j] = cs[j] * H[j][j] + sn[j] * H[j][j + 1];
                H[j][j + 1] = SCAL(0);

                SCAL g_j = g[j];
                g[j]     = cs[j] * g_j;
                g[j + 1] = SCAL(-1) * conj_(sn[j]) * g_j;

                double res = std::abs(g[j + 1]) / rhs_norm;
                if (printrates_)
                    std::cout << "GMRES iter " << total_iter + 1
                              << ": res = " << res << std::endl;

                if (res < tol_ || h_next < 1e-30) {
                    j++;
                    total_iter++;
                    break;
                }
            }

            // Back-solve upper triangular H * y = g
            int dim = j;
            std::vector<SCAL> y(dim);
            for (int i = dim - 1; i >= 0; --i) {
                y[i] = g[i];
                for (int k = i + 1; k < dim; ++k)
                    y[i] -= H[k][i] * y[k];
                if (std::abs(H[i][i]) > 1e-30)
                    y[i] /= H[i][i];
            }

            // Update solution: x += Z * y (right-preconditioned)
            for (int i = 0; i < dim; ++i)
                sol += y[i] * *Z[i];

            claimed = std::abs(g[dim]) / rhs_norm < tol_;
        }
        if (!restored) sol *= unscale;
        throw Exception(std::string("GMRESSolver did not converge (") + reason + ") after "
                        + std::to_string(iterations_) + " iterations: relative residual "
                        + ToString(beta / rhs_norm) + ", requested " + ToString(tol_)
                        + (freedofs_ ? "" : "; pass freedofs when the space has constrained degrees of freedom"));
    }

    int VHeight() const override { return mat_->VHeight(); }
    int VWidth() const override { return mat_->VWidth(); }
    VecFormat RowFormat() const override { return mat_->RowFormat(); }
    VecFormat ColFormat() const override { return mat_->ColFormat(); }
    AutoVector CreateRowVector() const override { return mat_->CreateRowVector(); }
    AutoVector CreateColVector() const override { return mat_->CreateColVector(); }
    bool IsComplex() const override { return mat_->IsComplex(); }

    int GetIterations() const { return iterations_; }

private:
    void project(BaseVector& vec) const {
        if (!freedofs_) return;
        SCAL* data = GetVectorData<SCAL>(vec);
        size_t n = vec.Size();
        ParallelFor(n, [&](size_t i) {
            if (!freedofs_->Test(i))
                data[i] = SCAL(0);
        });
    }

    static double norm(const BaseVector& v, bool conj) {
        return std::sqrt(std::abs(InnerProduct<SCAL>(v, v, conj)));
    }

    /// Compute Givens rotation: [c s; -conj(s) c] * [a; b] = [r; 0]
    /// Standard complex Givens (LAPACK ZLARTG convention):
    ///   c = |a|/d, s = a*conj(b)/(|a|*d), r = a*d/|a|
    static void compute_givens(SCAL a, SCAL b, double& c, SCAL& s) {
        if (std::abs(b) < 1e-30) {
            c = 1.0;
            s = SCAL(0);
        } else if (std::abs(a) < 1e-30) {
            c = 0.0;
            s = SCAL(1);
        } else {
            double denom = std::sqrt(std::norm(a) + std::norm(b));
            c = std::abs(a) / denom;
            s = a * conj_(b) / (std::abs(a) * denom);
        }
    }

    shared_ptr<BaseMatrix> mat_;
    shared_ptr<BaseMatrix> pre_;
    shared_ptr<BitArray> freedofs_;
    int maxiter_;
    double tol_;
    int restart_;
    bool printrates_;
    mutable int iterations_;
};

} // namespace ngla

#endif // NGSOLVE_RADIA_AMS_SOLVERS_HPP
