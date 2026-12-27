/* This Source Code Form is subject to the terms of the Mozilla Public
 * License, v. 2.0. If a copy of the MPL was not distributed with this
 * file, You can obtain one at http://mozilla.org/MPL/2.0/. */

/// @file compact_amg.hpp
/// @brief Compact Algebraic Multigrid (AMG) preconditioner using NGSolve TaskManager
///
/// Compact AMG implementation (~700 lines) that uses
/// NGSolve's SparseMatrix, TaskManager, and InverseMatrix infrastructure.
/// CPU builds use TaskManager; the GPU snapshot adapter may select OpenMP.
///
/// Algorithm: Classical AMG with PMIS coarsening + extended+i interpolation and l1 smoothing.
/// PMIS coarsening reference: doi:10.1137/040615729.

#ifndef RADIA_AMS_COMPACT_AMG_HPP
#define RADIA_AMS_COMPACT_AMG_HPP
#include "compact_parallel.hpp"

#include <comp.hpp>
#include <sparsecholesky.hpp>
#include <ng_lapack.hpp>
#ifdef RADIA_BLAS_MKL
#include "../../../../../core/rad_blas.h"
#endif
#include <limits>
#include <bit>
#include <cstdint>
#include <functional>
#include <vector>
#include <cmath>
#include <random>
#include <algorithm>
#include <stdexcept>
#include <exception>
#include <mutex>
#include <iostream>
#include <atomic>
#include <array>
#include <chrono>
#include <tuple>

namespace ngla {

inline bool FiniteAMGCoefficient(double value) {
    // Inspect the exponent even when the compiler assumes finite operands.
    return (std::bit_cast<uint64_t>(value) & 0x7ff0000000000000ULL) != 0x7ff0000000000000ULL;
}

inline int CheckedAMSHeight(size_t height) {
    if (height >= size_t(std::numeric_limits<int>::max()))
        throw std::overflow_error("AMS graph height exceeds the CSR offset limit");
    return static_cast<int>(height);
}

inline void CheckAMSShape(const char* name, const BaseMatrix& matrix, const BitArray* free) {
    if (matrix.Width() != matrix.Height())
        throw std::invalid_argument(std::string(name) + ": square matrix required");
    if (free && free->Size() != matrix.Height())
        throw std::invalid_argument(std::string(name) + ": freedofs has " + std::to_string(free->Size())
            + " entries but the matrix has " + std::to_string(matrix.Height()) + " rows");
}

inline void ValidateAMSMatrix(const SparseMatrix<double>& A, const BitArray* free = nullptr,
                              bool check_diagonal = false) {
    const size_t end = A.Height();
    struct Summary {
        double scale = 0, suspect = 0;
        size_t suspect_row, nonfinite_row;
    } result{0, 0, end, end};
    auto prefer = [](double magnitude, size_t row, const Summary& current) {
        return magnitude > current.suspect ||
               (magnitude == current.suspect && row < current.suspect_row);
    };
    std::mutex merge;
    CompactParallelForRange(end, [&](IntRange range) {
        Summary local{0, 0, end, end};
        for (size_t row : range) {
            if (free && !free->Test(row)) continue;
            auto cols = A.GetRowIndices(row);
            auto vals = A.GetRowValues(row);
            double diagonal = 0, largest = 0;
            for (size_t j = 0; j < cols.Size(); ++j) {
                if (free && !free->Test(cols[j])) continue;
                const double value = vals[j];
                if (!FiniteAMGCoefficient(value)) {
                    local.nonfinite_row = row;
                    break;
                }
                if (check_diagonal) {
                    largest = std::max(largest, std::abs(value));
                    if (cols[j] == row) diagonal = value;
                }
            }
            if (local.nonfinite_row != end) break;
            if (!check_diagonal) continue;
            local.scale = std::max(local.scale, largest);
            if (diagonal <= 0 && prefer(largest, row, local)) {
                local.suspect = largest;
                local.suspect_row = row;
            }
        }
        std::lock_guard<std::mutex> lock(merge);
        result.scale = std::max(result.scale, local.scale);
        result.nonfinite_row = std::min(result.nonfinite_row, local.nonfinite_row);
        if (prefer(local.suspect, local.suspect_row, result)) {
            result.suspect = local.suspect;
            result.suspect_row = local.suspect_row;
        }
    });
    if (result.nonfinite_row != end)
        throw std::runtime_error("Nonfinite AMS matrix coefficient at row " +
                                 std::to_string(result.nonfinite_row));
    // A row of a few rounding errors against the rest of the matrix is not a sign defect.
    constexpr double rounding = 8 * std::numeric_limits<double>::epsilon();
    if (result.suspect > rounding * result.scale)
        throw std::runtime_error("Invalid AMS smoother diagonal at row " + std::to_string(result.suspect_row));
}

inline double SafeAMSSmootherNorm(double norm) {
    return norm >= std::numeric_limits<double>::min() ? norm : 1.0;
}

template<class Values>
inline double AMSNonpositiveRowNorm(const Values& values) {
    double norm = 0;
    for (size_t j = 0; j < values.Size(); ++j) norm += std::abs(values[j]);
    return norm;
}

// Keep NGSolve's sparse factorization, but visit its solve blocks in a fixed
// order. Parallel microtasks otherwise atomically accumulate in varying order;
// nearly singular gradient coarse spaces amplify that rounding variation.
inline void DeterministicCoarseSolve(const BaseMatrix& inverse,
                                    const BaseVector& b, BaseVector& x) {
    const auto* factor = dynamic_cast<const SparseCholesky<double>*>(&inverse);
    if (!factor)
        throw std::runtime_error("AMG coarse solve requires real sparsecholesky");
    Vector<double> work(factor->GetNUsed());
    work = 0.0;
    const auto order = factor->GetOrder();
    const auto blocks = factor->GetBlocks();
    const auto diagonal = factor->GetDiag();
    auto rhs = b.FVDouble();
    auto result = x.FVDouble();
    for (int i = 0; i < order.Size(); ++i)
        if (order[i] != -1) work[order[i]] = rhs[i];
    for (int block = 0; block + 1 < blocks.Size(); ++block)
        factor->SolveBlock(block, work);
    for (int i = 0; i < work.Size(); ++i) work[i] *= diagonal[i];
    for (int block = int(blocks.Size()) - 2; block >= 0; --block)
        factor->SolveBlockT(block, work);
    for (int i = 0; i < order.Size(); ++i)
        result[i] = order[i] == -1 ? 0.0 : work[order[i]];
}

// Optional scoped native accelerator. Python/CPU execution leaves this null.
// It must return the same full-storage P^T A P, or throw; no backend fallback.
using CompactGalerkinCallback = shared_ptr<SparseMatrix<double>> (*)(
    const SparseMatrix<double>&, const SparseMatrix<double>&, const SparseMatrix<double>&);
inline thread_local CompactGalerkinCallback compact_galerkin_callback = nullptr;
inline shared_ptr<SparseMatrix<double>> CompactRestrict(const SparseMatrix<double>& A,
    const SparseMatrix<double>& P, const SparseMatrix<double>& Pt) {
    if (compact_galerkin_callback) return compact_galerkin_callback(A,P,Pt);
    return dynamic_pointer_cast<SparseMatrix<double>>(A.Restrict(P));
}

inline bool GalerkinProductOnPattern(const SparseMatrix<double>& Pt, const SparseMatrix<double>& A,
                                     const SparseMatrix<double>& P, SparseMatrix<double>& C);
inline shared_ptr<SparseMatrix<double>> GalerkinPattern(const SparseMatrix<double>& Pt,
                                                        const SparseMatrix<double>& A,
                                                        const SparseMatrix<double>& P);

/// Pt * A * P in one sweep: each row's pattern and values are accumulated
/// together (column marker), sorted, and kept in per-chunk buffers; the matrix
/// is allocated from the counts and filled in parallel. Rows are split into a
/// fixed number of chunks, so the result does not depend on scheduling.
inline shared_ptr<SparseMatrix<double>> GalerkinProduct(const SparseMatrix<double>& Pt,
                                                        const SparseMatrix<double>& A,
                                                        const SparseMatrix<double>& P) {
    if (Pt.Width() != A.Height() || A.Width() != P.Height())
        throw std::invalid_argument("GalerkinProduct: dimension mismatch");
    const size_t height = Pt.Height();
    const int width = P.Width();
    const size_t nchunks = std::max<size_t>(1, std::min<size_t>(height, 256));
    struct Chunk { std::vector<int> cols; std::vector<double> vals; std::vector<int> counts; };
    std::vector<Chunk> chunks(nchunks);
    ParallelFor(nchunks, [&](size_t c) {
        const size_t begin = height * c / nchunks, end = height * (c + 1) / nchunks;
        auto& chunk = chunks[c];
        chunk.counts.resize(end - begin);
        std::vector<int> marker(width, -1);
        std::vector<int> order;
        std::vector<int> row_cols;
        std::vector<double> row_vals;
        for (size_t u = begin; u < end; u++) {
            row_cols.clear(); row_vals.clear();
            auto ecols = Pt.GetRowIndices(u);
            auto evals = Pt.GetRowValues(u);
            for (int a = 0; a < ecols.Size(); a++) {
                const double pe = evals[a];
                auto kcols = A.GetRowIndices(ecols[a]);
                auto kvals = A.GetRowValues(ecols[a]);
                for (int b = 0; b < kcols.Size(); b++) {
                    const double w = pe * kvals[b];
                    auto jcols = P.GetRowIndices(kcols[b]);
                    auto jvals = P.GetRowValues(kcols[b]);
                    for (int k = 0; k < jcols.Size(); k++) {
                        const int j = jcols[k];
                        int pos = marker[j];
                        if (pos < 0) {
                            pos = marker[j] = int(row_cols.size());
                            row_cols.push_back(j);
                            row_vals.push_back(0.0);
                        }
                        row_vals[pos] += w * jvals[k];
                    }
                }
            }
            order.resize(row_cols.size());
            for (size_t i = 0; i < order.size(); i++) order[i] = int(i);
            std::sort(order.begin(), order.end(), [&](int x, int y) { return row_cols[x] < row_cols[y]; });
            for (int i : order) { chunk.cols.push_back(row_cols[i]); chunk.vals.push_back(row_vals[i]); }
            for (int j : row_cols) marker[j] = -1;
            chunk.counts[u - begin] = int(row_cols.size());
        }
    }, height);
    Array<int> counts(height);
    for (size_t c = 0; c < nchunks; c++) {
        const size_t begin = height * c / nchunks;
        for (size_t r = 0; r < chunks[c].counts.size(); r++) counts[begin + r] = chunks[c].counts[r];
    }
    auto C = make_shared<SparseMatrix<double>>(counts, width);
    ParallelFor(nchunks, [&](size_t c) {
        const size_t begin = height * c / nchunks, end = height * (c + 1) / nchunks;
        size_t k = 0;
        for (size_t u = begin; u < end; u++) {
            auto cols = C->GetRowIndices(u);
            auto vals = C->GetRowValues(u);
            for (int j = 0; j < cols.Size(); j++, k++) { cols[j] = chunks[c].cols[k]; vals[j] = chunks[c].vals[k]; }
        }
    }, height);
    return C;
}

/// res = b - A x in one pass over the rows. With `values` (a float32 mirror of
/// A's values in storage order) the products read the mirror: half the value
/// traffic; vectors and accumulation stay double.
inline void ResidualWithValues(const SparseMatrix<double>& A, const float* values,
                               const BaseVector& b, const BaseVector& x, BaseVector& res) {
    auto fb = b.FVDouble();
    auto fx = x.FVDouble();
    auto fr = res.FVDouble();
    ParallelForRange(A.Height(), [&](IntRange range) {
        for (auto i : range) {
            auto cols = A.GetRowIndices(i);
            double s = fb[i];
            if (values) {
                const float* v = values + A.First(i);
                for (int j = 0; j < cols.Size(); j++) s -= double(v[j]) * fx[cols[j]];
            } else {
                auto vals = A.GetRowValues(i);
                for (int j = 0; j < cols.Size(); j++) s -= vals[j] * fx[cols[j]];
            }
            fr[i] = s;
        }
    });
}

/// float32 copy of A's values in storage order (parallel).
inline void MirrorValues(const SparseMatrix<double>& A, std::vector<float>& out) {
    auto values = A.AsVector().FVDouble();
    out.resize(values.Size());
    ParallelForRange(values.Size(), [&](IntRange range) {
        for (auto k : range) out[k] = float(values[k]);
    });
}

/// Compact CSR graph (binary adjacency, no values)
struct CSRGraph {
    int n = 0;
    std::vector<int> row_ptr;
    std::vector<int> col_idx;

    int NumNeighbors(int i) const { return row_ptr[i + 1] - row_ptr[i]; }

    const int* NeighborBegin(int i) const { return col_idx.data() + row_ptr[i]; }
    const int* NeighborEnd(int i) const { return col_idx.data() + row_ptr[i + 1]; }
};

/// True when a and b have the same sparsity pattern (row lengths and column indices).
inline bool SameSparsityPattern(const SparseMatrix<double>& a, const SparseMatrix<double>& b) {
    if (&a == &b) return true;
    if (a.Height() != b.Height() || a.Width() != b.Width() || a.NZE() != b.NZE()) return false;
    std::atomic<bool> same{true};
    ParallelForRange(a.Height(), [&](IntRange range) {
        for (auto i : range) {
            auto ca = a.GetRowIndices(i);
            auto cb = b.GetRowIndices(i);
            if (ca.Size() != cb.Size()
                || !std::equal(ca.Data(), ca.Data() + ca.Size(), cb.Data())) {
                same.store(false, std::memory_order_relaxed);
                return;
            }
        }
    });
    return same.load();
}

/// Overwrite the values of B (which has A's pattern) with A, using identity rows
/// for constrained dofs and zero couplings to them -- the values of
/// CreateBCModifiedMatrix without allocating a new matrix.
inline void FillBCModifiedValues(const SparseMatrix<double>& A, const BitArray& freedofs,
                                 SparseMatrix<double>& B) {
    ParallelFor(A.Height(), [&](size_t i) {
        auto cols = A.GetRowIndices(i);
        auto src = A.GetRowValues(i);
        auto dst = B.GetRowValues(i);
        const bool free_row = freedofs.Test(i);
        for (int j = 0; j < cols.Size(); j++) {
            if (!free_row)
                dst[j] = (cols[j] == (int)i) ? 1.0 : 0.0;
            else
                dst[j] = freedofs.Test(cols[j]) ? src[j] : 0.0;
        }
    });
}

/// FillBCModifiedValues that also flags every row of B whose values change.
inline void FillBCModifiedValuesTracked(const SparseMatrix<double>& A, const BitArray& freedofs,
                                        SparseMatrix<double>& B, std::vector<char>& changed) {
    changed.assign(A.Height(), 0);
    ParallelFor(A.Height(), [&](size_t i) {
        auto cols = A.GetRowIndices(i);
        auto src = A.GetRowValues(i);
        auto dst = B.GetRowValues(i);
        const bool free_row = freedofs.Test(i);
        char row_changed = 0;
        for (int j = 0; j < cols.Size(); j++) {
            const double v = !free_row ? ((cols[j] == (int)i) ? 1.0 : 0.0)
                                       : (freedofs.Test(cols[j]) ? src[j] : 0.0);
            if (v != dst[j]) { dst[j] = v; row_changed = 1; }
        }
        changed[i] = row_changed;
    });
}

/// Structural pattern of Pt * A * P as a zero SparseMatrix (sorted columns):
/// row u holds every j reached by u -Pt-> e -A-> k -P-> j. Two parallel passes
/// (count, fill) with a per-task column marker; no values are computed.
inline shared_ptr<SparseMatrix<double>> GalerkinPattern(const SparseMatrix<double>& Pt,
                                                        const SparseMatrix<double>& A,
                                                        const SparseMatrix<double>& P) {
    if (Pt.Width() != A.Height() || A.Width() != P.Height())
        throw std::invalid_argument("GalerkinPattern: dimension mismatch");
    const size_t height = Pt.Height();
    const int width = P.Width();
    Array<int> counts(height);
    auto visit = [&](size_t u, std::vector<int>& marker, auto&& emit) {
        auto ecols = Pt.GetRowIndices(u);
        for (int a = 0; a < ecols.Size(); a++) {
            auto kcols = A.GetRowIndices(ecols[a]);
            for (int b = 0; b < kcols.Size(); b++) {
                auto jcols = P.GetRowIndices(kcols[b]);
                for (int c = 0; c < jcols.Size(); c++) {
                    const int j = jcols[c];
                    if (marker[j] != int(u)) { marker[j] = int(u); emit(j); }
                }
            }
        }
    };
    ParallelForRange(height, [&](IntRange range) {
        std::vector<int> marker(width, -1);
        for (auto u : range) {
            int n = 0;
            visit(u, marker, [&](int) { n++; });
            counts[u] = n;
        }
    });
    auto C = make_shared<SparseMatrix<double>>(counts, width);
    ParallelForRange(height, [&](IntRange range) {
        std::vector<int> marker(width, -1);
        for (auto u : range) {
            auto cols = C->GetRowIndices(u);
            int n = 0;
            visit(u, marker, [&](int j) { cols[n++] = j; });
            std::sort(cols.Data(), cols.Data() + cols.Size());
            C->GetRowValues(u) = 0.0;
        }
    });
    return C;
}

/// Galerkin product C = Pt * A * P computed into the existing pattern of C
/// (numeric phase only: no symbolic product, no allocation). Row u of C is
/// sum_e Pt[u,e] sum_k A[e,k] P[k,:], accumulated through a per-task column
/// marker. Returns false when a nonzero contribution falls outside C's
/// pattern; the values of C are then unspecified and the caller must rebuild.
inline bool GalerkinProductOnPatternRows(const SparseMatrix<double>& Pt, const SparseMatrix<double>& A,
                                         const SparseMatrix<double>& P, SparseMatrix<double>& C,
                                         const int* rows, size_t nrows);

inline bool GalerkinProductOnPattern(const SparseMatrix<double>& Pt, const SparseMatrix<double>& A,
                                     const SparseMatrix<double>& P, SparseMatrix<double>& C) {
    return GalerkinProductOnPatternRows(Pt, A, P, C, nullptr, C.Height());
}

/// Rows whose Galerkin row can change when the flagged rows of A change: row u
/// of Pt * A * P reads the A rows listed in row u of Pt.
inline std::vector<char> AffectedGalerkinRows(const SparseMatrix<double>& Pt,
                                              const std::vector<char>& changed) {
    std::vector<char> out(Pt.Height(), 0);
    ParallelFor(Pt.Height(), [&](size_t u) {
        for (int e : Pt.GetRowIndices(u))
            if (changed[e]) { out[u] = 1; break; }
    });
    return out;
}

/// Indices of the flagged entries, ascending.
inline std::vector<int> FlaggedRows(const std::vector<char>& flags) {
    std::vector<int> rows;
    for (size_t i = 0; i < flags.size(); i++) if (flags[i]) rows.push_back(int(i));
    return rows;
}

/// The Galerkin numeric pass on the given rows only (all rows when rows is
/// null); each row is computed exactly as in the full pass.
inline bool GalerkinProductOnPatternRows(const SparseMatrix<double>& Pt, const SparseMatrix<double>& A,
                                         const SparseMatrix<double>& P, SparseMatrix<double>& C,
                                         const int* rows, size_t nrows) {
    if (Pt.Height() != C.Height() || Pt.Width() != A.Height() || A.Width() != P.Height()
        || P.Width() != C.Width())
        throw std::invalid_argument("GalerkinProductOnPattern: dimension mismatch");
    std::atomic<bool> inside{true};
    const int width = C.Width();
    ParallelForRange(nrows, [&](IntRange range) {
        std::vector<int> marker(width, -1);
        for (auto r : range) {
            const size_t u = rows ? size_t(rows[r]) : size_t(r);
            auto ccols = C.GetRowIndices(u);
            auto cvals = C.GetRowValues(u);
            for (int p = 0; p < ccols.Size(); p++) {
                marker[ccols[p]] = p;
                cvals[p] = 0.0;
            }
            auto ecols = Pt.GetRowIndices(u);
            auto evals = Pt.GetRowValues(u);
            for (int a = 0; a < ecols.Size(); a++) {
                const double pe = evals[a];
                if (pe == 0.0) continue;
                const int e = ecols[a];
                auto kcols = A.GetRowIndices(e);
                auto kvals = A.GetRowValues(e);
                for (int b = 0; b < kcols.Size(); b++) {
                    const double w = pe * kvals[b];
                    if (w == 0.0) continue;
                    const int k = kcols[b];
                    auto jcols = P.GetRowIndices(k);
                    auto jvals = P.GetRowValues(k);
                    for (int c = 0; c < jcols.Size(); c++) {
                        const int pos = marker[jcols[c]];
                        if (pos < 0) {
                            if (jvals[c] != 0.0) inside.store(false, std::memory_order_relaxed);
                            continue;
                        }
                        cvals[pos] += w * jvals[c];
                    }
                }
            }
            for (int p = 0; p < ccols.Size(); p++) marker[ccols[p]] = -1;
        }
    });
    return inside.load();
}

/// Compact Algebraic Multigrid preconditioner for scalar H1 problems.
///
/// Uses NGSolve SparseMatrix for all matrix operations (Restrict, Mult, InverseMatrix).
/// All loops parallelized via NGSolve TaskManager.
///
/// Usage:
///   auto amg = make_shared<AMGPreconditioner>(mat, freedofs, 0.25, 25, 50, 1);
///   amg->Setup();
///   // Use as preconditioner with CG or other Krylov solver
class AMGPreconditioner : public BaseMatrix {
public:
    AMGPreconditioner(shared_ptr<SparseMatrix<double>> mat,
               shared_ptr<BitArray> freedofs = nullptr,
               double theta = 0.25,
               int max_levels = 25,
               int min_coarse = 50,
               int num_smooth = 1,
               int print_level = 0)
        : mat_(mat), freedofs_(freedofs),
          theta_(theta), max_levels_(max_levels),
          min_coarse_(min_coarse), num_smooth_(num_smooth),
          print_level_(print_level)
    {
    }


    /// Build the AMG hierarchy. Must be called before Mult().
    void Setup() { SetupTogether({this}); }

    /// Build several independent hierarchies level by level. Parallel loops use
    /// all threads for one hierarchy after the other; the steps that are serial
    /// for one hierarchy (block growth, PMIS) run for all of them at the same
    /// time, together with an independent serial step of the caller (side).
    /// Every hierarchy is identical to the one Setup() builds alone.
    static void SetupTogether(const std::vector<AMGPreconditioner*>& all, const std::function<void()>& side = nullptr) {
        {
#ifndef RADIA_AMS_SERIAL_AMS_SETUP
        ngcore::RegionTaskManager tasks;
#endif
        auto together = [](const std::vector<AMGPreconditioner*>& set, auto&& f) {
            ParallelFor(set.size(), [&](size_t i) { f(*set[i]); });
        };
        for (auto* p : all) p->ready_ = false;
        for (auto* p : all) p->BuildBegin();
        std::vector<AMGPreconditioner*> active;
        for (auto* p : all) if (p->max_levels_ > 1 && p->levels_[0].ndof > p->min_coarse_) active.push_back(p);
        const size_t grow = active.size();
        ParallelFor(grow + (side ? 1 : 0), [&](size_t i) { if (i < grow) active[i]->GrowBlocks(active[i]->levels_[0]); else side(); });
        for (int l = 0; !active.empty(); l++) {
            for (auto* p : active) p->BuildStrength(l);
            together(active, [l](AMGPreconditioner& p) { p.BuildCoarsen(l); });
            std::vector<AMGPreconditioner*> next;
            for (auto* p : active)
                if (p->BuildNextLevel(l) && l + 1 < p->max_levels_ - 1 && p->levels_[l + 1].ndof > p->min_coarse_) next.push_back(p);
            active.swap(next);
        }
        }
        for (auto* p : all) p->BuildFinish();
        for (auto* p : all) p->ready_ = true;
    }

private:
    struct BuildState { CSRGraph S; std::vector<int> cf, ranks; std::vector<double> priorities; std::vector<char> alone; } build_;

    bool ready_ = false;

    void RequireReady() const {
        if (!ready_) throw std::runtime_error("AMG requires successful setup before application");
    }

    void BuildBegin() {
        CheckedAMSHeight(mat_->Height());
        CheckAMSShape("AMGPreconditioner", *mat_, freedofs_.get());
        ValidateAMSMatrix(*mat_, freedofs_.get());
        levels_.clear();
        setup_workers_ = 0;
        // Level 0: finest level
        Level lev0;

        // If freedofs provided, create a modified matrix with identity rows
        // for constrained DOFs (standard AMG treatment of Dirichlet BC).
        // The original NGSolve matrix has full stiffness for all DOFs.
        if (freedofs_) {
            lev0.A = CreateBCModifiedMatrix(*mat_, *freedofs_);
        } else {
            lev0.A = mat_;
        }
        lev0.ndof = lev0.A->Height();
        ComputeL1Norms(*lev0.A, lev0.l1_norms);
        AllocWorkVectors(lev0);
        levels_.push_back(std::move(lev0));

        auto& ranks=build_.ranks; ranks=pmis_rank_;
        // Rank-derived priorities are exact and portable across standard libraries;
        // std::uniform_real_distribution output is implementation-defined.
        if (!ranks.empty() && int(ranks.size()) != levels_.front().ndof)
            throw std::invalid_argument("PMIS rank size does not match the AMG level");
        auto& priorities=build_.priorities; priorities.assign(ranks.size(),0.0);
        for (size_t r=0; r<priorities.size(); ++r)
            priorities[r]=(double(r)+0.5)/double(priorities.size());
        coarse_ids_.clear();
        line_blocks_.clear();
        line_id_.clear();
        line_profile_.fill(0.0);
        banded_lines_=0;
    }

    void BuildStrength(int l) {
            auto& cur = levels_[l]; auto& S = build_.S;
            auto t_phase = std::chrono::steady_clock::now();
            S = ComputeStrength(*cur.A, theta_);
            constexpr double row_sum_limit = 0.9; // Diagonally dominant rows stay on this level.
            auto& alone = build_.alone; alone.assign(cur.ndof, 0);
            ParallelFor(cur.ndof, [&](size_t i) { auto c = cur.A->GetRowIndices(i); auto v = cur.A->GetRowValues(i); double sum = 0, d = 0;
                for (int j = 0; j < c.Size(); j++) { sum += v[j]; if (c[j] == int(i)) d = v[j]; } alone[i] = std::abs(sum) > row_sum_limit * std::abs(d); });
            setup_phase_s_[0] += std::chrono::duration<double>(std::chrono::steady_clock::now() - t_phase).count();
    }

    // serial, called for several hierarchies at the same time
    void BuildCoarsen(int l) {
            auto& cur = levels_[l]; auto& S = build_.S; auto& cf_marker = build_.cf; auto& ranks = build_.ranks; auto& priorities = build_.priorities;
            auto t_phase = std::chrono::steady_clock::now();
            const auto& alone = build_.alone;
            CSRGraph K; K.n = S.n; K.row_ptr.assign(1, 0); K.col_idx.reserve(S.col_idx.size());
            for (int i = 0; i < cur.ndof; i++) { if (!alone[i]) for (int q = S.row_ptr[i]; q < S.row_ptr[i + 1]; q++) if (!alone[S.col_idx[q]]) K.col_idx.push_back(S.col_idx[q]); K.row_ptr.push_back(int(K.col_idx.size())); }
            S = std::move(K);
            // 2. PMIS coarsening
            cf_marker = CoarsenPMIS(S,ranks,priorities);
            std::vector<char> used(cur.ndof, 0);
            for (int c : S.col_idx) used[c] = 1;
            for (int i = 0; i < cur.ndof; i++) if (!used[i] && S.row_ptr[i] == S.row_ptr[i + 1]) cf_marker[i] = 0;
            setup_phase_s_[1] += std::chrono::duration<double>(std::chrono::steady_clock::now() - t_phase).count();
    }

    bool BuildNextLevel(int l) {
            auto& cur = levels_[l]; auto& S = build_.S; auto& cf_marker = build_.cf; auto& ranks = build_.ranks;
            auto t_phase = std::chrono::steady_clock::now();
            auto phase = [&](int k) { auto now = std::chrono::steady_clock::now(); setup_phase_s_[k] += std::chrono::duration<double>(now - t_phase).count(); t_phase = now; };
            // Count C-points
            int nc = 0;
            for (int i = 0; i < cur.ndof; i++)
                if (cf_marker[i] == 1) nc++;

            // Lean coarse levels: once coarsening stalls on a small level, solve it
            // directly instead of stacking levels that barely shrink.
            if (stall_ratio_ > 0 && cur.ndof <= min_coarse_ * 10 && nc > stall_ratio_ * cur.ndof)
                return false;
            constexpr double max_coarse_fraction = 0.9; // Stop when coarsening removes fewer than one in ten rows.
            if (nc > max_coarse_fraction * cur.ndof)
                return false;

            if (nc == 0 || nc >= cur.ndof) {
                if (print_level_ > 0) {
                    long long total_strong = 0;
                    int empty_rows = 0;
                    for (int i = 0; i < cur.ndof; i++) {
                        int ns = S.NumNeighbors(i);
                        total_strong += ns;
                        if (ns == 0) empty_rows++;
                    }
                    std::cout << "  AMGPreconditioner level " << l << " coarsening stopped: nc="
                              << nc << "/" << cur.ndof
                              << " strength_nnz=" << total_strong
                              << " empty=" << empty_rows << std::flush;
                }
                return false;
            }

            if (print_level_ > 0) {
                std::cout << "  AMGPreconditioner level " << l << ": " << cur.ndof
                          << " -> " << nc << " (ratio "
                          << (double)nc / cur.ndof << ")" << std::endl;
            }

            // 3. Build interpolation
            auto P = BuildExtendedInterp(*cur.A, S, cf_marker, nc);
            phase(2);
            if (!P) return false;

            cur.P = P;
            cur.Pt = dynamic_pointer_cast<SparseMatrix<double>>(P->CreateTranspose(true));
            phase(3);

            // 4. Galerkin coarse matrix: A_c = P^T * A * P
            Level next_lev;
            next_lev.A = native_galerkin_ ? GalerkinProduct(*cur.Pt, *cur.A, *P)
                                          : CompactRestrict(*cur.A,*P,*cur.Pt);
            phase(4);
            if (!next_lev.A) return false;

            if (!ranks.empty()) {
                std::vector<int> next;
                for (int i=0; i<cur.ndof; ++i)
                    if (cf_marker[i]==1) next.push_back(ranks[i]);
                ranks=std::move(next);
                auto sorted=ranks;
                std::sort(sorted.begin(),sorted.end());
                coarse_ids_.push_back(std::move(sorted));
            }
            BuildLevelBlocks(cur);
            next_lev.ndof = nc;
            std::vector<int> id(cur.ndof, -1); int c = 0;
            for (int i = 0; i < cur.ndof; i++) if (cf_marker[i] == 1) id[i] = c++;
            next_lev.order.resize(cur.order.size());
            for (size_t b = 0; b < cur.order.size(); b++) for (int i : cur.order[b]) if (id[i] >= 0) next_lev.order[b].push_back(id[i]);
            ValidateAMSMatrix(*next_lev.A);
            ComputeL1Norms(*next_lev.A, next_lev.l1_norms);
            AllocWorkVectors(next_lev);
            phase(5);
            levels_.push_back(std::move(next_lev));
            return true;
    }

    void BuildFinish() {
        build_ = BuildState();
        // Factorization remains outside the internally owned parallel region.
        // Coarsest level: direct solver
        auto& coarsest = levels_.back();
        auto t_factor = std::chrono::steady_clock::now();
        if (coarsest.ndof <= min_coarse_ * 10) FactorCoarsest();
        if (line_topology_ && levels_.size() > 1) BuildLines();
        // else: just use smoother at coarsest level too
        setup_phase_s_[6] += std::chrono::duration<double>(std::chrono::steady_clock::now() - t_factor).count();

        MirrorLevels();
        if (print_level_ > 0)
            std::cout << "\n  AMGPreconditioner: " << levels_.size() << " levels, coarsest = "
                      << levels_.back().ndof << " DOFs" << std::endl;
    }

public:
    /// Refresh the hierarchy for new values on the same sparsity pattern.
    /// Keeps the coarsening and the interpolation operators of the last
    /// Setup() ("frozen interpolation") and recomputes only the Galerkin
    /// coarse matrices P^T A P, the l1 smoother norms and the coarsest
    /// factorization. Falls back to Setup() when there is no hierarchy yet.
    /// When the new matrix has the sparsity pattern of the previous one, the
    /// level matrices are refreshed in place: the coarse patterns are those of
    /// the previous products, so only the numeric Galerkin phase runs.
    void Refresh(shared_ptr<SparseMatrix<double>> mat) {
        if (mat->Height() != mat_->Height() || mat->Width() != mat_->Width())
            throw std::invalid_argument("AMGPreconditioner::Refresh: matrix dimension changed");
        if (!ready_) { mat_ = mat; Setup(); return; }
        ready_ = false;
        {
#ifndef RADIA_AMS_SERIAL_AMS_SETUP
        ngcore::RegionTaskManager tasks;
#endif
        ValidateAMSMatrix(*mat, freedofs_.get());
        auto& fine = levels_[0];
        // fine.A carries the previous matrix pattern (a BC-modified copy or
        // the previous matrix itself).
        bool in_place = SameSparsityPattern(*mat, *fine.A);
        mat_ = mat;
        if (!freedofs_) fine.A = mat_;
        else if (in_place) FillBCModifiedValues(*mat_, *freedofs_, *fine.A);
        else fine.A = CreateBCModifiedMatrix(*mat_, *freedofs_);
        ComputeL1Norms(*fine.A, fine.l1_norms);
        if (!fine.gs.empty()) BuildLevelBlocks(fine);
        for (size_t l = 0; l + 1 < levels_.size(); l++) {
            auto& cur = levels_[l];
            if (!cur.P || !cur.Pt)
                throw std::runtime_error("AMGPreconditioner::Refresh: level without interpolation");
            auto& next = levels_[l + 1];
            in_place = in_place && GalerkinProductOnPattern(*cur.Pt, *cur.A, *cur.P, *next.A);
            if (!in_place) {
                auto coarse = native_galerkin_ ? GalerkinProduct(*cur.Pt, *cur.A, *cur.P)
                    : CompactRestrict(*cur.A,*cur.P,*cur.Pt);
                if (!coarse || coarse->Height() != next.ndof)
                    throw std::runtime_error("AMGPreconditioner::Refresh: Galerkin product changed size");
                next.A = coarse;
            } else {
                in_place_products_++;
            }
            ValidateAMSMatrix(*next.A);
            ComputeL1Norms(*next.A, next.l1_norms);
            if (!next.gs.empty()) BuildLevelBlocks(next);
        }
        }
        if (HasCoarseSolve(levels_.back())) FactorCoarsest();
        MirrorLevels();
        ready_ = true;
        refresh_count_++;
    }

    /// Refresh after the values of the level-0 matrix changed in place, only in
    /// the flagged rows (the same matrix object, no Dirichlet copy): each
    /// level recomputes only the Galerkin rows, l1 norms and float mirrors its
    /// changed fine rows reach; the coarsest factorization is redone when its
    /// matrix changed. Row by row identical to a full Refresh. Returns false
    /// (nothing done) when this does not apply; the caller then uses Refresh.
    bool RefreshRows(shared_ptr<SparseMatrix<double>> mat, const std::vector<char>& changed) {
        if (!ready_ || freedofs_ || mat != mat_ || levels_[0].A != mat_
            || changed.size() != size_t(mat_->Height()))
            return false;
        ready_ = false;
        bool coarsest_changed = false;
        {
#ifndef RADIA_AMS_SERIAL_AMS_SETUP
        ngcore::RegionTaskManager tasks;
#endif
        std::vector<char> flags = changed;
        for (size_t l = 0; l < levels_.size(); l++) {
            auto& lev = levels_[l];
            const auto rows = FlaggedRows(flags);
            ValidateAMSMatrix(*lev.A);
            RefreshRowNorms(lev, rows);
            if (!rows.empty() && !lev.gs.empty()) BuildLevelBlocks(lev);
            if (l + 1 == levels_.size()) { coarsest_changed = !rows.empty(); break; }
            if (!lev.P || !lev.Pt)
                throw std::runtime_error("AMGPreconditioner::RefreshRows: level without interpolation");
            auto next_flags = AffectedGalerkinRows(*lev.Pt, flags);
            const auto next_rows = FlaggedRows(next_flags);
            if (!GalerkinProductOnPatternRows(*lev.Pt, *lev.A, *lev.P, *levels_[l + 1].A,
                                              next_rows.data(), next_rows.size()))
                throw std::runtime_error("AMGPreconditioner::RefreshRows: contribution outside the coarse pattern");
            in_place_products_++;
            flags = std::move(next_flags);
        }
        }
        if (HasCoarseSolve(levels_.back()) && coarsest_changed) FactorCoarsest();
        ready_ = true;
        refresh_count_++;
        return true;
    }

    int RefreshCount() const { return refresh_count_; }
    /// Build coarse matrices with the native symbolic + numeric Galerkin product
    /// instead of SparseMatrix::Restrict (same matrices up to summation order).
    void SetNativeGalerkin(bool on) { native_galerkin_ = on; }
    // Only a caller with a known constant nullspace may request gauge fixing.
    void SetConstantNullspace(bool on) { constant_nullspace_ = on; }
    /// V-cycle residuals read float32 mirrors of the level matrices (set before Setup).
    void SetMixedPrecision(bool on) { mixed_precision_ = on; }
    /// Lean coarse levels (set before Setup): stop coarsening on a level of at
    /// most 10 * min_coarse rows once a step keeps more than stall_ratio of its
    /// rows, and solve a coarsest level of at most dense_max rows with a dense
    /// inverse (one parallel product for both right-hand sides of DualMult).
    // Auxiliary Galerkin operators can have a kernel even with nonzero diagonals.
    using NodalEdges = std::vector<std::vector<int>>;
    void SetLineTopology(shared_ptr<const NodalEdges> edges) { line_topology_ = std::move(edges); }
    void SetPMISRank(const std::vector<int>& rank) { pmis_rank_=rank; }
    /// Diagnostic line-construction controls (defaults keep the 256-node cap and
    /// input-order ties). Rank ties order exactly equal link strengths by the
    /// PMIS node ranks of their endpoints, independent of the input numbering.
    static constexpr int kLineCapacity = 1024;
    void SetLineMaxLength(int length) {
        if (length < 16 || length > kLineCapacity)
            throw std::invalid_argument("line max length must be in [16, 1024]");
        line_max_ = length;
    }
    /// Shortest merged line kept as a block (default 16). A thin layer resolved by
    /// n cells gives lines of about n+1 nodes, so 16 leaves layers under 15 cells on
    /// point Jacobi. The 50 % coverage rule still applies.
    void SetLineMinLength(int length) {
        if (length < 4 || length > kLineCapacity)
            throw std::invalid_argument("line min length must be in [4, 1024]");
        line_min_ = length;
    }
    void SetLineRankTies(bool enabled) { line_rank_ties_ = enabled; }
    const auto& CoarsePriorityIds() const { return coarse_ids_; }
    int LineBlocks() const { return int(line_blocks_.size()); }
    auto LineProfile() const { return line_profile_; }
    int BandedLineBlocks() const { return banded_lines_; }
    std::vector<std::vector<int>> LinePartitions() const {
        std::vector<std::vector<int>> result;
        for (const auto& block : line_blocks_) result.push_back(block.nodes);
        return result;
    }

    // Diagnostic hook for checking the same factor and apply kernels as the smoother.
    static auto ProbeTridiagonalLine(const std::vector<double>& diag,
                                    const std::vector<double>& off,
                                    const std::vector<double>& rhs) {
        const size_t n=diag.size();
        if (n == 0 || n > size_t(kLineCapacity) || off.size()!=n || rhs.size()!=n || off.front()!=0)
            throw std::invalid_argument("invalid tridiagonal diagnostic dimensions");
        Matrix<double> matrix(n,n);
        matrix=0.0;
        for (size_t i=0; i<n; ++i) {
            matrix(i,i)=diag[i];
            if (i) matrix(i-1,i)=matrix(i,i-1)=off[i];
        }
        auto inverse=SemidefiniteInverse(matrix);
        std::vector<double> dense(n);
        for (size_t i=0; i<n; ++i)
            for (size_t j=0; j<n; ++j) dense[i]+=inverse[i*n+j]*rhs[j];
        LineBlock block;
        const bool banded=FactorPositiveLine(diag,off,block);
        auto solution=banded ? rhs : dense;
        if (banded) SolvePositiveLine(block,solution.data());
        return std::make_tuple(banded,std::move(solution),std::move(dense));
    }

    void SetCoarsePseudoinverse(int max_rows) { coarse_pseudoinverse_max_ = max_rows; }

    void SetPairedDenseCoarseMaximum(int maximum) { paired_dense_coarse_max_ = maximum; }

    void SetLeanCoarse(double stall_ratio, int dense_max) {
        stall_ratio_ = stall_ratio;
        dense_coarse_max_ = dense_max;
    }
    /// Accumulated Setup phases: strength, coarsening, interpolation,
    /// transpose, Galerkin, l1 norms + work vectors, coarsest factorization.
    const std::array<double, 7>& SetupPhases() const { return setup_phase_s_; }
    /// Galerkin coarse matrices refreshed numerically on their existing pattern.
    int InPlaceProductCount() const { return in_place_products_; }

    // BaseMatrix interface
    int VHeight() const override { return mat_->Height(); }
    int VWidth() const override { return mat_->Width(); }
    bool IsComplex() const override { return false; }

    VecFormat RowFormat() const override { return mat_->RowFormat(); }
    VecFormat ColFormat() const override { return mat_->ColFormat(); }
    AutoVector CreateRowVector() const override { return mat_->CreateRowVector(); }
    AutoVector CreateColVector() const override { return mat_->CreateColVector(); }

    void Mult(const BaseVector& b, BaseVector& x) const override {
        RequireReady();
        x = 0;
        VCycle(0, b, x);

        // Zero constrained DOFs in output
        if (freedofs_) {
            auto fv = x.FVDouble();
            int n = (int)fv.Size();
            ParallelFor(n, [&](size_t i) {
                if (!freedofs_->Test(i))
                    fv[i] = 0;
            });
        }
    }

    void MultTrans(const BaseVector& b, BaseVector& x) const override {
        Mult(b, x);  // The V-cycle is symmetric.
    }

    /// Dual Mult: apply AMG V-cycle to two RHS simultaneously with fused SpMV.
    /// Every SpMV at every level loads matrix rows once for both RHS (halves bandwidth).
    /// Used by ComplexAMSPreconditioner for fused Re/Im processing.
    void DualMult(const BaseVector& b1, BaseVector& x1,
                  const BaseVector& b2, BaseVector& x2) const {
        RequireReady();
        // Every level's first pre-smoothing sweep (or the coarsest direct
        // solve) assigns x, so the cycle needs no zeroed start.
        if (num_smooth_ < 1) { x1 = 0; x2 = 0; }
        DualVCycle(0, b1, x1, b2, x2);

        if (freedofs_) {
            auto fv1 = x1.FVDouble();
            auto fv2 = x2.FVDouble();
            int n = (int)fv1.Size();
            ParallelFor(n, [&](size_t i) {
                if (!freedofs_->Test(i)) {
                    fv1[i] = 0;
                    fv2[i] = 0;
                }
            });
        }
    }

    int NumLevels() const { return (int)levels_.size(); }

    // Read-only numeric snapshot for explicit accelerator adapters. Setup,
    // coarsening and Galerkin assembly remain owned by this implementation.
    template <class Visitor> void VisitAcceleratorLevels(Visitor&& visit) const {
        RequireReady();
        if (line_topology_)
            throw std::runtime_error("AMS accelerator snapshot does not support CPU line smoothing");
        if (mixed_precision_)
            throw std::runtime_error("AMS accelerator snapshot requires FP64 levels");
        for (size_t i = 0; i < levels_.size(); ++i) {
            const auto& l = levels_[i];
            visit(i, *l.A, l.P.get(), l.Pt.get(), l.l1_norms,
                  l.inv.get(), l.dense_inv, num_smooth_);
        }
    }

    /// Per level of the dual V-cycle: {rows, nonzeros, seconds spent on the
    /// level itself (recursion excluded), coarsest solve: 0 none, 1 sparse, 2 dense}.
    std::vector<std::array<double, 4>> DualLevelProfile() const {
        std::vector<std::array<double, 4>> out;
        for (size_t l = 0; l < levels_.size(); l++)
            out.push_back({double(levels_[l].ndof), double(levels_[l].A->NZE()),
                           l < dual_level_s_.size() ? dual_level_s_[l] : 0.0,
                           !levels_[l].dense_inv.empty() ? 2.0 : (levels_[l].inv ? 1.0 : 0.0)});
        return out;
    }
    int SetupWorkers() const { return setup_workers_; }

private:
    mutable int setup_workers_ = 0;
    mutable std::vector<double> dual_level_s_;
    double stall_ratio_ = 0.0;   // 0: coarsen down to min_coarse (default)
    std::vector<int> pmis_rank_;
    std::vector<std::vector<int>> coarse_ids_;
    shared_ptr<const NodalEdges> line_topology_;
    struct LineBlock {
        std::vector<int> nodes;
        std::vector<double> inverse;
        std::vector<double> pivots, lower;
    };
    std::vector<LineBlock> line_blocks_;
    std::vector<int> line_id_;
    double line_weight_ = 0.5;
    int line_max_ = 256;
    int line_min_ = 16;
    bool line_rank_ties_ = false;
    std::array<double,4> line_profile_{};
    int banded_lines_ = 0;
    bool constant_nullspace_ = false;
    int coarse_pseudoinverse_max_ = 0;
    int paired_dense_coarse_max_ = 0;
    int dense_coarse_max_ = 0;   // 0: sparse Cholesky on the coarsest level (default)
    int refresh_count_ = 0;
    bool native_galerkin_ = false;
    bool mixed_precision_ = false;
    std::array<double, 7> setup_phase_s_{};
    int in_place_products_ = 0;
    // =====================================================================
    // Level data
    // =====================================================================
    struct Level {
        shared_ptr<SparseMatrix<double>> A;
        shared_ptr<SparseMatrix<double>> P;   // Prolongation to this level
        shared_ptr<SparseMatrix<double>> Pt;  // P^T (restriction)
        shared_ptr<BaseMatrix> inv;           // Direct solver (coarsest only)
        int ndof = 0;
        std::vector<double> l1_norms;
        struct GSBlock { std::vector<int> row, col; std::vector<size_t> in, mid, off; std::vector<double> val, d, dinv; mutable std::vector<double> z1, z2; };   // [in,mid) earlier rows, [mid,off) later rows, then other blocks
        std::vector<std::vector<int>> order;   // rows of each block, in sweep order
        std::vector<GSBlock> gs;
        std::vector<float> values_f;  // float32 mirror of A (mixed precision only)
        std::vector<double> dense_inv;  // row-major inverse of A (lean coarsest level only)

        // Work vectors (mutable for const Mult)
        mutable std::unique_ptr<VVector<double>> residual;
        mutable std::unique_ptr<VVector<double>> tmp;
        mutable std::unique_ptr<VVector<double>> correction;

        // Dual work vectors for fused Re/Im (DualMult)
        mutable std::unique_ptr<VVector<double>> residual2;
        mutable std::unique_ptr<VVector<double>> tmp2;
        mutable std::unique_ptr<VVector<double>> correction2;
    };

    shared_ptr<SparseMatrix<double>> mat_;
    shared_ptr<BitArray> freedofs_;
    double theta_;
    int max_levels_;
    int min_coarse_;
    int num_smooth_;
    int print_level_;
    std::vector<Level> levels_;

    void AllocWorkVectors(Level& lev) {
        lev.residual = std::make_unique<VVector<double>>(lev.ndof);
        lev.tmp = std::make_unique<VVector<double>>(lev.ndof);
        lev.correction = std::make_unique<VVector<double>>(lev.ndof);
        lev.residual2 = std::make_unique<VVector<double>>(lev.ndof);
        lev.tmp2 = std::make_unique<VVector<double>>(lev.ndof);
        lev.correction2 = std::make_unique<VVector<double>>(lev.ndof);
    }

    /// Create a copy of A with identity rows for constrained DOFs.
    /// Standard AMG treatment of Dirichlet BC: constrained DOFs are decoupled.
    shared_ptr<SparseMatrix<double>> CreateBCModifiedMatrix(
        const SparseMatrix<double>& A, const BitArray& freedofs) const
    {
        int n = A.Height();

        // Copy sparsity structure (same nnz per row)
        Array<int> cnt(n);
        for (int i = 0; i < n; i++)
            cnt[i] = A.GetRowIndices(i).Size();

        auto B = make_shared<SparseMatrix<double>>(cnt, A.Width());

        ParallelFor(n, [&](size_t i) {
            auto src_cols = A.GetRowIndices(i);
            auto src_vals = A.GetRowValues(i);
            auto dst_cols = B->GetRowIndices(i);
            auto dst_vals = B->GetRowValues(i);

            for (int j = 0; j < src_cols.Size(); j++) {
                dst_cols[j] = src_cols[j];

                if (!freedofs.Test(i)) {
                    // Constrained row: identity
                    dst_vals[j] = (src_cols[j] == (int)i) ? 1.0 : 0.0;
                } else if (!freedofs.Test(src_cols[j])) {
                    // Free row, but column is constrained: zero coupling
                    dst_vals[j] = 0.0;
                } else {
                    // Free row, free column: keep original
                    dst_vals[j] = src_vals[j];
                }
            }
        });

        return B;
    }

    // =====================================================================
    // Strength of Connection
    // =====================================================================
    CSRGraph ComputeStrength(const SparseMatrix<double>& A, double theta) const {
        int n = A.Height();
        CSRGraph S;
        S.n = n;
        S.row_ptr.resize(size_t(n) + 1);

        // Pass 1: count strong connections per row
        // Standard AMG strength for M-matrices / HCurl systems:
        //   For each row i, find max negative off-diagonal: max_neg = max_{j!=i}(-a_ij)
        //   Strong connection: -a_ij >= theta * max_neg
        //   If no negative off-diagonals (rare), fallback to absolute value criterion.
        std::vector<int> row_count(n, 0);
        std::vector<int> workers(ngcore::TaskManager::GetNumThreads(), 0);

        ParallelForRange(n, [&](IntRange range) {
            if (range.Size()) workers[ngcore::TaskManager::GetThreadId()] = 1;
            for (auto i : range) {
            auto cols = A.GetRowIndices(i);
            auto vals = A.GetRowValues(i);

            // Find max negative off-diagonal (standard AMG)
            double max_neg = 0;
            double max_abs = 0;
            for (int j = 0; j < cols.Size(); j++) {
                if (cols[j] != (int)i) {
                    double v = vals[j];
                    if (-v > max_neg) max_neg = -v;  // -a_ij for negative entries
                    double av = std::abs(v);
                    if (av > max_abs) max_abs = av;
                }
            }

            // Use max_neg for M-matrices; fallback to max_abs if all positive
            double ref = (max_neg > 0) ? max_neg : max_abs;
            double threshold = theta * ref;

            int cnt = 0;
            for (int j = 0; j < cols.Size(); j++) {
                if (cols[j] != (int)i) {
                    // Strong if -a_ij >= threshold (neg entries) OR |a_ij| >= threshold (general)
                    bool strong = (max_neg > 0) ? (-vals[j] >= threshold) : (std::abs(vals[j]) >= threshold);
                    if (strong) cnt++;
                }
            }
            row_count[i] = cnt;
            }
        });
        setup_workers_ = std::max(setup_workers_,
            (int)std::count(workers.begin(), workers.end(), 1));

        // Build row_ptr
        S.row_ptr[0] = 0;
        for (int i = 0; i < n; i++) {
            if (row_count[i] > std::numeric_limits<int>::max() - S.row_ptr[i])
                throw std::overflow_error("AMG strength graph exceeds the CSR offset limit");
            S.row_ptr[i + 1] = S.row_ptr[i] + row_count[i];
        }

        // Pass 2: fill col_idx
        S.col_idx.resize(S.row_ptr[n]);

        ParallelFor(n, [&](size_t i) {
            auto cols = A.GetRowIndices(i);
            auto vals = A.GetRowValues(i);

            double max_neg = 0;
            double max_abs = 0;
            for (int j = 0; j < cols.Size(); j++) {
                if (cols[j] != (int)i) {
                    double v = vals[j];
                    if (-v > max_neg) max_neg = -v;
                    double av = std::abs(v);
                    if (av > max_abs) max_abs = av;
                }
            }
            double ref = (max_neg > 0) ? max_neg : max_abs;
            double threshold = theta * ref;

            int pos = S.row_ptr[i];
            for (int j = 0; j < cols.Size(); j++) {
                if (cols[j] != (int)i) {
                    bool strong = (max_neg > 0) ? (-vals[j] >= threshold) : (std::abs(vals[j]) >= threshold);
                    if (strong)
                        S.col_idx[pos++] = cols[j];
                }
            }
        });

        return S;
    }

    // =====================================================================
    // PMIS Coarsening (Parallel Maximal Independent Set)
    // =====================================================================
    // Returns cf_marker: 1 = C-point, 0 = F-point
    std::vector<int> CoarsenPMIS(const CSRGraph& S,const std::vector<int>& ranks,
                                 const std::vector<double>& priorities) const {
        int n = S.n;
        std::vector<int> cf(n, -1);  // -1 = undecided

        // Compute S^T (transpose strength graph) for measure
        CSRGraph St = TransposeGraph(S);

        // Measure = |S^T_i| (number of vertices that strongly depend on i)
        // Plus random tiebreak in [0, 1)
        std::vector<double> measure(n);
        std::mt19937 rng(42);  // Deterministic
        std::uniform_real_distribution<double> dist(0.0, 1.0);

        for (int i = 0; i < n; i++) {
            measure[i] = (double)St.NumNeighbors(i) +
                         (ranks.empty() ? dist(rng) : priorities[ranks[i]]);
        }

        std::vector<int> scan;
        if (!ranks.empty()) {
            scan.resize(n);
            for (int i=0; i<n; ++i) scan[i]=i;
            std::sort(scan.begin(),scan.end(),[&](int a,int b){return ranks[a]<ranks[b];});
        }

        // PMIS iterations
        for (int iter = 0; iter < 100; iter++) {
            bool changed = false;

            // Phase 1: Mark new C-points (local maxima among undecided)
            std::vector<int> new_c;
            for (int pos=0; pos<n; ++pos) {
                const int i=scan.empty() ? pos : scan[pos];
                if (cf[i] != -1) continue;  // already decided

                bool is_max = true;
                for (const int* p = S.NeighborBegin(i); p != S.NeighborEnd(i); ++p) {
                    int j = *p;
                    if (cf[j] == -1 && measure[j] > measure[i]) {
                        is_max = false;
                        break;
                    }
                }
                // Also check transpose neighbors
                if (is_max) {
                    for (const int* p = St.NeighborBegin(i); p != St.NeighborEnd(i); ++p) {
                        int j = *p;
                        if (cf[j] == -1 && measure[j] > measure[i]) {
                            is_max = false;
                            break;
                        }
                    }
                }

                if (is_max) {
                    cf[i] = 1;  // Mark C-point immediately
                    new_c.push_back(i);
                    changed = true;
                }
            }

            // Phase 2: Mark new F-points (undecided neighbors of C-points)
            for (int i : new_c) {
                for (const int* p = S.NeighborBegin(i); p != S.NeighborEnd(i); ++p) {
                    if (cf[*p] == -1) {
                        cf[*p] = 0;  // F-point
                        changed = true;
                    }
                }
                for (const int* p = St.NeighborBegin(i); p != St.NeighborEnd(i); ++p) {
                    if (cf[*p] == -1) {
                        cf[*p] = 0;  // F-point
                        changed = true;
                    }
                }
            }

            if (!changed) break;
        }

        // Any remaining undecided → C-point
        for (int i = 0; i < n; i++)
            if (cf[i] == -1) cf[i] = 1;

        return cf;
    }

    /// Transpose a CSR graph
    CSRGraph TransposeGraph(const CSRGraph& G) const {
        int n = G.n;
        CSRGraph Gt;
        Gt.n = n;
        Gt.row_ptr.resize(size_t(n) + 1, 0);

        // Count entries per row in transpose
        for (int i = 0; i < n; i++)
            for (const int* p = G.NeighborBegin(i); p != G.NeighborEnd(i); ++p)
                Gt.row_ptr[*p + 1]++;

        // Prefix sum
        for (int i = 0; i < n; i++)
            Gt.row_ptr[i + 1] += Gt.row_ptr[i];

        // Fill
        Gt.col_idx.resize(Gt.row_ptr[n]);
        std::vector<int> pos(n, 0);
        for (int i = 0; i < n; i++)
            for (const int* p = G.NeighborBegin(i); p != G.NeighborEnd(i); ++p) {
                int j = *p;
                Gt.col_idx[Gt.row_ptr[j] + pos[j]] = i;
                pos[j]++;
            }

        return Gt;
    }

    // =====================================================================
    // Extended+i interpolation
    // =====================================================================

    // Extended+i interpolation (doi:10.1002/nla.559), at most 4 entries per row, row sum kept.
    shared_ptr<SparseMatrix<double>> BuildExtendedInterp(const SparseMatrix<double>& A, const CSRGraph& S,
                                                         const std::vector<int>& cf, int nc) const {
        constexpr int K = 4;
        const int n = A.Height();
        std::vector<int> coarse(n, -1), pc(size_t(n) * K), cnt(n, 0); std::vector<double> pv(size_t(n) * K), diag(n, 0.0);
        for (int i = 0, c = 0; i < n; i++) if (cf[i] == 1) coarse[i] = c++;
        std::vector<char> strong(A.NZE(), 0);
        ParallelFor(n, [&](size_t i) {
            auto cols = A.GetRowIndices(i); auto vals = A.GetRowValues(i); size_t base = A.First(i); int k = S.row_ptr[i];
            for (int j = 0; j < cols.Size(); j++) {
                if (cols[j] == int(i)) diag[i] = vals[j];
                if (k < S.row_ptr[i + 1] && S.col_idx[k] == cols[j]) { strong[base + j] = 1; k++; }   // same order as the row
            }
        });
        ParallelForRange(n, [&](IntRange range) {
            static thread_local std::vector<int> pos, cand;
            static thread_local std::vector<double> w;
            pos.resize(n, -1);
            struct ResetMarks {
                std::vector<int>& pos;
                const std::vector<int>& cand;
                int exceptions = std::uncaught_exceptions();
                ~ResetMarks() {
                    if (std::uncaught_exceptions() > exceptions)
                        for (int c : cand) pos[c] = -1;
                }
            } reset{pos, cand};
            for (auto ii : range) {
                const int i = int(ii);
                if (cf[i] == 1) { cnt[i] = 1; pc[size_t(i) * K] = coarse[i]; pv[size_t(i) * K] = 1.0; continue; }
                auto cols = A.GetRowIndices(i); auto vals = A.GetRowValues(i); const size_t base = A.First(i);
                cand.clear();
                auto add = [&](int c) { if (pos[c] < 0) { cand.push_back(c); pos[c] = int(cand.size() - 1); } };
                for (int j = 0; j < cols.Size(); j++) if (strong[base + j]) {
                    const int k = cols[j];
                    if (cf[k] == 1) add(k);
                    else for (int q = S.row_ptr[k]; q < S.row_ptr[k + 1]; q++) if (cf[S.col_idx[q]] == 1) add(S.col_idx[q]);
                }
                if (cand.empty()) continue;   // smoother only
                w.assign(cand.size(), 0.0); double d = diag[i];
                for (int j = 0; j < cols.Size(); j++) {
                    const int k = cols[j]; if (k == i) continue;
                    if (pos[k] >= 0) { w[pos[k]] += vals[j]; continue; }
                    if (!strong[base + j] || cf[k] == 1) { d += vals[j]; continue; }
                    auto kc = A.GetRowIndices(k); auto kv = A.GetRowValues(k); const double sg = diag[k] < 0 ? -1.0 : 1.0; double sum = 0;
                    for (int q = 0; q < kc.Size(); q++) if (kv[q] * sg < 0 && (kc[q] == i || pos[kc[q]] >= 0)) sum += kv[q];
                    if (sum == 0) { d += vals[j]; continue; }
                    const double f = vals[j] / sum;
                    for (int q = 0; q < kc.Size(); q++) if (kv[q] * sg < 0) {
                        if (kc[q] == i) d += f * kv[q]; else if (pos[kc[q]] >= 0) w[pos[kc[q]]] += f * kv[q];
                    }
                }
                double all = 0, kept = 0; int m = 0; const size_t o = size_t(i) * K;
                if (std::abs(d) > 1e-30) for (size_t c = 0; c < cand.size(); c++) {
                    const double v = -w[c] / d; all += v; if (v == 0) continue;
                    int at = m < K ? m : -1;
                    if (at < 0) { int lo = 0; for (int q = 1; q < K; q++) if (std::abs(pv[o + q]) < std::abs(pv[o + lo])) lo = q; if (std::abs(v) > std::abs(pv[o + lo])) at = lo; }
                    else m++;
                    if (at >= 0) { pv[o + at] = v; pc[o + at] = coarse[cand[c]]; }
                }
                double kept_abs = 0;
                for (int q = 0; q < m; q++) { kept += pv[o + q]; kept_abs += std::abs(pv[o + q]); }
                if (std::abs(kept) > std::sqrt(std::numeric_limits<double>::epsilon()) * kept_abs) for (int q = 0; q < m; q++) pv[o + q] *= all / kept;
                for (int a = 1; a < m; a++) for (int b = a; b > 0 && pc[o + b] < pc[o + b - 1]; b--) { std::swap(pc[o + b], pc[o + b - 1]); std::swap(pv[o + b], pv[o + b - 1]); }
                cnt[i] = m;
                for (int c : cand) pos[c] = -1;
            }
        });
        Array<int> rows(n);
        for (int i = 0; i < n; i++) rows[i] = cnt[i];   // rows left to the smoother stay empty
        auto P = make_shared<SparseMatrix<double>>(rows, nc);
        ParallelFor(n, [&](size_t i) {
            auto c = P->GetRowIndices(i); auto v = P->GetRowValues(i);
            for (int q = 0; q < cnt[i]; q++) { c[q] = pc[i * K + q]; v[q] = pv[i * K + q]; }
        });
        return P;
    }

    // Gauss-Seidel inside a block, old values across blocks, truncated l1 diagonal (doi:10.1137/100798806).
    // blocks grown over the matrix graph, balanced by nonzeros (serial)
    void GrowBlocks(Level& lev) const {
            const auto& A = *lev.A; const int n = A.Height();
            constexpr size_t target_blocks = 64; // Balance block sweeps by the number of stored entries.
            const size_t target = A.NZE() / target_blocks + 1; std::vector<char> used(n, 0); std::vector<int> queue; size_t have = 0;
            lev.order.assign(1, {});
            for (int s = 0; s < n; s++) {
                if (used[s]) continue;
                queue.assign(1, s); used[s] = 1;
                for (size_t h = 0; h < queue.size(); h++) {
                    const int v = queue[h];
                    if (have >= target) {
                        for (size_t k = h + 1; k < queue.size(); k++) used[queue[k]] = 0;
                        lev.order.emplace_back(); have = 0; queue.assign(1, v); h = 0;
                    }
                    lev.order.back().push_back(v); have += A.GetRowIndices(v).Size();
                    auto cols = A.GetRowIndices(v); auto vals = A.GetRowValues(v);
                    for (int j = 0; j < cols.Size(); j++) if (vals[j] != 0 && !used[cols[j]]) { used[cols[j]] = 1; queue.push_back(cols[j]); }
                }
            }
    }
    void BuildLevelBlocks(Level& lev) const {
        const auto& A = *lev.A; const int n = A.Height();
        if (A.NZE() < kSerialWork && lev.order.size() > 1) {   // small level: one block, solved by one thread
            for (size_t b = 1; b < lev.order.size(); b++) lev.order[0].insert(lev.order[0].end(), lev.order[b].begin(), lev.order[b].end());
            lev.order.resize(1);
        }
        std::vector<int> owner(n, -1), at(n, 0);
        for (size_t b = 0; b < lev.order.size(); b++) for (size_t h = 0; h < lev.order[b].size(); h++) { owner[lev.order[b][h]] = int(b); at[lev.order[b][h]] = int(h); }
        std::vector<Level::GSBlock> blocks(lev.order.size());
        ParallelFor(blocks.size(), [&](size_t b) {
            auto& g = blocks[b]; g.row = lev.order[b]; g.in.push_back(0);
            for (int i : g.row) {
                auto cols = A.GetRowIndices(i); auto vals = A.GetRowValues(i); double d = 0, o = 0;
                for (int k = 0; k < cols.Size(); k++) if (cols[k] == i) d = vals[k]; else if (vals[k] != 0 && owner[cols[k]] == int(b) && at[cols[k]] < at[i]) { g.col.push_back(cols[k]); g.val.push_back(vals[k]); }
                g.mid.push_back(g.col.size());
                for (int k = 0; k < cols.Size(); k++) if (vals[k] != 0 && owner[cols[k]] == int(b) && at[cols[k]] > at[i]) { g.col.push_back(cols[k]); g.val.push_back(vals[k]); }
                g.off.push_back(g.col.size());
                for (int k = 0; k < cols.Size(); k++) if (vals[k] != 0 && owner[cols[k]] != int(b)) { g.col.push_back(cols[k]); g.val.push_back(vals[k]); o += std::abs(vals[k]); }
                g.in.push_back(g.col.size());
                double l1 = d + 0.5 * o; if (l1 <= 4. / 3. * d) l1 = d;
                if (d <= 0) l1 = AMSNonpositiveRowNorm(vals);
                g.d.push_back(d); g.dinv.push_back(1.0 / SafeAMSSmootherNorm(l1));
            }
            g.z1.resize(g.row.size()); g.z2.resize(g.row.size());
        });
        lev.gs.swap(blocks);
    }
    // b - A x right after the forward sweep from zero: only the later rows and the other blocks are read
    void LevelResidualAfterForward(const Level& lev, const BaseVector& x1, BaseVector& r1, const BaseVector& x2, BaseVector& r2) const {
        const double* xr = x1.FVDouble().Data(); const double* xi = x2.FVDouble().Data(); double* rr = r1.FVDouble().Data(); double* ri = r2.FVDouble().Data();
        auto f = [&](size_t b) {
            const auto& g = lev.gs[b]; const int* col = g.col.data(); const double* val = g.val.data();
            for (size_t i = 0; i < g.row.size(); i++) {
                const int e = g.row[i]; double sr = g.z1[i] - g.d[i] * xr[e], si = g.z2[i] - g.d[i] * xi[e];
                for (size_t k = g.mid[i]; k < g.in[i + 1]; k++) { sr -= val[k] * xr[col[k]]; si -= val[k] * xi[col[k]]; }
                rr[e] = sr; ri[e] = si;
            }
        };
        if (lev.gs.size() == 1) f(0); else ngcore::ParallelFor(ngcore::T_Range<size_t>(0, lev.gs.size()), f, int(lev.gs.size()));
    }
    void LevelGS(const Level& lev, const BaseVector& b1, BaseVector& x1, const BaseVector& b2, BaseVector& x2, bool from_zero, bool forward) const {
        const double* br = b1.FVDouble().Data(); const double* bi = b2.FVDouble().Data(); double* xr = x1.FVDouble().Data(); double* xi = x2.FVDouble().Data();
        auto run = [&](auto&& f) {
            if (lev.gs.size() == 1) f(lev.gs[0]);
            else ngcore::ParallelFor(ngcore::T_Range<size_t>(0, lev.gs.size()), [&](size_t b) { f(lev.gs[b]); }, int(lev.gs.size()));
        };
        using Block = typename Level::GSBlock;
        if (from_zero) {   // z = b - (earlier rows) x is kept for the residual
            run([&](const Block& g) {
                const int* col = g.col.data(); const double* val = g.val.data();
                for (size_t i = 0; i < g.row.size(); i++) {
                    const int e = g.row[i]; double sr = br[e], si = bi[e];
                    for (size_t k = g.in[i]; k < g.mid[i]; k++) { sr -= val[k] * xr[col[k]]; si -= val[k] * xi[col[k]]; }
                    g.z1[i] = sr; g.z2[i] = si; xr[e] = sr * g.dinv[i]; xi[e] = si * g.dinv[i];
                }
            });
            return;
        }
        run([&](const Block& g) {
            const int* col = g.col.data(); const double* val = g.val.data();
            for (size_t i = 0; i < g.row.size(); i++) {
                double sr = br[g.row[i]], si = bi[g.row[i]];
                for (size_t k = g.off[i]; k < g.in[i + 1]; k++) { sr -= val[k] * xr[col[k]]; si -= val[k] * xi[col[k]]; }
                g.z1[i] = sr; g.z2[i] = si;
            }
        });
        run([&](const Block& g) {
            const int* col = g.col.data(); const double* val = g.val.data();
            for (size_t step = 0; step < g.row.size(); ++step) {
                const size_t i = forward ? step : g.row.size() - 1 - step;
                const int e = g.row[i]; double sr = g.z1[i] - g.d[i] * xr[e], si = g.z2[i] - g.d[i] * xi[e];
                for (size_t k = g.in[i]; k < g.off[i]; k++) { sr -= val[k] * xr[col[k]]; si -= val[k] * xi[col[k]]; }
                xr[e] += sr * g.dinv[i]; xi[e] += si * g.dinv[i];
            }
        });
    }



    // =====================================================================
    // l1-Jacobi Smoother (fully TaskManager parallel)
    //
    // x += D_l1^{-1} * (b - A*x) per sweep.
    // No data dependency between rows -> full ParallelFor parallelism.
    // Reference: doi:10.1137/100798806.
    // =====================================================================
    /// l1 norm and float mirror of the listed rows of a level (as ComputeL1Norms
    /// and MirrorValues do for all rows).
    void RefreshRowNorms(Level& lev, const std::vector<int>& rows) const {
        const auto& A = *lev.A;
        const bool mirror = mixed_precision_ && lev.values_f.size() == A.NZE();
        auto values = A.AsVector().FVDouble();
        ParallelFor(rows.size(), [&](size_t r) {
            const int i = rows[r];
            auto vals = A.GetRowValues(i);
            double sum = 0;
            for (int j = 0; j < vals.Size(); j++)
                sum += std::abs(vals[j]);
            lev.l1_norms[i] = SafeAMSSmootherNorm(sum);
            if (mirror)
                for (size_t k = A.First(i); k < A.First(i + 1); k++) lev.values_f[k] = float(values[k]);
        });
    }

    void ComputeL1Norms(const SparseMatrix<double>& A,
                        std::vector<double>& norms) const {
        int n = A.Height();
        norms.resize(n);
        ParallelFor(n, [&](size_t i) {
            auto vals = A.GetRowValues(i);
            double sum = 0;
            for (int j = 0; j < vals.Size(); j++)
                sum += std::abs(vals[j]);
            norms[i] = SafeAMSSmootherNorm(sum);
        });
    }

    static bool HasCoarseSolve(const Level& lev) { return lev.inv || !lev.dense_inv.empty(); }

    /// Factor the coarsest level: a dense inverse for a lean coarsest level of
    /// at most dense_coarse_max_ rows, sparse Cholesky otherwise.
    void FactorCoarsest() {
        auto& c = levels_.back();
        if (coarse_pseudoinverse_max_ > 0 && c.ndof <= coarse_pseudoinverse_max_) {
            FactorSemidefiniteCoarsest(c);
            return;
        }
        if (c.ndof <= std::max(dense_coarse_max_, paired_dense_coarse_max_)) {
            // Empty rows (a coarse node without stiffness) solve to zero, as the
            // sparse factorization treats them; the rest is inverted densely. A
            // zero diagonal on a coupled row falls back to sparse Cholesky.
            const int n = c.ndof;
            std::vector<int> keep;
            bool coupled_zero = false;
            for (int i = 0; i < n; i++) {
                auto cols = c.A->GetRowIndices(i);
                auto vals = c.A->GetRowValues(i);
                double diag = 0, off = 0;
                for (int j = 0; j < cols.Size(); j++)
                    (cols[j] == i ? diag : off) += std::abs(vals[j]);
                if (diag > 0) keep.push_back(i);
                else if (off > 0) coupled_zero = true;
            }
            if (!coupled_zero && !keep.empty()) {
                const int m = int(keep.size());
                std::vector<int> pos(n, -1);
                for (int k = 0; k < m; k++) pos[keep[k]] = k;
                Matrix<double> dense(m, m);
                dense = 0.0;
                for (int k = 0; k < m; k++) {
                    auto cols = c.A->GetRowIndices(keep[k]);
                    auto vals = c.A->GetRowValues(keep[k]);
                    for (int j = 0; j < cols.Size(); j++)
                        if (pos[cols[j]] >= 0) dense(k, pos[cols[j]]) = vals[j];
                }
                // A zero row-sum matrix (the gradient space keeps the constant in its
                // kernel) is inverted as A + s 1 1^T / m: the exact pseudo-inverse on
                // the right-hand sides it receives, which have no constant part.
                bool constant_kernel = true;
                double diag_mean = 0;
                for (int k = 0; k < m && constant_kernel; k++) {
                    double sum = 0, abs_sum = 0;
                    for (int j = 0; j < m; j++) { sum += dense(k, j); abs_sum += std::abs(dense(k, j)); }
                    if (std::abs(sum) > 1e-8 * abs_sum) constant_kernel = false;
                    diag_mean += dense(k, k) / m;
                }
                Matrix<double> orig = dense;
                if (constant_kernel)
                    for (int a = 0; a < m; a++)
                        for (int b = 0; b < m; b++) dense(a, b) += diag_mean / m;
                bool inverted;
#ifdef RADIA_BLAS_MKL
                if (n <= paired_dense_coarse_max_) {
                    auto* values = &dense(0, 0);
                    inverted = LAPACKE_dpotrf(LAPACK_ROW_MAJOR, 'L', m, values, m) == 0
                            && LAPACKE_dpotri(LAPACK_ROW_MAJOR, 'L', m, values, m) == 0;
                    if (inverted)
                        for (int i = 0; i < m; ++i)
                            for (int j = 0; j < i; ++j)
                                dense(j, i) = dense(i, j);
                } else
#endif
                    inverted = ParallelGaussJordanInverse(dense);
                // Accept the dense inverse only if it reproduces a test vector.
                Vector<double> xt(m), bt(m), yt(m);
                for (int k = 0; k < m; k++) xt(k) = std::sin(1.0 + 0.7 * k);
                if (constant_kernel) {
                    double mean = 0;
                    for (int k = 0; k < m; k++) mean += xt(k) / m;
                    for (int k = 0; k < m; k++) xt(k) -= mean;
                }
                bt = orig * xt;
                if (inverted) yt = dense * bt;
                else yt = 0.0;
                double dx = 0, nx = 0;
                for (int k = 0; k < m; k++) { dx += (yt(k) - xt(k)) * (yt(k) - xt(k)); nx += xt(k) * xt(k); }
                if (!inverted || !(dx <= 1e-12 * nx)) {
                    // Not reproduced (a nearly singular level): sparse Cholesky.
                    CheckedSparseCoarsest(c);
                    return;
                }
                c.dense_inv.assign(size_t(n) * n, 0.0);
                for (int a = 0; a < m; a++)
                    for (int b = 0; b < m; b++)
                        c.dense_inv[size_t(keep[a]) * n + keep[b]] = dense(a, b);
                c.inv = nullptr;
                return;
            }
        }
        CheckedSparseCoarsest(c);
    }

    /// Sparse Cholesky of the coarsest level, checked on one right-hand side in
    /// its range (b = A x_t). Auxiliary Galerkin blocks can be exactly singular
    /// beyond the constant kernel (structured hexahedra: Pi has an alternating
    /// nodal kernel), and a factorization of such a level returns NaN or a
    /// garbage solve. A failed check switches a level of at most
    /// kSemidefiniteFallbackMax rows to the semidefinite pseudo-inverse and
    /// raises above that. A level that passes is used unchanged.
    static constexpr int kSemidefiniteFallbackMax = 1024;
    void CheckedSparseCoarsest(Level& c) {
        SparseCoarsest(c);
        const int n = c.ndof;
        VVector<double> xt(n), bt(n), yt(n), rt(n);
        auto x = xt.FV();
        for (int i = 0; i < n; ++i) x[i] = std::sin(1.0 + 0.7 * i);
        c.A->Mult(xt, bt);
        DeterministicCoarseSolve(*c.inv, bt, yt);
        c.A->Mult(yt, rt);
        rt.Add(-1.0, bt);
        const double bn = L2Norm(bt), rn = L2Norm(rt);
        if (std::isfinite(rn) && rn <= 1e-8 * bn) return;
        if (n > kSemidefiniteFallbackMax)
            throw std::runtime_error("AMG coarsest sparse Cholesky failed its range check (relative residual "
                + std::to_string(bn > 0 ? rn / bn : rn) + ") on " + std::to_string(n)
                + " rows, above the semidefinite fallback limit");
        FactorSemidefiniteCoarsest(c);
    }

    void FactorSemidefiniteCoarsest(Level& c) {
        const int n = c.ndof;
        Matrix<double> a(n, n);
        a = 0.0;
        for (int i = 0; i < n; ++i) {
            auto cols = c.A->GetRowIndices(i);
            auto vals = c.A->GetRowValues(i);
            for (int j = 0; j < cols.Size(); ++j)
                a(i, cols[j]) = vals[j];
        }
        c.dense_inv = SemidefiniteInverse(a);
        c.inv = nullptr;
    }

    static std::vector<double> SemidefiniteInverse(Matrix<double>& a) {
        const int n = a.Height();
        Matrix<double> vectors(n,n);
        Vector<double> eigenvalues(n);
        for (int i = 0; i < n; ++i)
            for (int j = 0; j < i; ++j)
                a(i, j) = a(j, i) = 0.5 * (a(i, j) + a(j, i));
        ngbla::LapackEigenValuesSymmetric(a, eigenvalues, vectors);

        const double scale = L2Norm(eigenvalues);
        const double tol = 64 * n * std::numeric_limits<double>::epsilon() * scale;
        if (!std::isfinite(scale) || (n > 0 && eigenvalues(0) < -tol))
            throw std::runtime_error("AMG auxiliary coarse matrix is not positive semidefinite");

        // LAPACK's column eigenvectors are stored as rows in this row-major matrix.
        std::vector<double> inverse(size_t(n) * n, 0.0);
        for (int k = 0; k < n; ++k) {
            if (eigenvalues(k) <= tol) continue;
            for (int i = 0; i < n; ++i)
                for (int j = 0; j < n; ++j)
                    inverse[size_t(i) * n + j] +=
                        vectors(k, i) * vectors(k, j) / eigenvalues(k);
        }
        return inverse;
    }

    /// Sparse Cholesky of the coarsest level (kept as the factorization: storing
    /// its operator densely diverged on a nearly singular gradient level).
    void SparseCoarsest(Level& c) {
        std::vector<double>().swap(c.dense_inv);
        c.A->SetInverseType("sparsecholesky");
        shared_ptr<BitArray> coarse_free;
        if (constant_nullspace_) {
            // G annihilates constants. Pin one unknown in each connected
            // zero-row-sum component instead of factoring a singular matrix.
            // This chooses a potential gauge; its gradient is unchanged.
            coarse_free = make_shared<BitArray>(c.ndof);
            coarse_free->Set();
            std::vector<char> seen(c.ndof, 0);
            for (int seed = 0; seed < c.ndof; ++seed) {
                if (seen[seed]) continue;
                std::vector<int> component{seed};seen[seed] = 1;
                bool constant_kernel = true;
                for (size_t head = 0; head < component.size(); ++head) {
                    int i = component[head];
                    auto cols = c.A->GetRowIndices(i);
                    auto vals = c.A->GetRowValues(i);
                    double sum = 0, scale = 0;
                    for (int k = 0; k < cols.Size(); ++k) {
                        sum += vals[k];scale += std::abs(vals[k]);
                        int j = cols[k];
                        if (j != i && vals[k] != 0 && !seen[j]) {
                            seen[j] = 1;component.push_back(j);
                        }
                    }
                    if (!std::isfinite(sum) || !std::isfinite(scale))
                        throw std::runtime_error("AMG coarse matrix is nonfinite");
                    if (std::abs(sum) > 1e-10 * scale) constant_kernel = false;
                }
                if (constant_kernel) coarse_free->Clear(seed);
            }
        }
        // Without an active manager NGSolve opens a worker region for
        // factorization. Fix the setup-owned factorization order: its parallel
        // block updates amplify rounding in nearly singular coarse spaces.
        ngcore::RegionTaskManager serial_factor(1);
        c.inv = c.A->InverseMatrix(coarse_free);
    }

    /// In-place Gauss-Jordan inverse without pivoting (the coarse matrices are
    /// symmetric positive definite), each pivot step's row updates in parallel
    /// on the caller's TaskManager: no external BLAS threads compete with it.
    /// Returns false on a non-positive pivot.
    static bool ParallelGaussJordanInverse(Matrix<double>& a) {
        const int n = int(a.Height());
        for (int k = 0; k < n; k++) {
            const double pivot = a(k, k);
            if (!(pivot > 0)) return false;
            const double inv = 1.0 / pivot;
            for (int j = 0; j < n; j++) if (j != k) a(k, j) *= inv;
            a(k, k) = inv;
            ParallelForRange(n, [&](IntRange range) {
                for (auto i : range) {
                    if (int(i) == k) continue;
                    const double f = a(i, k);
                    if (f == 0.0) continue;
                    double* row = &a(i, 0);
                    const double* prow = &a(k, 0);
                    for (int j = 0; j < n; j++) row[j] -= f * prow[j];
                    row[k] = -f * inv;
                }
            });
        }
        return true;
    }

    /// x = A^-1 b (and x2 = A^-1 b2) with the dense coarsest inverse, rows in parallel.
    static void DenseSolve(const Level& lev, const BaseVector& b, BaseVector& x,
                           const BaseVector* b2, BaseVector* x2) {
        const int n = lev.ndof;
        const double* M = lev.dense_inv.data();
        auto fb = b.FVDouble();
        auto fx = x.FVDouble();
        if (b2) {
            auto fb2 = b2->FVDouble();
            auto fx2 = x2->FVDouble();
            ParallelForRange(n, [&](IntRange range) {
                for (auto i : range) {
                    const double* row = M + size_t(i) * n;
                    double s1 = 0, s2 = 0;
                    for (int j = 0; j < n; j++) { s1 += row[j] * fb[j]; s2 += row[j] * fb2[j]; }
                    fx[i] = s1;
                    fx2[i] = s2;
                }
            });
        } else {
            ParallelForRange(n, [&](IntRange range) {
                for (auto i : range) {
                    const double* row = M + size_t(i) * n;
                    double s = 0;
                    for (int j = 0; j < n; j++) s += row[j] * fb[j];
                    fx[i] = s;
                }
            });
        }
    }

    /// Level residual; with mixed precision A's values come from the level's
    /// float32 mirror (vectors and accumulation stay double).
    void LevelResidual(const Level& lev, const BaseVector& b, const BaseVector& x,
                       BaseVector& res) const {
        ResidualWithValues(*lev.A, mixed_precision_ ? lev.values_f.data() : nullptr, b, x, res);
    }

    void MirrorLevels() {
#ifndef RADIA_AMS_SERIAL_AMS_SETUP
        ngcore::RegionTaskManager tasks;
#endif
        for (auto& lev : levels_) {
            if (mixed_precision_) MirrorValues(*lev.A, lev.values_f);
            else std::vector<float>().swap(lev.values_f);
        }
    }

    /// Factor a tridiagonal line operator.
    static bool TridiagonalLDL(const std::vector<double>& diag,
                              const std::vector<double>& off, double shift,
                              double guard, std::vector<double>& pivots,
                              std::vector<double>& lower) {
        pivots.resize(diag.size());
        lower.assign(diag.size(),0.0);
        for (size_t i=0; i<diag.size(); ++i) {
            double pivot=diag[i]-shift;
            if (i) {
                lower[i]=off[i]/pivots[i-1];
                pivot-=lower[i]*off[i];
            }
            if (!std::isfinite(pivot) || pivot <= guard) return false;
            pivots[i]=pivot;
        }
        return true;
    }

    static bool FactorPositiveLine(const std::vector<double>& diag,
                                   const std::vector<double>& off, LineBlock& block) {
        double norm=0;
        for (size_t i=0; i<diag.size(); ++i)
            norm=std::hypot(norm,std::hypot(diag[i],std::sqrt(2.0)*off[i]));
        const double guard=64*diag.size()*std::numeric_limits<double>::epsilon()*norm;
        return std::isfinite(norm) && norm>0 &&
               TridiagonalLDL(diag,off,4*guard,guard,block.pivots,block.lower) &&
               TridiagonalLDL(diag,off,0,guard,block.pivots,block.lower);
    }

    static void SolvePositiveLine(const LineBlock& block, double* work) {
        const size_t n=block.pivots.size();
        for (size_t i=1; i<n; ++i) work[i]-=block.lower[i]*work[i-1];
        work[n-1]/=block.pivots[n-1];
        for (size_t i=n-1; i>0; --i)
            work[i-1]=work[i-1]/block.pivots[i-1]-block.lower[i]*work[i];
    }

    void BuildLines() {
        auto stamp=std::chrono::steady_clock::now();
        auto phase=[&](int idx) {
            const auto end=std::chrono::steady_clock::now();
            line_profile_[idx]+=std::chrono::duration<double>(end-stamp).count();
            stamp=end;
        };
        const auto& A = *levels_.front().A;
        const int n = CheckedAMSHeight(A.Height());
        std::vector<std::array<double,3>> strongest(n);
        struct Link { int a,b; double weight; };
        std::vector<Link> links;
        for (int i = 0; i < n; ++i) {
            auto cols = A.GetRowIndices(i);
            auto vals = A.GetRowValues(i);
            for (int k = 0; k < cols.Size(); ++k) {
                const int j = cols[k];
                const auto& neighbors = (*line_topology_)[i];
                if (j == i || vals[k] >= 0 ||
                    !std::binary_search(neighbors.begin(), neighbors.end(), j)) continue;
                auto& top=strongest[i];
                double candidate=-vals[k];
                for (auto& w : top)
                    if (candidate>w) std::swap(candidate,w);
                if (i < j) links.push_back({i,j,-vals[k]});
            }
        }
        if (line_rank_ties_ && int(pmis_rank_.size()) != n)
            throw std::invalid_argument("line rank ties require PMIS ranks for every node");
        const auto tie_key=[&](const Link& l) {
            const int ra=pmis_rank_[l.a], rb=pmis_rank_[l.b];
            return std::make_pair(std::min(ra,rb),std::max(ra,rb));
        };
        std::stable_sort(links.begin(), links.end(),
                         [&](const Link& a,const Link& b) {
                             if (a.weight != b.weight || !line_rank_ties_) return a.weight > b.weight;
                             return tie_key(a) < tie_key(b);
                         });
        std::vector<int> parent(n), degree(n), size(n,1);
        std::vector<std::array<int,2>> path(n,{-1,-1});
        for (int i = 0; i < n; ++i) parent[i]=i;
        auto root = [&](int i) {
            while (parent[i] != i) {
                parent[i] = parent[parent[i]];
                i = parent[i];
            }
            return i;
        };
        for (const auto& [a,b,w] : links) {
            if (degree[a] == 2 || degree[b] == 2 ||
                w < 0.6 * std::max(strongest[a][0], strongest[b][0]) ||
                w <= 1.5 * std::max(strongest[a][2], strongest[b][2])) continue;
            const int ra=root(a), rb=root(b);
            if (ra == rb || size[ra]+size[rb] > line_max_) continue;
            parent[rb]=ra;
            size[ra]+=size[rb];
            path[a][degree[a]++]=b;
            path[b][degree[b]++]=a;
        }
        line_blocks_.clear();
        line_id_.assign(n,-1);
        std::vector<int> block_for_root(n,-1), positions(n,-1);
        for (int i = 0; i < n; ++i) {
            const int r=root(i);
            if (size[r] < line_min_) continue;
            int& id = block_for_root[r];
            if (id < 0) {
                id=int(line_blocks_.size());
                line_blocks_.emplace_back();
            }
            auto& nodes=line_blocks_[id].nodes;
            positions[i]=int(nodes.size());
            nodes.push_back(i);
            line_id_[i]=id;
        }
        // Require mesh-scale coverage before changing the relaxation of this
        // auxiliary block. Sparse incidental chains leave point Jacobi intact.
        const int covered=int(std::count_if(line_id_.begin(),line_id_.end(),
                                            [](int i){return i>=0;}));
        if (2*covered < n) {
            line_blocks_.clear();
            line_id_.assign(n,-1);
        }
        if (!line_blocks_.empty()) {
            for (auto& block : line_blocks_) {
                const auto endpoint=std::find_if(block.nodes.begin(),block.nodes.end(),
                                                  [&](int i){return degree[i]==1;});
                const int first=*endpoint;
                int prev=-1, node=first;
                for (int k=0; k<int(block.nodes.size()); ++k) {
                    block.nodes[k]=node;
                    positions[node]=k;
                    const int next=path[node][0]==prev ? path[node][1] : path[node][0];
                    prev=node;
                    node=next;
                }
            }
        }
        phase(0);
        if (line_blocks_.empty()) return;
        // For a PSD matrix, normalized off-diagonal block norms are at most one.
        // Bound the block-Jacobi spectrum by maximum block adjacency (self included).
        std::vector<std::vector<int>> adjacent(line_blocks_.size()+n);
        for (int i = 0; i < n; ++i) {
            const int bi=line_id_[i] >= 0 ? line_id_[i] : int(line_blocks_.size())+i;
            auto cols=A.GetRowIndices(i);
            auto vals=A.GetRowValues(i);
            for (int k=0; k<cols.Size(); ++k) {
                const int j=cols[k];
                if (vals[k] == 0) continue;
                const int bj=line_id_[j] >= 0 ? line_id_[j] : int(line_blocks_.size())+j;
                adjacent[bi].push_back(bj);
            }
        }
        int max_neighbors=1;
        for (auto& ids : adjacent) {
            std::sort(ids.begin(),ids.end());
            max_neighbors=std::max(max_neighbors,int(std::unique(ids.begin(),ids.end())-ids.begin()));
        }
        line_weight_=std::min(0.5,1.9/max_neighbors);
        phase(1);
        for (auto& block : line_blocks_) {
            const int m=int(block.nodes.size());
            {
                std::vector<double> diag(m), off(m);
                bool tridiagonal=true;
                for (int k=0; k<m; ++k) {
                    const int i=block.nodes[k];
                    auto cols=A.GetRowIndices(i);
                    auto vals=A.GetRowValues(i);
                    for (int j=0; j<cols.Size(); ++j) {
                        if (line_id_[cols[j]] != line_id_[i] || vals[j] == 0) continue;
                        const int q=positions[cols[j]];
                        if (q==k) diag[k]=vals[j];
                        else if (q==k-1) off[k]+=0.5*vals[j];
                        else if (q==k+1) off[q]+=0.5*vals[j];
                        else tridiagonal=false;
                    }
                }
                phase(2);
                if (tridiagonal && FactorPositiveLine(diag,off,block)) {
                    ++banded_lines_;
                    phase(3);
                    continue;
                }
                block.pivots.clear();
                block.lower.clear();
                phase(3);
            }
            Matrix<double> dense(m,m);
            dense=0.0;
            for (int k=0; k<m; ++k) {
                const int i=block.nodes[k];
                auto cols=A.GetRowIndices(i);
                auto vals=A.GetRowValues(i);
                for (int j=0; j<cols.Size(); ++j)
                    if (line_id_[cols[j]] == line_id_[i]) dense(k,positions[cols[j]])=vals[j];
            }
            phase(2);
            block.inverse=SemidefiniteInverse(dense);
            phase(3);
        }
    }

    void ApplyLineSmoother(const BaseVector& b, BaseVector& x, bool initially_zero) const {
        const auto& lev=levels_.front();
        const BaseVector* rhs=&b;
        if (!initially_zero) {
            LevelResidual(lev,b,x,*lev.residual);
            rhs=lev.residual.get();
        }
        auto r=rhs->FVDouble();
        auto out=x.FVDouble();
        ParallelFor(lev.ndof,[&](size_t i) {
            if (line_id_[i] >= 0) return;
            const double delta=line_weight_*r[i]/lev.l1_norms[i];
            if (initially_zero) out[i]=delta;
            else out[i]+=delta;
        });
        ParallelFor(line_blocks_.size(),[&](size_t bidx) {
            const auto& block=line_blocks_[bidx];
            const size_t n=block.nodes.size();
            if (!block.pivots.empty()) {
                std::array<double,kLineCapacity> work;
                for (size_t i=0; i<n; ++i) work[i]=r[block.nodes[i]];
                SolvePositiveLine(block,work.data());
                for (size_t i=0; i<n; ++i) {
                    const int row=block.nodes[i];
                    if (initially_zero) out[row]=line_weight_*work[i];
                    else out[row]+=line_weight_*work[i];
                }
                return;
            }
            for (size_t i=0; i<n; ++i) {
                double value=0;
                for (size_t j=0; j<n; ++j) value+=block.inverse[i*n+j]*r[block.nodes[j]];
                const int row=block.nodes[i];
                if (initially_zero) out[row]=line_weight_*value;
                else out[row]+=line_weight_*value;
            }
        });
    }

    void L1JacobiSmooth(int level, const BaseVector& b, BaseVector& x,
                        bool initially_zero = false) const {
        if (level == 0 && !line_blocks_.empty()) {
            ApplyLineSmoother(b,x,initially_zero);
            return;
        }
        auto& lev = levels_[level];
        if (initially_zero) {
            // Every real V-cycle starts from zero, including coarse corrections.
            auto fv_b = b.FVDouble();
            auto fv_x = x.FVDouble();
            ParallelFor(lev.ndof, [&](size_t i) {
                fv_x[i] = fv_b[i] / lev.l1_norms[i];
            });
            return;
        }
        auto& res = *lev.residual;

        // Residual: r = b - A*x in one pass
        LevelResidual(lev, b, x, res);

        // Jacobi update: x[i] += r[i] / l1_norm[i] (fully parallel)
        auto fv_x = x.FVDouble();
        auto fv_r = res.FVDouble();
        int n = lev.ndof;
        ParallelFor(n, [&](size_t i) {
            fv_x[i] += fv_r[i] / lev.l1_norms[i];
        });
    }

    // =====================================================================
    // Dual V-Cycle (fused Re/Im at every level)
    // =====================================================================
    void DualVCycle(int level, const BaseVector& b1, BaseVector& x1,
                    const BaseVector& b2, BaseVector& x2) const {
        auto& lev = levels_[level];
        if (dual_level_s_.size() != levels_.size()) dual_level_s_.assign(levels_.size(), 0.0);
        auto t_level = std::chrono::steady_clock::now();
        auto charge = [&]() {
            auto now = std::chrono::steady_clock::now();
            dual_level_s_[level] += std::chrono::duration<double>(now - t_level).count();
            t_level = now;
        };

        if (level == (int)levels_.size() - 1) {
            // Coarsest level: direct solve (sequential, tiny problem)
            if (!lev.dense_inv.empty()) {
#ifdef RADIA_BLAS_MKL
                if (lev.ndof <= paired_dense_coarse_max_) {
                    const int n = lev.ndof;
                    std::vector<double> work(size_t(4) * n);
                    double* rhs = work.data();
                    double* solution = rhs + size_t(2) * n;
                    auto first_rhs = b1.FVDouble();
                    auto second_rhs = b2.FVDouble();
                    for (int i = 0; i < n; ++i) {
                        rhs[i] = first_rhs[i];
                        rhs[n + i] = second_rhs[i];
                    }
                    // The inverse is symmetric. Its row-major storage also
                    // represents it in column-major order for this GEMM.
                    // The apply is inside the caller's TaskManager.
                    const int previous_threads = radia_blas_set_num_threads_local(1);
                    cblas_dgemm(CblasColMajor, CblasNoTrans, CblasNoTrans,
                                n, 2, n, 1.0, lev.dense_inv.data(), n,
                                rhs, n, 0.0, solution, n);
                    radia_blas_set_num_threads_local(previous_threads);
                    auto first_solution = x1.FVDouble();
                    auto second_solution = x2.FVDouble();
                    for (int i = 0; i < n; ++i) {
                        first_solution[i] = solution[i];
                        second_solution[i] = solution[n + i];
                    }
                } else
#endif
                    DenseSolve(lev, b1, x1, &b2, &x2);
            } else if (lev.inv) {
                DeterministicCoarseSolve(*lev.inv, b1, x1);
                DeterministicCoarseSolve(*lev.inv, b2, x2);
            } else {
                for (int s = 0; s < 10; s++)
                    DualL1JacobiSmooth(level, b1, x1, b2, x2, s == 0);
            }
            charge();
            return;
        }

        // Pre-smooth from zero with forward block sweeps or the selected symmetric smoother.
        for (int s = 0; s < num_smooth_; s++)
            DualL1JacobiSmooth(level, b1, x1, b2, x2, s == 0, true);

        // Fused residual
        auto& res1 = *lev.residual;
        auto& res2 = *lev.residual2;
        if (!lev.gs.empty() && num_smooth_ == 1 && (level != 0 || line_blocks_.empty())) LevelResidualAfterForward(lev, x1, res1, x2, res2);
        else DualResidual(*lev.A, b1, x1, res1, b2, x2, res2, lev.ndof);

        // Fused restrict
        auto& next = levels_[level + 1];
        auto& rc1 = *next.tmp;
        auto& rc2 = *next.tmp2;
        DualSpMV(*lev.Pt, res1, rc1, res2, rc2, lev.Pt->Height());

        // Recursive dual V-cycle
        auto& ec1 = *next.correction;
        auto& ec2 = *next.correction2;
        if (num_smooth_ < 1) { ec1 = 0; ec2 = 0; }
        charge();
        DualVCycle(level + 1, rc1, ec1, rc2, ec2);
        t_level = std::chrono::steady_clock::now();

        // Fused prolongate: x += P * e_c
        DualMultAdd(*lev.P, ec1, x1, ec2, x2, lev.P->Height());

        // Post-smooth with the transpose sweeps.
        for (int s = 0; s < num_smooth_; s++)
            DualL1JacobiSmooth(level, b1, x1, b2, x2);
        charge();
    }

    /// Apply the selected smoother to both right-hand sides.
    void DualL1JacobiSmooth(int level, const BaseVector& b1, BaseVector& x1,
                            const BaseVector& b2, BaseVector& x2,
                            bool initially_zero = false, bool forward = false) const {
        if (level == 0 && !line_blocks_.empty()) {
            // Apply the symmetric line smoother separately to both right-hand sides.
            ApplyLineSmoother(b1, x1, initially_zero);
            ApplyLineSmoother(b2, x2, initially_zero);
            return;
        }
        auto& lev = levels_[level];
        if (!lev.gs.empty()) { LevelGS(lev, b1, x1, b2, x2, initially_zero, forward); return; }
        auto fv_x1 = x1.FVDouble();
        auto fv_x2 = x2.FVDouble();
        int n = lev.ndof;
        if (initially_zero) {
            // x = 0 before the sweep: it is x = b / l1 (x is assigned, never read).
            auto fv_b1 = b1.FVDouble();
            auto fv_b2 = b2.FVDouble();
            RowLoop(n, [&](size_t i) {
                double inv_l1 = 1.0 / lev.l1_norms[i];
                fv_x1[i] = fv_b1[i] * inv_l1;
                fv_x2[i] = fv_b2[i] * inv_l1;
            });
            return;
        }
        auto& res1 = *lev.residual;
        auto& res2 = *lev.residual2;

        // Phase 1: fused residual
        DualResidual(*lev.A, b1, x1, res1, b2, x2, res2, lev.ndof);

        // Phase 2: fused Jacobi update
        auto fv_r1 = res1.FVDouble();
        auto fv_r2 = res2.FVDouble();
        RowLoop(n, [&](size_t i) {
            double inv_l1 = 1.0 / lev.l1_norms[i];
            fv_x1[i] += fv_r1[i] * inv_l1;
            fv_x2[i] += fv_r2[i] * inv_l1;
        });
    }

    /// Row loop of the dual V-cycle: a loop touching fewer than kSerialWork
    /// entries runs on the calling thread, where a parallel dispatch would cost
    /// more than the work (work = matrix nonzeros, or rows for vector updates).
    static constexpr size_t kSerialWork = 16384;
    template <typename F>
    static void RowLoop(size_t n, F&& f, size_t work = 0) {
        if ((work ? work : n) < kSerialWork) { for (size_t i = 0; i < n; i++) f(i); }
        else ParallelFor(n, f);
    }

    /// Fused residual: res = b - A*x for two RHS in single matrix pass
    static void DualResidual(const SparseMatrix<double>& A,
                             const BaseVector& b1, const BaseVector& x1, BaseVector& res1,
                             const BaseVector& b2, const BaseVector& x2, BaseVector& res2,
                             int n) {
        auto fv_b1 = b1.FVDouble(); auto fv_x1 = x1.FVDouble(); auto fv_r1 = res1.FVDouble();
        auto fv_b2 = b2.FVDouble(); auto fv_x2 = x2.FVDouble(); auto fv_r2 = res2.FVDouble();

        RowLoop(n, [&](size_t i) {
            auto cols = A.GetRowIndices(i);
            auto vals = A.GetRowValues(i);
            double d1 = 0, d2 = 0;
            for (int j = 0; j < cols.Size(); j++) {
                int c = cols[j];
                double v = vals[j];
                d1 += v * fv_x1[c];
                d2 += v * fv_x2[c];
            }
            fv_r1[i] = fv_b1[i] - d1;
            fv_r2[i] = fv_b2[i] - d2;
        }, A.NZE());
    }

    /// Fused SpMV: y = A*x for two RHS in single matrix pass
    static void DualSpMV(const SparseMatrix<double>& A,
                         const BaseVector& x1, BaseVector& y1,
                         const BaseVector& x2, BaseVector& y2, int n) {
        auto fv_x1 = x1.FVDouble(); auto fv_y1 = y1.FVDouble();
        auto fv_x2 = x2.FVDouble(); auto fv_y2 = y2.FVDouble();

        RowLoop(n, [&](size_t i) {
            auto cols = A.GetRowIndices(i);
            auto vals = A.GetRowValues(i);
            double s1 = 0, s2 = 0;
            for (int j = 0; j < cols.Size(); j++) {
                int c = cols[j];
                double v = vals[j];
                s1 += v * fv_x1[c];
                s2 += v * fv_x2[c];
            }
            fv_y1[i] = s1;
            fv_y2[i] = s2;
        }, A.NZE());
    }

    /// Fused MultAdd: x += P*g for two RHS in single matrix pass
    static void DualMultAdd(const SparseMatrix<double>& P,
                            const BaseVector& g1, BaseVector& x1,
                            const BaseVector& g2, BaseVector& x2, int nrows) {
        auto fv_g1 = g1.FVDouble(); auto fv_x1 = x1.FVDouble();
        auto fv_g2 = g2.FVDouble(); auto fv_x2 = x2.FVDouble();

        RowLoop(nrows, [&](size_t i) {
            auto cols = P.GetRowIndices(i);
            auto vals = P.GetRowValues(i);
            double s1 = 0, s2 = 0;
            for (int j = 0; j < cols.Size(); j++) {
                int c = cols[j];
                double v = vals[j];
                s1 += v * fv_g1[c];
                s2 += v * fv_g2[c];
            }
            fv_x1[i] += s1;
            fv_x2[i] += s2;
        }, P.NZE());
    }

    // =====================================================================
    // V-Cycle (single RHS, original)
    // =====================================================================
    void VCycle(int level, const BaseVector& b, BaseVector& x) const {
        auto& lev = levels_[level];

        // Coarsest level: direct solve or just smooth
        if (level == (int)levels_.size() - 1) {
            if (!lev.dense_inv.empty()) {
                DenseSolve(lev, b, x, nullptr, nullptr);
            } else if (lev.inv) {
                DeterministicCoarseSolve(*lev.inv, b, x);
            } else {
                // Fall back to l1-Jacobi smoothing
                for (int s = 0; s < 10; s++)
                    L1JacobiSmooth(level, b, x, s == 0);
            }
            return;
        }

        // Pre-smooth: l1-Jacobi (fully parallel)
        for (int s = 0; s < num_smooth_; s++)
            L1JacobiSmooth(level, b, x, s == 0);

        // Compute residual: r = b - A*x
        auto& res = *lev.residual;
        LevelResidual(lev, b, x, res);

        // Restrict to coarse: r_c = P^T * r
        auto& next = levels_[level + 1];
        auto& r_c = *next.tmp;
        lev.Pt->Mult(res, r_c);

        // Coarse solve: e_c = 0; VCycle(level+1, r_c, e_c)
        auto& e_c = *next.correction;
        // With a pre-smoother the coarse V-cycle assigns every entry (first
        // smoother or direct solve); zero it only when there is none.
        if (num_smooth_ < 1) e_c = 0;
        VCycle(level + 1, r_c, e_c);

        // Prolongate and add: x += P * e_c
        lev.P->MultAdd(1.0, e_c, x);

        // Post-smooth: l1-Jacobi (symmetric V-cycle)
        for (int s = 0; s < num_smooth_; s++)
            L1JacobiSmooth(level, b, x);
    }
};

}  // namespace ngla

#endif  // RADIA_AMS_COMPACT_AMG_HPP
