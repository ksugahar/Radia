/* This Source Code Form is subject to the terms of the Mozilla Public
 * License, v. 2.0. If a copy of the MPL was not distributed with this
 * file, You can obtain one at http://mozilla.org/MPL/2.0/. */

/// @file compact_ams.hpp
/// @brief AMSPreconditioner -- a HYPRE-free reimplementation of the HYPRE AMS algorithm, on NGSolve TaskManager
///
/// This is NOT a new "compact" method: it is the SAME Auxiliary-space Maxwell Solver (AMS) algorithm that
/// HYPRE's AMS implements -- Hiptmair-Xu (2007) auxiliary-space preconditioning in the Kolev-Vassilevski
/// (2009) parallel form (Kolev & Vassilevski are the HYPRE AMS authors) -- reimplemented INDEPENDENTLY
/// (MPL-2.0, no HYPRE source, ~400 lines on AMGPreconditioner) so it carries NO HYPRE dependency and runs natively
/// on the NGSolve TaskManager. Requires a lowest-order HCurl space (order=1, nograds=True): the Pi interpolation below is
/// built from the Whitney edge-vertex incidence.  Components (identical to HYPRE AMS):
///   - Gradient subspace: G^T * A_bc * G solved by AMGPreconditioner
///   - Nodal subspace: Pi^T * A_bc * Pi solved by AMGPreconditioner (component-wise)
///   - Fine-grid smoother: l1-Jacobi (fully TaskManager parallel)
///
/// CPU builds use NGSolve TaskManager; the GPU snapshot adapter may select OpenMP.
///
/// Reference: Hiptmair & Xu, SIAM J. Numer. Anal. 45(6), 2007.
///            Kolev & Vassilevski, J. Comput. Math. 27(5), 2009 (the HYPRE AMS algorithm).

#ifndef RADIA_AMS_COMPACT_AMS_HPP
#define RADIA_AMS_COMPACT_AMS_HPP

#include "compact_amg.hpp"
#include <comp.hpp>
#include <core/taskmanager.hpp>
#include <vector>
#include <array>
#include <atomic>
#include <cmath>
#include <chrono>
#include <iostream>

namespace ngla {

/// Compact AMS preconditioner for real HCurl curl-curl + mass systems.
///
/// Implements the auxiliary space method: the HCurl system is preconditioned
/// by combining smoothing on the fine grid with corrections in the gradient
/// (H1) and Nedelec (H1^3) auxiliary spaces.
///
/// Usage:
///   auto ams = make_shared<AMSPreconditioner>(mat, grad, freedofs,
///                                      coord_x, coord_y, coord_z);
///   // Use as preconditioner with COCR or CG
class AMSPreconditioner;
/// Serial step of the owner of an AMSPreconditioner that needs only A, G and G^T; run during the construction.
inline thread_local std::function<void(const AMSPreconditioner&)> setup_side_task;

class AMSPreconditioner : public BaseMatrix {
public:
    // Reject caller-owned regions before touching matrix state. Setup owns
    // bounded internal regions, excluding coarse direct factorization.
    static void RequireSerialSetup() {
        if (ngcore::GetTaskManager() != nullptr && ActiveTaskManagerSetups() == 0)
            throw std::runtime_error(
                "AMS construction and Update must run outside ngsolve.TaskManager; "
                "leave the TaskManager context before setup, then re-enter for the solve.");
    }

    /// Setups that run inside a caller-owned TaskManager on purpose: an NGSolve
    /// preconditioner (the BDDC wirebasket solver) is built during
    /// BilinearForm.Assemble, which the caller runs inside TaskManager. The
    /// setup's own regions then join the active one instead of opening one.
    static int& ActiveTaskManagerSetups() {
        static int count = 0;
        return count;
    }
    struct AllowActiveTaskManagerSetup {
        AllowActiveTaskManagerSetup() { ActiveTaskManagerSetups()++; }
        ~AllowActiveTaskManagerSetup() { ActiveTaskManagerSetups()--; }
    };

    /// @param mat       HCurl system matrix (SparseMatrix<double>)
    /// @param grad      Discrete gradient G (H1 -> HCurl)
    /// @param freedofs  Free DOFs for HCurl space
    /// @param coord_x/y/z  Vertex coordinates (length = ndof_h1)
    /// @param cycle_type   1=01210 (default), 7=0201020
    /// @param num_smooth   Fine-grid smoother sweeps (default=1)
    /// @param amg_theta    AMG strength threshold (default=0.25)
    /// @param print_level  Verbosity (0=silent)
    /// @param subspace_solver  0=AMGPreconditioner (default), 1=SparseCholesky (diagnostic)
    /// @param beta_zero Omit gradient correction for compatible pure curl-curl systems.
    AMSPreconditioner(shared_ptr<SparseMatrix<double>> mat,
               shared_ptr<SparseMatrix<double>> grad,
               shared_ptr<BitArray> freedofs,
               const std::vector<double>& coord_x,
               const std::vector<double>& coord_y,
               const std::vector<double>& coord_z,
               int cycle_type = 1,
               int num_smooth = 1,
               double amg_theta = 0.25,
               int print_level = 0,
               double correction_weight = 1.0,
               int subspace_solver = 0,
               bool beta_zero = false,
               bool reuse_hierarchy = false,
               bool mixed_precision = false,
               bool smoothing_only_rows = false,
               bool lean_coarse = false,
               std::array<std::vector<double>, 3> edge_vectors = {},
               bool auto_line_smoothing = false, std::vector<int> pmis_rank = {},
               int line_max_length = 256, bool line_rank_ties = false,
               bool lines_with_gradient = false, int line_min_length = 16,
               int paired_dense_coarse_max = 0)
        : mat_(mat), grad_(grad), freedofs_(freedofs),
          ndof_hc_(CheckedAMSHeight(mat->Height())), ndof_h1_(CheckedAMSHeight(grad->Width())),
          cycle_type_(cycle_type), num_smooth_(num_smooth),
          print_level_(print_level), correction_weight_(correction_weight),
          subspace_solver_(subspace_solver), amg_theta_(amg_theta), beta_zero_(beta_zero),
          reuse_hierarchy_(reuse_hierarchy), mixed_precision_(mixed_precision),
          smoothing_only_rows_(smoothing_only_rows), lean_coarse_(lean_coarse),
          edge_vectors_(std::move(edge_vectors)), auto_line_smoothing_(auto_line_smoothing), pmis_rank_(std::move(pmis_rank)),
          line_max_length_(line_max_length), line_rank_ties_(line_rank_ties),
          line_min_length_(line_min_length),
          paired_dense_coarse_max_(paired_dense_coarse_max)
    {
        RequireSerialSetup();
        CheckAMSShape("AMSPreconditioner", *mat_, freedofs_.get());
        if (!pmis_rank_.empty()) {
            if (int(pmis_rank_.size())!=ndof_h1_)
                throw std::invalid_argument("PMIS rank size does not match H1");
            auto sorted=pmis_rank_;
            std::sort(sorted.begin(),sorted.end());
            for (int i=0; i<ndof_h1_; ++i)
                if (sorted[i]!=i) throw std::invalid_argument("PMIS ranks must be a permutation");
        }
        if (line_rank_ties_ && pmis_rank_.empty())
            throw std::invalid_argument("line_rank_ties requires pmis_rank");
        if ((line_max_length_ != 256 || line_rank_ties_ || line_min_length_ != 16) && !auto_line_smoothing_)
            throw std::invalid_argument("line_max_length, line_min_length and line_rank_ties require auto_line_smoothing");
        if (line_min_length_ > line_max_length_)
            throw std::invalid_argument("line_min_length must not exceed line_max_length");
        // lines_with_gradient: the complex path's real auxiliary H = K + omega M_sigma + eps M
        // keeps the gradient correction; lines act only on the SPD Pi^T H Pi blocks.
        if (auto_line_smoothing_ && ((!beta_zero_ && !lines_with_gradient) || reuse_hierarchy_
                                     || mixed_precision_ || subspace_solver_ != 0))
            throw std::invalid_argument("auto_line_smoothing requires curl-only default AMG without hierarchy reuse or mixed precision");
        if (mixed_precision_ && !beta_zero_)
            throw std::invalid_argument("AMSPreconditioner: mixed_precision requires beta_zero (float32 matrix values "
                "lose the gauge-scale gradient components that the G correction amplifies)");
        if ((int)coord_x.size() != ndof_h1_ ||
            (int)coord_y.size() != ndof_h1_ ||
            (int)coord_z.size() != ndof_h1_)
            throw std::runtime_error("AMSPreconditioner: coordinate size mismatch with H1 DOFs");
        RequireLowestOrderGradient();

        Setup(coord_x, coord_y, coord_z);
    }

    /// The auxiliary spaces are built from the lowest-order (Whitney) edge-vertex
    /// incidence: BuildPiComponents treats every row of G as an edge with two
    /// vertices.  An order>=2 space with nograds=True still has one gradient
    /// column per vertex, so the coordinate-size check above cannot see it, but
    /// its non-edge rows are empty: those dofs would get smoothing only and the
    /// preconditioner would silently degrade instead of failing.  Reject it,
    /// unless the caller declares such smoothing-only rows on purpose.
    void RequireLowestOrderGradient() const {
        if (grad_->Height() != ndof_hc_)
            throw std::runtime_error(
                "AMSPreconditioner: the discrete gradient has " + std::to_string(grad_->Height())
                + " rows but the HCurl matrix has " + std::to_string(ndof_hc_)
                + "; build both from the same HCurl space.");
        int bad = 0;
        for (int e = 0; e < grad_->Height(); e++) {
            auto vals = grad_->GetRowValues(e);
            int nonzeros = 0;
            for (int j = 0; j < vals.Size(); j++)
                if (vals[j] != 0.0) nonzeros++;
            if (nonzeros != 2 && !(smoothing_only_rows_ && nonzeros == 0)) bad++;
        }
        if (bad > 0)
            throw std::runtime_error(
                "AMSPreconditioner requires a lowest-order HCurl space (order=1, nograds=True): "
                + std::to_string(bad) + " of " + std::to_string(grad_->Height())
                + " discrete-gradient rows are not edge-vertex pairs. "
                  "For order >= 2 use NGSolve's bddc preconditioner.");
    }

    /// Update preconditioner with current matrix values.
    /// Geometry (G, Pi, transposes, work vectors) is preserved.
    /// Rebuilds: A_bc, Galerkin projections, AMG hierarchies, l1 norms.
    size_t GetMatrixVersion() const { return matrix_version_; }

    void Update() {
        RequireSerialSetup();
        mult_count_ = 0;
        t_smooth_ = t_grad_ = t_nodal_ = t_bc_ = 0;
        t_residual_ = t_restrict_ = t_auxiliary_ = t_prolong_ = 0;
        ++matrix_version_;
        const bool allow_reuse = matrix_ready_;
        matrix_ready_ = false;
        RebuildMatrix(allow_reuse);
        matrix_ready_ = true;
    }

    /// Update with a new system matrix, then rebuild.
    void Update(shared_ptr<SparseMatrix<double>> new_mat) {
        RequireSerialSetup();
        if (new_mat->Height() != mat_->Height() || new_mat->Width() != mat_->Width())
            throw std::invalid_argument("AMSPreconditioner::Update: new matrix dimension ("
                + std::to_string(new_mat->Height()) + "x" + std::to_string(new_mat->Width())
                + ") does not match original ("
                + std::to_string(mat_->Height()) + "x" + std::to_string(mat_->Width()) + ")");
        mat_ = new_mat;
        Update();
    }

    // BaseMatrix interface
    int VHeight() const override { return ndof_hc_; }
    int VWidth() const override { return ndof_hc_; }
    bool IsComplex() const override { return false; }

    VecFormat RowFormat() const override { return mat_->RowFormat(); }
    VecFormat ColFormat() const override { return mat_->ColFormat(); }
    AutoVector CreateRowVector() const override { return mat_->CreateRowVector(); }
    AutoVector CreateColVector() const override { return mat_->CreateColVector(); }

    // Const accessors for fused Re/Im preconditioner (ComplexAMSPreconditioner)
    bool IsMatrixReady() const { return matrix_ready_; }
    const SparseMatrix<double>& GetAbc() const { return *A_bc_; }
    const SparseMatrix<double>& GetGrad() const { return *grad_; }
    const SparseMatrix<double>& GetGradT() const { return *grad_t_; }
    const SparseMatrix<double>& GetPix() const { return *Pix_; }
    const SparseMatrix<double>& GetPiy() const { return *Piy_; }
    const SparseMatrix<double>& GetPiz() const { return *Piz_; }
    const SparseMatrix<double>& GetPixT() const { return *Pix_t_; }
    const SparseMatrix<double>& GetPiyT() const { return *Piy_t_; }
    const SparseMatrix<double>& GetPizT() const { return *Piz_t_; }
    const BaseMatrix& GetBG() const {
        if (!B_G_) throw std::runtime_error("AMS beta_zero has no gradient solver");
        return *B_G_;
    }
    const BaseMatrix& GetBPix() const { return *B_Pix_; }
    const BaseMatrix& GetBPiy() const { return *B_Piy_; }
    const BaseMatrix& GetBPiz() const { return *B_Piz_; }

    // Typed accessors for fused DualMult (returns nullptr if not AMGPreconditioner)
    AMGPreconditioner* GetBGAsAMG() const { return dynamic_cast<AMGPreconditioner*>(B_G_.get()); }
    AMGPreconditioner* GetBPixAsAMG() const { return dynamic_cast<AMGPreconditioner*>(B_Pix_.get()); }
    AMGPreconditioner* GetBPiyAsAMG() const { return dynamic_cast<AMGPreconditioner*>(B_Piy_.get()); }
    AMGPreconditioner* GetBPizAsAMG() const { return dynamic_cast<AMGPreconditioner*>(B_Piz_.get()); }
    const std::vector<double>& GetL1Norms() const { return fine_l1_norms_; }
    int GetNdofHC() const { return ndof_hc_; }
    int GetNdofH1() const { return ndof_h1_; }
    double GetCorrectionWeight() const { return correction_weight_; }
    int GetNumSmooth() const { return num_smooth_; }
    int GetCycleType() const { return cycle_type_; }
    bool GetBetaZero() const { return beta_zero_; }
    bool GetReuseHierarchy() const { return reuse_hierarchy_; }
    bool GetMixedPrecision() const { return mixed_precision_; }
    bool GetAutoLineSmoothing() const { return auto_line_smoothing_; }
    /// Pi_x/y/z (and their transposes) share one pattern: one pass serves all three.
    bool GetPiFused() const { return pi_fused_; }
    int GetHierarchyRefreshes() const { return hierarchy_refreshes_; }
    int GetInPlaceUpdates() const { return in_place_updates_; }
    int GetSetupWorkers() const { return setup_workers_; }
    shared_ptr<BitArray> GetFreeDofs() const { return freedofs_; }

    /// Apply one AMS V-cycle: cycle_type=1 -> "01210"
    void Mult(const BaseVector& b, BaseVector& x) const override {
        if (!matrix_ready_) throw std::runtime_error("AMS requires a successful Update before Mult");
        using clock = std::chrono::high_resolution_clock;
        auto tp = clock::now();
        auto elapsed = [&]() {
            auto now = clock::now();
            double dt = std::chrono::duration<double>(now - tp).count();
            tp = now;
            return dt;
        };

        // The matrix gateway may supply a freshly allocated parallel vector.
        // Every entry of x is written before it is read: the first smoother
        // assigns x = b0 / l1 (see FineSmooth), and without smoothing x is zeroed
        // here, so the cycle does not depend on BaseVector::SetScalar behavior
        // across concrete parallel-vector implementations.
        if (num_smooth_ < 1) x.FVDouble() = 0.0;

        // Zero constrained DOFs in RHS (one fused copy-and-mask pass)
        auto& b0 = *b0_;
        {
            auto src = b.FVDouble();
            auto dst = b0.FVDouble();
            if (freedofs_)
                ParallelFor(ndof_hc_, [&](size_t i) { dst[i] = freedofs_->Test(i) ? src[i] : 0.0; });
            else
                ParallelFor(ndof_hc_, [&](size_t i) { dst[i] = src[i]; });
        }
        ProjectGradientKernel(b0);
        t_bc_ += elapsed();

        if (cycle_type_ == 7) {
            FineSmooth(b0, x, true); t_smooth_ += elapsed();
            GradientCorrect(b0, x); t_grad_ += elapsed();
            FineSmooth(b0, x); t_smooth_ += elapsed();
            NodalCorrect(b0, x); t_nodal_ += elapsed();
            FineSmooth(b0, x); t_smooth_ += elapsed();
            GradientCorrect(b0, x); t_grad_ += elapsed();
            FineSmooth(b0, x); t_smooth_ += elapsed();
        } else if (num_smooth_ == 1) {
            // 01210 with one sweep: run the cycle in the work vector and let the
            // last smoother write x = w + (b0 - A w) / l1, masked, in one pass.
            auto& w = *w_;
            FineSmooth(b0, w, true); t_smooth_ += elapsed();
            GradientCorrect(b0, w); t_grad_ += elapsed();
            NodalCorrect(b0, w); t_nodal_ += elapsed();
            GradientCorrect(b0, w); t_grad_ += elapsed();
            FinalSmoothInto(b0, w, x); t_smooth_ += elapsed();
            ProjectGradientKernel(x); t_bc_ += elapsed();
            mult_count_++;
            PrintMultBreakdown();
            return;
        } else {
            // 01210 (default, cycle_type=1)
            FineSmooth(b0, x, true); t_smooth_ += elapsed();
            GradientCorrect(b0, x); t_grad_ += elapsed();
            NodalCorrect(b0, x); t_nodal_ += elapsed();
            GradientCorrect(b0, x); t_grad_ += elapsed();
            FineSmooth(b0, x); t_smooth_ += elapsed();
        }

        ProjectGradientKernel(x);

        // Zero constrained DOFs in output
        if (freedofs_) {
            auto fv = x.FVDouble();
            ParallelFor(ndof_hc_, [&](size_t i) {
                if (!freedofs_->Test(i)) fv[i] = 0;
            });
        }
        t_bc_ += elapsed();

        mult_count_++;
        PrintMultBreakdown();
    }

    void PrintMultBreakdown() const {
        if (print_level_ >= 1 && mult_count_ == 25) {
            std::cout << "\n  AMS Mult x" << mult_count_ << " breakdown:"
                      << " smooth=" << t_smooth_ << "s"
                      << " grad=" << t_grad_ << "s"
                      << " nodal=" << t_nodal_ << "s"
                      << " bc=" << t_bc_ << "s"
                      << " total=" << (t_smooth_+t_grad_+t_nodal_+t_bc_) << "s"
                      << std::endl;
            std::cout << "  AMS correction subphases: residual=" << t_residual_
                      << "s restrict=" << t_restrict_ << "s auxiliary=" << t_auxiliary_
                      << "s prolong=" << t_prolong_ << "s" << std::endl;
        }
    }

    /// x = w + (b - A_bc w) / l1 on free dofs, 0 on constrained ones, in one
    /// pass (the last l1-Jacobi sweep of the 01210 cycle written to the output).
    void FinalSmoothInto(const BaseVector& b, const BaseVector& w, BaseVector& x) const {
        auto fb = b.FVDouble();
        auto fw = w.FVDouble();
        auto fx = x.FVDouble();
        const auto& A = *A_bc_;
        const float* vf = mixed_precision_ ? abc_values_f_.data() : nullptr;
        ParallelForRange(ndof_hc_, [&](IntRange range) {
            for (auto i : range) {
                if (freedofs_ && !freedofs_->Test(i)) { fx[i] = 0.0; continue; }
                auto cols = A.GetRowIndices(i);
                double s = fb[i];
                if (vf) {
                    const float* v = vf + A.First(i);
                    for (int j = 0; j < cols.Size(); j++) s -= double(v[j]) * fw[cols[j]];
                } else {
                    auto vals = A.GetRowValues(i);
                    for (int j = 0; j < cols.Size(); j++) s -= vals[j] * fw[cols[j]];
                }
                fx[i] = fw[i] + s / fine_l1_norms_[i];
            }
        });
    }

    void MultTrans(const BaseVector& b, BaseVector& x) const override {
        Mult(b, x);
    }

private:
    shared_ptr<SparseMatrix<double>> mat_;
    shared_ptr<SparseMatrix<double>> A_bc_;  // BC-modified matrix (identity rows for constrained DOFs)
    shared_ptr<SparseMatrix<double>> grad_;
    shared_ptr<BitArray> freedofs_;
    int ndof_hc_, ndof_h1_;
    int cycle_type_;
    int num_smooth_;
    int print_level_;
    double correction_weight_;
    int subspace_solver_;  // 0=AMGPreconditioner, 1=SparseCholesky
    double amg_theta_;     // AMG strength threshold (preserved for Update)
    const bool beta_zero_; // Pure curl-curl: omit G correction and its hierarchy.
    size_t matrix_version_ = 0;
    bool matrix_ready_ = true;
    const bool reuse_hierarchy_; // Update(): frozen AMG coarsening, refreshed Galerkin matrices.
    const bool mixed_precision_; // Residual SpMVs inside the cycle read float32 value mirrors.
    // Empty gradient rows are dofs outside the edge space (e.g. BDDC wirebasket
    // face dofs): the fine smoother covers them, the auxiliary spaces do not.
    const bool smoothing_only_rows_;
    // Auxiliary AMGs stop coarsening where it stalls and solve a small coarsest
    // level with a dense inverse (AMGPreconditioner::SetLeanCoarse).
    const bool lean_coarse_;
    const bool auto_line_smoothing_;
    const std::vector<int> pmis_rank_;
    const int line_max_length_;
    const bool line_rank_ties_;
    const int line_min_length_;
    const int paired_dense_coarse_max_;
    // Optional physical edge vectors (x, y, z per row of G). Empty: G * coord.
    // A periodic G has representative vertex columns, so G * coord would give
    // the vector across the period on edges touching the periodic faces.
    const std::array<std::vector<double>, 3> edge_vectors_;
    std::vector<float> abc_values_f_;  // float32 mirror of A_bc_ (mixed precision only)
    std::vector<float> pi_values_f_, pit_values_f_;  // interleaved Pi / Pi^T values (mixed, fused)
    int hierarchy_refreshes_ = 0;
    int in_place_updates_ = 0;   // Updates whose auxiliary products ran on fixed patterns.
    bool row_refresh_ = false;   // last Update changed values in place (row-tracked)
    std::vector<char> changed_edges_, changed_nodes_, changed_gradient_nodes_;
    int pi_shared_pattern_ = -1; // Pi_x/y/z, transposes and products share patterns (-1 unknown).
    bool pi_fused_ = false;      // Pi_x/y/z and their transposes share patterns (set in SetupGeometry).
    shared_ptr<SparseMatrix<double>> pattern_source_;  // matrix A_bc_ was last built from
    int setup_workers_ = 0;

    // Gradient subspace
    shared_ptr<SparseMatrix<double>> grad_t_;  // G^T
    shared_ptr<SparseMatrix<double>> A_G_;     // G^T * A * G
    shared_ptr<BaseMatrix> B_G_;               // Solver for A_G (AMG or direct)
    bool project_gradient_ = false;
    shared_ptr<SparseMatrixTM<double>> gradient_gram_;
    shared_ptr<BaseMatrix> gradient_gram_inverse_;
    mutable std::unique_ptr<VVector<double>> projection_rhs_, projection_potential_;

    // Nodal subspace (component-wise Pix, Piy, Piz)
    shared_ptr<SparseMatrix<double>> Pix_, Piy_, Piz_;
    shared_ptr<SparseMatrix<double>> Pix_t_, Piy_t_, Piz_t_;
    shared_ptr<SparseMatrix<double>> A_Pix_, A_Piy_, A_Piz_;
    shared_ptr<BaseMatrix> B_Pix_, B_Piy_, B_Piz_;

    // Fine-grid l1-Jacobi smoother norms
    std::vector<double> fine_l1_norms_;

    // Work vectors
    mutable std::unique_ptr<VVector<double>> b0_;  // Modified RHS (constrained DOFs zeroed)
    mutable std::unique_ptr<VVector<double>> r0_;  // Fine residual
    mutable std::unique_ptr<VVector<double>> w_;   // Cycle iterate (01210, one sweep)
    mutable std::unique_ptr<VVector<double>> r_G_, g_G_;      // Gradient space
    mutable std::unique_ptr<VVector<double>> r_Pix_, g_Pix_;  // Pix space
    mutable std::unique_ptr<VVector<double>> r_Piy_, g_Piy_;  // Piy space
    mutable std::unique_ptr<VVector<double>> r_Piz_, g_Piz_;  // Piz space

    // Accumulated timing (mutable for const Mult)
    mutable int mult_count_ = 0;
    mutable double t_smooth_ = 0, t_grad_ = 0, t_nodal_ = 0, t_bc_ = 0;
    mutable double t_residual_ = 0, t_restrict_ = 0, t_auxiliary_ = 0, t_prolong_ = 0;

    template <class F> void ProfileCorrection(double& seconds, F&& action) const {
        if (print_level_ == 0) { action(); return; }
        auto start = std::chrono::steady_clock::now();
        action();
        seconds += std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
    }

    // =====================================================================
    // Setup: split into geometry (one-time) + matrix (per-Update) + alloc
    // =====================================================================
    void Setup(const std::vector<double>& cx,
               const std::vector<double>& cy,
               const std::vector<double>& cz) {
        auto t_total = std::chrono::high_resolution_clock::now();
        if (print_level_ > 0)
            std::cout << "AMSPreconditioner setup: HC=" << ndof_hc_
                      << " H1=" << ndof_h1_ << std::flush;

        // Phase 1: Geometry-dependent setup (one-time)
        SetupGeometry(cx, cy, cz);

        // Phase 2: Matrix-dependent setup (repeated on Update)
        RebuildMatrix();

        // Phase 3: Work vector allocation (one-time)
        AllocateWorkVectors();
        // Correction weight
        if (correction_weight_ <= 0.0)
            correction_weight_ = 1.0;
        if (print_level_ > 0)
            std::cout << "\n  correction_weight = " << correction_weight_;

        auto t_end = std::chrono::high_resolution_clock::now();
        if (print_level_ > 0)
            std::cout << "\n  AMSPreconditioner setup complete: "
                      << std::chrono::duration<double>(t_end - t_total).count()
                      << "s total" << std::endl;
    }

    void SetupGradientProjection() {
        const int n = ndof_h1_;
        Array<int> row, col;
        Array<double> value;
        auto active = make_shared<BitArray>(n);
        active->Set();
        std::vector<int> parent(n);
        for (int i = 0; i < n; ++i) parent[i] = i;
        auto root = [&](int i) {
            while (parent[i] != i) {
                parent[i] = parent[parent[i]];
                i = parent[i];
            }
            return i;
        };
        for (int e = 0; e < ndof_hc_; ++e) {
            auto ids = grad_->GetRowIndices(e);
            auto weights = grad_->GetRowValues(e);
            if (ids.Size() == 0) continue;
            if (ids.Size() != 2 || weights[0] == 0.0 || weights[0] != -weights[1])
                throw std::invalid_argument("AMS gradient projection requires edge incidence rows");
            parent[root(ids[0])] = root(ids[1]);
            for (int i = 0; i < 2; ++i)
                for (int j = 0; j < 2; ++j) {
                    row.Append(ids[i]);
                    col.Append(ids[j]);
                    value.Append(weights[i] * weights[j]);
                }
        }
        if (row.Size() == 0) return;
        for (int i = 0; i < n; ++i)
            if (root(i) == i) active->Clear(i);
        gradient_gram_ = SparseMatrix<double>::CreateFromCOO(row, col, value, n, n);
        gradient_gram_->SetInverseType("sparsecholesky");
        gradient_gram_inverse_ = gradient_gram_->InverseMatrix(active);
        projection_rhs_ = std::make_unique<VVector<double>>(n);
        projection_potential_ = std::make_unique<VVector<double>>(n);
    }

    void ProjectGradientKernel(BaseVector& v) const {
        if (!project_gradient_ || !gradient_gram_inverse_) return;
        grad_t_->Mult(v, *projection_rhs_);
        DeterministicCoarseSolve(*gradient_gram_inverse_, *projection_rhs_, *projection_potential_);
        grad_->MultAdd(-1.0, *projection_potential_, v);
    }

    // =====================================================================
    // SetupGeometry: Pi matrices + transposes (geometry-only, one-time)
    // =====================================================================
    void SetupGeometry(const std::vector<double>& cx,
                       const std::vector<double>& cy,
                       const std::vector<double>& cz) {
        // Parallel region (setup runs outside any caller TaskManager).
#ifndef RADIA_AMS_SERIAL_AMS_SETUP
        ngcore::RegionTaskManager tasks;
#endif
        auto t_geometry = std::chrono::steady_clock::now();
        BuildPiComponents(cx, cy, cz);
        grad_t_ = dynamic_pointer_cast<SparseMatrix<double>>(grad_->CreateTranspose(true));
        // Pi_d has G's pattern, so Pi_d^T has G^T's: copy it and read each
        // value from the edge row of Pi_d (an exact transpose, one transposition).
        Pix_t_ = make_shared<SparseMatrix<double>>(*grad_t_);
        Piy_t_ = make_shared<SparseMatrix<double>>(*grad_t_);
        Piz_t_ = make_shared<SparseMatrix<double>>(*grad_t_);
        ParallelFor(ndof_h1_, [&](size_t v) {
            auto edges = grad_t_->GetRowIndices(v);
            auto tx = Pix_t_->GetRowValues(v);
            auto ty = Piy_t_->GetRowValues(v);
            auto tz = Piz_t_->GetRowValues(v);
            for (int j = 0; j < edges.Size(); j++) {
                const int e = edges[j];
                auto ends = Pix_->GetRowIndices(e);
                int k = 0;
                while (k < ends.Size() && ends[k] != int(v)) k++;
                tx[j] = Pix_->GetRowValues(e)[k];
                ty[j] = Piy_->GetRowValues(e)[k];
                tz[j] = Piz_->GetRowValues(e)[k];
            }
        });
        // Pi_x/y/z are built on G's pattern; when their transposes share one
        // pattern too, restriction and prolongation run as single sweeps.
        pi_fused_ = SameSparsityPattern(*Pix_, *Piy_) && SameSparsityPattern(*Pix_, *Piz_)
            && SameSparsityPattern(*Pix_t_, *Piy_t_) && SameSparsityPattern(*Pix_t_, *Piz_t_);
        if (mixed_precision_ && pi_fused_) {
            // Geometry-only: interleaved (x, y, z) float32 values per entry.
            auto interleave = [](const SparseMatrix<double>& X, const SparseMatrix<double>& Y,
                                 const SparseMatrix<double>& Z, std::vector<float>& out) {
                auto vx = X.AsVector().FVDouble(), vy = Y.AsVector().FVDouble(), vz = Z.AsVector().FVDouble();
                out.resize(3 * vx.Size());
                ParallelFor(vx.Size(), [&](size_t k) {
                    out[3 * k] = float(vx[k]); out[3 * k + 1] = float(vy[k]); out[3 * k + 2] = float(vz[k]);
                });
            };
            interleave(*Pix_, *Piy_, *Piz_, pi_values_f_);
            interleave(*Pix_t_, *Piy_t_, *Piz_t_, pit_values_f_);
        }
        if (print_level_ > 0)
            std::cout << "\n  Geometry (Pi, transposes): "
                      << std::chrono::duration<double>(std::chrono::steady_clock::now() - t_geometry).count()
                      << "s" << std::flush;
    }

    /// G^T A G is symmetric, but independently accumulated triangles can
    /// disagree when curl energy cancels in the gradient space.
    void SymmetrizeGradientGalerkin(const std::vector<char>* changed_rows) {
        auto& matrix = *A_G_;
        auto entries = matrix.AsVector().FVDouble();
        ParallelFor(matrix.Height(), [&](size_t i) {
            const auto cols = matrix.GetRowIndices(i);
            auto values = matrix.GetRowValues(i);
            for (int k = 0; k < cols.Size(); ++k) {
                const size_t j = cols[k];
                const size_t opposite = matrix.GetPositionTest(j, i);
                if (opposite == std::numeric_limits<size_t>::max()) {
                    if (values[k] != 0.0)
                        throw std::runtime_error("AMS gradient Galerkin pattern is not symmetric");
                    continue;
                }
                if (j < i) continue;
                const double upper = values[k], lower = entries[opposite];
                if (!FiniteAMGCoefficient(upper) || !FiniteAMGCoefficient(lower))
                    throw std::runtime_error("AMS gradient Galerkin matrix is nonfinite");
                if (j == i || upper == lower) continue;
                // A symmetric input update can change a projected coefficient
                // only if both rows were affected. For a partially refreshed
                // pair, retain the already-symmetrized value of the unchanged row.
                const bool changed_i = !changed_rows || (*changed_rows)[i];
                const bool changed_j = !changed_rows || (*changed_rows)[j];
                const double value = !changed_i ? upper :
                    !changed_j ? lower : 0.5 * upper + 0.5 * lower;
                values[k] = entries[opposite] = value;
            }
        });
    }

    // =====================================================================
    // RebuildMatrix: A_bc, Galerkin projections, AMG, l1 norms
    // Called on every Update() — geometry is preserved.
    // =====================================================================
    void RebuildMatrix(bool allow_reuse = true) {
        setup_workers_ = 0;
        auto t_rebuild = std::chrono::high_resolution_clock::now();

        // reuse_hierarchy with an unchanged sparsity pattern: refresh A_bc and
        // the auxiliary Galerkin matrices in place (numeric products only).
        auto t0 = std::chrono::high_resolution_clock::now();
        bool in_place = false;
        {
#ifndef RADIA_AMS_SERIAL_AMS_SETUP
        ngcore::RegionTaskManager tasks;
#endif
            ValidateAMSMatrix(*mat_, freedofs_.get(), /*check_diagonal=*/true);
            // A SparseMatrix never changes its pattern, so the matrix object
            // A_bc was last built from needs no comparison.
            in_place = allow_reuse && reuse_hierarchy_ && A_bc_ && A_Pix_ && A_Piy_ && A_Piz_
                && (beta_zero_ || A_G_)
                && (mat_ == pattern_source_ || SameSparsityPattern(*mat_, *A_bc_));
            if (in_place) {
                // Track the rows whose values change: between Newton steps only
                // the nonlinear elements' rows do, and each dependent row below
                // is recomputed exactly as in a full refresh.
                std::vector<char> changed_edges;
                if (freedofs_) FillBCModifiedValuesTracked(*mat_, *freedofs_, *A_bc_, changed_edges);
                else { A_bc_ = mat_; changed_edges.assign(ndof_hc_, 1); }
                changed_edges_ = changed_edges;
                changed_nodes_ = AffectedGalerkinRows(*Pix_t_, changed_edges);
                const auto node_rows = FlaggedRows(changed_nodes_);
                if (pi_shared_pattern_ < 0)
                    pi_shared_pattern_ = SameSparsityPattern(*Pix_, *Piy_) && SameSparsityPattern(*Pix_, *Piz_)
                        && SameSparsityPattern(*Pix_t_, *Piy_t_) && SameSparsityPattern(*Pix_t_, *Piz_t_)
                        && SameSparsityPattern(*A_Pix_, *A_Piy_) && SameSparsityPattern(*A_Pix_, *A_Piz_);
                const int* nr = node_rows.data();
                const size_t nn = node_rows.size();
                const bool nodal = pi_shared_pattern_
                    ? FusedPiProducts(nr, nn)
                    : GalerkinProductOnPatternRows(*Pix_t_, *A_bc_, *Pix_, *A_Pix_, nr, nn)
                      && GalerkinProductOnPatternRows(*Piy_t_, *A_bc_, *Piy_, *A_Piy_, nr, nn)
                      && GalerkinProductOnPatternRows(*Piz_t_, *A_bc_, *Piz_, *A_Piz_, nr, nn);
                bool gradient = beta_zero_;
                if (!beta_zero_) {
                    const auto grad_rows = FlaggedRows(AffectedGalerkinRows(*grad_t_, changed_edges));
                    gradient = GalerkinProductOnPatternRows(*grad_t_, *A_bc_, *grad_, *A_G_,
                                                            grad_rows.data(), grad_rows.size());
                    changed_gradient_nodes_ = AffectedGalerkinRows(*grad_t_, changed_edges);
                }
                in_place = nodal && gradient;
            }
        }
        if (!in_place) pi_shared_pattern_ = -1;  // the products below get new patterns
        pattern_source_ = mat_;
        if (!in_place) {
#ifndef RADIA_AMS_SERIAL_AMS_SETUP
        ngcore::RegionTaskManager tasks;
#endif
            // 1. Create BC-modified matrix (identity rows for constrained DOFs).
            if (freedofs_) {
                A_bc_ = CreateBCModifiedMatrix(*mat_, *freedofs_);
            } else {
                A_bc_ = mat_;
            }

            // 2. Galerkin projection: A_G = G^T * A_bc * G, etc.
            // The gradient product can cancel the curl contribution almost
            // exactly. Use the two-stage restriction to preserve this cancellation.
            if (!beta_zero_) A_G_ = CompactRestrict(*A_bc_, *grad_, *grad_t_);
            if (pi_fused_) {
                // Native: one symbolic pass for the shared Pi pattern, then the
                // fused numeric pass for all three components.
                // For an element-graph A the pattern of Pi^T A Pi is the vertex
                // graph: every pair of tet vertices is an edge, so it is each
                // vertex and its edge neighbours (read off Pi^T). Any other A
                // falls back to the full symbolic product.
                A_Pix_ = VertexEdgePattern();
                A_Piy_ = make_shared<SparseMatrix<double>>(*A_Pix_);
                A_Piz_ = make_shared<SparseMatrix<double>>(*A_Pix_);
                pi_shared_pattern_ = 1;
                if (!FusedPiProducts()) {
                    A_Pix_ = GalerkinPattern(*Pix_t_, *A_bc_, *Pix_);
                    A_Piy_ = make_shared<SparseMatrix<double>>(*A_Pix_);
                    A_Piz_ = make_shared<SparseMatrix<double>>(*A_Pix_);
                    if (!FusedPiProducts())
                        throw std::runtime_error("AMSPreconditioner: Pi product outside its own pattern");
                }
            } else {
                A_Pix_ = CompactRestrict(*A_bc_,*Pix_,*Pix_t_);
                A_Piy_ = CompactRestrict(*A_bc_,*Piy_,*Piy_t_);
                A_Piz_ = CompactRestrict(*A_bc_,*Piz_,*Piz_t_);
            }
        }
        auto t1 = std::chrono::high_resolution_clock::now();
        double dt_restrict = std::chrono::duration<double>(t1 - t0).count();

        if (print_level_ > 0) {
            std::cout << (!in_place ? "\n  Galerkin restrict: "
                          : pi_shared_pattern_ == 1 ? "\n  Galerkin refresh (fixed pattern, fused Pi): "
                                                    : "\n  Galerkin refresh (fixed pattern): ")
                      << dt_restrict << "s";
            if (beta_zero_) std::cout << " beta_zero: gradient hierarchy omitted";
            else std::cout << " A_G=" << A_G_->Height() << "x" << A_G_->Width()
                           << " nnz=" << A_G_->NZE();
            std::cout << std::flush;
        }

        // 3. Fix zero rows: set diag = 1.0 for truly zero rows.
        {
#ifndef RADIA_AMS_SERIAL_AMS_SETUP
        ngcore::RegionTaskManager tasks;
#endif
            if (!beta_zero_) {
                SymmetrizeGradientGalerkin(in_place ? &changed_gradient_nodes_ : nullptr);
                FixZeroRows(*A_G_);
            }
            FixZeroRows(*A_Pix_);
            FixZeroRows(*A_Piy_);
            FixZeroRows(*A_Piz_);
        }
        row_refresh_ = in_place;

        // 4. Build solvers for auxiliary spaces
        if (subspace_solver_ == 1) {
            if (print_level_ > 0)
                std::cout << "\n  Subspace solver: SparseCholesky (diagnostic)" << std::flush;

            t0 = std::chrono::high_resolution_clock::now();
            if (!beta_zero_) {
                A_G_->SetInverseType("sparsecholesky");
                B_G_ = A_G_->InverseMatrix(shared_ptr<BitArray>(nullptr));
            }
            t1 = std::chrono::high_resolution_clock::now();
            if (print_level_ > 0 && !beta_zero_)
                std::cout << "\n  B_G setup: " << std::chrono::duration<double>(t1 - t0).count()
                          << "s (direct, n=" << A_G_->Height() << ")" << std::flush;

            t0 = std::chrono::high_resolution_clock::now();
            A_Pix_->SetInverseType("sparsecholesky");
            A_Piy_->SetInverseType("sparsecholesky");
            A_Piz_->SetInverseType("sparsecholesky");
            B_Pix_ = A_Pix_->InverseMatrix(shared_ptr<BitArray>(nullptr));
            B_Piy_ = A_Piy_->InverseMatrix(shared_ptr<BitArray>(nullptr));
            B_Piz_ = A_Piz_->InverseMatrix(shared_ptr<BitArray>(nullptr));
            t1 = std::chrono::high_resolution_clock::now();
            if (print_level_ > 0)
                std::cout << "\n  B_Pi setup: " << std::chrono::duration<double>(t1 - t0).count()
                          << "s (direct)" << std::flush;
        } else {
            int min_coarse_aux = 500;
            if (print_level_ > 0)
                std::cout << "\n  Subspace solver: AMGPreconditioner (min_coarse="
                          << min_coarse_aux << ")" << std::flush;

            // reuse_hierarchy: keep the coarsening and interpolation of the
            // first build and refresh only the Galerkin coarse matrices.
            auto existing = [](const shared_ptr<BaseMatrix>& solver) {
                return dynamic_pointer_cast<AMGPreconditioner>(solver);
            };
            const bool refresh = allow_reuse && reuse_hierarchy_ && existing(B_Pix_) && existing(B_Piy_)
                && existing(B_Piz_) && (beta_zero_ || existing(B_G_));
            shared_ptr<AMGPreconditioner> amg_G, amg_Pix, amg_Piy, amg_Piz;
            if (refresh) {
                if (!beta_zero_) amg_G = existing(B_G_);
                amg_Pix = existing(B_Pix_);
                amg_Piy = existing(B_Piy_);
                amg_Piz = existing(B_Piz_);
            } else {
                if (!beta_zero_)
                    amg_G = make_shared<AMGPreconditioner>(A_G_, nullptr, amg_theta_, 25, min_coarse_aux, 1, 0);
                if (amg_G) amg_G->SetConstantNullspace(true);
                amg_Pix = make_shared<AMGPreconditioner>(A_Pix_, nullptr, amg_theta_, 25, min_coarse_aux, 1, 0);
                amg_Piy = make_shared<AMGPreconditioner>(A_Piy_, nullptr, amg_theta_, 25, min_coarse_aux, 1, 0);
                amg_Piz = make_shared<AMGPreconditioner>(A_Piz_, nullptr, amg_theta_, 25, min_coarse_aux, 1, 0);
                if (auto_line_smoothing_) {
                    auto edges = make_shared<AMGPreconditioner::NodalEdges>(ndof_h1_);
                    for (int e=0; e<grad_->Height(); ++e) {
                        auto cols=grad_->GetRowIndices(e);
                        if (cols.Size()!=2 || (freedofs_ && !freedofs_->Test(e))) continue;
                        (*edges)[cols[0]].push_back(cols[1]);
                        (*edges)[cols[1]].push_back(cols[0]);
                    }
                    for (auto& neighbors : *edges) {
                        std::sort(neighbors.begin(),neighbors.end());
                        neighbors.erase(std::unique(neighbors.begin(),neighbors.end()),neighbors.end());
                    }
                    for (const auto& amg : {amg_Pix,amg_Piy,amg_Piz}) {
                        amg->SetLineTopology(edges);
                        amg->SetLineMaxLength(line_max_length_);
                        amg->SetLineMinLength(line_min_length_);
                        amg->SetLineRankTies(line_rank_ties_);
                    }
                }
                // reuse_hierarchy: coarse matrices from the native Galerkin product
                // (the refresh path's numeric pass then runs on those patterns).
                for (auto& amg : {amg_G, amg_Pix, amg_Piy, amg_Piz})
                    if (amg) {
                        // Curl-only blocks are semidefinite on normal terminal levels.
                        amg->SetCoarsePseudoinverse(beta_zero_ ? min_coarse_aux : 64);
                        amg->SetPMISRank(pmis_rank_);
                        amg->SetNativeGalerkin(true);
                        amg->SetMixedPrecision(mixed_precision_);
                        if (lean_coarse_) amg->SetLeanCoarse(0.8, 1024);
                        amg->SetPairedDenseCoarseMaximum(paired_dense_coarse_max_);
                    }
            }

            t0 = std::chrono::high_resolution_clock::now();
            if (refresh) {
                // In-place value changes: refresh only the rows they reach.
                if (!beta_zero_ && !(row_refresh_ && amg_G->RefreshRows(A_G_, changed_gradient_nodes_)))
                    amg_G->Refresh(A_G_);
                if (!(row_refresh_ && amg_Pix->RefreshRows(A_Pix_, changed_nodes_))) amg_Pix->Refresh(A_Pix_);
                if (!(row_refresh_ && amg_Piy->RefreshRows(A_Piy_, changed_nodes_))) amg_Piy->Refresh(A_Piy_);
                if (!(row_refresh_ && amg_Piz->RefreshRows(A_Piz_, changed_nodes_))) amg_Piz->Refresh(A_Piz_);
                hierarchy_refreshes_++;
            } else {
                std::vector<AMGPreconditioner*> all;
                for (auto& amg : {amg_G, amg_Pix, amg_Piy, amg_Piz}) if (amg) all.push_back(amg.get());
                AMGPreconditioner::SetupTogether(all, setup_side_task ? std::function<void()>([this, side = setup_side_task] { side(*this); }) : nullptr);
            }
            setup_workers_ = std::max({beta_zero_ ? 0 : amg_G->SetupWorkers(),
                amg_Pix->SetupWorkers(), amg_Piy->SetupWorkers(), amg_Piz->SetupWorkers()});
            t1 = std::chrono::high_resolution_clock::now();
            if (print_level_ > 0)
                std::cout << (refresh ? "\n  AMG refresh (frozen coarsening and interpolation): "
                                      : "\n  AMG setup (internally parallel hierarchy, serial coarse factorization): ")
                          << std::chrono::duration<double>(t1 - t0).count()
                          << "s, levels: G=" << (amg_G ? amg_G->NumLevels() : 0)
                          << " Px=" << amg_Pix->NumLevels()
                          << " Py=" << amg_Piy->NumLevels()
                          << " Pz=" << amg_Piz->NumLevels() << std::flush;

            if (print_level_ > 0 && !refresh) {
                std::array<double, 7> sum{};
                for (auto& amg : {amg_G, amg_Pix, amg_Piy, amg_Piz})
                    if (amg) for (int k = 0; k < 7; k++) sum[k] += amg->SetupPhases()[k];
                std::cout << "\n  AMG setup phases: strength=" << sum[0] << "s coarsen=" << sum[1]
                          << "s interp=" << sum[2] << "s transpose=" << sum[3] << "s galerkin=" << sum[4]
                          << "s l1+alloc=" << sum[5] << "s coarse_factor=" << sum[6] << "s" << std::flush;
            }
            B_G_ = amg_G;
            B_Pix_ = amg_Pix;
            B_Piy_ = amg_Piy;
            B_Piz_ = amg_Piz;
            // Preserve point smoothing when detection finds no lines. In
            // the unconstrained curl-only line path, project both sides of
            // AMS onto the complement of the discrete gradient range.
            project_gradient_ = beta_zero_ && auto_line_smoothing_ && !freedofs_
                && (amg_Pix->LineBlocks() || amg_Piy->LineBlocks() || amg_Piz->LineBlocks());
            if (project_gradient_ && !gradient_gram_inverse_)
                SetupGradientProjection();
        }

        // 5. Float mirror and truncated l1 norms for the fine-grid smoother,
        // in a parallel region (the coarse factorizations above stay outside).
        {
#ifndef RADIA_AMS_SERIAL_AMS_SETUP
        ngcore::RegionTaskManager tasks;
#endif
            // After an in-place update only the changed rows need new values.
            const bool rows_only = row_refresh_ && changed_edges_.size() == size_t(ndof_hc_)
                && fine_l1_norms_.size() == size_t(ndof_hc_)
                && (!mixed_precision_ || abc_values_f_.size() == A_bc_->NZE());
            const std::vector<int> rows = rows_only ? FlaggedRows(changed_edges_) : std::vector<int>();
            if (mixed_precision_) {
                if (rows_only) {
                    auto values = A_bc_->AsVector().FVDouble();
                    ParallelFor(rows.size(), [&](size_t r) {
                        for (size_t k = A_bc_->First(rows[r]); k < A_bc_->First(rows[r] + 1); k++)
                            abc_values_f_[k] = float(values[k]);
                    });
                } else {
                    MirrorValues(*A_bc_, abc_values_f_);
                }
            }
            fine_l1_norms_.resize(ndof_hc_);
            ParallelFor(rows_only ? rows.size() : size_t(ndof_hc_), [&](size_t r) {
                const size_t i = rows_only ? size_t(rows[r]) : r;
                auto cols = A_bc_->GetRowIndices(i);
                auto vals = A_bc_->GetRowValues(i);
                double diag = 0, off_diag = 0;
                for (int j = 0; j < cols.Size(); j++) {
                    if (cols[j] == (int)i)
                        diag = vals[j];
                    else
                        off_diag += std::abs(vals[j]);
                }
                double temp = diag + 0.5 * off_diag;
                if (diag <= 0) {
                    const double norm = std::abs(diag) + off_diag;
                    fine_l1_norms_[i] = SafeAMSSmootherNorm(norm);
                } else if (temp <= (4.0/3.0) * diag)
                    fine_l1_norms_[i] = SafeAMSSmootherNorm(diag);
                else
                    fine_l1_norms_[i] = SafeAMSSmootherNorm(temp);
            });
        }

        if (in_place) in_place_updates_++;
        if (print_level_ > 0) {
            auto t_end = std::chrono::high_resolution_clock::now();
            std::cout << "\n  RebuildMatrix: "
                      << std::chrono::duration<double>(t_end - t_rebuild).count()
                      << "s" << std::flush;
        }
    }

    // =====================================================================
    // AllocateWorkVectors (one-time, sizes depend on DOF counts only)
    // =====================================================================
    void AllocateWorkVectors() {
        b0_ = std::make_unique<VVector<double>>(ndof_hc_);
        r0_ = std::make_unique<VVector<double>>(ndof_hc_);
        w_ = std::make_unique<VVector<double>>(ndof_hc_);
        if (!beta_zero_) {
            r_G_ = std::make_unique<VVector<double>>(ndof_h1_);
            g_G_ = std::make_unique<VVector<double>>(ndof_h1_);
        }
        r_Pix_ = std::make_unique<VVector<double>>(ndof_h1_);
        g_Pix_ = std::make_unique<VVector<double>>(ndof_h1_);
        r_Piy_ = std::make_unique<VVector<double>>(ndof_h1_);
        g_Piy_ = std::make_unique<VVector<double>>(ndof_h1_);
        r_Piz_ = std::make_unique<VVector<double>>(ndof_h1_);
        g_Piz_ = std::make_unique<VVector<double>>(ndof_h1_);
    }

    // =====================================================================
    // Build Pi component matrices from G and coordinates
    // =====================================================================
    // Kolev-Vassilevski formula:
    //   Gd[e] = (G * coord_d)[e] = edge vector in d-direction
    //   Pix[e, v] = |G[e,v]| * 0.5 * Gx[e]
    //   Piy[e, v] = |G[e,v]| * 0.5 * Gy[e]
    //   Piz[e, v] = |G[e,v]| * 0.5 * Gz[e]
    //
    // For edge (v1,v2) with G[e,v1]=-1, G[e,v2]=+1:
    //   Gx[e] = x[v2] - x[v1] (edge vector x-component)
    //   Pix[e,v1] = Pix[e,v2] = 0.5 * (x[v2] - x[v1])
    //
    // Both vertices get the SAME value (half the edge vector).
    // This is the correct Nedelec interpolation operator.
    void BuildPiComponents(const std::vector<double>& cx,
                           const std::vector<double>& cy,
                           const std::vector<double>& cz) {
        int nedges = grad_->Height();

        // Step 1: Compute Gd[e] = (G * coord_d)[e] for d=x,y,z
        // This is the edge vector in each coordinate direction.
        std::vector<double> Gx(nedges, 0.0), Gy(nedges, 0.0), Gz(nedges, 0.0);
        const bool given = !edge_vectors_[0].empty();
        if (given)
            for (const auto& component : edge_vectors_)
                if ((int)component.size() != nedges)
                    throw std::runtime_error("AMSPreconditioner: edge vector size mismatch with G rows");
        if (given) {
            Gx = edge_vectors_[0]; Gy = edge_vectors_[1]; Gz = edge_vectors_[2];
        } else
        ParallelFor(nedges, [&](size_t e) {
            auto cols = grad_->GetRowIndices(e);
            auto vals = grad_->GetRowValues(e);
            double gx = 0, gy = 0, gz = 0;
            for (int j = 0; j < cols.Size(); j++) {
                int v = cols[j];
                gx += vals[j] * cx[v];
                gy += vals[j] * cy[v];
                gz += vals[j] * cz[v];
            }
            Gx[e] = gx;
            Gy[e] = gy;
            Gz[e] = gz;
        });

        // Step 2: Build Pi matrices with same sparsity as G
        Array<int> cnt(nedges);
        for (int i = 0; i < nedges; i++)
            cnt[i] = grad_->GetRowIndices(i).Size();

        Pix_ = make_shared<SparseMatrix<double>>(cnt, ndof_h1_);
        Piy_ = make_shared<SparseMatrix<double>>(cnt, ndof_h1_);
        Piz_ = make_shared<SparseMatrix<double>>(cnt, ndof_h1_);

        double* Gd_ptrs[3] = {Gx.data(), Gy.data(), Gz.data()};
        SparseMatrix<double>* Pi_mats[3] = {Pix_.get(), Piy_.get(), Piz_.get()};

        ParallelFor(nedges, [&](size_t e) {
            auto g_cols = grad_->GetRowIndices(e);
            auto g_vals = grad_->GetRowValues(e);

            for (int d = 0; d < 3; d++) {
                auto pi_cols = Pi_mats[d]->GetRowIndices(e);
                auto pi_vals = Pi_mats[d]->GetRowValues(e);

                for (int j = 0; j < g_cols.Size(); j++) {
                    pi_cols[j] = g_cols[j];
                    // Pi formula: |G[e,v]| * 0.5 * Gd[e]
                    pi_vals[j] = std::abs(g_vals[j]) * 0.5 * Gd_ptrs[d][e];
                }
            }
        });
    }

    /// Zero matrix on the vertex graph read off Pi^T (= |G|^T): row v holds v
    /// and the other endpoint of each of its edges, sorted.
    shared_ptr<SparseMatrix<double>> VertexEdgePattern() const {
        Array<int> counts(ndof_h1_);
        std::atomic<bool> valid{true};
        auto collect = [&](size_t v, std::vector<int>& columns) {
            columns.clear();
            columns.push_back(int(v));
            for (int edge : Pix_t_->GetRowIndices(v)) {
                auto indices = grad_->GetRowIndices(edge);
                auto values = grad_->GetRowValues(edge);
                int other = -1, nonzeros = 0;
                bool contains_vertex = false;
                for (size_t k = 0; k < indices.Size(); ++k) {
                    if (values[k] == 0) continue;
                    ++nonzeros;
                    if (indices[k] == int(v)) contains_vertex = true;
                    else other = indices[k];
                }
                if (nonzeros != 2 || !contains_vertex || other < 0) {
                    return false;
                }
                columns.push_back(other);
            }
            std::sort(columns.begin(), columns.end());
            columns.erase(std::unique(columns.begin(), columns.end()), columns.end());
            return true;
        };
        ParallelForRange(ndof_h1_, [&](IntRange range) {
            std::vector<int> columns;
            for (auto v : range) {
                if (!collect(v, columns)) {
                    valid.store(false, std::memory_order_relaxed);
                    return;
                }
                counts[v] = int(columns.size());
            }
        });
        if (!valid.load(std::memory_order_relaxed)) return GalerkinPattern(*Pix_t_, *A_bc_, *Pix_);
        auto C = make_shared<SparseMatrix<double>>(counts, ndof_h1_);
        ParallelForRange(ndof_h1_, [&](IntRange range) {
            std::vector<int> columns;
            for (auto v : range) {
                collect(v, columns);
                std::copy(columns.begin(), columns.end(), C->GetRowIndices(v).Data());
                C->GetRowValues(v) = 0.0;
            }
        });
        return C;
    }

    /// Pi_d^T A_bc Pi_d for d = x, y, z in one sweep of A_bc, on the existing
    /// patterns of A_Pix/y/z. The three Pi share G's pattern, so their
    /// transposes and products share theirs (checked by the caller); only the
    /// values differ. Returns false (values unspecified) when a nonzero
    /// contribution falls outside the pattern.
    bool FusedPiProducts(const int* rows = nullptr, size_t nrows = size_t(-1)) {
        auto& Cx = *A_Pix_;
        auto& Cy = *A_Piy_;
        auto& Cz = *A_Piz_;
        std::atomic<bool> inside{true};
        const int width = Cx.Width();
        if (!rows) nrows = Cx.Height();
        ParallelForRange(nrows, [&](IntRange range) {
            std::vector<int> marker(width, -1);
            for (auto r : range) {
                const size_t u = rows ? size_t(rows[r]) : size_t(r);
                auto ccols = Cx.GetRowIndices(u);
                auto cx = Cx.GetRowValues(u);
                auto cy = Cy.GetRowValues(u);
                auto cz = Cz.GetRowValues(u);
                for (int p = 0; p < ccols.Size(); p++) {
                    marker[ccols[p]] = p;
                    cx[p] = cy[p] = cz[p] = 0.0;
                }
                auto ecols = Pix_t_->GetRowIndices(u);
                auto tx = Pix_t_->GetRowValues(u);
                auto ty = Piy_t_->GetRowValues(u);
                auto tz = Piz_t_->GetRowValues(u);
                for (int a = 0; a < ecols.Size(); a++) {
                    const int e = ecols[a];
                    auto kcols = A_bc_->GetRowIndices(e);
                    auto kvals = A_bc_->GetRowValues(e);
                    for (int b = 0; b < kcols.Size(); b++) {
                        const double w = kvals[b];
                        if (w == 0.0) continue;
                        const double wx = tx[a] * w, wy = ty[a] * w, wz = tz[a] * w;
                        const int k = kcols[b];
                        auto jcols = Pix_->GetRowIndices(k);
                        auto px = Pix_->GetRowValues(k);
                        auto py = Piy_->GetRowValues(k);
                        auto pz = Piz_->GetRowValues(k);
                        for (int c = 0; c < jcols.Size(); c++) {
                            const int pos = marker[jcols[c]];
                            if (pos < 0) {
                                if (wx * px[c] != 0.0 || wy * py[c] != 0.0 || wz * pz[c] != 0.0)
                                    inside.store(false, std::memory_order_relaxed);
                                continue;
                            }
                            cx[pos] += wx * px[c];
                            cy[pos] += wy * py[c];
                            cz[pos] += wz * pz[c];
                        }
                    }
                }
                for (int p = 0; p < ccols.Size(); p++) marker[ccols[p]] = -1;
            }
        });
        return inside.load();
    }

    // =====================================================================
    // Fine-grid smoother: l1-Jacobi (fully TaskManager parallel)
    //
    // x += D_l1^{-1} * (b - A*x) per sweep, where D_l1 = truncated l1 norms.
    // Unlike GS, l1-Jacobi has NO data dependencies between rows, enabling
    // full parallelism via TaskManager. Each sweep requires an explicit
    // residual computation (A*x), which is also parallel (NGSolve SpMV).
    //
    // Reference: Baker et al., "Multigrid Smoothers for Ultraparallel Computing",
    //            SIAM J. Sci. Comput. 33(5), 2011, Remark 6.2.
    // =====================================================================

    /// res = b - A_bc x in one pass over the rows (no separate copy of b); with
    /// mixed precision A_bc's values come from its float32 mirror.
    void ResidualInto(const BaseVector& b, const BaseVector& x, BaseVector& res) const {
        ResidualWithValues(*A_bc_, mixed_precision_ ? abc_values_f_.data() : nullptr, b, x, res);
    }

    void FineSmooth(const BaseVector& b, BaseVector& x, bool initially_zero = false) const {
        // l1-Jacobi: fully parallel, no data dependency between rows.
        // Each sweep: compute residual r = b - A*x, then x += r / l1_norm.
        auto& res = *r0_;
        auto fv_x = x.FVDouble();

        for (int s = 0; s < num_smooth_; s++) {
            if (initially_zero && s == 0) {
                // x = 0 before the first sweep: the sweep is x = b / l1 (x is
                // assigned, so its previous content is never read).
                auto fv_b = b.FVDouble();
                ParallelFor(ndof_hc_, [&](size_t i) { fv_x[i] = fv_b[i] / fine_l1_norms_[i]; });
                continue;
            }
            ResidualInto(b, x, res);
            // Jacobi update: x[i] += r[i] / l1_norm[i] (fully parallel)
            auto fv_r = res.FVDouble();
            ParallelFor(ndof_hc_, [&](size_t i) {
                fv_x[i] += fv_r[i] / fine_l1_norms_[i];
            });
        }
    }

    // =====================================================================
    // Subspace corrections
    // =====================================================================
    void SubspaceCorrect(const SparseMatrix<double>& P,
                         const SparseMatrix<double>& Pt,
                         const BaseMatrix& B,
                         const BaseVector& residual,
                         BaseVector& x,
                         BaseVector& r_c,
                         BaseVector& g_c,
                         const char* label = "") const {
        // Restrict: r_c = P^T * residual
        ProfileCorrection(t_restrict_, [&]() { Pt.Mult(residual, r_c); });

        // Coarse solve: g_c = B^{-1} * r_c (one AMG V-cycle)
        g_c.FVDouble() = 0;
        ProfileCorrection(t_auxiliary_, [&]() {
            if (dynamic_cast<const SparseCholesky<double>*>(&B))
                DeterministicCoarseSolve(B, r_c, g_c);
            else
                B.Mult(r_c, g_c);
        });

        // Prolongate and add: x += omega * P * g_c
        ProfileCorrection(t_prolong_, [&]() { P.MultAdd(correction_weight_, g_c, x); });
    }

    void ComputeResidual(const BaseVector& b, const BaseVector& x, BaseVector& res) const {
        ProfileCorrection(t_residual_, [&]() { ResidualInto(b, x, res); });
    }

    void GradientCorrect(const BaseVector& b, BaseVector& x) const {
        if (beta_zero_) return;
        ComputeResidual(b, x, *r0_);
        SubspaceCorrect(*grad_, *grad_t_, *B_G_, *r0_, x, *r_G_, *g_G_, "G");
    }

    void NodalCorrect(const BaseVector& b, BaseVector& x) const {
        ComputeResidual(b, x, *r0_);

        // Additive Pi corrections: all 3 use the same residual (no recomputation).
        // Saves 2 fine-level SpMVs per AMS cycle vs multiplicative approach.

        // Restrict to all 3 subspaces from same residual (one sweep when the
        // three Pi share a pattern, as built)
        ProfileCorrection(t_restrict_, [&]() {
        if (pi_fused_) {
            auto r = r0_->FVDouble();
            auto rx = r_Pix_->FVDouble();
            auto ry = r_Piy_->FVDouble();
            auto rz = r_Piz_->FVDouble();
            const float* tf = pit_values_f_.empty() ? nullptr : pit_values_f_.data();
            ParallelForRange(ndof_h1_, [&](IntRange range) {
                for (auto v : range) {
                    auto cols = Pix_t_->GetRowIndices(v);
                    double sx = 0.0, sy = 0.0, sz = 0.0;
                    if (tf) {
                        const float* t = tf + 3 * Pix_t_->First(v);
                        for (int j = 0; j < cols.Size(); j++) {
                            const double re = r[cols[j]];
                            sx += double(t[3 * j]) * re; sy += double(t[3 * j + 1]) * re;
                            sz += double(t[3 * j + 2]) * re;
                        }
                    } else {
                        auto tx = Pix_t_->GetRowValues(v);
                        auto ty = Piy_t_->GetRowValues(v);
                        auto tz = Piz_t_->GetRowValues(v);
                        for (int j = 0; j < cols.Size(); j++) {
                            const double re = r[cols[j]];
                            sx += tx[j] * re; sy += ty[j] * re; sz += tz[j] * re;
                        }
                    }
                    rx[v] = sx; ry[v] = sy; rz[v] = sz;
                }
            });
        } else {
            Pix_t_->Mult(*r0_, *r_Pix_);
            Piy_t_->Mult(*r0_, *r_Piy_);
            Piz_t_->Mult(*r0_, *r_Piz_);
        }
        });

        // Solve all 3 (sequential: each AMG uses TaskManager internally)
        ProfileCorrection(t_auxiliary_, [&]() {
        // AMGPreconditioner::Mult initializes its output; other subspace solvers
        // (direct inverses) assign it as well.
        // Sequential on purpose: each AMG V-cycle is internally parallel, and
        // running the three inside one ParallelFor (nested jobs) livelocks.
        if (subspace_solver_ == 1) {
            DeterministicCoarseSolve(*B_Pix_, *r_Pix_, *g_Pix_);
            DeterministicCoarseSolve(*B_Piy_, *r_Piy_, *g_Piy_);
            DeterministicCoarseSolve(*B_Piz_, *r_Piz_, *g_Piz_);
        } else {
            B_Pix_->Mult(*r_Pix_, *g_Pix_);
            B_Piy_->Mult(*r_Piy_, *g_Piy_);
            B_Piz_->Mult(*r_Piz_, *g_Piz_);
        }
        });

        // Prolongate and add all 3 corrections (one sweep when fused)
        ProfileCorrection(t_prolong_, [&]() {
        if (pi_fused_) {
            auto fx = x.FVDouble();
            auto gx = g_Pix_->FVDouble();
            auto gy = g_Piy_->FVDouble();
            auto gz = g_Piz_->FVDouble();
            const double w = correction_weight_;
            const float* pf = pi_values_f_.empty() ? nullptr : pi_values_f_.data();
            ParallelForRange(ndof_hc_, [&](IntRange range) {
                for (auto e : range) {
                    auto cols = Pix_->GetRowIndices(e);
                    double s = 0.0;
                    if (pf) {
                        const float* p = pf + 3 * Pix_->First(e);
                        for (int j = 0; j < cols.Size(); j++) {
                            const int v = cols[j];
                            s += double(p[3 * j]) * gx[v] + double(p[3 * j + 1]) * gy[v]
                                 + double(p[3 * j + 2]) * gz[v];
                        }
                    } else {
                        auto px = Pix_->GetRowValues(e);
                        auto py = Piy_->GetRowValues(e);
                        auto pz = Piz_->GetRowValues(e);
                        for (int j = 0; j < cols.Size(); j++) {
                            const int v = cols[j];
                            s += px[j] * gx[v] + py[j] * gy[v] + pz[j] * gz[v];
                        }
                    }
                    fx[e] += w * s;
                }
            });
        } else {
            Pix_->MultAdd(correction_weight_, *g_Pix_, x);
            Piy_->MultAdd(correction_weight_, *g_Piy_, x);
            Piz_->MultAdd(correction_weight_, *g_Piz_, x);
        }
        });
    }

    // =====================================================================
    // Utility
    // =====================================================================
    /// Create a copy of A with identity rows for constrained DOFs.
    shared_ptr<SparseMatrix<double>> CreateBCModifiedMatrix(
        const SparseMatrix<double>& A, const BitArray& freedofs) const
    {
        int n = A.Height();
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
                    dst_vals[j] = (src_cols[j] == (int)i) ? 1.0 : 0.0;
                } else if (!freedofs.Test(src_cols[j])) {
                    dst_vals[j] = 0.0;
                } else {
                    dst_vals[j] = src_vals[j];
                }
            }
        });
        return B;
    }

    /// Fix zero rows: set diagonal to 1.0 for truly zero rows.
    /// Only modifies rows where the l1 norm is exactly zero (truly zero rows).
    /// Sets diagonal to 1.0 for such rows. Does NOT add epsilon to all diagonals.
    void FixZeroRows(SparseMatrix<double>& A) const {
        int n = A.Height();
        std::atomic<int> n_fixed{0};
        ParallelFor(n, [&](size_t i) {
            auto cols = A.GetRowIndices(i);
            auto vals = A.GetRowValues(i);
            double l1_norm = 0;
            int diag_pos = -1;
            for (int j = 0; j < cols.Size(); j++) {
                l1_norm += std::abs(vals[j]);
                if (cols[j] == (int)i) diag_pos = j;
            }
            if (l1_norm == 0.0 && diag_pos >= 0) {
                vals[diag_pos] = 1.0;
                n_fixed.fetch_add(1, std::memory_order_relaxed);
            }
        });
        if (n_fixed.load() > 0 && print_level_ > 0) {
            std::cout << "\n  FixZeroRows: fixed " << n_fixed.load()
                      << " / " << n << " zero rows" << std::flush;
        }
    }
};

}  // namespace ngla

#endif  // RADIA_AMS_COMPACT_AMS_HPP
