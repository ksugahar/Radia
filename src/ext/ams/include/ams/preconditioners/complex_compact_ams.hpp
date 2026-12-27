/* This Source Code Form is subject to the terms of the Mozilla Public
 * License, v. 2.0. If a copy of the MPL was not distributed with this
 * file, You can obtain one at http://mozilla.org/MPL/2.0/. */

/// @file complex_compact_ams.hpp
/// @brief Complex AMS preconditioner with fused Re/Im SpMV operations
///
/// For complex eddy current problems (A = K + jw*sigma*M), applies AMSPreconditioner
/// to real and imaginary parts with fused matrix operations.
///
/// Key optimization: fine-level SpMV is memory-bandwidth-bound. Loading matrix
/// row data once and processing both Re and Im halves the bandwidth cost.
/// AMG auxiliary cycles can apply the hierarchy to both right-hand sides together.

#ifndef RADIA_AMS_COMPLEX_COMPACT_AMS_HPP
#define RADIA_AMS_COMPLEX_COMPACT_AMS_HPP

#include "compact_ams.hpp"
#include <optional>
#include <array>
#include <atomic>
#include <iostream>
#include <comp.hpp>

namespace ngla {

/// Complex Compact AMS preconditioner with fused Re/Im SpMV.
///
/// Fine-level block Gauss-Seidel, residuals, restriction and prolongation
/// process both real and imaginary components together. Auxiliary AMG cycles
/// share the real hierarchy.
class ComplexAMSPreconditioner : public BaseMatrix {
public:
    ComplexAMSPreconditioner(
        shared_ptr<SparseMatrix<double>> a_real_mat,
        shared_ptr<SparseMatrix<double>> grad_mat,
        shared_ptr<BitArray> freedofs,
        const std::vector<double>& coord_x,
        const std::vector<double>& coord_y,
        const std::vector<double>& coord_z,
        int ndof_complex,
        int cycle_type = 1,
        int print_level = 0,
        double correction_weight = 1.0,
        int subspace_solver = 0,
        int num_smooth = 1,
        bool smoothing_only_rows = false,
        std::optional<bool> lean_coarse = std::nullopt,
        std::array<std::vector<double>, 3> edge_vectors = {},
        bool auto_line_smoothing = false,
        int line_max_length = 256,
        int line_min_length = 16)
        : ndof_complex_(ndof_complex != 0 ? ndof_complex : CheckedAMSHeight(a_real_mat->Height()))
    {
        if (size_t(ndof_complex_) != a_real_mat->Height())
            throw std::invalid_argument("ComplexAMSPreconditioner: ndof_complex is " + std::to_string(ndof_complex_)
                + " but the matrix has " + std::to_string(a_real_mat->Height()) + " rows");
        // The wirebasket flags select their existing lean or sparse policy.
#ifdef RADIA_BLAS_MKL
        const int paired_dense_coarse_maximum = lean_coarse.has_value() ? 0 : 384;
#else
        constexpr int paired_dense_coarse_maximum = 0;
#endif
        // Build the real AMS hierarchy (shared for Re and Im)
        setup_side_task = [this](const AMSPreconditioner& ams) { GrowEdgeBlocks(ams); };
        struct Clear { ~Clear() { setup_side_task = nullptr; } } clear;
        ams_ = make_shared<AMSPreconditioner>(
            a_real_mat, grad_mat, freedofs,
            coord_x, coord_y, coord_z,
            cycle_type, num_smooth, 0.25, print_level, correction_weight,
            subspace_solver, false, false, false, smoothing_only_rows, lean_coarse.value_or(false),
            std::move(edge_vectors), auto_line_smoothing, std::vector<int>{}, line_max_length, false,
            /*lines_with_gradient=*/true, line_min_length, paired_dense_coarse_maximum);

        // Cache accessors
        ndof_hc_ = ams_->GetNdofHC();
        ndof_h1_ = ams_->GetNdofH1();
        correction_weight_ = ams_->GetCorrectionWeight();
        num_smooth_ = ams_->GetNumSmooth();
        cycle_type_ = ams_->GetCycleType();

        // Allocate all work vectors (Re + Im pairs)
        b_re_ = std::make_unique<VVector<double>>(ndof_hc_);
        b_im_ = std::make_unique<VVector<double>>(ndof_hc_);
        x_re_ = std::make_unique<VVector<double>>(ndof_hc_);
        x_im_ = std::make_unique<VVector<double>>(ndof_hc_);
        res_re_ = std::make_unique<VVector<double>>(ndof_hc_);
        res_im_ = std::make_unique<VVector<double>>(ndof_hc_);

        rG_re_ = std::make_unique<VVector<double>>(ndof_h1_);
        rG_im_ = std::make_unique<VVector<double>>(ndof_h1_);
        gG_re_ = std::make_unique<VVector<double>>(ndof_h1_);
        gG_im_ = std::make_unique<VVector<double>>(ndof_h1_);

        rPx_re_ = std::make_unique<VVector<double>>(ndof_h1_);
        rPx_im_ = std::make_unique<VVector<double>>(ndof_h1_);
        gPx_re_ = std::make_unique<VVector<double>>(ndof_h1_);
        gPx_im_ = std::make_unique<VVector<double>>(ndof_h1_);
        rPy_re_ = std::make_unique<VVector<double>>(ndof_h1_);
        rPy_im_ = std::make_unique<VVector<double>>(ndof_h1_);
        gPy_re_ = std::make_unique<VVector<double>>(ndof_h1_);
        gPy_im_ = std::make_unique<VVector<double>>(ndof_h1_);
        rPz_re_ = std::make_unique<VVector<double>>(ndof_h1_);
        rPz_im_ = std::make_unique<VVector<double>>(ndof_h1_);
        gPz_re_ = std::make_unique<VVector<double>>(ndof_h1_);
        gPz_im_ = std::make_unique<VVector<double>>(ndof_h1_);

        BuildBlocks();
        if (print_level > 0)
            std::cout << "  ComplexAMSPreconditioner: fused Re/Im SpMV "
                      << "(ndof=" << ndof_complex_ << ")" << std::endl;
    }

    /// Update preconditioner with current matrix values (re-reads stored matrix).
    void Update() {
        ams_->Update();
        RebuildEdgeSmoother();
    }

    /// Update with a new real auxiliary matrix, then rebuild.
    void Update(shared_ptr<SparseMatrix<double>> new_a_real) {
        ams_->Update(new_a_real);
        RebuildEdgeSmoother();
    }

    int VHeight() const override { return ndof_complex_; }
    int VWidth() const override { return ndof_complex_; }
    bool IsComplex() const override { return true; }

    VecFormat RowFormat() const override { return VVectorFormat<Complex>(VWidth()); }
    VecFormat ColFormat() const override { return VVectorFormat<Complex>(VHeight()); }
    AutoVector CreateRowVector() const override {
        return std::make_unique<VVector<Complex>>(ndof_complex_);
    }
    AutoVector CreateColVector() const override {
        return std::make_unique<VVector<Complex>>(ndof_complex_);
    }

    void Mult(const BaseVector& f, BaseVector& u) const override {
        if (!edge_cache_ready_ || edge_cache_version_ != ams_->GetMatrixVersion())
            throw std::runtime_error("Complex AMS requires a successful complex Update before Mult");
        auto fv_f = f.FVComplex();

        auto b_re = b_re_->FVDouble();
        auto b_im = b_im_->FVDouble();
        auto x_re = x_re_->FVDouble();
        auto x_im = x_im_->FVDouble();

        auto fd = ams_->GetFreeDofs();
        // Symmetric edge sweeps bracket the auxiliary corrections.
        Tick();
        ParallelFor(ndof_hc_, [&](size_t i) {
            bool free = !fd || fd->Test(i);
            b_re[i] = free ? fv_f[i].real() : 0.0;
            b_im[i] = free ? fv_f[i].imag() : 0.0;
            x_re[i] = x_im[i] = 0.0;
        });
        if (num_smooth_ > 0) {
            GSForwardFromZero(b_re.Data(), x_re.Data(), b_im.Data(), x_im.Data());
            GSBackwardInto(b_re.Data(), x_re.Data(), b_im.Data(), x_im.Data(), nullptr, false, true);
        }
        for (int sweep = 1; sweep < num_smooth_; ++sweep)
            SymmetricSmooth(b_re, x_re, b_im, x_im);
        Tock(0);
        FusedGradientCorrect(b_re, x_re, b_im, x_im);
        if (cycle_type_ == 7) {
            Tick();
            for (int sweep = 0; sweep < num_smooth_; ++sweep)
                SymmetricSmooth(b_re, x_re, b_im, x_im);
            Tock(0);
        }
        FusedNodalCorrect(b_re, x_re, b_im, x_im);
        if (cycle_type_ == 7) {
            Tick();
            for (int sweep = 0; sweep < num_smooth_; ++sweep)
                SymmetricSmooth(b_re, x_re, b_im, x_im);
            Tock(0);
        }
        FusedGradientCorrect(b_re, x_re, b_im, x_im);
        auto uo = u.FVComplex();
        Tick();
        for (int sweep = 1; sweep < num_smooth_; ++sweep)
            SymmetricSmooth(b_re, x_re, b_im, x_im);
        if (num_smooth_ > 0)
            SymmetricSmooth(b_re, x_re, b_im, x_im, uo.Data());
        else
            ParallelFor(ndof_hc_, [&](size_t i) { uo[i] = Complex(x_re[i], x_im[i]); });
        if (fd) ParallelFor(ndof_hc_, [&](size_t i) { if (!fd->Test(i)) uo[i] = Complex(0.0, 0.0); });
        Tock(9);
        cycles_run_++;

    }

    void MultTrans(const BaseVector& f, BaseVector& u) const override {
        Mult(f, u);
    }

    /// Seconds per stage: input split and initial/middle sweeps, gradient
    /// residual and restriction, unused gradient restriction bucket, gradient
    /// AMG and prolongation, nodal residual / restriction / AMG / prolongation,
    /// and final sweep.
    std::vector<double> StageSeconds() const { return std::vector<double>(t_stage_, t_stage_ + 10); }
    long CyclesRun() const { return cycles_run_; }
    const AMSPreconditioner& Real() const { return *ams_; }
    shared_ptr<AMSPreconditioner> RealShared() const { return ams_; }

private:
    struct GSBlock { std::vector<int> row, col; std::vector<size_t> in, mid, off; std::vector<double> val, dinv, d; mutable std::vector<double> zr, zi, wr, wi; };   // [in,mid) earlier rows, [mid,off) later rows, then other blocks
    std::vector<GSBlock> gs_;
    shared_ptr<SparseMatrix<double>> gta_;   // G^T A
    template<class F> void GSRun(F&& f) const {
        ngcore::ParallelFor(ngcore::T_Range<size_t>(0, gs_.size()), [&](size_t b) { f(gs_[b]); }, int(gs_.size()));
    }
    // blocks of edges grown over the mesh, balanced by nonzeros (serial)
    void GrowEdgeBlocks(const AMSPreconditioner& ams) {
        const auto& A = ams.GetAbc(); const auto& Gt = ams.GetGradT(); const auto& G = ams.GetGrad(); auto fd = ams.GetFreeDofs();
        const int nv = Gt.Height(), B = kTargetEdgeBlocks;
        const int nd = A.Height(); size_t work = 0; for (int e = 0; e < nd; e++) if (!fd || fd->Test(e)) work += A.GetRowIndices(e).Size();
        const size_t target = work / B + 1;
        auto& owner = gs_owner_; owner.assign(nd, -1); std::vector<char> used(nv, 0);
        gs_.resize(1); size_t have = 0;
        std::vector<int> queue;
        auto add_edge = [&](int e) {
            if (owner[e] >= 0 || (fd && !fd->Test(e))) return;
            if (have >= target) { gs_.emplace_back(); have = 0; }
            owner[e] = int(gs_.size()) - 1;
            gs_.back().row.push_back(e);
            have += A.GetRowIndices(e).Size();
        };
        for (int s = 0; s < nv; s++) {
            if (used[s]) continue;
            queue.assign(1, s); used[s] = 1; size_t block = gs_.size();
            for (size_t h = 0; h < queue.size(); h++) {
                for (int e : Gt.GetRowIndices(queue[h])) add_edge(e);
                if (gs_.size() != block) {   // block full: grow the next one compactly from here
                    for (size_t k = h + 1; k < queue.size(); k++) used[queue[k]] = 0;
                    const int v = queue[h]; queue.assign(1, v); h = 0; block = gs_.size();
                }
                for (int e : Gt.GetRowIndices(queue[h])) for (int w : G.GetRowIndices(e)) if (!used[w]) { used[w] = 1; queue.push_back(w); }
            }
        }
        // Some free unknowns (for example face wirebasket modes) have no gradient incidence.
        for (int e = 0; e < nd; ++e) add_edge(e);
    }
    // Balance edge sweeps by stored entries across the target blocks.
    static constexpr int kTargetEdgeBlocks = 64;
    std::vector<int> gs_owner_;
    bool edge_cache_ready_ = false;
    size_t edge_cache_version_ = 0;
    void RebuildEdgeSmoother() {
        gs_.clear();
        BuildBlocks();
    }

    void BuildBlocks() {
        edge_cache_ready_ = false;
#ifndef RADIA_AMS_SERIAL_AMS_SETUP
        ngcore::RegionTaskManager tasks;
#endif
        const auto& A = ams_->GetAbc();
        gta_ = dynamic_pointer_cast<SparseMatrix<double>>(MatMult(ams_->GetGradT(), A));
        if (!gta_)
            throw std::runtime_error("AMS gradient restriction product has an unexpected matrix type");
        if (gs_.empty()) GrowEdgeBlocks(*ams_);
        const auto& owner = gs_owner_;
        std::vector<int> at(ndof_hc_, 0); for (auto& g : gs_) for (size_t h = 0; h < g.row.size(); h++) at[g.row[h]] = int(h);
        ngcore::ParallelFor(ngcore::T_Range<size_t>(0, gs_.size()), [&](size_t b) {
            auto& g = gs_[b]; std::vector<int> r(g.row); g.row.swap(r);
            g.in.push_back(0);
            for (int e : g.row) {
                auto cols = A.GetRowIndices(e); auto vals = A.GetRowValues(e); double d = 0, o = 0;
                for (int k = 0; k < cols.Size(); k++) if (cols[k] == e) d = vals[k]; else if (owner[cols[k]] == int(b) && at[cols[k]] < at[e]) { g.col.push_back(cols[k]); g.val.push_back(vals[k]); }
                g.mid.push_back(g.col.size());
                for (int k = 0; k < cols.Size(); k++) if (owner[cols[k]] == int(b) && at[cols[k]] > at[e]) { g.col.push_back(cols[k]); g.val.push_back(vals[k]); }
                g.off.push_back(g.col.size());
                for (int k = 0; k < cols.Size(); k++) if (owner[cols[k]] >= 0 && owner[cols[k]] != int(b)) { g.col.push_back(cols[k]); g.val.push_back(vals[k]); o += std::abs(vals[k]); }
                g.in.push_back(g.col.size());
                double l1 = d + 0.5 * o; if (l1 <= 4. / 3. * d) l1 = d;
                if (d <= 0) l1 = AMSNonpositiveRowNorm(vals);
                g.d.push_back(d); g.dinv.push_back(1.0 / SafeAMSSmootherNorm(l1));
            }
            for (auto* z : {&g.zr, &g.zi, &g.wr, &g.wi}) z->resize(g.row.size());
        }, int(gs_.size()));
        std::vector<int>().swap(gs_owner_);
        edge_cache_version_ = ams_->GetMatrixVersion();
        edge_cache_ready_ = true;
    }
    // zr, zi = b - (earlier rows) x after a forward sweep, reused by the backward sweep that follows it
    void GSForwardFromZero(const double* br, double* xr, const double* bi, double* xi) const {
        GSRun([&](const GSBlock& g) {
            const int* col = g.col.data(); const double* val = g.val.data();
            for (size_t i = 0; i < g.row.size(); i++) {
                const int e = g.row[i]; double sr = br[e], si = bi[e];
                for (size_t k = g.in[i]; k < g.mid[i]; k++) { sr -= val[k] * xr[col[k]]; si -= val[k] * xi[col[k]]; }
                g.zr[i] = sr; g.zi[i] = si; xr[e] = sr * g.dinv[i]; xi[e] = si * g.dinv[i];
            }
        });
    }
    // forward: full forward sweep. Otherwise a backward sweep; after_forward reuses b - (earlier rows) x of the sweep before it.
    void GSBackwardInto(const double* br, double* xr, const double* bi, double* xi, Complex* u, bool forward = false, bool after_forward = false) const {
        GSRun([&](const GSBlock& g) {   // coupling to the other blocks with the values before the sweep
            const int* col = g.col.data(); const double* val = g.val.data();
            for (size_t i = 0; i < g.row.size(); i++) {
                double sr = 0, si = 0;
                for (size_t k = g.off[i]; k < g.in[i + 1]; k++) { sr += val[k] * xr[col[k]]; si += val[k] * xi[col[k]]; }
                g.wr[i] = sr; g.wi[i] = si;
            }
        });
        GSRun([&](const GSBlock& g) {
            const int* col = g.col.data(); const double* val = g.val.data(); const size_t nr = g.row.size();
            for (size_t h = 0; h < nr; h++) {
                const size_t i = forward ? h : nr - 1 - h; const int e = g.row[i]; double sr, si;
                if (after_forward) { sr = g.zr[i]; si = g.zi[i]; }
                else {
                    sr = br[e]; si = bi[e];
                    for (size_t k = g.in[i]; k < g.mid[i]; k++) { sr -= val[k] * xr[col[k]]; si -= val[k] * xi[col[k]]; }
                    if (forward) { g.zr[i] = sr; g.zi[i] = si; }
                }
                for (size_t k = g.mid[i]; k < g.off[i]; k++) { sr -= val[k] * xr[col[k]]; si -= val[k] * xi[col[k]]; }
                xr[e] += (sr - g.wr[i] - g.d[i] * xr[e]) * g.dinv[i]; xi[e] += (si - g.wi[i] - g.d[i] * xi[e]) * g.dinv[i];
                if (u) u[e] = Complex(xr[e], xi[e]);
            }
        });
    }
    mutable double t_stage_[10] = {0};
    mutable long cycles_run_ = 0;
    mutable std::chrono::steady_clock::time_point t_mark_;
    void Tick() const { t_mark_ = std::chrono::steady_clock::now(); }
    void Tock(int stage) const {
        auto now = std::chrono::steady_clock::now();
        t_stage_[stage] += std::chrono::duration<double>(now - t_mark_).count();
        t_mark_ = now;
    }
    int ndof_complex_;
    int ndof_hc_, ndof_h1_;
    double correction_weight_;
    int num_smooth_;
    int cycle_type_;

    shared_ptr<AMSPreconditioner> ams_;

    // Work vectors (Re + Im pairs)
    mutable std::unique_ptr<VVector<double>> b_re_, b_im_;
    mutable std::unique_ptr<VVector<double>> x_re_, x_im_;
    mutable std::unique_ptr<VVector<double>> res_re_, res_im_;
    mutable std::unique_ptr<VVector<double>> rG_re_, rG_im_, gG_re_, gG_im_;
    mutable std::unique_ptr<VVector<double>> rPx_re_, rPx_im_, gPx_re_, gPx_im_;
    mutable std::unique_ptr<VVector<double>> rPy_re_, rPy_im_, gPy_re_, gPy_im_;
    mutable std::unique_ptr<VVector<double>> rPz_re_, rPz_im_, gPz_re_, gPz_im_;

    // =====================================================================
    // Fused operations: process Re and Im in single pass over matrix rows
    // =====================================================================

    void SymmetricSmooth(FlatVector<double> b_re, FlatVector<double> x_re,
                         FlatVector<double> b_im, FlatVector<double> x_im,
                         Complex* output = nullptr) const {
        GSBackwardInto(b_re.Data(), x_re.Data(), b_im.Data(), x_im.Data(), nullptr, true);
        GSBackwardInto(b_re.Data(), x_re.Data(), b_im.Data(), x_im.Data(), output, false, true);
    }

    void FusedResidual(FlatVector<double> b_re, FlatVector<double> x_re,
                       FlatVector<double> res_re,
                       FlatVector<double> b_im, FlatVector<double> x_im,
                       FlatVector<double> res_im) const {
        const auto& A = ams_->GetAbc();
        ParallelFor(ndof_hc_, [&](size_t i) {
            auto cols = A.GetRowIndices(i);
            auto vals = A.GetRowValues(i);
            double dot_re = 0, dot_im = 0;
            for (int j = 0; j < cols.Size(); j++) {
                int c = cols[j];
                double v = vals[j];
                dot_re += v * x_re[c];
                dot_im += v * x_im[c];
            }
            res_re[i] = b_re[i] - dot_re;
            res_im[i] = b_im[i] - dot_im;
        });
    }

    /// Fused restrict: r_c = P^T * res for Re and Im in single matrix pass.
    void FusedRestrict(const SparseMatrix<double>& Pt,
                       FlatVector<double> res_re, FlatVector<double> r_c_re,
                       FlatVector<double> res_im, FlatVector<double> r_c_im) const {
        int nc = Pt.Height();
        ParallelFor(nc, [&](size_t i) {
            auto cols = Pt.GetRowIndices(i);
            auto vals = Pt.GetRowValues(i);
            double s_re = 0, s_im = 0;
            for (int j = 0; j < cols.Size(); j++) {
                int c = cols[j];
                double v = vals[j];
                s_re += v * res_re[c];
                s_im += v * res_im[c];
            }
            r_c_re[i] = s_re;
            r_c_im[i] = s_im;
        });
    }

    /// Fused prolongate: x += w * P * g for Re and Im in single matrix pass.
    void FusedProlongate(const SparseMatrix<double>& P, double w,
                         FlatVector<double> g_re, FlatVector<double> x_re,
                         FlatVector<double> g_im, FlatVector<double> x_im) const {
        int nrows = P.Height();
        ParallelFor(nrows, [&](size_t i) {
            auto cols = P.GetRowIndices(i);
            auto vals = P.GetRowValues(i);
            double s_re = 0, s_im = 0;
            for (int j = 0; j < cols.Size(); j++) {
                int c = cols[j];
                double v = vals[j];
                s_re += v * g_re[c];
                s_im += v * g_im[c];
            }
            x_re[i] += w * s_re;
            x_im[i] += w * s_im;
        });
    }

    // =====================================================================
    // Subspace corrections (fused fine-level, sequential AMG V-cycles)
    // =====================================================================

    void FusedGradientCorrect(FlatVector<double> b_re, FlatVector<double> x_re,
                              FlatVector<double> b_im, FlatVector<double> x_im) const {
        auto rG_re = rG_re_->FVDouble();
        auto rG_im = rG_im_->FVDouble();
        // Restrict the residual using the cached product G^T A.
        const auto& Gt = ams_->GetGradT(); const auto& K = *gta_;
        ParallelForRange(ndof_h1_, [&](IntRange range) {
            for (auto v : range) {
                double sr = 0, si = 0;
                auto c = Gt.GetRowIndices(v); auto w = Gt.GetRowValues(v);
                for (int j = 0; j < c.Size(); j++) { sr += w[j] * b_re[c[j]]; si += w[j] * b_im[c[j]]; }
                auto d = K.GetRowIndices(v); auto k = K.GetRowValues(v);
                for (int j = 0; j < d.Size(); j++) { sr -= k[j] * x_re[d[j]]; si -= k[j] * x_im[d[j]]; }
                rG_re[v] = sr; rG_im[v] = si;
            }
        });
        Tock(1);
        Tock(2);

        // AMG V-cycle: fused DualMult or sequential fallback
        auto* amg = ams_->GetBGAsAMG();
        if (amg) {
            amg->DualMult(*rG_re_, *gG_re_, *rG_im_, *gG_im_);
        } else {
            gG_re_->FVDouble() = 0;
            ams_->GetBG().Mult(*rG_re_, *gG_re_);
            gG_im_->FVDouble() = 0;
            ams_->GetBG().Mult(*rG_im_, *gG_im_);
        }
        Tock(3);

        // Fused prolongate
        FusedProlongate(ams_->GetGrad(), correction_weight_,
                        gG_re_->FVDouble(), x_re, gG_im_->FVDouble(), x_im);
        Tock(4);
    }

    void FusedNodalCorrect(FlatVector<double> b_re, FlatVector<double> x_re,
                           FlatVector<double> b_im, FlatVector<double> x_im) const {
        auto res_re = res_re_->FVDouble();
        auto res_im = res_im_->FVDouble();

        // Fused residual: 1 matrix pass for both Re and Im
        FusedResidual(b_re, x_re, res_re, b_im, x_im, res_im);
        Tock(5);

        // Fused restrict to all 3 Pi subspaces (from same residual)
        auto rPx_re = rPx_re_->FVDouble(); auto rPx_im = rPx_im_->FVDouble();
        auto rPy_re = rPy_re_->FVDouble(); auto rPy_im = rPy_im_->FVDouble();
        auto rPz_re = rPz_re_->FVDouble(); auto rPz_im = rPz_im_->FVDouble();

        const bool pi_fused = ams_->GetPiFused();
        if (pi_fused) {
            // One pass over the shared Pi^T pattern serves x/y/z and Re/Im.
            const auto& Tx = ams_->GetPixT();
            const auto& Ty = ams_->GetPiyT();
            const auto& Tz = ams_->GetPizT();
            ParallelForRange(ndof_h1_, [&](IntRange range) {
                for (auto v : range) {
                    auto cols = Tx.GetRowIndices(v);
                    auto tx = Tx.GetRowValues(v);
                    auto ty = Ty.GetRowValues(v);
                    auto tz = Tz.GetRowValues(v);
                    double xr = 0, yr = 0, zr = 0, xi = 0, yi = 0, zi = 0;
                    for (int j = 0; j < cols.Size(); j++) {
                        const int c = cols[j];
                        const double re = res_re[c], im = res_im[c];
                        xr += tx[j] * re; yr += ty[j] * re; zr += tz[j] * re;
                        xi += tx[j] * im; yi += ty[j] * im; zi += tz[j] * im;
                    }
                    rPx_re[v] = xr; rPy_re[v] = yr; rPz_re[v] = zr;
                    rPx_im[v] = xi; rPy_im[v] = yi; rPz_im[v] = zi;
                }
            });
        } else {
            FusedRestrict(ams_->GetPixT(), res_re, rPx_re, res_im, rPx_im);
            FusedRestrict(ams_->GetPiyT(), res_re, rPy_re, res_im, rPy_im);
            FusedRestrict(ams_->GetPizT(), res_re, rPz_re, res_im, rPz_im);
        }
        Tock(6);

        // AMG V-cycles: fused DualMult (3 calls instead of 6)
        auto* amg_x = ams_->GetBPixAsAMG();
        auto* amg_y = ams_->GetBPiyAsAMG();
        auto* amg_z = ams_->GetBPizAsAMG();

        if (amg_x && amg_y && amg_z) {
            amg_x->DualMult(*rPx_re_, *gPx_re_, *rPx_im_, *gPx_im_);
            amg_y->DualMult(*rPy_re_, *gPy_re_, *rPy_im_, *gPy_im_);
            amg_z->DualMult(*rPz_re_, *gPz_re_, *rPz_im_, *gPz_im_);
        } else {
            gPx_re_->FVDouble() = 0; ams_->GetBPix().Mult(*rPx_re_, *gPx_re_);
            gPx_im_->FVDouble() = 0; ams_->GetBPix().Mult(*rPx_im_, *gPx_im_);
            gPy_re_->FVDouble() = 0; ams_->GetBPiy().Mult(*rPy_re_, *gPy_re_);
            gPy_im_->FVDouble() = 0; ams_->GetBPiy().Mult(*rPy_im_, *gPy_im_);
            gPz_re_->FVDouble() = 0; ams_->GetBPiz().Mult(*rPz_re_, *gPz_re_);
            gPz_im_->FVDouble() = 0; ams_->GetBPiz().Mult(*rPz_im_, *gPz_im_);
        }
        Tock(7);

        // Fused prolongate all 3 corrections
        if (pi_fused) {
            const auto& Px = ams_->GetPix();
            const auto& Py = ams_->GetPiy();
            const auto& Pz = ams_->GetPiz();
            auto gxr = gPx_re_->FVDouble(); auto gxi = gPx_im_->FVDouble();
            auto gyr = gPy_re_->FVDouble(); auto gyi = gPy_im_->FVDouble();
            auto gzr = gPz_re_->FVDouble(); auto gzi = gPz_im_->FVDouble();
            const double w = correction_weight_;
            ParallelForRange(ndof_hc_, [&](IntRange range) {
                for (auto e : range) {
                    auto cols = Px.GetRowIndices(e);
                    auto px = Px.GetRowValues(e);
                    auto py = Py.GetRowValues(e);
                    auto pz = Pz.GetRowValues(e);
                    double sr = 0, si = 0;
                    for (int j = 0; j < cols.Size(); j++) {
                        const int v = cols[j];
                        sr += px[j] * gxr[v] + py[j] * gyr[v] + pz[j] * gzr[v];
                        si += px[j] * gxi[v] + py[j] * gyi[v] + pz[j] * gzi[v];
                    }
                    x_re[e] += w * sr;
                    x_im[e] += w * si;
                }
            });
            Tock(8);
            return;
        }
        Tick();
        FusedProlongate(ams_->GetPix(), correction_weight_,
                        gPx_re_->FVDouble(), x_re, gPx_im_->FVDouble(), x_im);
        FusedProlongate(ams_->GetPiy(), correction_weight_,
                        gPy_re_->FVDouble(), x_re, gPy_im_->FVDouble(), x_im);
        FusedProlongate(ams_->GetPiz(), correction_weight_,
                        gPz_re_->FVDouble(), x_re, gPz_im_->FVDouble(), x_im);
        Tock(8);
    }
};

}  // namespace ngla

#endif  // RADIA_AMS_COMPLEX_COMPACT_AMS_HPP
