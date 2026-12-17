/* This Source Code Form is subject to the terms of the Mozilla Public
 * License, v. 2.0. If a copy of the MPL was not distributed with this
 * file, You can obtain one at http://mozilla.org/MPL/2.0/. */

/// @file ams_precond.hpp
/// @brief NGSolve sparse matrix adapters.

#ifndef NGSOLVE_RADIA_AMS_PRECOND_HPP
#define NGSOLVE_RADIA_AMS_PRECOND_HPP

#include <basematrix.hpp>
#include <sparsematrix.hpp>

// Radia AMS headers
#include "../ams.hpp"

namespace ngla {

template<typename SCAL>
const SCAL* GetVectorData(const BaseVector& vec) {
    return vec.FV<SCAL>().Data();
}

template<typename SCAL>
SCAL* GetVectorData(BaseVector& vec) {
    return vec.FV<SCAL>().Data();
}

// ============================================================================
// Common: NGSolve SparseMatrix → Radia AMS view conversion
// ============================================================================

/// Convert NGSolve SparseMatrix to Radia AMS view (identity rows for constrained DOFs)
template<typename SCAL>
ams::SparseMatrixView<SCAL> BuildSparseMatrixView(
    const SparseMatrix<SCAL>& mat,
    const BitArray* freedofs,
    ams::index_t height, ams::index_t width,
    std::vector<ams::index_t>& row_ptr,
    std::vector<ams::index_t>& col_idx,
    std::vector<SCAL>& modified_values)
{
    const auto& firsti = mat.GetFirstArray();
    const auto& colnr = mat.GetColIndices();
    const auto& values = mat.GetValues();

    const size_t nrows = firsti.Size();
    const size_t nnz = colnr.Size();

    row_ptr.resize(nrows);
    ams::parallel_for(static_cast<ams::index_t>(nrows), [&](ams::index_t i) {
        row_ptr[i] = static_cast<ams::index_t>(firsti[i]);
    });

    col_idx.resize(nnz);
    ams::parallel_for(static_cast<ams::index_t>(nnz), [&](ams::index_t i) {
        col_idx[i] = static_cast<ams::index_t>(colnr[i]);
    });

    if (freedofs) {
        modified_values.resize(values.Size());
        ams::parallel_for(static_cast<ams::index_t>(values.Size()), [&](ams::index_t i) {
            modified_values[i] = values[i];
        });
        ams::parallel_for(height, [&](ams::index_t i) {
            for (ams::index_t k = row_ptr[i]; k < row_ptr[i + 1]; ++k) {
                ams::index_t j = col_idx[k];
                if (!freedofs->Test(i)) {
                    modified_values[k] = (j == i) ? SCAL(1) : SCAL(0);
                } else if (!freedofs->Test(j)) {
                    modified_values[k] = SCAL(0);
                }
            }
        });
        return ams::SparseMatrixView<SCAL>(
            height, width, row_ptr.data(), col_idx.data(), modified_values.data());
    } else {
        return ams::SparseMatrixView<SCAL>(
            height, width, row_ptr.data(), col_idx.data(), values.Data());
    }
}

// ============================================================================
// Preconditioner Base Class
// ============================================================================

/// Base class: NGSolve SparseMatrix → Radia AMS view, FreeDofs handling
template<typename SCAL>
class AMSPrecondBase : public BaseMatrix {
protected:
    shared_ptr<SparseMatrix<SCAL>> mat_;
    shared_ptr<BitArray> freedofs_;
    ams::index_t height_;
    ams::index_t width_;

    // CSR conversion buffers
    std::vector<ams::index_t> row_ptr_;
    std::vector<ams::index_t> col_idx_;
    std::vector<SCAL> modified_values_;

    // Cached temp buffer for MultAdd (avoids per-call allocation)
    mutable std::unique_ptr<SCAL[]> cached_temp_;
    mutable ams::index_t cached_temp_size_ = 0;

    AMSPrecondBase(shared_ptr<SparseMatrix<SCAL>> mat,
                          shared_ptr<BitArray> freedofs)
        : mat_(mat)
        , freedofs_(freedofs ? make_shared<BitArray>(*freedofs) : nullptr)
        , height_(static_cast<ams::index_t>(mat->Height()))
        , width_(static_cast<ams::index_t>(mat->Width()))
    {}

    ams::SparseMatrixView<SCAL> prepare_matrix_view() {
        return BuildSparseMatrixView<SCAL>(
            *mat_, freedofs_.get(), height_, width_,
            row_ptr_, col_idx_, modified_values_);
    }

    /// Apply the underlying Radia AMS preconditioner (implemented by derived classes)
    virtual void apply_precond(const SCAL* x, SCAL* y) const = 0;

public:
    void Mult(const BaseVector& x, BaseVector& y) const override {
        const SCAL* x_data = GetVectorData<SCAL>(x);
        SCAL* y_data = GetVectorData<SCAL>(y);

        apply_precond(x_data, y_data);

        if (freedofs_) {
            ams::parallel_for(height_, [&](ams::index_t i) {
                if (!freedofs_->Test(i)) {
                    y_data[i] = SCAL(0);
                }
            });
        }
    }

    void MultAdd(double s, const BaseVector& x, BaseVector& y) const override {
        const SCAL* x_data = GetVectorData<SCAL>(x);
        SCAL* y_data = GetVectorData<SCAL>(y);

        if (!cached_temp_ || cached_temp_size_ != height_) {
            cached_temp_.reset(new SCAL[height_]);
            cached_temp_size_ = height_;
        }
        SCAL* temp = cached_temp_.get();
        apply_precond(x_data, temp);

        if (freedofs_) {
            ams::parallel_for(height_, [&](ams::index_t i) {
                if (freedofs_->Test(i)) {
                    y_data[i] += s * temp[i];
                }
            });
        } else {
            ams::parallel_for(height_, [&](ams::index_t i) {
                y_data[i] += s * temp[i];
            });
        }
    }

    bool IsComplex() const override { return mat_->IsComplex(); }
    int VHeight() const override { return static_cast<int>(height_); }
    int VWidth() const override { return static_cast<int>(width_); }

    VecFormat RowFormat() const override { return mat_->RowFormat(); }
    VecFormat ColFormat() const override { return mat_->ColFormat(); }
    AutoVector CreateRowVector() const override {
        return mat_->CreateRowVector();
    }

    AutoVector CreateColVector() const override {
        return mat_->CreateColVector();
    }
};

} // namespace ngla

#endif // NGSOLVE_RADIA_AMS_PRECOND_HPP
