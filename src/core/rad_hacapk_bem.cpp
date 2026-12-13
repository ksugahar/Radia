/*-------------------------------------------------------------------------
*
* File name:      rad_hacapk_bem.cpp
*
* Project:        RADIA
*
* Description:    Implementation of RadHACApKBEMManager.
*
* First release:  2026-04-30
*
-------------------------------------------------------------------------*/

#include "rad_hacapk_bem.h"
#include "../ext/HACApK/cHACApK_calc_entry_ij.h"
#include "../ext/HACApK/cHACApK_cpp.h"

#include <algorithm>
#include <limits>

RadHACApKBEMManager::RadHACApKBEMManager(const double* coordinates,
                                          const double* dense_entries,
                                          int n_v)
    : RadHACApKBase()
    , m_coords_ext(coordinates)
    , m_entries_ext(dense_entries)
    , m_n_v(n_v)
{
}

RadHACApKBEMManager::RadHACApKBEMManager(std::shared_ptr<radia::bem::P1EntryProvider> provider, bool double_layer)
    : m_coords_ext(provider->Coordinates()), m_entries_ext(nullptr), m_n_v(provider->Size()),
      m_provider(std::move(provider)), m_double_layer(double_layer) {}

RadHACApKBEMManager::RadHACApKBEMManager(const double* coordinates, int n_v,
                                       EntryBlock entry_block, bool symmetric)
    : m_coords_ext(coordinates), m_entries_ext(nullptr), m_n_v(n_v),
      m_entry_block(std::move(entry_block)), m_symmetric(symmetric) {}

void RadHACApKBEMManager::MatVec(const std::vector<double>& x, std::vector<double>& y) {
    if (m_symmetric) MatVecSym(x, y);
    else RadHACApKBase::MatVec(x, y);
}

void RadHACApKBEMManager::MatVecTranspose(const std::vector<double>& x, std::vector<double>& y) {
    if (m_symmetric) MatVecSym(x, y);
    else RadHACApKBase::MatVecTranspose(x, y);
}

void RadHACApKBEMManager::ExtractCoordinates() {
    m_n_elem = m_n_v;
    m_ndof = m_n_v;
    m_coordinates.resize(static_cast<size_t>(m_n_v) * 3);
    m_dof_offset.resize(static_cast<size_t>(m_n_v) + 1);

    for (int i = 0; i < m_n_v; ++i) {
        m_coordinates[i * 3 + 0] = m_coords_ext[i * 3 + 0];
        m_coordinates[i * 3 + 1] = m_coords_ext[i * 3 + 1];
        m_coordinates[i * 3 + 2] = m_coords_ext[i * 3 + 2];
        m_dof_offset[i] = i;
    }
    m_dof_offset[m_n_v] = m_ndof;
}

void RadHACApKBEMManager::OnBeforeBuild() {
    if (!m_entry_block) return;
    cHACApK_set_index_set_entries(
        [](int nr, int nc, const int* rows, const int* cols, double* out, void* context) {
            const auto& self = *static_cast<RadHACApKBEMManager*>(context);
            try {
                std::vector<int> row_ids(rows, rows + nr), col_ids(cols, cols + nc);
                for (auto& row : row_ids) --row;
                for (auto& col : col_ids) --col;
                self.m_entry_block(nr, nc, row_ids.data(), col_ids.data(), out);
            } catch (...) {
                RadHACApKCallback::CaptureCallbackException();
                std::fill_n(out, static_cast<std::size_t>(nr) * nc,
                            std::numeric_limits<double>::quiet_NaN());
            }
        }, this);
}

void RadHACApKBEMManager::OnBuildFinished(bool succeeded) noexcept {
    if (m_entry_block) cHACApK_set_index_set_entries(nullptr, nullptr);
    if (!succeeded || !m_symmetric) return;

    // The shared tree retains lower-leaf descriptors for the mirrored
    // apply. Only upper and diagonal leaves carry matrix coefficients.
    const auto* matrix = static_cast<const HACApK_leafmtxp*>(m_leafmtxp);
    int dense = 0;
    int lowrank = 0;
    std::size_t coefficients = 0;
    for (int i = 1; i <= matrix->nlf; ++i) {
        const auto* leaf = matrix->st_lf[i];
        if (!leaf || leaf->nstrtl > leaf->nstrtt) continue;
        const auto rows = static_cast<std::size_t>(leaf->ndl);
        const auto cols = static_cast<std::size_t>(leaf->ndt);
        if (leaf->ltmtx == 1) {
            ++lowrank;
            coefficients += (rows + cols) * leaf->kt;
        } else {
            ++dense;
            coefficients += rows * cols;
        }
    }
    m_stats.n_leaves = dense + lowrank;
    m_stats.n_dense = dense;
    m_stats.n_lowrank = lowrank;
    m_stats.memory_mb = static_cast<double>(coefficients) * sizeof(double) / (1024 * 1024);
    m_stats.compression = m_stats.memory_mb / m_stats.dense_memory_mb;
}

void RadHACApKBEMManager::InitializeInvChi() {
    // Scalar BEM has no "1/chi" material diagonal; the system matrix
    // stored by HACApK is M directly.  Frequency-dependent terms
    // (e.g. Z_s scaling for SIBC) are applied outside HACApK by the
    // enclosing solver loop.
    m_inv_chi.assign(static_cast<size_t>(m_ndof), 0.0);
}

double RadHACApKBEMManager::GetInteractionMatrixElement(int dof_i, int dof_j) const {
    if (m_provider) {
        auto entry=m_provider->Entry(dof_i,dof_j);
        return m_double_layer ? entry.dl : entry.sl;
    }
    if (m_entry_block) {
        double value;
        m_entry_block(1, 1, &dof_i, &dof_j, &value);
        return value;
    }
    // Legacy dense-entry reference route.
    return m_entries_ext[static_cast<size_t>(dof_i) * m_n_v + dof_j];
}
