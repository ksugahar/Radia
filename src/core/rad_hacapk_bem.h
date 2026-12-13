/*-------------------------------------------------------------------------
*
* File name:      rad_hacapk_bem.h
*
* Project:        RADIA
*
* Description:    HACApK adapter for real BEM Galerkin operators.
*
* First release:  2026-04-30
*
-------------------------------------------------------------------------*/

#ifndef __RAD_HACAPK_BEM_H
#define __RAD_HACAPK_BEM_H

#include "rad_hacapk.h"
#include <vector>
#include "rad_bem_galerkin.h"
#include <memory>
#include <functional>

/**
 * Default HACApK parameters tuned for the scalar Laplace SL kernel
 * (Galerkin P1 on flat triangles).
 *
 * SL has weak (logarithmic) singular-value decay, so eps must be small
 * to retain accuracy; leaf_size is moderate (1 DOF per vertex, smaller
 * blocks fine).  eta=2.0 is the standard admissibility for Laplace.
 */
inline RadHACApKParams RadHACApKBEMDefaultParams() {
    RadHACApKParams p;
    p.aca_eps = 1.0e-6;   // Laplace SL: ACA needs tighter eps than compact magnetic kernels
    p.leaf_size = 64;     // 1 DOF/vertex; 64 vertices per leaf
    p.eta = 2.0;
    p.max_rank = 400;
    p.print_level = 0;
    return p;
}

/**
 * HACApK clusters one point per DOF and stores the Galerkin matrix directly.
 * Entry sources are a dense table, a P1 quadrature provider, or an index-set
 * callback from a real Galerkin operator. The callback receives zero-based
 * DOF indices and writes one row-major block.
 */
class RadHACApKBEMManager : public RadHACApKBase {
public:
    /**
     * @param coordinates n_v x 3 vertex coordinate array, row-major,
     *                    not owned (caller keeps the buffer alive until
     *                    BuildHMatrix returns).
     * @param dense_entries n_v * n_v row-major dense matrix, M[i, j] at
     *                      offset i * n_v + j, not owned (kept alive
     *                      until BuildHMatrix returns).
     * @param n_v number of vertices (= number of DOFs).
     */
    RadHACApKBEMManager(const double* coordinates,
                        const double* dense_entries,
                        int n_v);
    RadHACApKBEMManager(std::shared_ptr<radia::bem::P1EntryProvider> provider, bool double_layer);

    using EntryBlock = std::function<void(int, int, const int*, const int*, double*)>;
    RadHACApKBEMManager(const double* coordinates, int n_v, EntryBlock entry_block, bool symmetric);

    ~RadHACApKBEMManager() override = default;

    void MatVec(const std::vector<double>& x, std::vector<double>& y) override;
    void MatVecTranspose(const std::vector<double>& x, std::vector<double>& y) override;

    // Return one Galerkin entry from the selected source.
    double GetInteractionMatrixElement(int dof_i, int dof_j) const override;

    // Base::ComputeSystemEntry default (return GetInteractionMatrixElement)
    // is correct for BEM -- no override needed.

protected:
    void ExtractCoordinates() override;
    void OnBeforeBuild() override;
    void OnBuildFinished(bool) noexcept override;
    void InitializeInvChi() override;
    bool UseSymmetricFill() const override { return m_symmetric; }
    bool IsVariableDOF() const override { return false; }
    int GetUniformNFFC() const override { return 1; }

private:
    const double* m_coords_ext;   // not owned, n_v * 3
    const double* m_entries_ext;  // not owned, n_v * n_v row-major
    int m_n_v;
    std::shared_ptr<radia::bem::P1EntryProvider> m_provider;
    bool m_double_layer = false;
    EntryBlock m_entry_block;
    bool m_symmetric = false;
};

#endif // __RAD_HACAPK_BEM_H
