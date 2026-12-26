"""Checks for rows handled by the CPU AMG smoother."""

import numpy as np
import pytest

from ngsolve import SetNumThreads, TaskManager
from radia.ngsolve_sparse import RealSparseMatrixType
from radia import ams


def test_diagonally_dominant_row_does_not_interpolate():
    """Guards: Rows selected by the row-sum criterion stay on the fine level.
    Assumes: The tridiagonal operator has a connected strength graph before filtering.
    """
    size = 129
    isolated = 63
    ids = np.arange(size)
    diagonal = np.full(size, 2.0)
    diagonal[isolated] = 100.0
    matrix = RealSparseMatrixType().CreateFromCOO(
        np.concatenate((ids, ids[:-1], ids[1:])).tolist(),
        np.concatenate((ids, ids[1:], ids[:-1])).tolist(),
        np.concatenate((diagonal, -np.ones(2 * (size - 1)))).tolist(),
        size,
        size,
    )
    SetNumThreads(2)
    preconditioner = ams.AMGPreconditioner(matrix, min_coarse=20)
    with TaskManager():
        levels = preconditioner._accelerator_snapshot()["levels"]

    rows = levels[0]["P"]["rowptr"]
    assert rows[isolated] == rows[isolated + 1]
    assert rows[-1] > 0


def test_complex_update_rebuilds_edge_smoother():
    """Guards: A changed auxiliary matrix refreshes complex caches, and a real-only update invalidates them.
    Assumes: Rebuilding from the same geometry and coefficients gives the same preconditioner.
    """
    from ngsolve import BilinearForm, HCurl, curl, dx
    from ngsolve.meshes import MakeStructured3DMesh

    SetNumThreads(2)
    mesh = MakeStructured3DMesh(hexes=False, nx=4, ny=4, nz=3)
    space = HCurl(mesh, order=0, dirichlet=".*")
    trial, test = space.TnT()
    with TaskManager():
        initial = BilinearForm((curl(trial) * curl(test) + trial * test) * dx).Assemble()
        changed = BilinearForm((curl(trial) * curl(test) + 3 * trial * test) * dx).Assemble()
        gradient, _ = space.CreateGradient()
    x, y, z = np.asarray(mesh.ngmesh.Coordinates()).T.tolist()
    options = dict(
        grad_mat=gradient, freedofs=space.FreeDofs(), ndof_complex=space.ndof,
        coord_x=x, coord_y=y, coord_z=z,
    )
    updated = ams.ComplexAMSPreconditioner(a_real_mat=initial.mat, **options)
    expected = ams.ComplexAMSPreconditioner(a_real_mat=changed.mat, **options)
    rhs = updated.CreateColVector()
    values = np.arange(space.ndof)
    rhs.FV().NumPy()[:] = np.sin(values) + 1j * np.cos(values)
    updated.real.Update(changed.mat)
    with TaskManager(), pytest.raises(RuntimeError, match="successful complex Update"):
        updated.Mult(rhs, updated.CreateColVector())
    updated.Update(changed.mat)
    with TaskManager():
        actual = (updated * rhs).Evaluate()
        reference = (expected * rhs).Evaluate()
    np.testing.assert_allclose(actual.FV().NumPy(), reference.FV().NumPy(), rtol=1e-10, atol=1e-11)
