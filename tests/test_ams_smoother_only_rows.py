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
    assert np.max(np.diff(rows)) <= 4
    weights = np.asarray(levels[0]["P"]["values"])
    for row, (lo, hi) in enumerate(zip(rows[:-1], rows[1:])):
        total = weights[lo:hi].sum()
        assert 0 <= total <= 1 + 1e-12
        if lo < hi and 2 <= row < size - 2 and abs(row - isolated) > 2:
            np.testing.assert_allclose(total, 1.0, rtol=0.0, atol=1e-12)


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

@pytest.mark.parametrize("cycle", [1, 7])
@pytest.mark.parametrize("sweeps", [1, 2, 3])
def test_complex_block_sweeps_are_symmetric(cycle, sweeps):
    """Guards: The complex cycle has nonzero symmetric bilinear action.
    Assumes: The structured mesh supplies multiple blocks in the hierarchy.
    """
    from ngsolve import BilinearForm, HCurl, curl, dx
    from ngsolve.meshes import MakeStructured3DMesh

    SetNumThreads(2)
    mesh = MakeStructured3DMesh(hexes=False, nx=8, ny=7, nz=6)
    space = HCurl(mesh, order=0, dirichlet=".*")
    u, v = space.TnT()
    with TaskManager():
        form = BilinearForm((curl(u) * curl(v) + u * v) * dx).Assemble()
        gradient, _ = space.CreateGradient()
    x, y, z = np.asarray(mesh.ngmesh.Coordinates()).T.tolist()
    pre = ams.ComplexAMSPreconditioner(
        form.mat, gradient, space.FreeDofs(), ndof_complex=space.ndof,
        coord_x=x, coord_y=y, coord_z=z, cycle_type=cycle, num_smooth=sweeps,
    )
    rng = np.random.default_rng(194)
    a, b = pre.CreateColVector(), pre.CreateColVector()
    for vector in (a, b):
        vector.FV().NumPy()[:] = rng.normal(size=space.ndof) + 1j * rng.normal(size=space.ndof)
    with TaskManager():
        pa, pb = (pre * a).Evaluate(), (pre * b).Evaluate()
    av, bv = a.FV().NumPy(), b.FV().NumPy()
    pav, pbv = pa.FV().NumPy(), pb.FV().NumPy()
    assert np.linalg.norm(pav) > 0
    np.testing.assert_allclose(bv @ pav, av @ pbv, rtol=1e-11, atol=1e-11)

@pytest.mark.parametrize("bad", [float("nan"), float("inf"), 0.0])
def test_amg_rejects_invalid_coupled_row(bad):
    """Guards: Invalid smoother coefficients fail at the offending row.
    Assumes: The tridiagonal problem builds a nonterminal AMG level.
    """
    SetNumThreads(2)
    n = 257
    i = np.arange(n)
    diagonal = np.full(n, 2.1)
    diagonal[5] = bad
    matrix = RealSparseMatrixType().CreateFromCOO(
        np.r_[i, i[:-1], i[1:]].tolist(), np.r_[i, i[1:], i[:-1]].tolist(),
        np.r_[diagonal, -np.ones(2 * (n - 1))].tolist(), n, n,
    )
    with pytest.raises(RuntimeError, match="row 5"):
        ams.AMGPreconditioner(matrix, min_coarse=10)


def test_reused_hierarchy_recovers_after_failed_update():
    """Guards: A failed in-place update forces a full rebuild on retry.
    Assumes: Negating the positive operator fails while building its auxiliary hierarchy.
    """
    from ngsolve import BilinearForm, HCurl, curl, dx
    from ngsolve.meshes import MakeStructured3DMesh

    SetNumThreads(2)
    mesh = MakeStructured3DMesh(hexes=False, nx=5, ny=5, nz=5)
    space = HCurl(mesh, order=0, dirichlet=".*")
    u, v = space.TnT()
    with TaskManager():
        initial = BilinearForm((curl(u) * curl(v) + u * v) * dx).Assemble()
        bad = BilinearForm(-(curl(u) * curl(v) + u * v) * dx).Assemble()
        good = BilinearForm((curl(u) * curl(v) + 3 * u * v) * dx).Assemble()
        gradient, _ = space.CreateGradient()
    x, y, z = np.asarray(mesh.ngmesh.Coordinates()).T.tolist()
    args = dict(grad_mat=gradient, freedofs=space.FreeDofs(), coord_x=x, coord_y=y, coord_z=z)
    reused = ams.AMSPreconditioner(initial.mat, reuse_hierarchy=True, **args)
    with pytest.raises(RuntimeError):
        reused.Update(bad.mat)
    reused.Update(good.mat)
    assert reused.hierarchy_refreshes == 0
    fresh = ams.AMSPreconditioner(good.mat, **args)
    rhs = reused.CreateColVector()
    rhs.FV().NumPy()[:] = np.random.default_rng(35).normal(size=space.ndof)
    with TaskManager():
        a, b = (reused * rhs).Evaluate(), (fresh * rhs).Evaluate()
    np.testing.assert_allclose(a.FV().NumPy(), b.FV().NumPy(), rtol=1e-11, atol=1e-11)


def test_periodic_vertex_product_has_unique_columns():
    """Guards: Parallel periodic edges do not duplicate entries in the nodal product.
    Assumes: Identifying the two end faces produces parallel edges on a two-cell mesh.
    """
    import ngsolve as ng
    from ngsolve.meshes import MakeStructured3DMesh

    SetNumThreads(2)
    mesh = MakeStructured3DMesh(hexes=False, nx=2, ny=2, nz=2, periodic_x=True)
    space = ng.HCurl(mesh, order=0)
    periodic = ng.Periodic(ng.H1(mesh, order=1))
    vertex_map = np.array([periodic.GetDofNrs(v)[0] for v in mesh.vertices])
    u, v = space.TnT()
    with TaskManager():
        form = ng.BilinearForm((ng.curl(u) * ng.curl(v) + u * v) * ng.dx).Assemble()
        grad, _ = space.CreateGradient()
    rows, cols, vals = map(np.asarray, grad.COO())
    nonzero = vals != 0
    rows, cols, vals = rows[nonzero], vertex_map[cols[nonzero]], vals[nonzero]
    pairs = {}
    for row, col in zip(rows, cols):
        pairs.setdefault(row, []).append(col)
    ends = [tuple(sorted(pair)) for pair in pairs.values()]
    assert len(set(ends)) < len(ends)
    gradient = RealSparseMatrixType().CreateFromCOO(
        rows.tolist(), cols.tolist(), vals.tolist(), space.ndof, mesh.nv,
    )
    x, y, z = np.asarray(mesh.ngmesh.Coordinates()).T.tolist()
    pre = ams.AMSPreconditioner(form.mat, gradient, coord_x=x, coord_y=y, coord_z=z)
    snapshot = pre._accelerator_snapshot()

    def dense(csr, shape):
        p, c = np.asarray(csr["rowptr"]), np.asarray(csr["columns"])
        result = np.zeros(shape)
        for row, (lo, hi) in enumerate(zip(p[:-1], p[1:])):
            assert np.all(np.diff(c[lo:hi]) > 0)
            result[row, c[lo:hi]] = csr["values"][lo:hi]
        return result

    a = dense(snapshot["A"], (space.ndof, space.ndof))
    for aux in snapshot["spaces"][1:]:
        p = dense(aux["P"], (space.ndof, mesh.nv))
        coarse = dense(aux["levels"][0]["A"], (mesh.nv, mesh.nv))
        expected = p.T @ a @ p
        # AMG regularizes structurally zero auxiliary rows.
        empty = np.flatnonzero(~np.any(p, axis=0))
        expected[empty, empty] = 1.0
        np.testing.assert_allclose(coarse, expected, rtol=1e-11, atol=1e-12)


def test_thin_prism_complex_ams_converges():
    """Guards: Complex AMS retains convergence on a thin prism layer.
    Assumes: Three structured prism layers resolve the short axis.
    """
    import ngsolve as ng
    from ngsolve.meshes import MakeStructured3DMesh

    SetNumThreads(2)
    mesh = MakeStructured3DMesh(hexes=False, nx=6, ny=6, nz=3, prism=True,
                                mapping=lambda x, y, z: (x, y, .015 * z))
    real = ng.HCurl(mesh, order=0, dirichlet=".*")
    space = ng.HCurl(mesh, order=0, dirichlet=".*", complex=True)
    u, v = space.TnT()
    ur, vr = real.TnT()
    with TaskManager():
        a = ng.BilinearForm((ng.curl(u) * ng.curl(v) + (.01 + 1j) * u * v) * ng.dx).Assemble()
        ar = ng.BilinearForm((ng.curl(ur) * ng.curl(vr) + 1.01 * ur * vr) * ng.dx).Assemble()
        gradient, _ = real.CreateGradient()
    x, y, z = np.asarray(mesh.ngmesh.Coordinates()).T.tolist()
    free = space.FreeDofs()
    mask = np.asarray(list(free), dtype=bool)
    pre = ams.ComplexAMSPreconditioner(ar.mat, gradient, free, coord_x=x, coord_y=y,
                                       coord_z=z, ndof_complex=space.ndof)
    rhs, solution = a.mat.CreateColVector(), a.mat.CreateRowVector()
    rhs.FV().NumPy()[:] = np.sin(np.arange(space.ndof)) * mask
    solver = ams.COCRSolver(a.mat, pre, freedofs=free, maxiter=60, tol=1e-8)
    solution[:] = 0
    with TaskManager():
        solver.Mult(rhs, solution)
        residual = (rhs - a.mat * solution).Evaluate()
    assert solver.iterations < 30
    assert np.linalg.norm(residual.FV().NumPy()[mask]) <= 1e-8 * ng.Norm(rhs)
