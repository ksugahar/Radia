import os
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
    SetNumThreads(int(os.environ.get("RUN5_NGS_THREADS", "2")))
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

    SetNumThreads(int(os.environ.get("RUN5_NGS_THREADS", "2")))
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

    SetNumThreads(int(os.environ.get("RUN5_NGS_THREADS", "2")))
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

@pytest.mark.parametrize("bad", [float("nan"), float("inf")])
@pytest.mark.parametrize("min_coarse", [10, 300])
def test_amg_rejects_invalid_coupled_row(bad, min_coarse):
    """Guards: Invalid smoother coefficients fail at the offending row.
    Assumes: The two coarse-size limits exercise multilevel and terminal AMG.
    """
    SetNumThreads(int(os.environ.get("RUN5_NGS_THREADS", "2")))
    n = 257
    i = np.arange(n)
    diagonal = np.full(n, 2.1)
    diagonal[5] = bad
    matrix = RealSparseMatrixType().CreateFromCOO(
        np.r_[i, i[:-1], i[1:]].tolist(), np.r_[i, i[1:], i[:-1]].tolist(),
        np.r_[diagonal, -np.ones(2 * (n - 1))].tolist(), n, n,
    )
    with pytest.raises(RuntimeError, match="row 5"):
        ams.AMGPreconditioner(matrix, min_coarse=min_coarse)


@pytest.mark.parametrize("bad_entry", ["negative diagonal", "NaN diagonal", "NaN coupling"])
def test_reused_hierarchy_recovers_after_failed_update(bad_entry):
    """Guards: A failed in-place update forces a full rebuild on retry.
    Assumes: The assembled matrix has a free row with both diagonal and off-diagonal entries.
    """
    from ngsolve import BilinearForm, HCurl, curl, dx
    from ngsolve.meshes import MakeStructured3DMesh

    SetNumThreads(int(os.environ.get("RUN5_NGS_THREADS", "2")))
    mesh = MakeStructured3DMesh(hexes=False, nx=5, ny=5, nz=5)
    space = HCurl(mesh, order=0, dirichlet=".*")
    u, v = space.TnT()
    with TaskManager():
        initial = BilinearForm((curl(u) * curl(v) + u * v) * dx).Assemble()
        bad = BilinearForm((curl(u) * curl(v) + u * v) * dx).Assemble()
        good = BilinearForm((curl(u) * curl(v) + 3 * u * v) * dx).Assemble()
        gradient, _ = space.CreateGradient()
    x, y, z = np.asarray(mesh.ngmesh.Coordinates()).T.tolist()
    args = dict(grad_mat=gradient, freedofs=space.FreeDofs(), coord_x=x, coord_y=y, coord_z=z)
    rows, cols, values = bad.mat.COO()
    values = np.asarray(values).copy()
    free = space.FreeDofs()
    for k, (row, col) in enumerate(zip(rows, cols)):
        if free[row] and free[col] and (row != col) == (bad_entry == "NaN coupling"):
            values[k] = -values[k] if bad_entry == "negative diagonal" else np.nan
            break
    else:
        pytest.fail("missing free entry to modify")
    bad_matrix = RealSparseMatrixType().CreateFromCOO(
        list(rows), list(cols), values.tolist(), space.ndof, space.ndof
    )
    with pytest.raises(RuntimeError, match=f"row {row}"):
        ams.AMSPreconditioner(bad_matrix, **args)
    full = ams.AMSPreconditioner(initial.mat, **args)
    with pytest.raises(RuntimeError, match=f"row {row}"):
        full.Update(bad_matrix)
    reused = ams.AMSPreconditioner(initial.mat, reuse_hierarchy=True, **args)
    with pytest.raises(RuntimeError, match=f"row {row}"):
        reused.Update(bad_matrix)
    with pytest.raises(RuntimeError, match="successful Update"):
        reused.Mult(reused.CreateColVector(), reused.CreateRowVector())
    with pytest.raises(RuntimeError, match="successful Update"):
        reused._accelerator_snapshot()
    reused.Update(good.mat)
    assert reused.hierarchy_refreshes == 0
    fresh = ams.AMSPreconditioner(good.mat, **args)
    rhs = reused.CreateColVector()
    rhs.FV().NumPy()[:] = np.random.default_rng(35).normal(size=space.ndof)
    with TaskManager():
        a, b = (reused * rhs).Evaluate(), (fresh * rhs).Evaluate()
    np.testing.assert_allclose(a.FV().NumPy(), b.FV().NumPy(), rtol=1e-11, atol=1e-11)


@pytest.mark.parametrize("stored_zeros", [False, True])
def test_periodic_vertex_product_has_unique_columns(stored_zeros):
    """Guards: Parallel periodic edges do not duplicate entries in the nodal product.
    Assumes: Identifying the two end faces produces parallel edges on a two-cell mesh.
    """
    import ngsolve as ng
    from ngsolve.meshes import MakeStructured3DMesh

    SetNumThreads(int(os.environ.get("RUN5_NGS_THREADS", "2")))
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
    if stored_zeros:
        extra = [(row, next(col for col in range(mesh.nv) if col not in pair))
                 for row, pair in pairs.items()]
        rows = np.r_[rows, [row for row, _ in extra]]
        cols = np.r_[cols, [col for _, col in extra]]
        vals = np.r_[vals, np.zeros(len(extra))]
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
    for aux in snapshot["spaces"]:
        p = dense(aux["P"], (space.ndof, mesh.nv))
        coarse = dense(aux["levels"][0]["A"], (mesh.nv, mesh.nv))
        expected = p.T @ a @ p
        # AMG regularizes structurally zero auxiliary rows.
        empty = np.flatnonzero(~np.any(p, axis=0))
        level = aux["levels"][0]["A"]
        offsets, columns = np.asarray(level["rowptr"]), np.asarray(level["columns"])
        for row in empty:
            expected[row, row] = float(row in columns[offsets[row]:offsets[row + 1]])
        np.testing.assert_allclose(coarse, expected, rtol=1e-11, atol=1e-12)


def test_thin_prism_complex_ams_converges():
    """Guards: Complex AMS retains convergence on a thin prism layer.
    Assumes: Three structured prism layers resolve the short axis.
    """
    import ngsolve as ng
    from ngsolve.meshes import MakeStructured3DMesh

    SetNumThreads(int(os.environ.get("RUN5_NGS_THREADS", "2")))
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


@pytest.mark.parametrize("diagonal,coupling", [(-1e-16, -1e-16), (0.0, 1e-16), (0.0, 1.0)])
def test_amg_accepts_rounding_size_row(diagonal, coupling):
    """Guards: Cancellation at the matrix rounding scale is accepted.
    Assumes: The isolated tiny row is adjacent to order-one tridiagonal rows.
    """
    SetNumThreads(int(os.environ.get("RUN5_NGS_THREADS", "2")))
    n = 257
    i = np.arange(n)
    d = np.full(n, 2.1)
    d[5] = diagonal
    off = -np.ones(n - 1)
    off[4:6] = coupling
    matrix = RealSparseMatrixType().CreateFromCOO(
        np.r_[i, i[:-1], i[1:]].tolist(), np.r_[i, i[1:], i[:-1]].tolist(),
        np.r_[d, off, off].tolist(), n, n,
    )
    pre = ams.AMGPreconditioner(matrix, min_coarse=10)
    rhs, result = matrix.CreateColVector(), matrix.CreateRowVector()
    rhs.FV().NumPy()[:] = 1
    with TaskManager():
        pre.Mult(rhs, result)
    assert np.isfinite(result.FV().NumPy()).all()


@pytest.mark.parametrize("bad,expected", [
    ((np.nan, np.inf), 17),
    ((-2.0, np.inf), 5971),
])
def test_amg_reports_deterministic_bad_row(bad, expected):
    """Guards: Validation selects the same offending row across worker counts.
    Assumes: The two bad rows lie far enough apart to reach separate ranges.
    """
    n = 6000
    rows = list(range(n))
    values = [1.0] * n
    values[17], values[5971] = bad
    matrix = RealSparseMatrixType().CreateFromCOO(rows, rows, values, n, n)
    with pytest.raises(RuntimeError, match=rf"row {expected}$"):
        ams.AMGPreconditioner(matrix)

@pytest.mark.parametrize("complex_space", [False, True])
def test_ams_air_half_without_mass(complex_space):
    """Guards: The singular zero-mass operator permits setup and application.
    Assumes: The singular zero-mass system is not solved.
    """
    result = solve_ams_air_half(11, 0.0, complex_space, int(os.environ.get("RUN5_NGS_THREADS", "2")))
    assert np.isfinite(result).all()
    assert np.any(result != 0)


@pytest.mark.parametrize("complex_space", [False, True])
def test_ams_air_half_with_small_mass(complex_space):
    """Guards: A small mass permits convergence on the air-half mesh.
    Assumes: The singular zero-mass system is not solved.
    """
    result = solve_ams_air_half(11, 1e-6, complex_space, int(os.environ.get("RUN5_NGS_THREADS", "2")))
    assert result["failure"] is None, result
    assert result["iterations"] < (55 if complex_space else 40)
    assert result["residual"] <= 1e-8


def solve_ams_air_half(n, relative_mass, complex_space, threads):
    import ngsolve as ng
    from ngsolve.meshes import MakeStructured3DMesh

    SetNumThreads(threads)
    mesh = MakeStructured3DMesh(
        hexes=False, nx=n, ny=n, nz=n-1,
        mapping=lambda x, y, z: (.1*x + .013*y, .1*y, .07*z + .003*x),
    )
    boundary = "back|front|left|right|top|bottom"
    real = ng.HCurl(mesh, order=0, dirichlet=boundary)
    space = ng.HCurl(mesh, order=0, complex=True, dirichlet=boundary) if complex_space else real
    # A non-unit relative permeability exercises cancellation in the curl projection.
    mu0 = 1.01 * 4e-7 * np.pi
    mass = ng.IfPos(ng.x - .05, 2*np.pi*7e3*5.8e7, 0) + relative_mass / mu0 / 1e-4
    u, v = real.TnT()
    with TaskManager():
        aux = ng.BilinearForm((ng.curl(u)*ng.curl(v)/mu0 + mass*u*v)*ng.dx).Assemble()
        gradient, _ = real.CreateGradient()
        if complex_space:
            u, v = space.TnT()
            system = ng.BilinearForm((ng.curl(u)*ng.curl(v)/mu0 + 1j*mass*u*v)*ng.dx).Assemble()
        else:
            system = aux
    x, y, z = np.asarray(mesh.ngmesh.Coordinates()).T.tolist()
    opts = dict(grad_mat=gradient, freedofs=space.FreeDofs(), coord_x=x, coord_y=y, coord_z=z)
    if complex_space:
        pre = ams.ComplexAMSPreconditioner(a_real_mat=aux.mat, ndof_complex=space.ndof, **opts)
    else:
        pre = ams.AMSPreconditioner(mat=aux.mat, **opts)
    matrix = system.mat
    free = np.array(list(space.FreeDofs()), dtype=bool)
    rhs, solution = (matrix.CreateColVector() for _ in range(2))
    load_field = ng.CoefficientFunction((ng.y * ng.z, ng.x * ng.z, ng.x * ng.y**2))
    if complex_space:
        load_field = (1 + 0.5j) * load_field
    load = ng.LinearForm(space)
    load += load_field * ng.curl(space.TestFunction()) * ng.dx
    solver = ams.COCRSolver(matrix, pre, freedofs=space.FreeDofs(), maxiter=3000, tol=1e-8)
    with TaskManager():
        load.Assemble()
        rhs.data = load.vec
        solution[:] = 0
        rhs.FV().NumPy()[~free] = 0
        failure = None
        if relative_mass == 0:
            pre.Mult(rhs, solution)
            return solution.FV().NumPy().copy()
        try:
            solver.Mult(rhs, solution)
        except Exception as error:
            failure = str(error)
        residual = rhs.CreateVector()
        residual.data = rhs - matrix * solution
        vector = residual.FV().NumPy()
    return dict(iterations=solver.iterations, failure=failure,
                residual=float(np.linalg.norm(vector[free]) / np.linalg.norm(rhs.FV().NumPy()[free])))


def test_ams_ignores_eliminated_nonfinite_coupling():
    """Guards: A discarded coupling cannot invalidate the free operator."""
    import ngsolve as ng
    from ngsolve.meshes import MakeStructured3DMesh

    SetNumThreads(int(os.environ.get("RUN5_NGS_THREADS", "2")))
    mesh = MakeStructured3DMesh(hexes=False, nx=3, ny=3, nz=3)
    space = ng.HCurl(mesh, order=0, dirichlet=".*")
    u, v = space.TnT()
    with TaskManager():
        form = ng.BilinearForm((ng.curl(u)*ng.curl(v) + u*v)*ng.dx).Assemble()
        gradient, _ = space.CreateGradient()
    free = space.FreeDofs()
    rows, cols, data = map(np.asarray, form.mat.COO())
    values = data.copy()
    mask = np.array(list(free), dtype=bool)
    contacts = mask[rows] != mask[cols]
    assert contacts.any()
    values[contacts] = np.nan
    matrix = RealSparseMatrixType().CreateFromCOO(
        rows.tolist(), cols.tolist(), values.tolist(), space.ndof, space.ndof)
    x, y, z = np.asarray(mesh.ngmesh.Coordinates()).T.tolist()
    pre = ams.AMSPreconditioner(matrix, gradient, free, coord_x=x, coord_y=y, coord_z=z)
    rhs, result = matrix.CreateColVector(), matrix.CreateRowVector()
    rhs.FV().NumPy()[:] = mask
    with TaskManager():
        pre.Mult(rhs, result)
    assert np.isfinite(result.FV().NumPy()).all()


def test_amg_subnormal_smoother_norm_uses_unit_fallback():
    """Guards: Inverting a subnormal l1 norm does not overflow."""
    SetNumThreads(int(os.environ.get("RUN5_NGS_THREADS", "2")))
    n = 257
    rows = list(range(n))
    diag = [1e-310] * n
    matrix = RealSparseMatrixType().CreateFromCOO(rows, rows, diag, n, n)
    pre = ams.AMGPreconditioner(matrix, min_coarse=10, max_levels=1)
    snapshot = pre._accelerator_snapshot()
    np.testing.assert_array_equal(snapshot["levels"][0]["l1"], np.ones(n))
