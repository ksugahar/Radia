"""Contracts of the Krylov solvers and preconditioner inputs of radia.ams.

Guards: a solver returns only a solution whose residual, computed here with the
caller's matrix, meets the tolerance; inputs of the wrong size are refused.
Assumes: the small matrices below, whose solutions are known in closed form.
"""
import numpy as np
import pytest
import ngsolve as ng
from netgen.geom2d import SplineGeometry

from radia import ams
from radia.ngsolve_sparse import RealSparseMatrixType

ng.SetNumThreads(2)


def matrix(dense):
    """Sparse matrix with the given entries; a complex one has three rows."""
    dense = np.asarray(dense)
    if not np.iscomplexobj(dense):
        rows, columns = np.nonzero(dense)
        return RealSparseMatrixType().CreateFromCOO(rows.tolist(), columns.tolist(),
                                                    dense[rows, columns].tolist(), *dense.shape)
    geometry = SplineGeometry()
    corners = [geometry.AppendPoint(*point) for point in ((0, 0), (1, 0), (0, 1))]
    for k in range(3):
        geometry.Append(["line", corners[k], corners[(k + 1) % 3]])
    space = ng.H1(ng.Mesh(geometry.GenerateMesh(maxh=10)), order=1, complex=True)
    assert dense.shape == (space.ndof, space.ndof) == (3, 3)
    u, v = space.TnT()
    result = ng.BilinearForm(u*v*ng.dx).Assemble().mat
    for row in range(3):
        for column in range(3):
            result[row, column] = complex(dense[row, column])
    return result


def three_rows(corner, kind):
    """The 2x2 matrix, uncoupled from a third unknown."""
    dense = np.eye(3, dtype=kind)
    dense[:2, :2] = corner
    return dense


def vector(mat, values):
    result = mat.CreateColVector()
    result.FV().NumPy()[:] = values
    return result


def values(vec):
    return vec.FV().NumPy().copy()


def solve(name, mat, rhs, tol, solution=None, maxiter=500):
    """Solution of COCRSolver, GMRESSolver or NativePCG with the identity as preconditioner."""
    pre = matrix(np.eye(mat.height, dtype=complex if mat.is_complex else float))
    solution = mat.CreateColVector() if solution is None else solution
    with ng.TaskManager():
        if name == "NativePCG":
            assert ams.NativePCG(mat, pre, None).Solve(rhs, solution, tol, maxiter)[2]
        else:
            getattr(ams, name)(mat, pre, tol=tol, maxiter=maxiter).Mult(rhs, solution)
    return values(solution)


@pytest.mark.parametrize("name", ["COCRSolver", "GMRESSolver"])
@pytest.mark.parametrize("unit", [1.0, 1 + 1j])
@pytest.mark.parametrize("delta", [1e-4, 1e-10, 1e-12])
def test_returned_solution_meets_the_tolerance_or_the_solver_raises(name, unit, delta):
    dense = three_rows([[1, -1], [-1, 1 + unit*delta]], type(unit))
    rhs = np.array([1, 0.3, 0])
    mat = matrix(dense)
    try:
        x = solve(name, mat, vector(mat, rhs), 1e-8)
    except Exception as error:
        assert "did not converge" in str(error)
        assert delta < 1e-8, "a residual of 1e-8 is attainable for this matrix"
        return
    residual = np.linalg.norm(rhs - values((mat*vector(mat, x)).Evaluate()))/np.linalg.norm(rhs)
    print(name, unit, delta, "residual", residual, "limit 1e-8")
    assert residual <= 1.01e-8


@pytest.mark.parametrize("name", ["COCRSolver", "GMRESSolver"])
def test_missed_iteration_limit_raises(name):
    n = 40
    mat = matrix(2.0*np.eye(n) - np.eye(n, k=1) - np.eye(n, k=-1))
    with pytest.raises(Exception, match=f"{name} did not converge .iteration limit reached. after 5 iterations"):
        solve(name, mat, vector(mat, np.ones(n)), 1e-10, maxiter=5)
    x = solve(name, mat, vector(mat, np.ones(n)), 1e-10)
    k = np.arange(1, n + 1)
    np.testing.assert_allclose(x, k*(n + 1 - k)/2, rtol=1e-8)


@pytest.mark.parametrize("overwrite", [False, True])
@pytest.mark.parametrize("name,kind", [("COCRSolver", float), ("COCRSolver", complex), ("GMRESSolver", float),
                                       ("GMRESSolver", complex), ("NativePCG", float)])
def test_solution_scales_with_the_right_hand_side_and_may_overwrite_it(name, kind, overwrite):
    dense = np.array([[2, 1, 0], [1, 3, 1], [0, 1, 4]], dtype=kind)
    if kind is complex:
        dense = dense + 1j*np.diag([1.0, 2.0, 0.5])
    mat = matrix(dense)
    rhs = np.array([1, -2, 0.5])
    expected = np.linalg.solve(dense, rhs)
    for power in (0, -600, 600, -1000):
        b = vector(mat, rhs*2.0**power)
        x = solve(name, mat, b, 1e-12, solution=b if overwrite else None)
        print(name, power, x*2.0**-power, "expected", expected)
        np.testing.assert_allclose(x*2.0**-power, expected, rtol=1e-10)


@pytest.mark.parametrize("method", ["CG", "COCR"])
@pytest.mark.parametrize("kind", [float, complex])
def test_constrained_values_enter_the_solution(method, kind):
    mat = matrix(three_rows([[2, 1], [1, 2]], kind))
    free = ng.BitArray(3)
    free.Clear()
    free[1] = True
    x = vector(mat, [2, 0, 0])
    with ng.TaskManager():
        result = ams.AMSSolver(mat, method=method, freedofs=free).Solve(vector(mat, [1, 0.3, 0]), x)
    print(values(x), "expected", [2, -0.85, 0])
    np.testing.assert_allclose(values(x), [2, (0.3 - 2)/2, 0], rtol=1e-12)
    assert result.converged and result.true_residual <= 1e-8


def edge_problem(n=2):
    from ngsolve.meshes import MakeStructured3DMesh
    mesh = MakeStructured3DMesh(hexes=False, nx=n)
    space = ng.HCurl(mesh, order=0)
    u, v = space.TnT()
    with ng.TaskManager():
        form = ng.BilinearForm((ng.curl(u)*ng.curl(v) + u*v)*ng.dx).Assemble()
        gradient, _ = space.CreateGradient()
    x, y, z = np.asarray(mesh.ngmesh.Coordinates()).T.tolist()
    return space, form.mat, dict(grad_mat=gradient, coord_x=x, coord_y=y, coord_z=z)


@pytest.mark.parametrize("change", [-1, 1])
def test_preconditioners_refuse_wrong_sizes(change):
    space, mat, options = edge_problem()
    size = space.ndof + change
    with pytest.raises(ValueError, match=f"ndof_complex is {size} but the matrix has {space.ndof} rows"):
        ams.ComplexAMSPreconditioner(a_real_mat=mat, ndof_complex=size, **options)
    assert ams.ComplexAMSPreconditioner(a_real_mat=mat, ndof_complex=space.ndof, **options).height == space.ndof
    mask = ng.BitArray(size)
    mask.Set()
    for build in (lambda: ams.AMSPreconditioner(mat=mat, freedofs=mask, **options),
                  lambda: ams.ComplexAMSPreconditioner(a_real_mat=mat, freedofs=mask, **options),
                  lambda: ams.AMGPreconditioner(mat, freedofs=mask)):
        with pytest.raises(ValueError, match=f"freedofs has {size} entries"):
            build()
    pre = ams.AMSPreconditioner(mat=mat, **options)
    for name in ("COCRSolver", "GMRESSolver"):
        with pytest.raises(Exception, match=f"{name}: freedofs size"):
            getattr(ams, name)(mat, pre, freedofs=mask).Mult(mat.CreateColVector(), mat.CreateColVector())


def test_preconditioners_refuse_rectangular_matrices():
    space, mat, options = edge_problem(1)
    wide = matrix(np.eye(space.ndof, space.ndof + 1))
    for build in (lambda: ams.AMSPreconditioner(mat=wide, **options),
                  lambda: ams.ComplexAMSPreconditioner(a_real_mat=wide, **options),
                  lambda: ams.AMGPreconditioner(wide), lambda: ams.AMSSolver(wide, method="CG")):
        with pytest.raises(ValueError, match="square matrix required"):
            build()
