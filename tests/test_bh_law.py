"""The shared soft-iron B(H) interpolant keeps dB/dH >= mu0 whenever the table's M rises."""
import ngsolve as ng
import numpy as np
import pytest
from ngsolve.meshes import MakeStructured3DMesh
from scipy.interpolate import PchipInterpolator

from radia.ams import _PiecewisePolynomial
from radia.bh_law import (FLUX_DENSITY_PCHIP, MAGNETIZATION_PCHIP, MU_0, _bh_interpolation_kind,
                          MonotoneBHPiecewiseCubicHermiteInterpolator)

# Rising-M rows on which PCHIP of B(H) itself dips to dB/dH = 0 between rows
KNEE = np.array([[0, 0], [100, 0.2], [300, 0.9], [600, 1.3], [1000, 1.45], [3000, 1.6],
                 [10000, 1.75], [50000, 1.9], [200000, 2.1]], dtype=float)
# M = B/mu0 - H falls above 3e4 A/m (the saturation-audit stress fixture shape)
FALLING = np.array([[0, 0], [100, 0.6], [1e3, 1.7], [1e4, 2.05], [3e4, 2.1], [1e5, 2.15]], dtype=float)


def _grid(table):
    return np.unique(np.concatenate([np.linspace(0.0, table[-1, 0], 40001),
                                     np.geomspace(1e-2, table[-1, 0], 40001)]))


def test_rising_magnetization_keeps_vacuum_slope_floor():
    H, B = KNEE.T
    assert _bh_interpolation_kind(H, B) == MAGNETIZATION_PCHIP
    h = _grid(KNEE)
    assert np.min(PchipInterpolator(H, B).derivative()(h)) < 0.5*MU_0   # the defect this law removes
    law = MonotoneBHPiecewiseCubicHermiteInterpolator(H, B)
    assert np.min(law.derivative()(h)) >= MU_0*(1.0 - 1e-12)
    assert np.all(np.diff(law(h)/MU_0 - h) >= -1e-9*np.max(B/MU_0))
    assert np.allclose(law(H), B, rtol=0.0, atol=1e-12)


def test_law_is_c1_on_the_table_knots_and_a_ppoly_drop_in():
    H, B = KNEE.T
    law = MonotoneBHPiecewiseCubicHermiteInterpolator(H, B, extrapolate=False)
    assert law.c.shape == (4, len(H) - 1) and np.array_equal(law.x, H)
    assert np.allclose(law.c[-1], B[:-1], rtol=0.0, atol=1e-12)            # value at each left knot
    slope = law.derivative()
    for knot in H[1:-1]:
        left, right = slope(knot*(1 - 1e-12)), slope(knot*(1 + 1e-12))
        assert left == pytest.approx(right, rel=1e-6)
    assert np.isnan(law(H[-1]*1.5))                                         # caller owns the tail
    primitive = law.antiderivative()
    grid = np.linspace(0.0, H[-1], 200001)
    trapezoid = float(np.sum(0.5*(law(grid[1:]) + law(grid[:-1]))*np.diff(grid)))
    assert primitive(H[-1]) - primitive(0.0) == pytest.approx(trapezoid, rel=1e-8)


def test_falling_magnetization_keeps_monotone_flux_density():
    H, B = FALLING.T
    assert _bh_interpolation_kind(H, B) == FLUX_DENSITY_PCHIP
    law = MonotoneBHPiecewiseCubicHermiteInterpolator(H, B)
    reference = PchipInterpolator(H, B)
    h = _grid(FALLING)
    assert np.array_equal(law(h), reference(h))
    assert np.min(law.derivative()(h)) >= 0.0


@pytest.mark.parametrize(("point", "expected"), [
    (-1.0, (0, 0, 0)),
    (0.0, (1, 2, 6)),
    (0.5, (2.75, 5, 6)),
    (1.0, (6, 4, 10)),
    (2.0, (15, 14, 10)),
])
def test_value_and_derivatives(point, expected):
    x = ng.Parameter(point)
    law = _PiecewisePolynomial(
        x, np.array([0., 1.]), np.array([[1., 2., 3.], [6., 4., 5.]]))
    first = law.Diff(x)
    mesh = MakeStructured3DMesh(hexes=False, nx=1, ny=1, nz=1)
    sample = mesh(0.1, 0.2, 0.3)
    assert (law(sample), first(sample), first.Diff(x)(sample)) == pytest.approx(expected)


def test_form_and_linearization_match_bspline():
    mesh = MakeStructured3DMesh(hexes=False, nx=1, ny=1, nz=1)
    space = ng.H1(mesh, order=2)
    trial, test = space.TnT()
    state = ng.GridFunction(space)
    state.Set(ng.x)
    reference = ng.BSpline(2, [0., 0., .5, 1., 1.], [0., 1., 3., 3.])
    knots = np.array([0., .5, 1.])
    pieces = np.array([[0., 2.], [1., 4.], [3., 4.]])
    actual = ng.BilinearForm(space)
    actual += _PiecewisePolynomial(trial, knots, pieces) * test * ng.dx
    expected = ng.BilinearForm(space)
    expected += reference(trial) * test * ng.dx
    values = []
    matrices = []
    with ng.TaskManager():
        for form in (actual, expected):
            result = state.vec.CreateVector()
            form.Apply(state.vec, result)
            form.AssembleLinearization(state.vec)
            values.append(result.FV().NumPy().copy())
            matrices.append(np.asarray(form.mat.ToDense()).copy())
    np.testing.assert_allclose(*values, atol=1e-13)
    np.testing.assert_allclose(*matrices, atol=1e-13)


@pytest.mark.parametrize(("knots", "coefficients", "error"), [
    (np.array([0., 1.]), np.ones((2, 2), dtype=complex), TypeError),
    (np.array([0., 1.]), np.ones((2, 2), dtype=np.float32), TypeError),
    (np.array([0., 1.]), np.ones((2, 4))[:, ::2], TypeError),
    (np.array([[0., 1.]]), np.ones((2, 2)), ValueError),
    (np.array([0., 1.]), np.ones(2), ValueError),
    (np.array([0., 0.]), np.ones((2, 2)), ValueError),
    (np.array([0., 1.]), np.ones((3, 2)), ValueError),
])
def test_invalid_arrays(knots, coefficients, error):
    with pytest.raises(error):
        _PiecewisePolynomial(ng.x, knots, coefficients)


@pytest.mark.parametrize("inverse", [False, True], ids=["mixed-omega", "reduced-a"])
def test_law_builders_propagate_nonfinite_inputs(inverse):
    from radia.scalar_potential_solver import _build_bh_spline_law
    from radia.vector_potential_solver import _coercive_bh_law

    h, b = KNEE.T
    mesh = MakeStructured3DMesh(hexes=False, nx=1, ny=1, nz=1)
    sample = mesh(0.1, 0.2, 0.3)
    argument = ng.Parameter(0.0)
    if inverse:
        builder = _coercive_bh_law(b, h)
        expected_slope = 1.0 / MU_0
    else:
        builder = _build_bh_spline_law(KNEE)
        expected_slope = MU_0
    field, energy = (make(argument) for make in builder[:2])
    with ng.TaskManager():
        argument.Set(float("nan"))
        for law in (field, energy):
            assert np.isnan(law(sample))
            assert np.isnan(law.Diff(argument)(sample))
        argument.Set(float("inf"))
        assert field(sample) == float("inf")
        assert field.Diff(argument)(sample) == expected_slope
        assert energy(sample) == float("inf")
        assert energy.Diff(argument)(sample) == float("inf")


@pytest.mark.parametrize("knot", [np.nextafter(1.0, 2.0), 1.0 + 1e-12])
def test_spline_law_refuses_almost_equal_knots(knot):
    """Guards: a table interval too short for its slope raises instead of returning a zero slope."""
    from radia.scalar_potential_solver import _build_bh_spline_law

    knots = np.array([0.0, 1.0, knot, 3.0])
    with pytest.raises(ValueError, match="1e-9 of their size"):
        _build_bh_spline_law(np.column_stack((knots, knots)))


@pytest.mark.parametrize("use_diff", [False, True])
@pytest.mark.parametrize("simd", [False, True])
def test_polynomial_energy_derivatives(monkeypatch, use_diff, simd):
    from netgen.csg import unit_cube

    monkeypatch.setattr(ng.ngsglobals, "symbolic_integrator_uses_diff", use_diff)
    mesh = ng.Mesh(unit_cube.GenerateMesh(maxh=2))
    space = ng.L2(mesh, order=0)
    u = space.TrialFunction()
    g = ng.GridFunction(space)
    g.vec[:] = 2.0
    volume = ng.Integrate(ng.CF(1), mesh, element_wise=True).NumPy().copy()
    for argument, coefficients, exact in (
        (u, [0., 0., 0., 1.], (8, 12, 12)),
        (u, [5., 0., 0., 1.], (13, 12, 12)),
        (u*u, [0., 0., 1.], (16, 32, 48)),
    ):
        law = _PiecewisePolynomial(argument, np.array([0.]), np.array([coefficients]))
        a = ng.BilinearForm(space, symmetric=True)
        a += ng.SymbolicEnergy(law, simd_evaluate=simd)
        residual = g.vec.CreateVector()
        a.Apply(g.vec, residual)
        a.AssembleLinearization(g.vec)
        actual = (a.Energy(g.vec)/volume.sum(), residual[0]/volume[0], a.mat[0, 0]/volume[0])
        np.testing.assert_allclose(actual, exact, rtol=1e-12, atol=0)
