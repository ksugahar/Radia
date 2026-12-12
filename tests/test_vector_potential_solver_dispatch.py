import importlib.util
import inspect
import sys
import types
from pathlib import Path

import numpy as np
import pytest


MODULE_PATH = (
    Path(__file__).resolve().parents[1]
    / "src"
    / "radia"
    / "vector_potential_solver.py"
)
KELVIN_SOLVER_PATH = MODULE_PATH.with_name("kelvin_solver.py")
SPEC = importlib.util.spec_from_file_location("vector_potential_solver_under_test", MODULE_PATH)
MODULE = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
SPEC.loader.exec_module(MODULE)
VectorPotentialSolver = MODULE.VectorPotentialSolver


def selector(order):
    value = VectorPotentialSolver.__new__(VectorPotentialSolver)
    value.order = order
    value._kelvin_region = None
    return value


def test_explicit_sparsecholesky_does_not_register_pardiso(monkeypatch):
    monkeypatch.setitem(sys.modules, "ngsolve.solvers.mkl_pardiso", None)
    assert MODULE.DirectInverseType("sparsecholesky") == "sparsecholesky"
    assert MODULE.DirectInverseType() == "sparsecholesky"
    value = selector(2)
    value._kelvin_region = "kelvin"
    assert value._select_solver(1_000_000, "sparsecholesky") == "sparsecholesky"


@pytest.mark.parametrize("source_kind", ["radia", "callback"])
def test_switching_source_discards_previous_kelvin_source(monkeypatch, source_kind):
    ng = types.ModuleType("ngsolve")
    ng.VoxelCoefficient = lambda *args, **kwargs: object()
    ng.CF = tuple
    monkeypatch.setitem(sys.modules, "ngsolve", ng)
    rad = types.ModuleType("radia")
    rad.Field = lambda obj, component, points: np.ones_like(points)
    monkeypatch.setitem(sys.modules, "radia", rad)
    value = selector(1)
    value.mesh = types.SimpleNamespace(ngmesh=types.SimpleNamespace(
        bounding_box=((0, 0, 0), (1, 1, 1))))
    value.SetSourceCoefficientFunction(object(), kelvin_source_cf=object())
    if source_kind == "radia":
        value.SetSourceFromRadia(1, resolution=2, bbox=[[0, 1]] * 3)
    else:
        value.SetSourceFromCallback(
            lambda x, y, z: np.column_stack((x, y, z)), resolution=2)
    assert value._kelvin_source_cf is None
    assert len(value._B_source_cf) == 3


def test_high_order_auto_dispatches_to_bddc_before_ams_setup():
    assert selector(2)._select_solver(200_001, "auto") == "bddc"


def test_high_order_explicit_ams_fails_loud():
    with pytest.raises(ValueError, match="requires HCurl order=1"):
        selector(2)._select_solver(200_001, "ams")


def test_order_one_auto_uses_current_ams_factory(monkeypatch):
    package = types.ModuleType("radia")
    package.__path__ = []
    ssn = types.ModuleType("radia.sparsesolv_ngsolve")
    ssn.HypreBasedAMSPreconditioner = object()
    package.sparsesolv_ngsolve = ssn
    monkeypatch.setitem(sys.modules, "radia", package)
    monkeypatch.setitem(sys.modules, "radia.sparsesolv_ngsolve", ssn)
    assert selector(1)._select_solver(200_001, "auto") == "ams"


def test_periodic_kelvin_auto_uses_bddc_for_large_system():
    value = selector(1)
    value._kelvin_region = "kelvin"
    assert value._select_solver(1_000_000, "auto") == "bddc"


def test_periodic_kelvin_auto_keeps_direct_for_small_system():
    value = selector(1)
    value._kelvin_region = "kelvin"
    assert value._select_solver(200_000, "auto") == "direct"


def test_periodic_kelvin_accepts_bddc():
    value = selector(2)
    value._kelvin_region = "kelvin"
    assert value._select_solver(1_000_000, "bddc") == "bddc"


def test_periodic_kelvin_accepts_explicit_order_one_ams():
    """The Periodic gradient exists now (_periodic_lowest_order_gradient)."""
    value = selector(1)
    value._kelvin_region = "kelvin"
    assert value._select_solver(50_000, "ams") == "ams"
    value = selector(2)
    value._kelvin_region = "kelvin"
    with pytest.raises(ValueError, match="requires HCurl order=1"):
        value._select_solver(50_000, "ams")


def test_gauge_defaults_are_stable_and_shared_across_solve_paths():
    assert MODULE.DEFAULT_GAUGE_EPSILON == pytest.approx(1.0e-6)
    for method in (
        VectorPotentialSolver.SolveLinear,
        VectorPotentialSolver.SolveNonlinear,
        VectorPotentialSolver.SolveNonlinearNewton,
    ):
        signature = inspect.signature(method)
        assert signature.parameters["eps"].default == pytest.approx(1.0e-6)


def test_kelvin_gauge_defaults_to_physical_value_but_can_be_split():
    value = selector(2)
    value._kelvin_region = "kelvin"
    assert value._resolve_gauge_epsilons(1.0e-6, None) == (
        pytest.approx(1.0e-6), pytest.approx(1.0e-6))
    assert value._resolve_gauge_epsilons(2.0e-6, 5.0e-6) == (
        pytest.approx(2.0e-6), pytest.approx(5.0e-6))


@pytest.mark.parametrize("eps", [0.0, -1.0, float("inf"), float("nan")])
def test_gauge_rejects_non_positive_or_non_finite_values(eps):
    value = selector(2)
    with pytest.raises(ValueError, match="positive finite"):
        value._resolve_gauge_epsilons(eps, None)


def test_nonlinear_reduced_a_assembles_split_gauge_coefficients():
    source = MODULE_PATH.read_text(encoding="utf-8")
    nonlinear = source.split("def SolveNonlinear(", 1)[1].split(
        "def SolveHysteresis(", 1
    )[0]

    assert "physical_gauge_coeff = physical_eps * nu_air" in nonlinear
    assert "kelvin_gauge_coeff" in nonlinear
    assert "physical_gauge_coeff * InnerProduct" in nonlinear
    assert "kelvin_gauge_coeff * InnerProduct" in nonlinear


def test_newton_reduced_a_uses_vacuum_scaled_gauge_energy():
    source = MODULE_PATH.read_text(encoding="utf-8")
    newton = source.split("def SolveNonlinearNewton(", 1)[1].split(
        "def SolveNonlinear(", 1
    )[0]

    assert "eps, _ = self._resolve_gauge_epsilons(eps, None)" in newton
    assert "gauge_coeff = eps * nu_0" in newton
    assert "gauge_coeff / 2.0 * InnerProduct(A, A)" in newton


def test_linear_solve_has_finite_solution_and_true_residual_gate():
    source = MODULE_PATH.read_text(encoding="utf-8")
    linear = source.split("def SolveLinear(", 1)[1].split(
        "def SolveNonlinearNewton(", 1
    )[0]

    assert "np.all(np.isfinite(solution_values))" in linear
    assert "linear_residual.data = f.vec - a.mat * self._A_gf.vec" in linear
    assert "_relative_residual_on_free_dofs" in linear
    assert "LINEAR_RELATIVE_RESIDUAL_LIMIT" in linear


def test_relative_residual_ignores_dirichlet_reaction_and_rhs():
    matrix = np.diag([2.0, 3.0, 4.0])
    solution = np.array([0.5, 2.0 / 3.0, 0.0])
    rhs = np.array([1.0, 2.0, 7.0])
    residual = rhs - matrix @ solution
    free = np.array([True, True, False])

    assert np.linalg.norm(residual) > 0.0
    assert MODULE._relative_residual_on_free_dofs(
        residual, rhs, free) == pytest.approx(0.0)


def test_low_level_kelvin_a_helpers_use_the_stable_gauge_default():
    source = KELVIN_SOLVER_PATH.read_text(encoding="utf-8")
    assert "gauge_eps=1e-8" not in source
    assert source.count("gauge_eps=1e-6") == 3
