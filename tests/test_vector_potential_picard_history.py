"""Reduced-A Picard loop: history, per-element warm start, constrained Anderson mixing."""
import math

import numpy as np
import pytest

ng = pytest.importorskip("ngsolve")
pytest.importorskip("netgen.occ")

from radia.vector_potential_solver import (  # noqa: E402
    PicardConvergenceError, VectorPotentialSolver,
)

MU_0 = 4.0e-7 * math.pi


def _iron_in_air(maxh=0.45):
    from netgen.occ import Box, Glue, OCCGeometry, Pnt

    iron = Box(Pnt(-0.4, -0.4, -0.4), Pnt(0.4, 0.4, 0.4))
    iron.mat("iron")
    outer = Box(Pnt(-1.5, -1.5, -1.5), Pnt(1.5, 1.5, 1.5))
    # Name the outer boundary before the boolean so the iron/air interface
    # keeps its own label: a Dirichlet interface would isolate the iron and turn
    # the Picard loop into a two-iteration no-op.
    for face in outer.faces:
        face.name = "outer"
    air = outer - iron
    air.mat("air")
    with ng.TaskManager():
        mesh = ng.Mesh(OCCGeometry(Glue([iron, air])).GenerateMesh(maxh=maxh))
    boundaries = mesh.GetBoundaries()
    assert boundaries.count("outer") == 6, boundaries
    assert len(boundaries) > 6, boundaries
    return mesh


def _bh_table():
    return [[0.0, 0.0], [100.0, 0.6], [400.0, 1.2], [2000.0, 1.6], [20000.0, 1.9]]


def _solve(mesh, **overrides):
    solver = VectorPotentialSolver(mesh, iron_domains="iron", mu_r=1000.0, order=1)
    # A source that drives the block into the knee of the table, with a tolerance
    # tight enough that the damped Picard loop needs a genuine iteration count.
    solver.SetSourceCoefficientFunction(ng.CoefficientFunction((0.0, 0.0, 1.3)))
    settings = dict(tol=1.0e-6, maxiter=80, relax=0.3, dirichlet="outer",
                    verbose=False, solver="direct")
    settings.update(overrides)
    with ng.TaskManager():
        solver.SolveNonlinear(_bh_table(), **settings)
    return solver, dict(solver._last_nonlinear_stats)


def test_reduced_a_picard_records_history_and_per_element_state(monkeypatch):
    """Guards: public Picard diagnostics report the values used by both gates."""
    mesh = _iron_in_air()
    observation = np.array([[0.0, 0.0, 0.9], [0.5, 0.2, 0.0]])
    solver, stats = _solve(mesh, observation_points=observation)
    diagnostics = solver.PicardDiagnostics
    assert diagnostics.Converged is True
    assert type(diagnostics.Iterations) is int
    assert diagnostics.NonlinearUpdateNorm < diagnostics.NonlinearTolerance
    assert type(diagnostics.LinearRelativeResidual) is float
    assert diagnostics.LinearRelativeResidual == stats["history"][-1]["linear_relative_residual"]
    assert 0.0 <= diagnostics.LinearRelativeResidual <= 1e-6
    assert stats["anderson_depth"] == 0
    assert stats["warm_start"] is False
    assert stats["relaxation"] == 0.3
    assert len(stats["history"]) == diagnostics.Iterations
    assert "relative_B_change" not in stats["history"][0]
    assert all("relative_B_change" in row for row in stats["history"][1:])
    assert stats["history"][-1]["relative_B_change"] == diagnostics.NonlinearUpdateNorm
    assert all("observation_relative_change" in row for row in stats["history"][1:])
    assert np.asarray(stats["observation_field_T"]).shape == (2, 3)
    iron = [el.nr for el in mesh.Elements(ng.VOL) if str(el.mat) == "iron"]
    assert stats["element_numbers"] == iron
    nu = np.asarray(stats["nu_elements"])
    assert nu.shape == (len(iron),)
    assert np.all(nu > 0.0) and np.all(nu <= 1.0 / MU_0)

    from radia import vector_potential_solver as module

    rejected = 2e-6
    monkeypatch.setattr(module, "_relative_residual_on_free_dofs", lambda *args: rejected)
    with pytest.raises(PicardConvergenceError, match="true relative residual") as caught:
        _solve(mesh)
    failed = caught.value.Diagnostics
    assert failed.Converged is False
    assert failed.Iterations == 1
    assert failed.NonlinearUpdateNorm is None
    assert failed.NonlinearTolerance == diagnostics.NonlinearTolerance
    assert failed.LinearRelativeResidual == rejected


def test_reduced_a_picard_warm_start_and_anderson_reach_the_same_field():
    mesh = _iron_in_air()
    cold_solver, cold = _solve(mesh)
    warm_solver, warm = _solve(mesh, nu_initial=np.asarray(cold["nu_elements"]))
    assert warm["warm_start"] is True
    assert warm_solver.PicardDiagnostics.Converged
    assert cold_solver.PicardDiagnostics.Iterations >= 5
    assert warm_solver.PicardDiagnostics.Iterations <= 4
    assert warm_solver.PicardDiagnostics.Iterations < cold_solver.PicardDiagnostics.Iterations
    mixed_solver, mixed = _solve(mesh, anderson_depth=2)
    assert mixed_solver.PicardDiagnostics.Converged
    assert mixed["anderson"]["accelerated_steps"] >= 1
    assert mixed_solver.PicardDiagnostics.Iterations <= cold_solver.PicardDiagnostics.Iterations
    probe = mesh(0.0, 0.0, 0.9)
    reference = np.asarray(cold_solver.GetFluxDensity()(probe))
    np.testing.assert_allclose(np.asarray(warm_solver.GetFluxDensity()(probe)), reference, rtol=2.0e-3)
    np.testing.assert_allclose(np.asarray(mixed_solver.GetFluxDensity()(probe)), reference, rtol=5.0e-3)
    with pytest.raises(ValueError, match="one reluctivity per iron element"):
        _solve(mesh, nu_initial=np.ones(2))


def test_reduced_a_does_not_clip_rising_permeability_targets(monkeypatch):
    from radia.esrf_examples import GetESRFBHTable
    from radia.picard_acceleration import ConstrainedAndersonAccelerator

    steps = []
    original = ConstrainedAndersonAccelerator.Step

    def record_step(self, current, target):
        result = original(self, current, target)
        steps.append((current.copy(), target.copy(), result.copy()))
        return result

    monkeypatch.setattr(ConstrainedAndersonAccelerator, "Step", record_step)
    mesh = _iron_in_air()
    solver = VectorPotentialSolver(mesh, iron_domains="iron", mu_r=1000.0, order=1)
    solver.SetSourceCoefficientFunction(ng.CoefficientFunction((0.0, 0.0, 0.1)))
    table = GetESRFBHTable(7)
    with ng.TaskManager(), pytest.raises(PicardConvergenceError) as caught:
        solver.SolveNonlinear(table, maxiter=2, tol=1e-12, relax=0.1,
                               anderson_depth=0, dirichlet="outer", solver="direct",
                               verbose=False)
    diagnostics = caught.value.Diagnostics
    assert diagnostics is solver.PicardDiagnostics
    assert diagnostics.Converged is False
    assert diagnostics.Iterations == 2
    assert diagnostics.NonlinearUpdateNorm >= diagnostics.NonlinearTolerance
    assert 0.0 <= diagnostics.LinearRelativeResidual <= 1e-6
    assert len(steps) == 2
    current, target, result = steps[0]
    assert np.min(target) < np.min(current)
    for current, target, result in steps:
        np.testing.assert_array_equal(result, 0.1 * target + 0.9 * current)


@pytest.mark.parametrize("method", ["SolveNonlinearNewton", "SolveNonlinear"])
def test_nonlinear_vector_ams_refresh_preserves_the_fresh_field(monkeypatch, method):
    """Guards: one initial hierarchy and numeric refreshes on changing operators."""
    mesh = _iron_in_air()
    points = [(0.0, 0.0, 0.9), (0.5, 0.2, 0.0)]
    setup = VectorPotentialSolver._setup_ams_preconditioner
    step = VectorPotentialSolver._solve_nonlinear_ams_step
    builds = []

    def solve():
        solver = VectorPotentialSolver(mesh, iron_domains="iron", mu_r=1000.0, order=1)
        solver.SetSourceCoefficientFunction(ng.CF((0.0, 0.0, 1.3)))
        options = (
            {"relax": 0.3, "ams_solve_context": ng.TaskManager}
            if method == "SolveNonlinear"
            else {"task_manager": ng.TaskManager}
        )
        getattr(solver, method)(
            _bh_table(), dirichlet="outer", solver="ams", tol=1e-6,
            maxiter=80, verbose=False, **options)
        stats = solver._last_nonlinear_stats
        if method == "SolveNonlinear":
            assert solver.PicardDiagnostics.Converged
            tolerance = solver.PicardDiagnostics.NonlinearTolerance
        else:
            assert stats["converged"], stats
            tolerance = stats["tolerance"]
        return np.asarray([solver.GetFluxDensity()(mesh(*point)) for point in points]), stats, tolerance

    def fresh_step(self, matrix, fes, mass, ams, full_count, history, *args):
        return step(self, matrix, fes, mass, None, None, history, *args)

    with monkeypatch.context() as baseline:
        def setup_fresh(self, matrix, fes, mass, *, reuse_hierarchy=False):
            return setup(self, matrix, fes, mass)

        baseline.setattr(VectorPotentialSolver, "_setup_ams_preconditioner", setup_fresh)
        baseline.setattr(VectorPotentialSolver, "_solve_nonlinear_ams_step", fresh_step)
        expected, _, _ = solve()

    def record_setup(self, *args, **kwargs):
        ams = setup(self, *args, **kwargs)
        builds.append(ams)
        return ams

    monkeypatch.setattr(VectorPotentialSolver, "_setup_ams_preconditioner", record_setup)
    actual, stats, tolerance = solve()
    kinds = [row["ams_build_kind"] for row in stats["history"]]
    assert kinds[0] == "full" and "update" in kinds, kinds
    assert len(builds) == len(kinds) - kinds.count("update"), kinds
    assert sum(ams.in_place_updates for ams in builds) == kinds.count("update"), kinds
    assert all(np.isfinite(row["linear_relative_residual"]) for row in stats["history"])
    np.testing.assert_allclose(actual, expected, rtol=tolerance, atol=1e-9)
