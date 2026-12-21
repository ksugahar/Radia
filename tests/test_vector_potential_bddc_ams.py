"""Small reduced-A BDDC/AMS fixtures with actual periodic edge identifications."""

from contextlib import nullcontext

import ngsolve as ng
import numpy as np
import pytest

from radia import ams as ams
from radia._bddc_ams import _edge_only_wirebasket
from radia._residual_gate import RELATIVE_LIMIT
from radia.vector_potential_solver import (
    PicardConvergenceError, VectorPotentialSolver, _check_linear_residual,
)


def _solver(periodic):
    from netgen.csg import Pnt
    from netgen.meshing import (
        Element2D, Element3D, FaceDescriptor, IdentificationType, Mesh, MeshPoint,
    )

    native = Mesh(dim=3)
    origins = [(0, "iron")] + ([(3, "kelvin")] if periodic else [])
    points = []
    for material, (shift, name) in enumerate(origins, 1):
        vertices = [
            native.Add(MeshPoint(Pnt(shift + x, y, z)))
            for x, y, z in ((0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1))
        ]
        points.append(vertices)
        native.SetMaterial(material, name)
        native.Add(Element3D(material, vertices))
        pair_name = ("kelvin_int" if material == 1 else "kelvin_ext") if periodic else "outer"
        other = native.Add(FaceDescriptor(
            surfnr=2 * material - 1, domin=material, domout=0, bc=2 * material - 1))
        paired = native.Add(FaceDescriptor(
            surfnr=2 * material, domin=material, domout=0, bc=2 * material))
        native.SetBCName(2 * material - 1, pair_name)
        native.SetBCName(2 * material - 2, "outer")
        native.Add(Element2D(paired, [vertices[i] for i in (0, 2, 1)]))
        for face in ((0, 1, 3), (0, 3, 2), (1, 2, 3)):
            native.Add(Element2D(other, [vertices[i] for i in face]))
    if periodic:
        for master, slave in zip(points[0][:3], points[1][:3]):
            native.AddPointIdentification(master, slave, 1, IdentificationType.PERIODIC)

    mesh = ng.Mesh(native)
    options = dict(kelvin_region="kelvin", kelvin_radius=1, kelvin_center=(3, 0, 0)) if periodic else {}
    solver = VectorPotentialSolver(mesh, mu_r=2, order=2, **options)
    solver.SetSourceCoefficientFunction(ng.CF((0.1, 0.2, 0.3)))
    return solver


_BH = [(0, 0), (100_000, 0.2), (200_000, 0.35), (500_000, 0.7), (1_000_000, 1.2)]


@pytest.mark.parametrize("periodic", [False, True])
def test_bddc_ams_reduced_a_newton(periodic):
    fields = []
    reference_iterations = None
    for route, context in (("bddc", nullcontext), ("bddc_ams", nullcontext),
                           ("bddc_ams", ng.TaskManager)):
        solver = _solver(periodic)
        with context():
            solver.SolveNonlinearNewton(_BH, solver=route, dirichlet="", verbose=False)
        stats = solver._last_nonlinear_stats
        assert stats["converged"]
        assert len(stats["history"]) == stats["iterations"]
        assert all(row["linear_relative_residual"] <= RELATIVE_LIMIT
                   for row in stats["history"])
        field = np.asarray(solver.GetFluxDensity()(solver.mesh(0.2, 0.2, 0.2)))
        assert np.all(np.isfinite(field))
        fields.append(field)
        if route == "bddc":
            reference_iterations = stats["iterations"]
        else:
            coarse = ams.AMSCoarseStats()
            assert coarse["cycles"] == 3
            assert coarse["n_extra"] == 0
            assert coarse["n_free"] == (9 if periodic else 6)
        print(f"{periodic=} {route=} {context.__name__} "
              f"Newton steps={stats['iterations']} reference={reference_iterations} "
              f"B difference (T)={np.linalg.norm(field - fields[0]):.6e}")
    np.testing.assert_array_equal(fields[1], fields[2])


def test_high_order_wirebasket_dof_is_returned_to_interface():
    solver = _solver(True)
    fes = solver._make_hcurl_space("")
    free = fes.FreeDofs()
    high_order = next(dof for dof in range(solver.mesh.nedge, fes.ndof) if free[dof])
    fes.SetCouplingType(high_order, ng.COUPLING_TYPE.WIREBASKET_DOF)
    assert _edge_only_wirebasket(fes, solver.mesh) >= 1
    assert fes.CouplingType(high_order) == ng.COUPLING_TYPE.INTERFACE_DOF


def test_picard_rejects_a_bad_linear_solution(monkeypatch):
    """Guards: Picard raises with the true free-DoF residual and its limit."""
    import ngsolve.krylovspace

    def zero_solver(*args, **kwargs):
        class ZeroInverse:
            def __mul__(self, rhs):
                solution = rhs.CreateVector()
                solution[:] = 0
                return solution

        return ZeroInverse()

    monkeypatch.setattr(ngsolve.krylovspace, "CGSolver", zero_solver)
    solver = _solver(False)
    with pytest.raises(
        RuntimeError,
        match=r"reduced-A Picard step 1 true relative residual 1\.000000e\+00 exceeds 1\.0e-06",
    ):
        solver.SolveNonlinear(_BH, solver="bddc", dirichlet="", maxiter=1, verbose=False)


def test_bad_linear_residual_reports_actual_and_limit():
    with pytest.raises(RuntimeError, match=r"2\.000000e-06 exceeds 1\.0e-06"):
        _check_linear_residual(2 * RELATIVE_LIMIT, "test solve")
    with pytest.raises(RuntimeError, match=r"nan exceeds 1\.0e-06"):
        _check_linear_residual(float("nan"), "test solve")
    assert _check_linear_residual(RELATIVE_LIMIT, "test solve") == RELATIVE_LIMIT


def test_linear_picard_and_hysteresis_bddc_ams_residuals():
    class LinearMaterial:
        def SaveState(self):
            return None

        def RestoreState(self, _state):
            pass

        def Magnetization(self, field):
            return field

        def CommitState(self):
            pass

    solver = _solver(False)
    solver.SolveLinear(solver="bddc_ams", dirichlet="")
    assert solver._last_linear_stats["linear_relative_residual"] <= RELATIVE_LIMIT

    with pytest.raises(PicardConvergenceError) as caught:
        solver.SolveNonlinear(
            _BH, solver="bddc_ams", maxiter=2, dirichlet="", verbose=False)
    assert caught.value.Diagnostics.Converged is False
    assert caught.value.Diagnostics.Iterations == 2
    picard = solver._last_nonlinear_stats["history"]
    assert len(picard) == 2
    assert all(row["linear_relative_residual"] <= RELATIVE_LIMIT for row in picard)

    solver.SolveHysteresis(
        LinearMaterial, alpha=1, solver="bddc_ams", maxiter=2,
        dirichlet="", verbose=False)
    hysteresis = solver._last_nonlinear_stats["history"]
    assert len(hysteresis) == 2
    assert all(row["linear_relative_residual"] <= RELATIVE_LIMIT for row in hysteresis)
