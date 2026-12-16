"""Exact iron source samples for reduced-A Newton.

Guards: Cached Newton matches direct source assembly, samples the physical iron
once per solve, and rejects incompatible rules before assembling.
Assumes: The coil is outside the iron and the mesh uses tetrahedra.
"""

import numpy as np
import pytest

ng = pytest.importorskip("ngsolve")
occ = pytest.importorskip("netgen.occ")

import radia
from radia import vector_potential_solver as vp
from radia.kelvin_geometry import AddKelvinExteriorDomain


CENTER = (3.0, 0.0, 0.0)
IRON_POINT = (0.013, 0.026, -0.144)
AIR_POINT = (0.38, 0.019, 0.29)
GAP_CENTER = (0.0, 0.0, 0.0)
KELVIN_POINT = (3.25, 0.10, 0.09)
BH = [(b / (5 * vp.MU_0), b) for b in (0.0, 0.05, 0.1, 0.2)]


def _mesh(kelvin, maxh=0.32):
    outer = occ.Sphere(occ.Pnt(0, 0, 0), 1.0)
    lower = occ.Box(occ.Pnt(-0.2, -0.18, -0.24), occ.Pnt(0.2, 0.18, -0.05))
    upper = occ.Box(occ.Pnt(-0.2, -0.18, 0.05), occ.Pnt(0.2, 0.18, 0.24))
    for block in (lower, upper):
        block.mat("iron")
    air = outer - lower - upper
    air.mat("air")
    max(air.faces, key=lambda face: face.mass).name = "kelvin_int"
    shapes = [air, lower, upper]
    if kelvin:
        geometry, _ = AddKelvinExteriorDomain(shapes, CENTER, 1.0, inner_maxh=maxh)
    else:
        geometry = occ.Glue(shapes)
    return ng.Mesh(occ.OCCGeometry(geometry).GenerateMesh(maxh=maxh, grading=0.5))


def _coil():
    vertices = [[-0.15, -0.11, 0.40], [0.13, -0.11, 0.40],
                [-0.15, 0.16, 0.40], [-0.15, -0.11, 0.57]]
    return radia.TetrahedronCurrent(vertices, [0, 2e6, 0])


def _solver(mesh, kelvin, source, kelvin_source=None):
    options = dict(kelvin_region="kelvin", kelvin_radius=1.0,
                   kelvin_center=CENTER) if kelvin else {}
    solver = vp.VectorPotentialSolver(mesh, order=2, iron_domains="iron", **options)
    solver.SetSourceCoefficientFunction(source, kelvin_source_cf=kelvin_source)
    return solver


def _uncached_source(source, fes, region, bonus_intorder):
    # The pre-cache Newton route passed the original CF to SymbolicEnergy.
    # Its tetrahedron rule restored the two orders dropped for curl proxies.
    el = next(iter(fes.mesh.Elements(ng.VOL)))
    order = fes.GetFE(ng.ElementId(el)).order
    rule_order = 2 * order + bonus_intorder
    return source, {ng.ET.TET: ng.IntegrationRule(ng.ET.TET, rule_order)}, {ng.ET.TET: rule_order}


def _solve(solver, maxiter=50, verbose=False):
    dirichlet = "default" if solver._kelvin_region else "kelvin_int"
    solver.SolveNonlinearNewton(BH, tol=1e-12, eps=1e-4, solver="direct",
                                dirichlet=dirichlet,
                                bonus_intorder=4, maxiter=maxiter, verbose=verbose)


@pytest.mark.parametrize("kelvin", [False, True])
def test_newton_source_cache_matches_uncached(kelvin, monkeypatch, capsys):
    mesh = _mesh(kelvin)
    coil = _coil()
    source = radia.FieldCoefficient(coil, "b")
    kelvin_source = radia.KelvinRadiaFluxDensity(coil, CENTER, 1.0) if kelvin else None
    probes = [("iron B", IRON_POINT), ("air B", AIR_POINT), ("gap B", GAP_CENTER)]
    if kelvin:
        probes.append(("Kelvin B", KELVIN_POINT))

    def solve():
        solver = _solver(mesh, kelvin, source, kelvin_source)
        _solve(solver, verbose=True)
        iterations = capsys.readouterr().out
        assert "Converged at Newton iteration" in iterations, iterations
        field = solver.GetFluxDensity()
        results = {"A": solver._A_gf.vec.FV().NumPy().copy()}
        results.update((label, np.asarray(field(mesh(*point)))) for label, point in probes)
        return results

    with ng.TaskManager():
        cached = solve()
        monkeypatch.setattr(vp, "_newton_source_at_quadrature", _uncached_source)
        uncached = solve()

    for label, actual in cached.items():
        expected = uncached[label]
        relative_error = np.linalg.norm(actual - expected) / np.linalg.norm(expected)
        print(f"{label} relative error={relative_error:.3e}")
        # The raw A vector keeps the regularized gauge component, which moves
        # by about 1e-10 between runs; the probed B fields stay near 1e-15.
        limit = 1e-9 if label == "A" else 1e-10
        assert relative_error <= limit, (label, relative_error, limit)


@pytest.mark.parametrize("kelvin", [False, True])
def test_newton_samples_iron_source_once_per_solve(kelvin, monkeypatch, tmp_path):
    mesh = _mesh(kelvin)
    source = radia.FieldCoefficient(_coil(), "b")
    iron_count = sum(el.mat == "iron" for el in mesh.Elements(ng.VOL))

    def count(path, maxiter):
        # Serial so NGSolve records each element batch intact.
        solver = _solver(mesh, kelvin, ng.fem.LoggingCF(source, str(path)))
        _solve(solver, maxiter)
        del solver  # Close the evaluation log before reading its last batch.
        return path.read_text(encoding="utf-8").count("======== Evaluate(")

    one_step = count(tmp_path / "one-step.log", 1)
    cached = count(tmp_path / "cached.log", 50)
    monkeypatch.setattr(vp, "_newton_source_at_quadrature", _uncached_source)
    uncached = count(tmp_path / "uncached.log", 50)

    print(f"iron elements={iron_count}, cached evaluations={cached} "
          f"(one-step solve: {one_step}), uncached evaluations={uncached}")
    assert one_step == cached == iron_count, (one_step, cached, iron_count)
    assert uncached > cached, (uncached, cached)


def test_newton_rejects_incompatible_source_quadrature():
    mesh = _mesh(False)
    solver = _solver(mesh, False, radia.FieldCoefficient(_coil(), "b"))
    with pytest.raises(ValueError, match="cannot represent the iron quadrature points"):
        solver.SolveNonlinearNewton(BH, bonus_intorder=3, verbose=False)
