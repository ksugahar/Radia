"""Surrogate tests for the high-order AMS on the linear conducting slab.

Guards: HighOrderAMS solutions with conductor gradients, compared with the
errors stored at the coarsest level of the adopted slab.
Assumes: surrogate test of adoption record induction_heating/20261228_high_order_ams_slab (convergence level 1).
Orders 1 and 2 on the coarse mesh. The adopted case checks accuracy on the wheel.
"""
import importlib.util
import json
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
RECORD = ROOT / "validation_records/induction_heating/20261228_high_order_ams_slab"


@pytest.mark.parametrize("p", [1, 2])
def test_coarse_slab_matches_adopted_level(p):
    spec = importlib.util.spec_from_file_location("adopted_f1_cpu", ROOT / "tools/adopted_f1_cpu.py")
    slab = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(slab)
    actual = slab.solve_high_order(2, p, {"direct": "sparsecholesky"})
    cases = json.loads((RECORD / "adoption-result.json").read_text(encoding="utf-8"))["cases"]
    expected = next(case for case in cases if (case["m"], case["p"]) == (2, p))
    assert actual["true_residual"] <= 1e-6
    assert max(actual["parity"].values()) <= 1e-6
    assert actual["errors"] == pytest.approx(expected["errors"], rel=1e-2, abs=0)


@pytest.mark.parametrize("tolerance", [1e-10, 3e-11])
def test_cocr_recovers_when_solution_update_rounds_away(tolerance):
    """Guards: COCR recovery and the requested true residual.
    Assumes: a complex conducting slab with a curl and mass form.
    """
    import math

    import ngsolve as ng
    from numpy.linalg import norm
    from ngsolve.meshes import MakeStructured3DMesh
    from radia import ams
    from tests.thread_limit import LimitThreads

    width, length, height = 0.004, 0.008, 0.004
    mu = 4e-7 * math.pi
    sigma = 5.8e7
    omega = 2 / (mu * sigma * 0.0015**2)
    LimitThreads(2)
    with ng.TaskManager():
        raw = MakeStructured3DMesh(
            hexes=False, nx=8, ny=2, nz=2,
            mapping=lambda x, y, z: ((2*x-1)*width, y*length, z*height),
        ).ngmesh
        raw.SetMaterial(1, "conductor")
        raw.SetMaterial(2, "air")
        for element in raw.Elements3D():
            center = sum(raw[vertex].p[0] for vertex in element.vertices) / len(element.vertices)
            if abs(center) > width / 2:
                element.index = 2
        mesh = ng.Mesh(raw)
        space = ng.HCurl(
            mesh, order=1, complex=True, dirichlet="left|right|front|back",
            gradientdomains=[name == "conductor" for name in mesh.GetMaterials()],
        )
        u, v = space.TnT()
        conductivity = mesh.MaterialCF({"conductor": sigma}, default=0)
        air_mass = mesh.MaterialCF({"air": 1e-6 / mu / 0.01**2}, default=0)
        form = ng.BilinearForm(space, symmetric=False)
        mass = 1j*omega*conductivity
        form += ((1/mu)*ng.curl(u)*ng.curl(v) + air_mass*u*v + mass*u*v)*ng.dx
        rhs = ng.LinearForm(space)
        rhs += -conductivity*ng.CF((0, -1/length, 0))*v*ng.dx
        form.Assemble()
        rhs.Assemble()
        solver = ams.HighOrderAMS(form, Tolerance=tolerance, MaxIterations=1000)
        solution = solver.Solve(rhs.vec)
        residual = rhs.vec.CreateVector()
        residual.data = rhs.vec - form.mat*solution
        free = list(space.FreeDofs())
        relative = norm(residual.FV().NumPy()[free]) / norm(rhs.vec.FV().NumPy()[free])
    assert relative <= tolerance, (relative, tolerance)
