"""Regression for the default HDiv energy-Newton inner PCG."""

from time import perf_counter

import numpy as np
import pytest


def test_hdiv_energy_newton_deep_saturation(request):
    """Guards: the default preconditioner reaches a certified saturated state.

    Assumes: order-one HDiv on a coarse sphere and a saturating soft-iron law.
    """
    ng = pytest.importorskip("ngsolve")
    occ = pytest.importorskip("netgen.occ")
    from radia.vim import Solve

    fields = [0, 50, 100, 200, 500, 1e3, 2e3, 5e3, 1e4, 3e4, 1e5, 3e5, 1e6]
    flux = [0, 0.30, 0.60, 1.0, 1.45, 1.7, 1.9, 2.0, 2.05, 2.1, 2.15, 2.25, 2.5]
    saturation = flux[-1] / (4e-7 * np.pi) - fields[-1]
    start = perf_counter()
    geometry = occ.OCCGeometry(occ.Sphere(occ.Pnt(0, 0, 0), 1))
    mesh = ng.Mesh(geometry.GenerateMesh(maxh=1.6, curvaturesafety=1.7))
    with pytest.warns(RuntimeWarning, match="magnetization M=B/mu0-H falls"), ng.TaskManager():
        result = Solve(mesh, bh_table=list(zip(fields, flux)), order=1,
                       H_ext=ng.CoefficientFunction((0, 0, 3e6)))
    request.node.user_properties.append(("elapsed_seconds", perf_counter() - start))
    stats = result["nonlinear_solve_stats"]
    assert stats["nonlinear_converged_final_stage"]
    assert stats["nonlinear_final_relative_residual"] <= 1e-6
    assert 0.95 * saturation < result["M_avg"][2] < 1.03 * saturation
