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
    from radia import Solve

    fields = [0, 50, 100, 200, 500, 1e3, 2e3, 5e3, 1e4, 3e4, 1e5, 3e5, 1e6]
    flux = [0, 0.30, 0.60, 1.0, 1.45, 1.7, 1.9, 2.0, 2.05, 2.1, 2.15, 2.25, 2.5]
    saturation = flux[-1] / (4e-7 * np.pi) - fields[-1]
    start = perf_counter()
    geometry = occ.OCCGeometry(occ.Sphere(occ.Pnt(0, 0, 0), 1))
    mesh = ng.Mesh(geometry.GenerateMesh(maxh=1.6, curvaturesafety=1.0))
    with pytest.warns(RuntimeWarning, match="magnetization M=B/mu0-H falls"), ng.TaskManager():
        result = Solve(mesh, bh_table=list(zip(fields, flux)), order=1,
                       H_ext=ng.CoefficientFunction((0, 0, 3e6)))
    request.node.user_properties.append(("elapsed_seconds", perf_counter() - start))
    stats = result["nonlinear_solve_stats"]
    assert stats["nonlinear_converged_final_stage"]
    assert stats["nonlinear_final_relative_residual"] <= 1e-6
    assert 0.95 * saturation < result["M_avg"][2] < 1.03 * saturation


@pytest.mark.parametrize("element", ["hex", "tet"])
def test_mirror_cut_cone_newton_reaches_reference_tolerance(tmp_path, element):
    """Guards: order-two cone Newton converges on both mirror-cut meshes.

    Assumes: the CPU side of the device agreement fixtures, with the same
    saturating material, loading and reference residual tolerance.
    """
    from tests import test_hdiv_gpu_images_device as hex_cases
    from tests import test_hdiv_gpu_images_tet_device as tet_cases

    lower, upper = (0., -.01, -.01), (.02, .01, .01)
    mesh_path = tmp_path / "cut.vol"
    if element == "hex":
        mesh = hex_cases._box(mesh_path, lower, upper, (2, 1, 1))
        tolerance = hex_cases.REFERENCE_NL_TOL
        result, _ = hex_cases._cpu_solve(
            mesh, 2, bh_table=hex_cases._BH, nl_tol=tolerance, image="-x")
    else:
        from netgen.occ import Box, Pnt

        mesh = tet_cases._occ(mesh_path, Box(Pnt(*lower), Pnt(*upper)), 0.012)
        tolerance = tet_cases.REFERENCE_NL_TOL
        _, result = tet_cases._cpu_solve(
            mesh, 2, 1, bh_table=tet_cases._BH, nl_tol=tolerance, image="-x")
    stats = result["nonlinear_solve_stats"]
    actual = stats["nonlinear_final_relative_residual"]
    assert stats["nonlinear_converged_final_stage"]
    assert actual <= tolerance, f"{element}: residual {actual:.3e} exceeds {tolerance:.3e}"
