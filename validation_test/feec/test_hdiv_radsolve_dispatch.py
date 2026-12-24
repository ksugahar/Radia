"""Gate-2: radia.Solve dispatches the FEEC HDiv-VIM backend (demag_backend='hdiv').

Previously radia.Solve did not route mesh-backed soft iron through HDiv-VIM; selecting 'hdiv' raised
NotImplementedError.  This locks the wiring (radia.SoftIron +
radia.vim._radsolve.dispatch): a soft-iron container built from an NGSolve mesh, solved
via radia.Solve(demag_backend='hdiv'), reproduces a direct radia.Solve to
machine precision and writes the per-element M back so the element magnetization and radia.Field reflect it.

With hdiv wired in, radia.Solve keeps a working soft-iron demag path: pure TET / HEX / WEDGE soft irons
solve via HDiv-VIM (RT1) in the 'auto' split, while unsupported mesh-less, mixed, or pyramid soft irons
fail loud instead of falling back to a retired collocation route.
"""
import math

import numpy as np
import pytest

pytest.importorskip("ngsolve")
pytest.importorskip("netgen.occ")
import radia  # noqa: E402
import radia.vim as vim  # noqa: E402
import ngsolve as ng  # noqa: E402
from netgen.occ import Box, OCCGeometry  # noqa: E402

MU0 = 4.0e-7 * math.pi
H0 = 1000.0
L = 0.02
MU_R = 100.0


def _tet_cube_mesh(maxh=L / 6):
    with ng.TaskManager():
        return ng.Mesh(OCCGeometry(Box((-L / 2, -L / 2, -L / 2), (L / 2, L / 2, L / 2))).GenerateMesh(maxh=maxh))


def test_radsolve_hdiv_equals_direct():
    """radia.Solve(demag_backend='hdiv') on a SoftIron container == direct radia.Solve
    (same mesh, same applied field) to machine precision, and writes M back onto the Radia elements."""
    radia._test_reset_registry()
    mesh = _tet_cube_mesh()
    with ng.TaskManager():
        direct = radia.Solve(mesh, MU_R, ng.CoefficientFunction((0, 0, H0)))

    iron = radia.SoftIron(mesh, mu_r=MU_R).container
    bkg = radia.BackgroundField(lambda p: [0.0, 0.0, MU0 * H0])      # free-space B whose H is H0
    cont = radia.Compound([iron, bkg])
    # No SetDemagnetizationBackend: a mesh-backed TET soft iron (SoftIron) auto-routes to HDiv-VIM RT1.
    with ng.TaskManager():
        res = radia.Solve(cont, 1e-6, 1000, 0)

    rel = abs(res["M_avg"][2] - direct["M_avg"][2]) / abs(direct["M_avg"][2])
    assert rel < 1e-9, f"radia.Solve(hdiv) M_avg {res['M_avg'][2]:.3f} != direct {direct['M_avg'][2]:.3f} (rel {rel:.2e})"

    # write-back: The compound magnetization reflects the HDiv per-element M (element-mean ~ volume-avg within tet-size spread)
    objm = iron.magnetization
    mz_objm = float(np.mean([m[2] for m in objm]))
    assert abs(mz_objm - res["M_avg"][2]) / abs(res["M_avg"][2]) < 0.05, \
        f"Element write-back mean Mz {mz_objm:.1f} not consistent with solved M_avg {res['M_avg'][2]:.1f}"
    radia._test_reset_registry()


# (test_radsolve_hdiv_image_passed_through removed 2026-06-29 because the old case mixed several concerns.
#  Flat pure-TET / HEX / WEDGE IMA is now locked by the dedicated IMA and charge-Gram tests; curved / mixed /
#  pyramid reduced models have dedicated fail-loud coverage.)


def test_meshless_hex_soft_iron_not_registered_fails_loud():
    """A hex soft iron built the mesh-less way (Hexahedron + LinearMaterial, NOT via SoftIron) has
    no mesh association, so radia.Solve does NOT route it to HDiv-VIM."""
    from radia.vim import _radsolve
    radia.SetDemagnetizationBackend("auto")
    radia._test_reset_registry()
    hexv = [[-1, -1, -1], [1, -1, -1], [1, 1, -1], [-1, 1, -1],
            [-1, -1, 1], [1, -1, 1], [1, 1, 1], [-1, 1, 1]]
    obj = radia.Hexahedron([[c * 0.005 for c in v] for v in hexv], [0, 0, 0])
    obj.mat = radia.LinearMaterial(1000.0)
    cont = radia.Compound([obj])
    assert not _radsolve.is_registered(cont)        # mesh-less -> not HDiv-registered
    with pytest.raises(RuntimeError, match="[Mm]esh-less soft iron"):
        radia.Solve(cont, 1e-6, 100, 0)
    radia._test_reset_registry()
    radia.SetDemagnetizationBackend("auto")


def test_radsolve_multiple_irons_dispatches_coupled_hdiv_and_sums_field():
    from ngsolve.meshes import MakeStructured3DMesh
    from radia.vim import _radsolve

    def body_mesh(shift):
        return MakeStructured3DMesh(
            hexes=True, nx=1, ny=1, nz=1,
            mapping=lambda x, y, z: (
                0.01*(x-0.5)+shift, 0.01*(y-0.5), 0.01*(z-0.5)))

    radia._test_reset_registry()
    _radsolve.clear_registry()
    meshes = [body_mesh(-0.015), body_mesh(0.015)]
    applied = ng.CoefficientFunction((0.0, 0.0, H0))
    specs = [
        vim.CoupledBody(meshes[0], "left", mu_r=40.0),
        vim.CoupledBody(meshes[1], "right", mu_r=80.0),
    ]
    with ng.TaskManager():
        direct = vim.SolveCoupled(specs, H_ext=applied)
        irons = [
            radia.SoftIron(meshes[0], mu_r=40.0).container,
            radia.SoftIron(meshes[1], mu_r=80.0).container,
        ]
        background = radia.BackgroundField(lambda _p: [0.0, 0.0, MU0*H0])
        top = radia.Compound([*irons, background])
        result = radia.Solve(top, 1.0e-6, 1000, 0)

    assert result["hdiv_body_count"] == 2
    assert result["converged"] is True
    for got, expected in zip(result["bodies"], direct["bodies"]):
        np.testing.assert_allclose(
            got["_m_coefficients"], expected["_m_coefficients"],
            rtol=2.0e-12, atol=1.0e-8)

    probes = np.array([[0.0, 0.0, 0.04], [0.03, -0.01, 0.02]])
    got_b = np.asarray(radia.Field(top, "b", probes), dtype=float)
    expected_b = MU0*(
        radia.Field(direct, "h", probes, algorithm="multipole")   # the algorithm of the container route
        + np.array([0.0, 0.0, H0]))
    np.testing.assert_allclose(got_b, expected_b, rtol=2.0e-13, atol=1.0e-14)

    for iron, body_result in zip(irons, result["bodies"]):
        got_body_b = np.asarray(radia.Field(iron, "b", probes), dtype=float)
        expected_body_b = MU0*radia.Field(body_result, "h", probes)
        np.testing.assert_allclose(
            got_body_b, expected_body_b, rtol=2.0e-13, atol=1.0e-14)

    radia._test_reset_registry()
    _radsolve.clear_registry()
