"""radia.vim mesh-less-SHAPE intent constructors: soft_iron_box / soft_iron_hex -> auto -> HDiv-VIM.

Item (b) of the HDiv-only gate (CLAUDE.md DIRECTION 2026-07-04): the mesh-less soft-iron capability is KEPT
via intent constructors that STRUCTURE-MESH a simple shape (subdivided structured hex mesh) and register it
through radia.SoftIron, so radia.Solve auto-routes it to the FEEC HDiv-VIM (RT1). The returned
container IS the sub-mesh, so radia.Field reflects the resolved per-sub-element M (no write-back plumbing).

VALIDATED 2026-07-05: box demag 0.33284 (== the earlier full-hex HDiv ground truth), box==hex(box corners)
to 0.0 (trilinear CHEXA order correct), nonlinear bh_table path works.
"""
import math

import numpy as np
import pytest

pytest.importorskip("ngsolve")
import radia  # noqa: E402
import radia.vim as vim  # noqa: E402
import ngsolve as ng  # noqa: E402

pytestmark = pytest.mark.compute_host

A = 0.01
MU_R = 1000.0
MU0 = 4.0e-7 * math.pi
H0 = 1.0e4
PROBE = [0.0, 0.0, 3 * A]


def test_soft_iron_box_auto_routes_to_hdiv():
    """soft_iron_box -> radia.Solve auto -> HDiv-VIM (dict return with demag), cube demag ~1/3, Mz_avg
    matches a direct full-hex HDiv solve; radia.Field reflects the resolved field."""
    radia._test_reset_registry()
    with ng.TaskManager():
        cont = vim.soft_iron_box(center=(0, 0, 0), size=(2 * A, 2 * A, 2 * A), mu_r=MU_R, nsub=4)
        from radia.vim import _radsolve
        assert _radsolve.is_hdiv_eligible(cont)       # mesh-backed hex sub-mesh -> HDiv-eligible
        res = radia.Solve(radia.Compound([cont, radia.BackgroundField(lambda p: [0.0, 0.0, MU0 * H0])]), 1e-6, 2000, 0)
        B = np.array(radia.Field(cont, 'b', PROBE), float)
    assert isinstance(res, dict) and "demag" in res, "soft_iron_box did not auto-route to the HDiv-VIM"
    assert 0.30 < res["demag"] < 0.36, f"box demag {res['demag']:.4f} not ~1/3 (energy demag)"
    # Mz_avg matches the direct full-hex HDiv ground truth (~36111) to a few %
    assert 3.4e4 < res["M_avg"][2] < 3.8e4, f"box Mz_avg {res['M_avg'][2]:.1f} out of band"
    assert abs(B[2]) > 1e-4, f"box external Bz {B[2]:.2e} implausibly small (Field not reflecting resolved M)"
    radia._test_reset_registry()


def test_soft_iron_hex_box_corners_equals_box():
    """soft_iron_hex given the 8 corners of the SAME box == soft_iron_box -- locks the trilinear CHEXA
    corner ordering (a twisted order would change the mesh -> a different demag)."""
    radia._test_reset_registry()
    with ng.TaskManager():
        box = vim.soft_iron_box(center=(0, 0, 0), size=(2 * A, 2 * A, 2 * A), mu_r=MU_R, nsub=4)
        rb = radia.Solve(radia.Compound([box, radia.BackgroundField(lambda p: [0.0, 0.0, MU0 * H0])]), 1e-6, 2000, 0)
        radia._test_reset_registry()
        verts = [[-A, -A, -A], [A, -A, -A], [A, A, -A], [-A, A, -A],
                 [-A, -A, A], [A, -A, A], [A, A, A], [-A, A, A]]
        hexi = vim.soft_iron_hex(verts, mu_r=MU_R, nsub=4)
        rh = radia.Solve(radia.Compound([hexi, radia.BackgroundField(lambda p: [0.0, 0.0, MU0 * H0])]), 1e-6, 2000, 0)
    assert abs(rh["demag"] - rb["demag"]) < 1e-3, \
        f"soft_iron_hex(box corners) demag {rh['demag']:.5f} != soft_iron_box {rb['demag']:.5f} (trilinear order?)"
    radia._test_reset_registry()


def test_soft_iron_box_nonlinear():
    """soft_iron_box with a bh_table (nonlinear) auto-routes to the HDiv-VIM energy-Newton path."""
    radia._test_reset_registry()
    BH = [[0, 0], [100, 0.5], [1000, 1.2], [10000, 1.8], [100000, 2.0]]
    with ng.TaskManager():
        cont = vim.soft_iron_box(center=(0, 0, 0), size=(2 * A, 2 * A, 2 * A), bh_table=BH, nsub=3)
        res = radia.Solve(radia.Compound([cont, radia.BackgroundField(lambda p: [0.0, 0.0, MU0 * 5 * H0])]), 1e-6, 2000, 0)
    assert isinstance(res, dict) and res.get("nonlinear") is True, "box bh_table did not run the nonlinear HDiv path"
    assert res["M_avg"][2] > 1.0e5, f"nonlinear box Mz_avg {res['M_avg'][2]:.1f} too small (expect saturated)"
    radia._test_reset_registry()


def test_soft_iron_box_input_validation():
    """Fail-loud (No-Fallbacks) on bad input: both/neither of mu_r/bh_table, non-positive size."""
    with pytest.raises(ValueError):
        vim.soft_iron_box(center=(0, 0, 0), size=(2 * A, 2 * A, 2 * A))                 # neither
    with pytest.raises(ValueError):
        vim.soft_iron_box(center=(0, 0, 0), size=(2 * A, 2 * A, 2 * A), mu_r=1000, bh_table=[[0, 0], [1, 1]])
    with pytest.raises(ValueError):
        vim.soft_iron_box(center=(0, 0, 0), size=(0.0, 2 * A, 2 * A), mu_r=1000)          # non-positive size
    with pytest.raises(ValueError):
        vim.soft_iron_hex(np.zeros((4, 3)), mu_r=1000)                                    # not 8x3


# --------------------------------------------------------------------------------------------------
# Shape contracts: hex/wedge antisymmetric-plane IMA and PM constructors.
# Multi-iron auto dispatch is covered by test_hdiv_radsolve_dispatch.py.

def _hexbox(x0, x1, y0, y1, z0, z1, nx, ny, nz):
    from ngsolve.meshes import MakeStructured3DMesh
    return MakeStructured3DMesh(hexes=True, nx=nx, ny=ny, nz=nz,
                                mapping=lambda X, Y, Z: (x0 + (x1 - x0) * X, y0 + (y1 - y0) * Y, z0 + (z1 - z0) * Z))


def test_hex_antisymmetric_image_plane_matches_full_cube():
    """hex IMA supports an ANTISYMMETRIC (negative-sign, field-perpendicular) mirror plane.

    The reduced z>=0 half-cube with ``image='-z'`` should reproduce the explicit full cube.  This locks the
    C++ reflected-block self-pair fix: an on-plane cut-face host reflected onto itself must use the same exact
    self-radial quadrature as the direct self term, so the large perpendicular cut-face charge cancels.
    """
    Hz = ng.CoefficientFunction((0.0, 0.0, H0))
    radia._test_reset_registry()
    with ng.TaskManager():
        full = _hexbox(-A, A, -A, A, -A, A, 2, 2, 2)
        half = _hexbox(-A, A, -A, A, 0.0, A, 2, 2, 1)
        r_full = radia.Solve(full, mu_r=MU_R, H_ext=Hz)
        r_half = radia.Solve(half, mu_r=MU_R, H_ext=Hz, image='-z')     # z perpendicular to Hz -> '-'
        # the half cube spans x in [-A, A], so an x=0 image would overlap its own mirror
        with pytest.raises(ValueError, match="crosses the image plane x=0"):
            radia.Solve(half, mu_r=MU_R, H_ext=Hz, image='+x')
    rel_mz = abs(r_half["M_avg"][2] - r_full["M_avg"][2]) / max(abs(r_full["M_avg"][2]), 1e-30)
    assert rel_mz < 5e-3, \
        f"hex half image='-z' Mz {r_half['M_avg'][2]:.6g} != full {r_full['M_avg'][2]:.6g} (rel {rel_mz:.2e})"
    assert abs(r_half["demag"] - r_full["demag"]) < 5e-3, \
        f"hex half image='-z' demag {r_half['demag']:.6g} != full {r_full['demag']:.6g}"
    radia._test_reset_registry()


def test_image_masks_numpy_robust():
    """build_charge_gram normalizes NumPy-array image_masks/signs WITHOUT the ambiguous-truth-value error
    (list(x or []) raised on arrays)."""
    radia._test_reset_registry()
    with ng.TaskManager():
        fes = ng.HDiv(_hexbox(0.0, A, 0.0, A, 0.0, A, 2, 2, 2), order=1)
        vim.ChargeGram(fes, image_masks=np.array([1]), image_signs=np.array([1.0]))  # must not raise
    radia._test_reset_registry()


def test_magnet_box_field():
    """magnet_box builds a uniform PERMANENT-MAGNET box (radia.magnet_box) with an analytic external field."""
    radia._test_reset_registry()
    mag = vim.magnet_box(center=(0, 0, 0), size=(2 * A, 2 * A, 2 * A), M=(0, 0, 1.2 / MU0))
    B = np.array(radia.Field(mag, 'b', [0, 0, 3 * A]), float)
    assert abs(B[2]) > 1e-3, f"magnet_box PM field Bz {B[2]:.2e} implausibly small"
    radia._test_reset_registry()


def test_magnet_drives_soft_iron_via_hdiv():
    """A magnet_box (PM source) + soft_iron_box in one container: radia.Solve auto-routes the iron to the
    HDiv-VIM with the magnet's field as the applied H_ext; the iron magnetizes (non-zero M)."""
    from radia.vim import _radsolve
    radia._test_reset_registry(); _radsolve.clear_registry()
    with ng.TaskManager():
        mag = vim.magnet_box(center=(0, 0, 0), size=(2 * A, 2 * A, 2 * A), M=(0, 0, 1.2 / MU0))
        iron = vim.soft_iron_box(center=(0, 0, 4 * A), size=(2 * A, 2 * A, 2 * A), mu_r=MU_R, nsub=3)
        res = radia.Solve(radia.Compound([iron, mag]), 1e-6, 2000, 0)             # auto: iron -> HDiv, PM = source
    assert isinstance(res, dict) and "demag" in res, "PM + soft_iron_box did not route to the HDiv-VIM"
    assert abs(res["M_avg"][2]) > 10.0, f"iron did not magnetize in the PM field (Mz_avg {res['M_avg'][2]:.1f})"
    radia._test_reset_registry(); _radsolve.clear_registry()


def test_magnet_input_validation():
    """Fail-loud (No-Fallbacks) on bad PM input: non-positive size, non-8x3 hex vertices."""
    with pytest.raises(ValueError):
        vim.magnet_box(center=(0, 0, 0), size=(0.0, A, A), M=(0, 0, 1.0))     # non-positive size
    with pytest.raises(ValueError):
        vim.magnet_hex(np.zeros((4, 3)), M=(0, 0, 1.0))                        # not 8x3


def test_hex_mixed_symmetric_antisymmetric_image_planes():
    """hex IMA with a MIXED reduction combining a SYMMETRIC ('+', field-parallel) and an ANTISYMMETRIC
    ('-', field-perpendicular) plane -- the quarter '+x-z' and the standard octant '+x+y-z' of a cube in a
    uniform Hz.

    Reported ``M_avg`` is the PHYSICAL FULL-DOMAIN average: a transverse component (Mx/My) is ODD across an
    image plane, so its reduced-domain one-sided partial average CANCELS in the full domain -> M_avg ~ (0,0,Mz)
    matching the full cube.  The RAW reduced average (with the large nonzero one-sided transverse) stays
    available as ``M_avg_reduced`` -- comparing THAT to a full-domain average is the category error that once
    looked like a 15%% 'transverse bug'.  The demag/energy matches the full model to ~5e-6 (the Gram IS correct
    -- there is no reflected-block bug), which is what this test really locks."""
    Hz = ng.CoefficientFunction((0.0, 0.0, H0))
    radia._test_reset_registry()
    with ng.TaskManager():
        full = radia.Solve(_hexbox(-A, A, -A, A, -A, A, 4, 4, 4), mu_r=MU_R, H_ext=Hz)
        qtr = radia.Solve(_hexbox(0.0, A, -A, A, 0.0, A, 2, 4, 2), mu_r=MU_R, H_ext=Hz, image='+x-z')
        octa = radia.Solve(_hexbox(0.0, A, 0.0, A, 0.0, A, 2, 2, 2), mu_r=MU_R, H_ext=Hz, image='+x+y-z')
    for r, name in [(qtr, '+x-z'), (octa, '+x+y-z')]:
        assert abs(r["M_avg"][0]) < 1.0 and abs(r["M_avg"][1]) < 1.0, \
            f"{name} full-domain transverse M_avg {r['M_avg'][:2]} should be ~0 (odd component cancels)"
        assert abs(r["M_avg"][2] - full["M_avg"][2]) / abs(full["M_avg"][2]) < 5e-3, \
            f"{name} full-domain Mz {r['M_avg'][2]:.1f} != full {full['M_avg'][2]:.1f}"
        assert abs(r["demag"] - full["demag"]) < 5e-3, \
            f"{name} demag {r['demag']:.6g} != full {full['demag']:.6g} (Gram consistency)"
        assert max(abs(r["M_avg_reduced"][0]), abs(r["M_avg_reduced"][1])) > 1e3, \
            f"{name} M_avg_reduced must retain the nonzero one-sided transverse (got {r['M_avg_reduced'][:2]})"
    radia._test_reset_registry()
