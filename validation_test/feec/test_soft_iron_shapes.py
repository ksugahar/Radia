"""Structured Netgen mesh and Radia hexahedron validation for 3D magnetostatics."""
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


def _centered_cube(nsub, z_center=0.0):
    from ngsolve.meshes import MakeStructured3DMesh

    return MakeStructured3DMesh(
        hexes=True, nx=nsub, ny=nsub, nz=nsub,
        mapping=lambda x, y, z: (2*A*(x-0.5), 2*A*(y-0.5), z_center+2*A*(z-0.5)),
    )


def _mapped_hexahedron_mesh(vertices, nsub):
    from ngsolve.meshes import MakeStructured3DMesh

    corners = np.array([[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0],
                        [0, 0, 1], [1, 0, 1], [1, 1, 1], [0, 1, 1]])
    vertices = np.asarray(vertices, dtype=float)

    def map_vertex(x, y, z):
        x, y, z = (np.asarray(axis, dtype=float) for axis in (x, y, z))
        point = np.zeros(x.shape + (3,))
        for vertex, (i, j, k) in zip(vertices, corners, strict=True):
            weight = (x if i else 1-x) * (y if j else 1-y) * (z if k else 1-z)
            point += weight[..., None] * vertex
        return point[..., 0], point[..., 1], point[..., 2]

    return MakeStructured3DMesh(hexes=True, nx=nsub, ny=nsub, nz=nsub, mapping=map_vertex)


def test_soft_iron_box_auto_routes_to_hdiv():
    """Structured hex mesh -> radia.Solve auto -> HDiv-VIM (dict return with demag), cube demag ~1/3, Mz_avg
    matches a direct full-hex HDiv solve; radia.Field reflects the resolved field."""
    radia._test_reset_registry()
    with ng.TaskManager():
        cont = radia.SoftIron(_centered_cube(4), mu_r=MU_R).container
        from radia.vim import _radsolve
        assert _radsolve.is_hdiv_eligible(cont)       # mesh-backed hex sub-mesh -> HDiv-eligible
        res = radia.Solve(radia.Compound([cont, radia.BackgroundField(lambda p: [0.0, 0.0, MU0 * H0])]), 1e-6, 2000, 0)
        B = np.array(radia.Field(cont, 'b', PROBE), float)
    assert isinstance(res, dict) and "demag" in res, "Mesh-backed cube did not auto-route to the HDiv-VIM"
    assert 0.30 < res["demag"] < 0.36, f"box demag {res['demag']:.4f} not ~1/3 (energy demag)"
    # Mz_avg matches the direct full-hex HDiv ground truth (~36111) to a few %
    assert 3.4e4 < res["M_avg"][2] < 3.8e4, f"box Mz_avg {res['M_avg'][2]:.1f} out of band"
    assert abs(B[2]) > 1e-4, f"box external Bz {B[2]:.2e} implausibly small (Field not reflecting resolved M)"
    radia._test_reset_registry()


def test_soft_iron_hex_box_corners_equals_box():
    """The trilinear map of the eight cube vertices matches its direct mesh; this locks the CHEXA
    corner ordering (a twisted order would change the mesh -> a different demag)."""
    radia._test_reset_registry()
    with ng.TaskManager():
        box = radia.SoftIron(_centered_cube(4), mu_r=MU_R).container
        rb = radia.Solve(radia.Compound([box, radia.BackgroundField(lambda p: [0.0, 0.0, MU0 * H0])]), 1e-6, 2000, 0)
        radia._test_reset_registry()
        verts = [[-A, -A, -A], [A, -A, -A], [A, A, -A], [-A, A, -A],
                 [-A, -A, A], [A, -A, A], [A, A, A], [-A, A, A]]
        hexi = radia.SoftIron(_mapped_hexahedron_mesh(verts, 4), mu_r=MU_R).container
        rh = radia.Solve(radia.Compound([hexi, radia.BackgroundField(lambda p: [0.0, 0.0, MU0 * H0])]), 1e-6, 2000, 0)
    assert abs(rh["demag"] - rb["demag"]) < 1e-3, \
        f"Trilinear cube demag {rh['demag']:.5f} != direct cube {rb['demag']:.5f} (trilinear order?)"
    radia._test_reset_registry()


def test_soft_iron_box_nonlinear():
    """The mesh-backed cube with a B-H table (nonlinear) auto-routes to the HDiv-VIM energy-Newton path."""
    radia._test_reset_registry()
    BH = [[0, 0], [100, 0.5], [1000, 1.2], [10000, 1.8], [100000, 2.0]]
    with ng.TaskManager():
        cont = radia.SoftIron(_centered_cube(3), bh_table=BH).container
        res = radia.Solve(radia.Compound([cont, radia.BackgroundField(lambda p: [0.0, 0.0, MU0 * 5 * H0])]), 1e-6, 2000, 0)
    assert isinstance(res, dict) and res.get("nonlinear") is True, "box bh_table did not run the nonlinear HDiv path"
    assert res["M_avg"][2] > 1.0e5, f"nonlinear box Mz_avg {res['M_avg'][2]:.1f} too small (expect saturated)"
    radia._test_reset_registry()


def test_soft_iron_box_input_validation():
    """Material input must be complete, and an element must have eight vertices."""
    mesh = _centered_cube(4)
    with pytest.raises(ValueError, match="EXACTLY ONE"):
        radia.Solve(radia.SoftIron(mesh), H_external=(0.0, 0.0, 0.0))
    with pytest.raises(ValueError):
        radia.SoftIron(mesh, mu_r=1000, bh_table=[[0, 0], [1, 1]])
    with pytest.raises(ValueError, match="requires exactly 8 vertices"):
        radia.Hexahedron(np.zeros((4, 3)).tolist(), [0, 0, 0])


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
    mag = radia.magnet_box((0, 0, 0), (2 * A, 2 * A, 2 * A), (0, 0, 1.2 / MU0))
    B = np.array(radia.Field(mag, 'b', [0, 0, 3 * A]), float)
    assert abs(B[2]) > 1e-3, f"magnet_box PM field Bz {B[2]:.2e} implausibly small"
    radia._test_reset_registry()


def test_magnet_drives_soft_iron_via_hdiv():
    """A magnet_box (PM source) and mesh-backed iron in one container: radia.Solve auto-routes the iron to the
    HDiv-VIM with the magnet's field as the applied H_ext; the iron magnetizes (non-zero M)."""
    from radia.vim import _radsolve
    radia._test_reset_registry(); _radsolve.clear_registry()
    with ng.TaskManager():
        mag = radia.magnet_box((0, 0, 0), (2 * A, 2 * A, 2 * A), (0, 0, 1.2 / MU0))
        iron = radia.SoftIron(_centered_cube(3, z_center=4*A), mu_r=MU_R).container
        res = radia.Solve(radia.Compound([iron, mag]), 1e-6, 2000, 0)             # auto: iron -> HDiv, PM = source
    assert isinstance(res, dict) and "demag" in res, "PM and mesh-backed iron did not route to the HDiv-VIM"
    assert abs(res["M_avg"][2]) > 10.0, f"iron did not magnetize in the PM field (Mz_avg {res['M_avg'][2]:.1f})"
    radia._test_reset_registry(); _radsolve.clear_registry()


def test_magnet_input_validation():
    """A fixed-magnet element must have eight vertices."""
    with pytest.raises(ValueError, match="requires exactly 8 vertices"):
        radia.Hexahedron(np.zeros((4, 3)).tolist(), [0, 0, 1.0])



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
