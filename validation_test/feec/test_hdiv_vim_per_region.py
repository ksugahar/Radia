"""Check per-region HDiv material solves against the concentric shell solution."""

import radia
import numpy as np
import pytest

pytest.importorskip("ngsolve")
pytest.importorskip("netgen.occ")
import ngsolve as ng  # noqa: E402
from netgen.occ import Box, OCCGeometry, Pnt, Glue, Sphere  # noqa: E402

from radia import Solve

H0 = 1000.0
HEXT = ng.CoefficientFunction((0.0, 0.0, H0))


def _two_region_mesh(maxh=0.25):
    """Unit box split at x=0 into materials 'lo' (x<0) and 'hi' (x>0)."""
    lo = Box(Pnt(-0.5, -0.5, -0.5), Pnt(0.0, 0.5, 0.5)).mat("lo")
    hi = Box(Pnt(0.0, -0.5, -0.5), Pnt(0.5, 0.5, 0.5)).mat("hi")
    with ng.TaskManager():
        return ng.Mesh(OCCGeometry(Glue([lo, hi])).GenerateMesh(maxh=maxh))


def _concentric_shell():
    inner = Sphere(Pnt(0, 0, 0), 0.10).mat("inner")
    shell = (Sphere(Pnt(0, 0, 0), 0.13) - inner).mat("shell")
    return ng.Mesh(OCCGeometry(Glue([inner, shell])).GenerateMesh(maxh=0.13))


def _shell_relative_b_error(mesh, magnetization):
    # The scalar potential factors multiplying -cos(theta) are u*r inside
    # and v*r + w/r**2 in the shell. Match potential and normal B at the
    # two radii, with unit applied H and relative permeabilities 4 and 2.
    direction = ng.CF((0, 0, 1))
    xyz = ng.CF((ng.x, ng.y, ng.z))
    radius = ng.sqrt(xyz * xyz)
    dipole = (direction - 3 * ng.z * xyz / radius**2) / radius**3
    exact = mesh.MaterialCF({
        "inner": (4 * 2197 / 4128) * direction,
        "shell": 2 * ((2197 / 3096) * direction - (2197 / 12384000) * dipole),
    })
    computed = mesh.MaterialCF({"inner": 4 / 3, "shell": 2}) * magnetization
    difference = computed - exact
    return float(np.sqrt(ng.Integrate(difference * difference, mesh, order=6)
                         / ng.Integrate(exact * exact, mesh, order=6)))


def _linear_range_table(mu_r):
    # The exact shell field lies within the first, linear interval.
    h = np.array([0., 10., 20.])
    return np.column_stack((h, radia.MU0 * mu_r * h))


def test_per_region_equal_mu_matches_scalar():
    """A {lo: mu, hi: mu} dict must reproduce the scalar-mu solve exactly (weighted mass == chi Mm).

    For equal mu the per-region form-1 operator A = M_mass + M_chi M_mass^-1 N (M_chi = chi M_mass) and
    the scalar +N system ((1/chi) M_mass + N) m = M_mass h_ext are the SAME operator (the chi-scaling
    cancels), so the build is correct iff the two solves agree at the SOLUTION.  But they take DIFFERENT
    Krylov paths -- the dict path is GMRES on the form-1 operator, the scalar default is CG with the mass
    Riesz preconditioner -- so at the default tol=1e-8 they agree only to the Krylov stopping level
    (~3e-4 abs / 1e-5 rel), NOT to atol=1e-5.  Solve tightly (tol=1e-11) so both reach the true solution
    and the build-correctness comparison is meaningful (then they agree to ~1e-8).  Pin gram_eps=1e-12 on
    BOTH so the dict (GMRES form-1, default 1e-10) and scalar (CG mass-riesz, whose default tightens to
    1e-12) build the IDENTICAL Gram -- comparing the SAME operator, not two ACA tolerances.  Pin
    ho_far_factor=float("inf") on BOTH too: the scalar CG-tet path defaults to the fast near/far build (near_factor=2
    + far_quad=4) while the dict GMRES path stays all-analytic, so force both to the exact all-analytic Gram."""
    mesh = _two_region_mesh()
    with ng.TaskManager():
        rd = Solve(mesh, mu_r={"lo": 200.0, "hi": 200.0}, H_ext=HEXT,
                              tol=1e-11, gram_eps=1e-12, ho_far_factor=float("inf"))
        rs = Solve(mesh, mu_r=200.0, H_ext=HEXT,
                              tol=1e-11, gram_eps=1e-12, ho_far_factor=float("inf"))
    assert np.allclose(rd["M"], rs["M"], rtol=1e-8, atol=1e-5)
    assert np.allclose(rd["M_avg"], rs["M_avg"], rtol=1e-8, atol=1e-5)


def test_per_region_default_is_cpp_symmetric_cg():
    """Per-region linear (RT1) uses the all-C++ SYMMETRIC mass-Riesz CG on the Galerkin system
    (M_{1/chi} + N) m = M_mass h_ext.  W = M_{1/chi} remains the system mass while the immutable geometry
    mass is the Riesz preconditioner, so nonlinear/material updates cannot perturb the sparsecholesky Riesz map.
    The per-region path's correctness is locked by
    test_per_region_equal_mu_matches_scalar; the legacy form-1 cross-check is retired.
    """
    mesh = _two_region_mesh()
    with ng.TaskManager():
        cg = Solve(mesh, mu_r={"lo": 200.0, "hi": 200.0}, H_ext=HEXT,
                              tol=1e-11, gram_eps=1e-12, ho_far_factor=float("inf"))
    assert cg["linear_solver"] == "mass-riesz-cg"     # per-region RT1 = C++ symmetric CG
    assert cg["cpp_solve_timings"]["mass_riesz_geometry_preconditioner"] == 1.0


def test_per_region_different_mu_physics():
    """The exact shell has independent magnetization traces at its interface."""
    mesh = _concentric_shell()
    with ng.TaskManager():
        result = Solve(mesh, mu_r={"inner": 4., "shell": 2.}, H_ext=ng.CF((0, 0, 1)),
                       order=1, tol=1e-9, gram_eps=1e-10)
        error = _shell_relative_b_error(mesh, result["gfM"])
    assert error < .03, error


def test_per_region_fail_loud():
    """Missing region or mu_r <= 1 must raise (No-Fallbacks), not silently guess."""
    mesh = _two_region_mesh()
    with pytest.raises(ValueError):
        with ng.TaskManager():
            Solve(mesh, mu_r={"lo": 100.0}, H_ext=HEXT)          # 'hi' missing
    with pytest.raises(ValueError):
        with ng.TaskManager():
            Solve(mesh, mu_r={"lo": 100.0, "hi": 1.0}, H_ext=HEXT)   # mu_r <= 1


# ---------------------------------------------------------------------------------------------------
# Per-region NONLINEAR soft iron: bh_table as {material: [[H,B]]} (multiple iron grades).  Same
# structural fact as the linear case -- N = B^T G B is geometry-only -- but now each region carries its
# OWN BH curve, so per-region nonlinear enters through the per-element constitutive law
# (_table_tensor_tangent_multi) + the per-region zero-field-chi Newton warmstart.
# ---------------------------------------------------------------------------------------------------
_MU0 = 4e-7 * np.pi


def _bh(chi0, Bsat, n=40):
    """Saturating BH table [[H,B]]: M(H) = chi0 H/(1+chi0|H|/Msat), Msat = Bsat/mu0, B = mu0(H+M)."""
    H = np.concatenate([[0.0], np.geomspace(1.0, 1e6, n)])
    M = chi0 * H / (1.0 + chi0 * np.abs(H) / (Bsat / _MU0))
    return np.column_stack([H, _MU0 * (H + M)])


BH_SOFT = _bh(5000.0, 2.0)        # high-permeability grade
BH_HARD = _bh(200.0, 2.0)         # low-permeability grade (same saturation)
HEXT_NL = ng.CoefficientFunction((0.0, 0.0, 1.0e5))   # drive that genuinely saturates the soft grade


@pytest.mark.slow
def test_per_region_nl_equal_table_matches_single():
    """A {lo: BH, hi: BH} dict with the SAME table in both regions must reproduce the single-table
    nonlinear solve up to the INDEPENDENT-CONVERGENCE scatter of two energy-Newton paths.

    The two runs take different assembly/warmstart code paths and each stops at nl_tol=1e-6, so
    their difference is the Newton-endpoint scatter, NOT Krylov precision -- and that scatter is
    thread-schedule dependent (TaskManager reduction order feeds the nonlinear iteration).  Measured
    2026-07-12 (validation runtime, 38 threads, 5 runs): worst per-element relative difference 6.7e-5 .. 1.0e-3,
    worst absolute 5.8 .. 44 A/m at |M|_max ~ 1.5e6; volume-averaged M agrees to <= 2.5e-5 relative.
    The previous gate (rtol=1e-5, atol=1.0) sat INSIDE that band and flipped with the machine's idle
    thread count (~50% failure rate when idle).  Gates below sit ~5x above the observed scatter and
    ~2 orders below a real per-region wiring bug (the different-tables physics test measures >= 0.85%
    region contrast), so silent table-collapse regressions still fail loudly."""
    mesh = _two_region_mesh()
    with ng.TaskManager():
        rd = Solve(mesh, bh_table={"lo": BH_SOFT, "hi": BH_SOFT}, H_ext=HEXT_NL, nl_tol=1e-6)
        rs = Solve(mesh, bh_table=BH_SOFT, H_ext=HEXT_NL, nl_tol=1e-6)
    assert rd["nonlinear"] and rs["nonlinear"]
    scale = float(np.max(np.abs(np.asarray(rs["M"], float))))
    assert np.allclose(rd["M"], rs["M"], rtol=5e-3, atol=1e-4 * scale)
    assert np.allclose(rd["M_avg"], rs["M_avg"], rtol=1e-4, atol=1e-4 * scale)


@pytest.mark.slow
def test_per_region_nl_different_tables_physics():
    """Different B-H tables recover the same shell solution in their linear intervals."""
    mesh = _concentric_shell()
    with ng.TaskManager():
        result = Solve(mesh, bh_table={"inner": _linear_range_table(4.), "shell": _linear_range_table(2.)},
                       H_ext=ng.CF((0, 0, 1)), order=1, gram_eps=1e-10)
        error = _shell_relative_b_error(mesh, result["gfM"])
    assert error < .03, error


@pytest.mark.slow
def test_nonlinear_table_departs_from_linear_when_drive_saturates():
    """At 1 MA/m the supplied soft table is genuinely saturated, unlike the low-drive routing test.

    This keeps a material-model regression from silently replacing the BH solve with its zero-field linear
    chi0 tangent while avoiding an invalid saturation claim at the 100 kA/m per-region test drive.
    """
    mesh = _two_region_mesh()
    saturated_drive = ng.CoefficientFunction((0.0, 0.0, 1.0e6))
    with ng.TaskManager():
        nonlinear = Solve(mesh, bh_table=BH_SOFT, H_ext=saturated_drive, nl_tol=1e-6)
        linear = Solve(mesh, mu_r=5001.0, H_ext=saturated_drive)
    nonlinear_vs_linear = abs(nonlinear["M_avg"][2] - linear["M_avg"][2]) / abs(linear["M_avg"][2])
    assert nonlinear_vs_linear > 0.4


def test_per_region_nl_fail_loud():
    """Missing region or a malformed per-region table must raise (No-Fallbacks)."""
    mesh = _two_region_mesh()
    with pytest.raises(ValueError):
        with ng.TaskManager():
            Solve(mesh, bh_table={"lo": BH_SOFT}, H_ext=HEXT_NL)          # 'hi' missing
    with pytest.raises(ValueError):
        with ng.TaskManager():
            Solve(mesh, bh_table={"lo": BH_SOFT, "hi": BH_HARD[:, 0]}, H_ext=HEXT_NL)  # 1-col table
