"""Golden lock for the Clebsch hodograph RESEARCH examples
(docs/clebsch_hodograph/demos/): the A-method (vector-potential primary) dual
and the Kelvin (exact open boundary) variant.  Imports each script's
solve() and asserts the headline accuracy + bidirectional consistency bands.

These are research demonstrations (not panel modes); the verified FORWARD
panel mode is locked separately by validation_test/panels/test_clebsch_golden.py.

Verified 2026-06-12:
  A-method 2-D   field_error ~3e-5  consistency ~4e-4
  Kelvin axisym  field_error ~1e-7  consistency ~2e-5  (exact open boundary)
"""
import sys
from pathlib import Path

import pytest

EXDIR = Path(__file__).resolve().parents[2] / "docs" / "clebsch_hodograph" / "demos"
sys.path.insert(0, str(EXDIR))


def test_a_method_clebsch_2d():
    import a_method_clebsch_2d as am
    r = am.solve(mu_r=1000.0, order=3, maxh=0.10)   # coarser for CI speed
    # Vector-potential A-method recovers the 2-D interior field 2 mu_r/(mu_r+1).
    assert r["field_error"] < 2e-3, r
    # A_z / V accuracy vs the exact conjugate pair.
    assert r["Az_error"] < 2e-3 and r["V_error"] < 2e-3, r
    # Hodograph self-consistency B(from A_z) vs B(from V).
    assert 0.0 < r["consistency"] < 2e-3, r


def test_hodograph_kelvin_axisym():
    import hodograph_kelvin_axisym as hk
    r = hk.solve(mu_r=100.0, order=3, maxh=0.05)    # coarser for CI speed
    # Kelvin open boundary is EXACT -> field_error must be tiny (<< the
    # ~3e-3 of the far-truncated panel-mode sphere).
    assert r["field_error"] < 1e-3, r
    assert 0.0 < r["consistency"] < 5e-3, r


def test_hodograph_kelvin_2d():
    """rung 1 of 'Kelvin in the hodograph': the 2-D CARTESIAN Kelvin transform
    (conformal -> WEIGHT-FREE, mu'=mu0) gives an EXACT open boundary -- interior
    B = 2mu_r/(mu_r+1)B0 to a tiny field error, vastly better than a truncated
    air box (r/a=6) -- and the flux/scalar conjugate net W = A_z + i mu0 V is
    self-consistent."""
    pytest.importorskip("ngsolve")
    pytest.importorskip("netgen.occ")
    pytest.importorskip("radia")
    import hodograph_kelvin_2d as hk
    r = hk.solve(mu_r=100.0, order=2, maxh=0.07)
    assert r["field_error"] < 1e-3, r                        # Kelvin = exact open bdry
    assert r["airbox_error"] > 1e-2, r                       # truncated box is bad
    assert r["airbox_error"] > 50.0 * r["field_error"], r    # the Kelvin win
    assert abs(r["Bx_in"]) < 1e-6, r                         # no transverse field (symmetry)
    assert 0.0 < r["consistency"] < 1e-2, r                  # conjugate net consistent


def test_clebsch_kelvin_3d():
    """rung 2 of 'Kelvin in the hodograph': the 3-D CARTESIAN Kelvin two-sphere
    (mu'=(R/rho')^2 mu0 -- NOT weight-free, unlike 2-D) gives an EXACT open
    boundary -- interior H = 3/(mu_r+2)H0 to a small field error, far better
    than a truncated air box -- and the 3-D CLEBSCH potentials
    B = grad(psi) x grad(chi) (psi,chi 0-forms) reproduce the field."""
    pytest.importorskip("ngsolve")
    pytest.importorskip("netgen.occ")
    pytest.importorskip("radia")
    import clebsch_kelvin_3d as ck
    r = ck.solve(mu_r=100.0, order=3, maxh=0.08, with_airbox=True)
    assert r["field_error"] < 2e-3, r                        # interior (boundary-insensitive)
    # STRONG test: the EXTERIOR field matches the exact uniform+induced-dipole --
    # this is what actually stresses the Kelvin open boundary (mesh-limited here;
    # the example at maxh 0.045 reaches ~1.4e-3).  Confirms the Kelvin transform
    # is interpreted correctly, not just the boundary-insensitive interior.
    assert r["exterior_error"] < 1.2e-2, r
    assert r["airbox_error"] > 5e-3, r                       # truncated box is worse
    assert r["airbox_error"] > 10.0 * r["field_error"], r    # the Kelvin win
    assert abs(r["Hx_in"]) < 1e-3, r                         # no transverse field (symmetry)
    assert 0.0 < r["consistency"] < 2e-2, r                  # Clebsch net reproduces B


def test_saturation_loop_2d():
    """The nonlinear saturation LOOP (the reference for the Chaplygin rung):
    the A-formulation nu(|B|) Picard.  B_in/B0 falls from the unsaturated demag
    value 2mu_r0/(mu_r0+1) toward 1 (saturated), monotone, respecting the demag
    limit -- and the iterate is its OWN frozen re-solve to machine precision (the
    diagnostic that the B-input loop found the TRUE solution, not the spurious
    fixed point the ill-conditioned H-input mu(|H|) Picard converges to)."""
    pytest.importorskip("ngsolve")
    pytest.importorskip("netgen.occ")
    import saturation_loop_2d as sl
    r = sl.solve_saturation(B0_list=(0.05, 0.5, 5.0), mur0=10.0, Bk=1.0,
                            order=2, maxh=0.12, R=3.0)
    # unsaturated low field -> the demag limit; clearly saturating at high field.
    assert 0.96 * r["demag_linear"] < r["ratio_lowfield"] <= r["demag_linear"] + 1e-2, r
    assert r["ratio_highfield"] < 1.25, r
    assert r["monotone"], r                                # B_in/B0 monotone decreasing
    assert r["respects_demag"], r                          # all in [1, 2mu_r0/(mu_r0+1)]
    # the clean-Picard diagnostic: the iterate IS the solution (true fixed point).
    assert r["max_inconsistency"] < 1e-5, r


def test_cohomology_currentlink():
    """The hodograph's scalar coordinate is a 1st-cohomology class iff a
    current threads a hole (period != 0).  Locks the radia.cohomology
    generator + the grad-fit obstruction contrast."""
    import cohomology_hodograph_currentlink as ch
    r = ch.solve(maxh=0.025)
    assert r["b1_solid"] == 0 and r["b1_washer"] == 1, r
    assert r["curl_rel"] < 1e-6, r                       # generator is curl-free
    assert abs(abs(r["oint_hole"]) - 1.0) < 0.05, r      # unit circulation
    assert abs(r["oint_contractible"]) < 1e-2, r
    # current-linking field is NOT a gradient -> cohomology required.
    assert r["residual_cohomology_field"] > 0.5, r
    # zero-period field IS a gradient -> single-valued scalar coordinate.
    assert r["residual_gradient_field"] < 1e-3, r


def test_accel_pole_design_multipole_analyzer():
    """The design+measurement foundation for the hodograph + HDiv-VIM
    combination: the multipole analyzer returns ONLY the quad for a pure
    quad field and detects an injected octupole to machine precision."""
    import accel_pole_design as apd
    r = apd.solve()
    assert r["quad_spurious_rel"] < 1e-10, r          # pure quad -> only b_2
    assert r["qo_b4_rel_err"] < 1e-9, r               # octupole b_4 exact
    assert abs(r["pole_hyperbola_xy_const"] - 0.5) < 1e-12, r   # xy = r0^2/2


def test_accel_pole_harmonics_design_lever():
    """(A) 'iron face off the equipotential = harmonics': ideal hyperbola
    pole -> pure quad; a shim -> sextupole a_6 grows ~linearly with it."""
    import accel_pole_harmonics as aph
    r = aph.solve()
    assert r["ideal_spurious_rel"] < 1e-10, r         # ideal pole -> pure quad
    assert r["ideal_residual"] < 1e-10, r             # exact equipotential
    assert r["a6_at_shim"]["0.04"] > 1e-2, r          # shim -> nonzero a_6
    assert r["a6_slope_spread"] < 0.1, r              # a_6 linear in the shim


def test_one_turn_streamfunction_limit():
    """(B) 1-turn coil via the stream function: the single best wire (one
    contour) is the coarsest realization -- worse than the multi-turn
    stream-function current, the honest 1-turn limit."""
    import one_turn_coil_streamfunction as otc
    r = otc.solve()
    assert r["err_multiturn"] < 0.05, r               # full SF current is good
    assert r["err_one_turn"] > r["err_multiturn"], r  # 1 turn is coarser
    assert 0.0 < r["one_turn_radius"], r              # a real wire came out


def test_accel_pole_ends_3d_integrated():
    """(A) the magnet ENDS in 3-D: the INTEGRATED multipole analyzer + the
    equipotential-following end rule (DESIGN_METHODOLOGY sec 3.2).  A
    Maxwellian (equipotential-following) end -> the integrated field is a PURE
    quad (fringe pseudo-multipoles are total z-derivatives -> integrate to 0);
    a non-equipotential end defect -> spurious integrated b_6 growing linearly
    with the deviation."""
    import accel_pole_ends_3d as ae
    r = ae.solve()
    # Maxwellian end: integrated quad strength is exact, NO spurious harmonic.
    assert r["good_b2_rel_err"] < 1e-4, r              # bbar_2 = (INT G) r_ref
    assert r["good_spurious_b6_rel"] < 1e-10, r        # fringe integrates away
    # Non-equipotential end defect: spurious integrated b_6 ~ linear in deviation.
    assert r["bad_b6_rel_at_c6"]["8000"] > 1e-6, r     # defect -> nonzero bbar_6
    assert r["bad_b6_slope_spread"] < 0.05, r          # linear in the deviation


def test_accel_pole_dipole_body_2d():
    """(A) the dipole BODY lever: the transverse b_3,5 are a pole-SHAPE lever
    (width + curvature) -- the honest other half of the two-lever split, the
    lever the END chamfer cannot move.  A finite flat pole droops at its edges
    (b_3 < 0); a wider pole flattens it; a concave shim z_face = g/2-delta(x/w)^2
    drives b_3 through zero, leaving |b_5| as the residual."""
    pytest.importorskip("ngsolve")
    pytest.importorskip("netgen.occ")
    import accel_pole_dipole_body_2d as bd
    r = bd.solve()
    # WIDTH lever: a finite flat pole droops (b_3 < 0), a wider pole flattens it.
    assert r["b3_flat"] < 0, r                              # edge droop
    w_b3 = [abs(row[1]) for row in r["width_sweep"]]
    assert w_b3[-1] < w_b3[0] / 10.0, r                     # widening cuts |b3| >10x
    assert r["wide_spurious_rel"] < r["narrow_spurious_rel"], r
    # CURVATURE lever: b_3 crosses zero at a finite in-range concavity, and
    # zeroing it genuinely improves field quality (residual ~ |b5| < |b3_flat|).
    assert 0.0 < r["delta_opt_m"] < 0.0024, r
    cs = r["curvature_sweep"]
    assert cs[0][1] < 0 < cs[-1][1], r                      # flat<0, max-delta>0
    assert r["spurious_at_opt_rel"] < abs(r["b3_flat"]), r  # genuine improvement


@pytest.mark.slow
@pytest.mark.filterwarnings("ignore::UserWarning")   # benign CoilBuilder gimbal-lock
def test_accel_pole_ends_fem_forward():
    """(A) the FEM rung: reduced-Omega + CoilBuilder finite-length dipole
    (netgen.occ, no Cubit) fed to the SAME integrated analyzer.  Loose
    qualitative bands (a forward FEM solve, not a precision benchmark): a clean
    flat-top dipole with a real end fringe and a sane integrated dipole."""
    pytest.importorskip("ngsolve")
    pytest.importorskip("netgen.occ")
    pytest.importorskip("radia")
    import accel_pole_ends_fem as af
    # faster-than-default knobs for CI; bands are loose so tuning won't break it.
    r = af.solve(maxh_air=0.06, maxh_iron=0.03, n_beam=61, n_theta=24)
    # band re-centred 2026-07-11: the CoilBuilder.mirror() straight-heading fix
    # restored the lower coil's full contribution (CI mesh measures ~0.313 T;
    # the buggy mirror delivered ~24% of the lower coil and sat near 0.2x T).
    assert 0.10 < abs(r["bz_body_T"]) < 0.45, r            # a real flat-top dipole
    assert r["bx_over_bz_centre"] < 0.15, r                # x-symmetric -> small skew
    assert r["L_eff_m"] > 0.001 + 0.120, r                 # L_eff > iron L (fringe)
    # band re-centred 2026-07-11 (mirror() fix): the corrected symmetric pair
    # measures end_overshoot ~0.017 at the CI mesh (still a real end bump).
    assert r["end_overshoot"] > 0.01, r                    # pole-end flux concentration
    assert r["integrated_dipole_bbar1_Tm"] > 0.01, r       # sane integrated dipole
    assert r["integrated_spurious_rel"] < 0.25, r          # ends + finite pole width
    # (B) the equipotential end contour: body recovers the flat pole face g/2
    # (self-consistency), and the equipotential lifts past the iron end (chamfer).
    assert abs(r["z_pole_body_m"] - af.GAP / 2) < 0.001, r  # body z_p == g/2
    assert r["end_contour_lift_m"] > 0.002, r               # equipotential lift at the end


@pytest.mark.slow
@pytest.mark.filterwarnings("ignore::UserWarning")   # benign CoilBuilder gimbal-lock
def test_accel_pole_ends_fem_design_loop():
    """(C) close the §3.2 design loop: re-shape the pole END (chamfer it) ->
    re-solve -> the longitudinal pole-end enhancement is driven DOWN (through
    zero).  Honest: the integrated TRANSVERSE spurious b_3,5 is body-dominated
    and is NOT the end-shaping lever."""
    pytest.importorskip("ngsolve")
    pytest.importorskip("netgen.occ")
    pytest.importorskip("radia")
    import accel_pole_ends_fem as af
    straight = af.solve(maxh_air=0.06, maxh_iron=0.03, n_beam=61, n_theta=24,
                        chamfer_depth=0.0)
    chamfered = af.solve(maxh_air=0.06, maxh_iron=0.03, n_beam=61, n_theta=24,
                         chamfer_depth=0.012)
    # the chamfer drives the longitudinal end enhancement clearly DOWN (the
    # magnitude is mesh-dependent; the CI mesh is coarse, so assert a clear
    # >2 pt reduction -- finer meshes drive it through zero to negative).
    assert chamfered["end_overshoot"] < straight["end_overshoot"] - 0.02, \
        (straight["end_overshoot"], chamfered["end_overshoot"])
    # ... while the integrated transverse spurious stays body-dominated (small change).
    assert abs(chamfered["integrated_spurious_rel"]
               - straight["integrated_spurious_rel"]) < 0.05, \
        (straight["integrated_spurious_rel"], chamfered["integrated_spurious_rel"])


@pytest.mark.slow
@pytest.mark.filterwarnings("ignore::UserWarning")   # benign CoilBuilder gimbal-lock
def test_accel_pole_ends_fem_curved_chamfer():
    """(C+) follow z_p(y) EXACTLY: a CURVED end chamfer matching the measured
    equipotential bow-out (a parameter-free shape), vs the linear taper.  The
    robust, mesh-noise-tolerant facts: the bow-out shape is CONVEX (rises faster
    than linear); following it drives the end bump from + through zero to
    negative, so the curved profile zeros the bump; the naive SINGLE-PASS depth
    OVER-corrects (shape right, depth needs one knob); and the integrated
    transverse spurious stays body-dominated (the end shape is not its lever)."""
    pytest.importorskip("ngsolve")
    pytest.importorskip("netgen.occ")
    pytest.importorskip("radia")
    pytest.importorskip("scipy")
    import numpy as np
    import accel_pole_ends_fem as af
    r = af.curved_chamfer_study(maxh_air=0.06, maxh_iron=0.03, n_beam=61, n_theta=22)
    # the equipotential bow-out is a real, convex curve (not the linear taper).
    assert np.interp(0.5, r["ghat_x"], r["ghat_y"]) > 0.6, r   # Ghat(0.5) >> 0.5
    # the straight pole has an end bump, and the curved chamfer drives it through
    # zero: at the over-deep (~natural) depth it is clearly reduced/over-corrected.
    # band re-centred 2026-07-11 (mirror() fix): the corrected symmetric pair
    # measures end_overshoot_straight ~0.017 at the CI mesh (still a real bump).
    assert r["end_overshoot_straight"] > 0.01, r
    assert r["end_overshoot_curved_overdeep"] < r["end_overshoot_straight"] - 0.04, r
    # the naive single-pass equipotential depth OVER-corrects (zero-bump depth is
    # a fraction of it): the shape is right, the depth needs one knob/iteration.
    assert 0.0 < r["depth_zerobump_m"] < r["depth_natural_m"] / 1.5, r
    # the END shape does not move the body-dominated transverse spurious.
    assert abs(r["spurious_curved_zerobump"] - r["spurious_straight"]) < 0.05, r


@pytest.mark.slow
@pytest.mark.filterwarnings("ignore::UserWarning")   # benign CoilBuilder gimbal-lock
def test_accel_pole_ends_fem_open_boundary():
    """Open boundary: for this iron-FLUX-RETURN dipole the Dirichlet air-box
    truncation is below the mesh-noise floor -- the integrated dipole bbar_1 is
    stable across box sizes, so the open boundary is NOT the limiting error
    (an exact Kelvin would not change the answer; Kelvin matters for a
    flux-return-FREE magnet, demonstrated exactly in hodograph_kelvin_axisym.py)."""
    pytest.importorskip("ngsolve")
    pytest.importorskip("netgen.occ")
    pytest.importorskip("radia")
    import accel_pole_ends_fem as af
    ob = af.open_boundary_convergence(air_halves=(0.20, 0.34), maxh_air=0.04,
                                      maxh_iron=0.02, n_beam=61, n_theta=22)
    # bbar_1 is stable across box sizes -> the air-box truncation is small
    # (below the mesh-noise floor; the example at a finer mesh shows < 1%): the
    # open boundary is adequate here.  Loose band to tolerate coarse-mesh noise.
    assert ob["bbar1_box_spread"] < 0.06, ob
    # both boxes give a sane integrated dipole (same flat-top magnet).
    # band re-centred 2026-07-11 (mirror() fix): the corrected lower coil
    # roughly doubles the integrated dipole (~0.050 T*m at this mesh).
    for a, ne, bz, bb in ob["rows"]:
        assert 0.03 < bb < 0.08, (a, bb)


@pytest.mark.slow
def test_accel_quad_ends_fem():
    """(A) the QUADRUPOLE FEM rung: the integrated analyzer handles any
    multipole.  A real finite-length 4-pole hyperbola quad (scalar-potential
    high-mu model, netgen.occ) fed to the SAME integrated analyzer gives a CLEAN
    integrated quadrupole: main b_2; the symmetry-forbidden normals n=1,3,5
    suppressed well below the first ALLOWED spurious, the 12-pole b_6."""
    pytest.importorskip("ngsolve")
    pytest.importorskip("netgen.occ")
    import accel_quad_ends_fem as aq
    r = aq.solve()
    assert r["rel_harmonics"][2] == 1.0, r                      # main = b_2 (the quad)
    # the hodograph pole face is the hyperbola xy = r0^2/2.
    assert abs(r["hyperbola_xy_const"] - aq.R0 ** 2 / 2) < 1e-12, r
    # the symmetry-forbidden normals (n=1,3,5) are suppressed near the numerical floor.
    assert r["forbidden_max_rel"] < 1.5e-3, r
    # the 12-pole b_6 is the dominant ALLOWED spurious, clearly above that floor.
    assert 2e-3 < r["b6_rel"] < 8e-3, r
    assert r["b6_rel"] > 2.0 * r["forbidden_max_rel"], r        # allowed >> forbidden
    assert r["b6_rel"] > r["b10_rel"], r                        # b_6 the leading allowed spurious


@pytest.mark.slow
def test_chaplygin_hodograph_2d():
    """Chaplygin rung 1.5b: the 2-D hodograph LINEARISES saturation.  On a
    simple-hodograph geometry (a saturable tapered flux guide) the nonlinearity
    becomes a COEFFICIENT mu(q), so a single 1-shot quadrature reproduces the
    full 2-D nonlinear FEM loop -- and the agreement tightens toward the segment
    (lubrication) limit as the throat is made more slender."""
    pytest.importorskip("ngsolve")
    pytest.importorskip("netgen.occ")
    import chaplygin_hodograph_2d as ch
    r = ch.solve_chaplygin(Psi_list=(0.008, 0.016, 0.032), order=2, maxh=0.010)
    # 1-shot quadrature matches the nonlinear loop across the saturation range.
    assert r["max_relerr"] < 3e-2, r
    # the magnetomotive drive rises monotonically with flux (physical solve).
    fem = [row[3] for row in r["rows"]]
    assert all(fem[i] < fem[i + 1] for i in range(len(fem) - 1)), r
    # the SATURATION BEND of drive/flux agrees between 1-shot and loop.
    assert abs(r["bend_fem"] - r["bend_1shot"]) / r["bend_fem"] < 0.05, r
    assert r["bend_fem"] > 1.5, r                               # genuinely saturating
    # the hodograph image is a thin BAND about theta=0 (not a tautological 0,
    # not a 2-D blob): off-axis throat tilt is bounded and nonzero.
    assert 1.0 < r["hodo_theta_max_deg"] < 45.0, r
    # the segment 1-shot is the slender limit: rel.err shrinks as the throat
    # gets more gradual (larger notch radius).
    trend = ch.slenderness_trend(Rcs=(0.11, 0.30), order=2, maxh=0.010)
    assert trend[1][1] < trend[0][1], trend                    # gentler -> tighter


@pytest.mark.slow
def test_clebsch_kelvin_nonlinear_3d():
    """Rung 3: the 3-D MERGE -- one Picard handles the exact Kelvin open boundary
    (geometry) AND the mu(|H|) saturation (material) together.  3-D does NOT
    auto-linearise (helicity), so this is a single loop, not the 2-D 1-shot.
    Verified against the exact scalar demag fixed point of a saturable sphere
    (whose nonlinear interior is uniform == a linear mu_r_eff sphere)."""
    pytest.importorskip("ngsolve")
    pytest.importorskip("netgen.occ")
    pytest.importorskip("radia")
    import clebsch_kelvin_nonlinear_3d as nk
    r = nk.SolveNonlinear(order=3, maxh=0.09, tol=1e-7, with_airbox=False)
    # the single Picard CONVERGED (did not hit the cap) ...
    assert r["n_iter"] < 120, r
    # ... to a TRUE fixed point: the iterate is its own frozen re-solve
    # (mesh-independent diagnostic -- this is the scheme correctness lock).
    assert r["self_consistency"] < 1e-6, r
    # genuinely SATURATING (mu_r_eff well below mu_r0) in the STABLE regime.
    assert r["mur_eff_ref"] < 0.85 * r["mur0"], r
    assert r["contraction"] < 1.0, r                           # H-input Picard stable
    # interior field matches the EXACT scalar demag fixed point (order 3, this
    # mesh ~2.6e-3; the headline order 3 maxh 0.06 reaches 2.5e-4).
    assert r["field_error"] < 5e-3, r
    assert abs(r["Hx_in"]) < 0.05 * abs(r["Hz_in"]), r         # axial by symmetry


@pytest.mark.slow
def test_chaplygin_turning_guide_2d():
    """The Chaplygin frontier: a TURNING field (theta varies over a 2-D range)
    solved by ONE LINEAR elliptic PDE on the genuine 2-D hodograph plane (NOT a
    quadrature like the slender-guide 1-shot).  Verified: the solver reproduces
    the exact Laplace harmonic A=ln(q)*theta for mu_r=const; the saturating case
    is the SAME single linear solve with mu(q) as a coefficient; and it back-maps
    single-valued to a realisable physical turning field."""
    pytest.importorskip("ngsolve")
    pytest.importorskip("netgen.occ")
    import chaplygin_turning_guide_2d as tg
    # solver verification: reproduce the EXACT Laplace harmonic (genuinely 2-D).
    v = tg.verify_solver()
    assert v["laplace_error"] < 1e-5, v                        # solver correct (order 3)
    assert v["lin_residual"] < 1e-10, v                        # ONE direct linear solve
    # nonlinear: same turning data through the saturating operator = one solve,
    # genuinely 2-D (deviates from the linear harmonic), realisable back-map.
    r, mesh, gf = tg.nonlinear_turn(mur0=20.0, qk=1.0, maxh=0.06)
    assert r["lin_residual"] < 1e-10, r                        # still ONE linear solve
    assert r["twoD_deviation"] > 0.05, r                       # genuine saturation bend
    bm = tg.back_map(mesh, gf, r["mur0"], r["qk"], *r["q_range"],
                     r["theta_range"][1], Nq=31, Nth=31)
    assert bm["closure"] < 5e-2, bm                            # single-valued physical field


@pytest.mark.slow
def test_chaplygin_free_boundary_2d():
    """Frontier 2 (the turning-guide free boundary): the hodograph IMAGE of a
    turning flux guide is a RECTANGLE for constant width (theta-independent
    q-extent = the 1-D self-linearising case) but theta-DEPENDENT once the guide
    tapers (a genuine FREE BOUNDARY).  Confirms the structure that makes the
    inverse hodograph solve the open frontier."""
    pytest.importorskip("ngsolve")
    pytest.importorskip("netgen.occ")
    import chaplygin_free_boundary_2d as fb
    rc = fb.solve_image(taper=0.0, maxh=0.04)
    rt = fb.solve_image(taper=0.5, maxh=0.04)
    # the field genuinely TURNS (theta_B spans a wide range = the bend).
    span = rc["theta_range_deg"][1] - rc["theta_range_deg"][0]
    assert span > 30.0, rc
    # constant width -> rectangle image (q-extent ~ theta-independent).
    assert rc["free_measure"] < 0.10, rc
    # tapering -> markedly more theta-dependent q-extent = a free boundary.
    assert rt["free_measure"] > 2.0 * rc["free_measure"], (rc, rt)


def test_chaplygin_inverse_vonmises_2d():
    """Frontier 2 inverse: the von Mises (Phi,A) coordinate change DISSOLVES the
    turning-guide free boundary into a fixed-rectangle solve.  Verified in the
    linear case: the least-squares solver recovers the exact conformal annular-
    bend map (f=e^{i(Phi+iA)}) to ~1e-8, residual J->0.  (The nonlinear
    free-boundary inverse needs slip BCs and is the documented open wall.)"""
    pytest.importorskip("ngsolve")
    pytest.importorskip("netgen.occ")
    import chaplygin_inverse_vonmises_2d as iv
    r = iv.solve_inverse(order=3, maxh=0.06)
    assert r["rel_err"] < 1e-6, r                              # recovers conformal map
    assert r["J"] < 1e-9, r                                    # LS residual -> 0
    span = r["theta_range_deg"][1] - r["theta_range_deg"][0]
    assert span > 30.0, r                                      # the field genuinely turns


def test_chaplygin_inverse_nonlinear_2d():
    """Frontier 2 CLOSED: the NONLINEAR von Mises free-boundary inverse, by
    freeing the rectangle height A1=lambda (the mu-dependent saturable flux) as a
    global NumberSpace unknown -- this removes the over-determination that stalled
    the earlier attempt at J~0.24.  Verified: (a) const-width closes to ~machine
    zero with a valid map and a rectangle image; (b) the tapered guide closes to
    J~1e-6 with the on-curve wall fit satisfied, a valid map, AND a genuinely
    theta-dependent hodograph image = the free boundary recovered; (c) the
    saturable flux lambda grows far above its linear (conformal) value."""
    pytest.importorskip("ngsolve")
    pytest.importorskip("netgen.occ")
    import chaplygin_inverse_nonlinear_2d as nl
    # const-width: the inverse closes to ~machine zero, rectangle image, valid map
    rc = nl.solve_inverse(taper=0.0, Ms_target=12.0, order=2, maxh=0.07)
    assert rc["J"] < 1e-9, rc                                  # closed to ~machine zero
    assert rc["free_measure"] < 0.10, rc                       # rectangle (self-linearising)
    assert rc["jac_min"] > 0.0, rc                             # globally valid map
    assert rc["lambda"] > 2.0 * rc["lambda_lin"], rc           # high-mu flux >> linear flux
    # tapered: the free boundary is recovered (theta-dependent image), J->0, wall fit ok
    rt = nl.solve_inverse(taper=0.3, Ms_target=12.0, order=2, maxh=0.07)
    assert rt["J"] < 1e-4, rt                                  # PDE residual -> 0
    assert rt["wall_fit"] < 1e-5, rt                           # on-curve slip penalty met
    assert rt["jac_min"] > 0.0, rt                             # valid (no fold) at 30% taper
    assert rt["free_measure"] > 5.0 * rc["free_measure"], (rc, rt)   # theta-dependent = free bdry


@pytest.mark.slow
def test_hdiv_vim_clebsch_loopstar():
    """The de Rham CAPSTONE: the HDiv-VIM demag operator's LOOP modes ARE Clebsch
    (solenoidal) magnetizations grad(alpha) x grad(beta).  On a sphere an azimuthal
    Clebsch field M=(y,-x,0) is (a) machine-zero divergence (charge-free) and
    ~field-null in the demag operator N=B^T G B (D ~ 0 vs the gradient's D ~ 1 and
    the uniform sphere's D = 1/3); (b) makes ~no external field vs the uniform
    dipole; (c) is a GAUGE -- adding it to a charged magnetization does not change
    the external field.  This bridges the HDiv-VIM solver (operator side) and the
    Clebsch hodograph design line (potential side): loop-star = Clebsch-gradient =
    Hodge = pole / flux-guide."""
    pytest.importorskip("ngsolve")
    pytest.importorskip("netgen.csg")
    pytest.importorskip("radia")
    import hdiv_vim_clebsch_loopstar as br
    r = br.analyze(maxh=0.6, order=1)               # coarser for CI speed
    # (1) field-null: the Clebsch (loop) mode carries ~no demag; the gradient does.
    assert r["divM_clebsch"] < 1e-9, r              # exactly charge-free in the volume
    assert r["D_clebsch"] < 1e-2, r                 # ~field-null (residual = faceting M.n)
    assert r["ratio_D"] < 1e-2, r                   # D_Clebsch << D_gradient
    assert r["D_gradient"] > 0.9, r                 # a pure gradient carries the demag
    assert 0.28 < r["D_uniform"] < 0.38, r          # the textbook sphere demag factor 1/3
    # (2) no stray field: the Clebsch external field is tiny vs the uniform dipole.
    assert r["ratio_ext"] < 2e-2, r
    # (3) gauge: adding t*Clebsch to the uniform star barely changes the external field.
    assert all(dev < 3e-2 for _, dev in r["gauge"]), r


def test_hdiv_vim_clebsch_2d_az():
    """2-D unification: the flux function A_z IS the Clebsch potential (the single scalar the 3-D
    Clebsch pair collapses to in 2-D -- why the Chaplygin hodograph linearises the 2-D saturation).
    A loop field B = grad(A_z) x z_hat from a known A_z is machine-zero divergence AND tangential on
    the boundary (fully charge-free -> field-null), while a gradient field carries the charge; and A_z
    is RECOVERED from B via the stream-function weak form."""
    pytest.importorskip("ngsolve")
    pytest.importorskip("netgen.geom2d")
    import hdiv_vim_clebsch_2d_az as az
    r = az.analyze(maxh=0.07, order=3)
    assert r["div_loop"] < 1e-10, r            # rot(A_z) is exactly charge-free (volume)
    assert r["bn_loop"] < 1e-10, r             # tangential on the boundary (no surface charge)
    assert r["div_star"] > 1.0, r              # the gradient field carries the charge
    assert r["recover_err"] < 1e-4, r          # A_z recovered from B
    assert r["clebsch_err"] < 1e-3, r          # rot(A_z_recovered) reproduces B -> A_z IS the Clebsch potential


def test_flux_line_closure_symplectic():
    """The dynamical face of the Clebsch / de Rham structure: a flux line dx/ds = B closes IFF A_z
    (the Clebsch potential = the flux-line-flow Hamiltonian) is conserved.  Closure needs BOTH (i) a
    CLOSED 2-form field (div B = 0 -- the de Rham / edge-FE requirement, Noguchi) and (ii) a SYMPLECTIC
    integrator (A_z-conserving -- accelerator tracking, Sugahara 2020).  Pure-numpy, fast."""
    import flux_line_closure_symplectic as fl
    r = fl.analyze(turns=25, steps_per_turn=300)
    # (1) closed 2-form + symplectic: A_z bounded -> the line closes (returns to the start)
    assert r["drift_sym"] < 0.1, r
    assert r["ret_sym"] < 1e-2, r
    # (2) same 1st order but forward Euler (non-symplectic): A_z drifts, line spirals out
    assert r["drift_fe"] > 1.0, r
    assert r["drift_fe"] / r["drift_sym"] > 50.0, r        # the symplecticity is the difference
    # (3) same integrator but a charged field (not a closed 2-form): no global A_z -> spirals
    assert r["drift_mix"] > 10.0, r
    assert r["drift_mix"] / r["drift_sym"] > 100.0, r      # the field must be a closed 2-form


def test_flux_line_realfield_ngsolve():
    """The dynamical face on a REAL solved NGSolve field: trace ONE flux line of three
    reconstructions of the SAME 2-D magnetostatic solve with the SAME RK4 integrator, so
    the only variable is the reconstruction.  The de Rham field rot(grad A_z) (= the
    edge-FE B = curl A, Noguchi) is a CLOSED 2-form exactly tangent to the flux surfaces
    A_z = const, so its flux line closes; a nodal-averaged reconstruction and an explicit
    charge (de Rham-complement) admixture both leak off the flux surface and spiral.  This
    is the field-reconstruction-quality diagnostic for the HDiv-VIM migration: a spiralling
    flux line reveals a solenoidal leak (the M_mass^-1 N m reconstruction bug)."""
    pytest.importorskip("ngsolve")
    pytest.importorskip("netgen.geom2d")
    import flux_line_realfield_ngsolve as fr
    r = fr.analyze(order=2, maxh=0.07, turns=3.0, steps_per_turn=360)
    # de Rham rot(grad A_z): exactly tangent (closed 2-form) -> the flux line CLOSES.
    assert r["mis_closed"] < 1e-6, r                       # B . grad(A_z) = 0 pointwise
    assert r["drift_closed"] < 5e-3, r                     # A_z bounded (integrator floor)
    assert r["ret_closed"] < 1e-3, r                       # returns to the start
    # explicit charge leak (the controlled de Rham-complement admixture): SPIRALS, robustly.
    assert r["mis_leaky"] > 3e-2, r                        # off the flux surface
    assert r["drift_leaky"] > 0.1, r                       # A_z drifts secularly
    assert r["ret_leaky"] > 1e-2, r                        # never returns
    assert r["drift_leaky"] / r["drift_closed"] > 50.0, r  # the reconstruction is the variable
    assert r["ret_leaky"] > 10.0 * r["ret_closed"], r
    # nodal-averaged (the realistic edge-vs-nodal leak, Noguchi): leaks measurably too.
    assert r["mis_nodal"] > 1e-2, r
    assert r["drift_nodal"] > 5.0 * r["drift_closed"], r


def test_derham_closure_order_sweep():
    """Does raising the element ORDER make flux lines close?  No -- the de Rham
    REPRESENTATION does.  (A) B = curl A is divergence-free for ANY conforming A --
    edge H(curl) OR nodal [H1]^3 -- at EVERY order (machine zero): div curl = 0 is a de
    Rham property, not an order property.  The closure-breaker is leaving that
    representation: nodally SMOOTHING B leaks (decreasing with order but never zero ->
    'even 2nd order does not close').  (B) on a 2-D solve the de Rham rot(grad A_z) is
    exactly tangent to the flux surfaces (misalignment 0.0) and closes at every order;
    the smoothed reconstruction's misalignment / A_z drift fall with order but stay far
    above de Rham -- it does not close even at 2nd order.  Answers: yes, a de Rham
    2nd-order field closes (Kameari); de Rham is the closed-2-form precondition for a
    symplectic/volume-preserving tracker (the Noguchi extension)."""
    pytest.importorskip("ngsolve")
    pytest.importorskip("netgen.csg")
    pytest.importorskip("netgen.geom2d")
    import derham_closure_order_sweep as ds
    r = ds.analyze(orders=(1, 2, 3))
    # (A) 3-D: div(curl)=0 at every order for BOTH edge and nodal A; smoothing is the leak.
    dv = {row[0]: row for row in r["divergence"]["rows"]}
    for p in (1, 2, 3):
        _, derham, nodalA, smoothed = dv[p]
        assert derham < 1e-10, dv[p]                 # de Rham curl div-free at order p
        assert nodalA < 1e-10, dv[p]                 # nodal-A curl ALSO div-free (not the discriminator)
        assert smoothed > 1e-6, dv[p]                # smoothing leaks at every order
        assert smoothed > 1e6 * max(derham, 1e-16), dv[p]
    sm = [dv[p][3] for p in (1, 2, 3)]
    assert sm[0] > sm[1] > sm[2], sm                 # leak decreases with order ...
    assert sm[2] > 1e3 * max(dv[3][1], 1e-16), sm    # ... but never reaches the de Rham floor
    # (B) 2-D closure: de Rham exactly tangent (closes) at every order; smoothed leaks.
    cl = {row["order"]: row for row in r["closure"]["rows"]}
    for p in (1, 2, 3):
        assert cl[p]["mis_derham"] < 1e-9, cl[p]     # de Rham misalignment ~0 (closed 2-form)
        assert cl[p]["mis_smoothed"] > 1e-3, cl[p]   # smoothed leaks even at 2nd, 3rd order
    msm = [cl[p]["mis_smoothed"] for p in (1, 2, 3)]
    assert msm[0] > msm[1] > msm[2], msm             # falls with order, never to the de Rham floor
    # at 2nd order the smoothed A_z drift (the tracking-closure signal) >> de Rham.
    assert cl[2]["drift_smoothed"] > 5.0 * cl[2]["drift_derham"], cl[2]
    # de Rham closure refines with order (integrator/mesh floor), confirming it closes.
    assert cl[3]["drift_derham"] < cl[1]["drift_derham"], cl


@pytest.mark.slow
def test_clebsch_3d_closing_condition():
    """The 3-D closing condition = vanishing HELICITY = existence of a global Clebsch pair (Moffatt).
    A Clebsch field B=grad(a)xgrad(b) is helicity-free pointwise (A.B=0) -> global Clebsch exists,
    flux lines on surfaces; the ABC Beltrami field (A=B) has h=INT|B|^2=3(2pi)^3 != 0 -> NO global
    Clebsch, and its single flux line's Poincare section fills a 2-D region (chaotic, never closes)."""
    import clebsch_3d_closing_condition as cc
    r = cc.analyze(n=32, n_cross=700)
    # Clebsch field: helicity ~ 0 (machine, pointwise A.B=0)
    assert r["rel_clebsch"] < 1e-6, r
    # ABC Beltrami field: helicity = 3(2pi)^3 exactly (NONZERO -> no global Clebsch)
    assert abs(r["h_abc"] - r["h_abc_exact"]) / r["h_abc_exact"] < 1e-2, r
    assert r["h_abc"] > 100.0, r
    # the ABC flux line is chaotic: its Poincare section fills a 2-D region (does not close on a curve)
    assert r["occ_abc"] > 0.15, r


def test_clebsch_dipole_workflow_design():
    """The Clebsch level-set dipole design workflow, fast tier (Stage A + B): the iron
    pole face is a scalar-potential equipotential = the Clebsch level set.  At a given
    pole width a finite flat pole droops (b_3 < 0); a curvature shim drives b_3 through
    zero (the corrected level set).  The WIDTH knob: a wider pole needs less shim.
    Stage B reflects the level set into the 3-D pole surface (body = extruded 2-D
    contour; end = the equipotential/Maxwellian end)."""
    pytest.importorskip("ngsolve")
    pytest.importorskip("netgen.occ")
    import clebsch_dipole_design_workflow as wf
    # Stage A: design the cross-section at the magnet width.
    a = wf.design_cross_section(half_w=0.060)
    assert a["b3_flat"] < 0, a                              # finite flat pole droops
    assert 0.0 < a["delta_opt"] < 0.1e-3, a                 # a small shim zeroes b_3
    assert a["spur_opt"] < a["spur_flat"], a               # the shim improves the field
    assert a["improve_factor"] > 3.0, a
    # the WIDTH knob: wider pole -> smaller droop AND smaller shim.
    lev = wf.width_lever(widths=(0.030, 0.060))
    assert abs(lev[0][1]) > abs(lev[1][1]), lev            # |b3_flat| falls with width
    assert lev[0][2] > lev[1][2], lev                      # delta_opt falls with width
    # Stage B: reflect the level set into the 3-D pole surface.
    b = wf.reflect_to_3d(a)
    assert b["body_is_extruded_2d_contour"], b
    assert b["shim_negligible_at_width"], b                # 60 mm width -> shim < 0.05 mm


@pytest.mark.slow
@pytest.mark.filterwarnings("ignore::UserWarning")   # benign CoilBuilder gimbal-lock
def test_clebsch_dipole_workflow_fem():
    """The Clebsch level-set dipole workflow, full chain incl. Stage C (3-D reduced-Omega
    FEM).  The level set carried 2-D cross-section -> 3-D body (extrude) -> 3-D end: the
    3-D solve gives a clean flat-top dipole, a clean integrated dipole, and reads back the
    equipotential END contour (= g/2 in the body, lifting past the iron end = the
    Maxwellian end).  The integrated transverse spurious is mesh-noise-limited (the 2-D
    cross-section is the instrument for the transverse harmonics)."""
    pytest.importorskip("ngsolve")
    pytest.importorskip("netgen.occ")
    pytest.importorskip("radia")
    import accel_pole_ends_fem as fem3d
    import clebsch_dipole_design_workflow as wf
    out = wf.run_workflow(with_fem=True, maxh_air=0.06, maxh_iron=0.03,
                          n_beam=61, n_theta=24)
    sc = out["stage_c"]
    # clean flat-top dipole (x-symmetric).
    # band re-centred 2026-07-11: the CoilBuilder.mirror() straight-heading fix
    # restored the lower coil's full contribution (see test_accel_pole_ends_fem_forward).
    assert 0.10 < abs(sc["bz_body_T"]) < 0.45, sc
    assert sc["bx_over_bz_centre"] < 0.15, sc
    # a sane integrated dipole, longer than the iron by the fringes.
    assert sc["integrated_dipole_bbar1_Tm"] > 0.01, sc
    assert sc["L_eff_m"] > fem3d.L_BEAM, sc
    # the level set in 3-D: body contour = g/2, lifts past the iron end (Maxwellian).
    assert abs(sc["z_pole_body_m"] - fem3d.GAP / 2) < 1e-3, sc
    assert sc["end_contour_lift_m"] > 0.002, sc
    # the integrated transverse spurious is mesh-noise-limited (loose band, honest).
    assert sc["integrated_spurious_rel"] < 0.25, sc


def test_chaplygin_design_sweep_linear_cost():
    """Maximally exploiting nonlinear-as-linear: a saturable-magnet DESIGN MAP over
    (throat width x throat field) computed by ONE linear hodograph quadrature per
    point (mesh-free, milliseconds).  The drive bends UP with saturation for every
    width; the flux-regulator transfer Psi(drive) CLAMPS, and a narrower throat clamps
    at a LOWER flux level (knee ~ Bk*w_throat) -- the throat width is the clamp knob."""
    pytest.importorskip("ngsolve")          # module import pulls ngsolve/netgen
    pytest.importorskip("netgen.occ")
    import chaplygin_design_sweep_2d as ds
    out = ds.run(with_fem=False)
    mp = out["design_map"]
    assert mp["n_points"] == 36, mp                          # the whole map, mesh-free
    assert mp["map_seconds"] < 1.0, mp                       # milliseconds (linear cost)
    assert all(b > 1.5 for b in mp["bend_per_width"]), mp    # drive bends up (saturation)
    # the flux regulator clamps; a narrower throat clamps at a lower flux.
    knees = [c["knee_Psi"] for c in out["transfer"]]         # widths 24, 16, 8 mm
    assert knees[0] > knees[1] > knees[2], knees
    # the clamp knee scales with the throat width (knee ~ Bk * w_throat, Bk = 1 T).
    for c in out["transfer"]:
        assert 0.4 * c["w_throat"] < c["knee_Psi"] < 1.2 * c["w_throat"], c


def test_chaplygin_inverse_design_sizing():
    """INVERSE DESIGN at linear cost: spec -> geometry.  Size the throat so the flux
    regulator CLAMPS at a TARGET flux (the knee), by bisecting the throat depth -- the
    clamp knee is monotone in depth, so a handful of mesh-free 1-shot quadratures (no
    Picard, no mesh) hit the target to machine precision.  This is the engineer's actual
    step (spec -> geometry), not just a forward sweep."""
    pytest.importorskip("ngsolve")
    pytest.importorskip("netgen.occ")
    import chaplygin_design_sweep_2d as ds
    sz = ds.size_for_clamp(12.0e-3)
    assert sz["rel_err"] < 1e-6, sz                      # hits the target clamp flux
    assert sz["sizing_seconds"] < 2.0, sz                # sub-second, mesh-free
    lo, hi = sz["feasible_Psi_range"]
    assert lo < sz["target_clamp_Psi"] < hi, sz          # target inside feasible range
    assert 0.0 < sz["sized_w_throat"] < 0.04, sz         # a physical throat width


@pytest.mark.slow
def test_chaplygin_design_sweep_vs_fem():
    """Validate the LINEAR design sweep against the full NONLINEAR FEM Picard loop: the
    1-shot agrees to ~1-2 % (slenderness-limited), and each FEM point costs ~12 Picard
    iterations -- the per-point cost the linear sweep replaces with one quadrature, so
    the whole nonlinear design map is obtained at linear cost."""
    pytest.importorskip("ngsolve")
    pytest.importorskip("netgen.occ")
    import chaplygin_design_sweep_2d as ds
    out = ds.run(with_fem=True)
    val, cost = out["validation"], out["cost"]
    assert val["max_rel_err"] < 5e-2, val                   # 1-shot agrees with nonlinear FEM
    assert val["mean_picard_iters"] > 3.0, val              # FEM needs a real Picard loop
    # the whole map is one quadrature per point; the equivalent FEM is many solves.
    assert cost["one_shot_solves"] == cost["map_points"], cost
    assert cost["fem_equiv_linear_solves"] > 5 * cost["one_shot_solves"], cost
    # the design loop CLOSES: the inverse-sized design is confirmed by the nonlinear FEM.
    sf = out["sizing_fem"]["rows"][0]
    assert sf["rel_err"] < 5e-2, sf


def test_chaplygin_turning_design_sweep_linear():
    """The design-at-linear-cost exploit one rung up: a TURNING saturable field (hodograph
    image = a 2-D region, not a segment) is ONE LINEAR elliptic hodograph solve per design.
    Sweeping material (mu_r0) and operating depth (q1/q_k), each entry is one direct linear
    solve (machine-zero residual, no Picard); the saturation bend grows; and each back-maps
    single-valued to a realisable physical turning field.  The mu_r=1 Laplace limit
    reproduces the exact harmonic A=ln(q)*theta -- the linear solver is correct."""
    pytest.importorskip("ngsolve")
    pytest.importorskip("netgen.occ")
    import chaplygin_turning_design_sweep_2d as ts
    out = ts.run(with_fem=False)
    sw = out["sweep"]
    assert sw["max_lin_residual"] < 1e-10, sw                 # each IS one direct linear solve
    assert sw["verify_laplace"]["laplace_error"] < 1e-4, sw   # mu_r=1 -> exact harmonic (solver OK)
    mb = [d["bend"] for d in sw["material"]]
    assert mb[0] < mb[1] < mb[2], mb                          # bend grows with material
    db = [d["bend"] for d in sw["depth"]]
    assert db[0] < db[1] < db[2], db                          # bend grows with operating depth
    for d in sw["material"]:
        assert d["closure"] < 0.1, d                          # realisable physical turning field
    assert sw["n_solves"] >= 7, sw


@pytest.mark.slow
def test_chaplygin_turning_design_sweep_cost():
    """The linear-cost win for the turning sweep: each design is ONE direct linear solve,
    where the equivalent PHYSICAL-space nonlinear solve needs a Picard loop -- measured on
    the same Froehlich material via the slender-guide reference (chaplygin_hodograph_2d)."""
    pytest.importorskip("ngsolve")
    pytest.importorskip("netgen.occ")
    import chaplygin_turning_design_sweep_2d as ts
    out = ts.run(with_fem=True)
    cost = out["cost"]
    assert out["picard_reference"]["mean_picard_iters"] > 3.0, out   # physical FEM needs a loop
    assert cost["fem_equiv_linear_solves"] > 5 * cost["designs"], cost


def test_clebsch_dipole_saturation_circuit():
    """Saturation in the dipole, at linear cost: the iron flux RETURN path is a saturable
    Chaplygin guide, so the gap-field operating curve B_gap(NI) is a magnetic-circuit
    1-shot (gap + iron segments incl. a saturable THROAT).  The gap field softens as the
    iron saturates; a thinner iron throat saturates the magnet EARLIER (the saturation
    knee moves to a lower drive).  Pure circuit (no FEM) -- the whole map is milliseconds."""
    import clebsch_dipole_saturation_2d as sat
    out = sat.run(with_fem=False)
    mp = out["design_map"]
    assert mp["n_points"] == 120, mp
    assert mp["map_seconds"] < 1.0, mp                            # milliseconds (linear cost)
    cs = mp["curves"]
    for c in cs:
        assert c["B_gap"][-1] > c["B_gap"][0], c                  # gap field rises with drive
        assert min(c["NI"]) < c["knee_NI"] < max(c["NI"]), c      # a real saturation knee
    # the design knob: a thinner throat saturates EARLIER (lower knee drive + onset field).
    assert cs[0]["knee_NI"] < cs[1]["knee_NI"] < cs[2]["knee_NI"], cs
    assert cs[0]["Bgap_knee_pred"] < cs[1]["Bgap_knee_pred"] < cs[2]["Bgap_knee_pred"], cs


@pytest.mark.slow
def test_clebsch_dipole_saturation_vs_fem():
    """Validate the magnetic-circuit B_gap(NI) against a real 2-D nonlinear FEM (an
    A-formulation Froehlich-iron window-frame electromagnet, under-relaxed Picard).  The
    lumped circuit matches the FEM to ~20% (the lumped-circuit error: gap fringing +
    corner flux crowding), and each FEM point costs ~20 Picard iterations -- the per-point
    cost the circuit replaces with one root-find, so the whole map is at linear cost."""
    pytest.importorskip("ngsolve")
    pytest.importorskip("netgen.occ")
    import clebsch_dipole_saturation_2d as sat
    out = sat.run(with_fem=True)
    val, cost = out["validation"], out["cost"]
    assert val["max_rel_err"] < 0.30, val                        # lumped circuit ~ FEM (~20%)
    assert val["mean_iters"] > 5.0, val                          # FEM needs a Picard loop
    assert cost["fem_equiv_linear_solves"] > 5 * cost["one_shot_solves"], cost


def test_chaplygin_taper_design_sweep():
    """Closing Task 1's free boundary: a TURNING+TAPERING saturable design sweep by the
    von Mises inverse.  A guide that turns AND tapers has a theta-dependent hodograph
    image = a FREE BOUNDARY; the von Mises (Phi, A) change of variables DISSOLVES it onto
    a FIXED rectangle, so each tapered design is the nonlinear inverse (a Newton
    continuation, every step LINEAR, no remesh).  Sweeping the taper: each closes (J->0)
    with a valid (non-folded) map, and the free-boundary measure (theta-drift of the
    hodograph q-extent) GROWS -- constant width = a rectangle image (self-linearising),
    tapering = a theta-dependent image = the free boundary recovered."""
    pytest.importorskip("ngsolve")
    pytest.importorskip("netgen.occ")
    import chaplygin_taper_design_sweep_2d as ts
    out = ts.run()
    sw = out["sweep"]; rows = sw["rows"]
    assert sw["max_J"] < 1e-4, sw                             # each inverse closed (J -> 0)
    assert sw["min_jac"] > 0.0, sw                           # each map valid (no fold)
    fm = [r["free_measure"] for r in rows]
    assert fm[0] < fm[1] < fm[2], fm                         # free boundary grows with taper
    assert rows[0]["free_measure"] < 0.1, rows[0]            # constant width = rectangle image
    assert rows[-1]["free_measure"] > 0.5, rows[-1]          # tapered = free boundary recovered
    for r in rows:
        assert r["turn_deg"] > 30.0, r                       # the field genuinely turns


@pytest.mark.slow
@pytest.mark.filterwarnings("ignore::UserWarning")   # benign CoilBuilder gimbal-lock
def test_clebsch_dipole_saturation_3d_aform():
    """Saturation in a 3-D dipole, done RIGHT: the B-input A-formulation (reduced vector
    potential, B = B_s + curl A_r with B_s the coil Biot-Savart field, nu(|B|)) -- the
    documented CURE for the reduced-Omega ill-conditioning.  It converges at EVERY drive,
    including the low-drive HIGH-mu regime where the reduced-Omega mu(|H|) Picard STALLS;
    and the iron saturates (<mu_r> falls).  Honest: this large-gap dipole is
    gap-reluctance-dominated, so B_gap softens only mildly -- the point is the SOLVER."""
    pytest.importorskip("ngsolve")
    pytest.importorskip("netgen.occ")
    pytest.importorskip("radia")
    import clebsch_dipole_saturation_3d as s3
    out = s3.run(ks=(0.3, 3.0, 30.0), k_compare=0.3)
    # the A-formulation converges at EVERY drive (incl. the low-drive high-mu regime).
    assert out["max_resid"] < 1e-4, out
    assert out["max_iters"] < 30, out
    rows = out["rows"]
    # the iron saturates: mean mu_r falls monotonically with drive ...
    mur = [r["mur_mean"] for r in rows]
    assert mur[0] > mur[1] > mur[2], mur
    # ... while the gap field rises with drive.
    bg = [r["B_gap_T"] for r in rows]
    assert bg[0] < bg[1] < bg[2], bg
    # THE CURE: at the low-drive high-mu point the A-form converges while the
    # reduced-Omega residual remains orders of magnitude larger.
    cure = out["cure"]
    assert cure["aform_final"] < 1e-4, cure
    assert cure["redomega_final"] > 100.0 * cure["aform_final"], cure


def test_clebsch_dipole_saturation_3d_throat_circuit():
    """B(b): a STRONG 3-D B_gap knee, by THROAT flux-concentration -- the magnetic
    circuit design map at linear cost.  A thin iron throat in series with the gap
    carries B_throat = B_gap*(A_gap/A_throat), so it saturates FIRST; when it reaches
    J_sat its reluctance explodes and B_gap clamps near J_sat/(A_gap/A_throat).  The
    operating curve B_gap(NI) is a 1-shot scalar reluctance solve (no mesh): a real,
    strong knee (slope drops >10x across it).  Contrast B(a)'s gap-dominated dipole,
    where iron saturation softens B_gap only ~14%."""
    import clebsch_dipole_saturation_3d_throat as t3
    out = t3.run(with_fem=False)
    c = out["circuit"]
    bg = c["B_gap"]
    assert all(bg[i] < bg[i + 1] for i in range(len(bg) - 1)), c   # rises with drive
    assert min(c["NI"]) < c["knee_NI"] < max(c["NI"]), c           # a real knee in range
    assert c["slope_drop"] > 8.0, c                                # STRONG knee (>8x)
    assert abs(c["clamp_pred"] - out["geometry"]["J_sat"]
               / out["geometry"]["area_ratio"]) < 1e-9, c          # clamp = J_sat/ratio
    # the throat carries the area-ratio-amplified field (the concentration that knees).
    for i in range(len(bg)):
        assert abs(c["B_throat"][i] / bg[i] - out["geometry"]["area_ratio"]) < 1e-6, c


@pytest.mark.slow
def test_clebsch_dipole_saturation_3d_throat_fem():
    """Validate B(b) with the convergent 3-D B-input A-formulation FEM (adaptive
    under-relaxation -- halve the step when the residual rises -- carries the Picard
    THROUGH the steep saturation knee, where a fixed step diverges).  (1) A LINEAR
    solve proves the LINKING coil concentrates flux: B_throat/B_gap exceeds the
    geometric area ratio (the throat funnels flux -- the fix for the failed
    racetrack-over-gap attempts that gave B_throat ~ B_gap, no knee).  (2) The
    nonlinear sweep shows the CHANNELED flux (the throat field, the bottleneck) clamp
    near the iron's saturated carrying capacity as the throat chokes -- a strong
    iron-driven knee.  (The raw gap field also carries the linking coil's local,
    un-saturable Biot-Savart field, so the saturating quantity is B_throat, not the raw
    B_gap.)"""
    pytest.importorskip("ngsolve")
    pytest.importorskip("netgen.occ")
    pytest.importorskip("radia")
    import clebsch_dipole_saturation_3d_throat as t3
    out = t3.run(with_fem=True, fem_NI=(200, 1500, 3000, 6000, 12000, 24000))
    amp = out["linear_amplification"]
    assert amp["ratio"] > out["geometry"]["area_ratio"], amp       # flux concentrates
    assert out["fem_max_resid"] < 1e-3, out                        # A-form converges
    fem = out["fem"]
    bt = [r["B_throat"] for r in fem]
    assert all(bt[i] < bt[i + 1] for i in range(len(bt) - 1)), fem  # rises with drive
    assert bt[2] > out["geometry"]["J_sat"], fem    # throat past J_sat by NI=3000 (early)
    # the throat (bottleneck) field CLAMPS near the iron saturated carrying capacity:
    # an 8x drive (3000 -> 24000) lifts it only mildly -> a strong knee.
    assert bt[-1] < 1.5 * out["geometry"]["J_sat"], fem            # clamped near J_sat
    assert out["fem_throat_slope_drop"] > 20.0, out                # STRONG channeled knee


def test_clebsch_dipole_saturation_3d_throat_inverse_sizing():
    """3-D INVERSE design (spec -> geometry), the 3-D analog of the 2-D
    flux-limiter sizing.  Size the throat thickness so the magnet's SATURATION ONSET
    (the knee drive) hits a target, by the 1-shot circuit -- the knee drive is monotone
    in throat thickness, so a handful of closed-form circuit evals (no mesh) hit the
    target to machine precision; a higher target onset needs a thicker throat."""
    pytest.importorskip("ngsolve")
    pytest.importorskip("netgen.occ")
    import clebsch_dipole_saturation_3d_throat as t3
    sz = t3.size_throat_for_knee(4000.0)
    assert sz["rel_err"] < 1e-6, sz                      # hits the target knee drive
    assert sz["sizing_seconds"] < 1.0, sz                # mesh-free, sub-second
    lo, hi = sz["feasible_NI_range"]
    assert lo < sz["target_knee_NI"] < hi, sz            # target in feasible range
    assert 0.0 < sz["sized_tt"] < t3.T, sz               # throat thinner than the limb
    assert (t3.size_throat_for_knee(2500.0)["sized_tt"]
            < t3.size_throat_for_knee(6000.0)["sized_tt"])   # monotone: higher -> thicker


@pytest.mark.slow
def test_clebsch_dipole_saturation_3d_throat_inverse_fem():
    """Close the 3-D design loop: the circuit-sized throat is verified by the adaptive
    B-input A-formulation FEM at the SIZED geometry.  The throat field crosses J_sat (a
    real saturation knee at the sized throat), and the FEM onset is EARLIER than the
    circuit target by the flux-funneling factor (the lumped-circuit correction -- the
    linking coil funnels more flux than the geometric area ratio) -- reported, not
    hidden."""
    pytest.importorskip("ngsolve")
    pytest.importorskip("netgen.occ")
    pytest.importorskip("radia")
    import clebsch_dipole_saturation_3d_throat as t3
    out = t3.run_inverse_3d(4000.0, with_fem=True)
    assert out["fem_max_resid"] < 1e-3, out              # FEM converges at the sized throat
    assert out["fem_knee_NI"] is not None, out           # B_throat crosses J_sat (a knee)
    assert 1.2 < out["funneling_factor"] < 2.5, out      # the lumped-circuit funneling factor


def test_bidirectional_coordinate_transform_2d():
    """The Tampere bidirectional coordinate transformation, made concrete + unifying the
    lab's 2-D Kelvin and hodograph maps.  Exterior calculus pulls the 2-D magnetostatic
    Dirichlet energy back under ANY smooth map F with the metric weight
    W = |det J| (J^T J)^{-1}: so solving on the DEFORMED physical mesh and solving on the
    simple computational mesh with W are IDENTICAL assemblies (machine precision), for
    conformal AND non-conformal maps.  A 2-D CONFORMAL map gives W = I (weight-free) --
    the reason hodograph_kelvin_2d carries mu'=mu0 with no (R/rho')^2 factor -- while 3-D
    and axisymmetric keep a weight (derived symbolically)."""
    pytest.importorskip("ngsolve")
    pytest.importorskip("netgen")
    sympy = pytest.importorskip("sympy")
    import bidirectional_coordinate_transform_2d as bx
    out = bx.run(order=2, maxh=0.12)
    cases = {c["label"].split()[0]: c for c in out["cases"]}
    for c in out["cases"]:
        # the pullback weight reproduces the deformed-mesh assembly EXACTLY (any map)...
        assert c["mat_rel"] < 1e-12, c
        # ... so the two solves and the exact harmonic field all agree.
        assert c["sol_rel"] < 1e-9, c
        assert c["err_exact"] < 1e-3, c
    conf = next(c for c in out["cases"] if c["label"].startswith("conformal"))
    nonc = next(c for c in out["cases"] if c["label"].startswith("non-conformal"))
    assert conf["W_dev"] < 1e-8, conf      # conformal => W = I (weight-free)
    assert nonc["W_dev"] > 0.1, nonc       # non-conformal => a genuine metric weight
    s = out["symbolic"]
    assert s["conformal_is_identity"] is True, s     # symbolic: 2-D conformal W = I
    assert s["generic_is_identity"] is False, s      # a generic 2-D map is NOT weight-free
    assert s["threeD_weight_free"] is False, s       # 3-D conformal scaling keeps a weight


def test_weakform_pullback_kata():
    """The weak-form-in-forms kata: the 2-D Laplace Dirichlet form
    INT mu dv ^ star du, pulled into the (A, phi) potential chart, gives the
    hodograph weight W = diag(mu, 1/mu) -- the Tampere bidirectional eq (8).
    Symbolic (sympy): both the line-element derivation (the field magnitude q
    cancels) and the conjugate-map pullback for the conformal maps z, z^2, z^3,
    1/z give W = diag(mu, 1/mu) EXACTLY (the conformal factor cancels every
    time -- the q-independence is why the hodograph linearises)."""
    pytest.importorskip("sympy")
    import weakform_pullback_kata as wp
    out = wp.run()
    # line-element derivation: the field magnitude q cancels -> W = diag(mu, 1/mu)
    assert out["line_element"]["q_cancels"] is True, out["line_element"]
    assert out["line_element"]["W_diag"] == ["mu", "1/mu"], out["line_element"]
    # every conformal conjugate map gives the SAME diagonal W = diag(mu, 1/mu)
    assert out["all_diag_mu_invmu"] is True, out
    for c in out["cases"]:
        assert c["is_diag_mu_invmu"] is True, c
        assert c["W_diag"] == ["mu", "1/mu"], c
        assert c["W_offdiag"] == ["0", "0"], c


@pytest.mark.slow
def test_clebsch_pole_shape_optimization_2d():
    """3-D Clebsch pole-face shape OPTIMIZATION: the pole face is a magnetic-scalar
    equipotential (a Clebsch level set), and the 3-D body pole is its extrusion, so
    optimizing the 2-D contour optimizes the 3-D pole.  A SINGLE quadratic shim has one
    knob -> it nulls b3 but leaves b5; a TWO-parameter (quadratic+quartic) Clebsch
    contour, optimized by a 2-D Newton on (b3, b5) = 0, nulls BOTH leading spurious
    harmonics simultaneously.  A genuine multi-parameter shape optimization."""
    pytest.importorskip("ngsolve")
    pytest.importorskip("netgen.occ")
    import clebsch_pole_shape_optimization_2d as po
    out = po.run()
    flat, one, two = out["flat"], out["one_param"], out["two_param"]
    # the flat pole has BOTH spurious harmonics ...
    assert abs(flat["b3"]) > 1e-4 and abs(flat["b5"]) > 5e-5, flat
    # the single shim nulls b3 but CANNOT null b5 (one knob) ...
    assert abs(one["b3"]) < 1e-5, one
    assert abs(one["b5"]) > 5e-5, one
    # the two-parameter optimum nulls BOTH simultaneously.
    assert abs(two["b3"]) < 1e-5, two
    assert abs(two["b5"]) < 1e-5, two
    assert two["spurious"] < flat["spurious"] / 50.0, out   # >=50x cleaner field


def test_scaling_ffag_pole_2d_step1():
    """Scaling-FFAG proton-gantry pole, Step 1 (linear): the field index
    k(r) = d log B_y / d log r is the achromaticity condition, and the
    naive g ~ r^{-k} pole is certified by the A/phi COMPLEMENTARY bracket.

    Locks: (i) the field_index metric is exact on B ~ r^k; (ii) the proton
    70-250 MeV band -> radial aperture ratio ~1.12; (iii) the A-formulation
    and phi-formulation field indices BRACKET (gap tiny -> k well resolved);
    (iv) the naive pole's bulk index sits just under k_design (the 2-D
    fringing deficit that Steps 2-3's reshape closes)."""
    pytest.importorskip("ngsolve")
    pytest.importorskip("netgen.occ")
    import scaling_ffag_pole_2d as sf
    r = sf.run(maxh=0.012)                      # coarser for CI speed
    # (i) the metric is exact: B ~ r^k -> k.
    assert r["analytic_index_err"] < 1e-10, r
    # (ii) proton band -> aperture ratio ~1.12 (k=5, 70-250 MeV).
    rmin, rmax = r["aperture"]
    assert 1.10 < rmax / rmin < 1.14, r
    # (iii) A/phi complementary bracket is tight -> the field index is resolved.
    assert r["bracket_gap_max"] < 1e-3, r
    # (iv) the naive scaling pole's bulk index sits just under k_design=5
    #      (2-D fringing softens it; the certified deficit Steps 2-3 close).
    assert 4.7 < r["k_interior_mid_mean"] < 5.0, r
    assert r["k_design"] == 5.0, r


def test_scaling_ffag_pole_2d_step2_saturation():
    """Step 2 (saturation): a super-ferric iron pole (Froehlich mu(B)) droops the
    field index k(r) at the high-r (high-B) edge as the drive rises -- the
    achromaticity degrades at the high-energy edge of the momentum acceptance
    (the super-ferric operating wall the Step-3 reshape closes).

    Referenced to the lowest (unsaturated) drive, Dk(r) = k - k_ref isolates
    the saturation from the geometric baseline.  Locks: monotone deepening of
    the high-r index loss with drive; the high-r edge droops MORE than the low-r
    edge (the index TILTS); a significant loss once the high-r end is deep in
    saturation."""
    pytest.importorskip("ngsolve")
    pytest.importorskip("netgen.occ")
    import scaling_ffag_pole_2d as sf
    out = sf.run_step2(b_targets=(0.6, 1.4, 2.6), maxh=0.010)   # coarser for CI
    L = out["levels"]
    Bk = out["Bk_iron"]
    # the reference (unsaturated) level has Dk == 0 by construction.
    assert abs(L[0]["dk_hi"]) < 1e-9 and abs(L[0]["dk_tilt"]) < 1e-9, L[0]
    # all solves converged (Picard well inside the cap).
    assert all(x["iters"] < 40 for x in L), L
    # the high-r index loss deepens MONOTONICALLY with drive.
    assert L[0]["dk_hi"] > L[1]["dk_hi"] > L[2]["dk_hi"], [x["dk_hi"] for x in L]
    # at the top drive the high-r end is DEEP in saturation (B >> Bk) ...
    assert L[2]["B_gap_max"] > 2.0 * Bk, L[2]
    # ... and the high-r index has dropped significantly below baseline.
    assert L[2]["dk_hi"] < -0.15, L[2]
    # the saturation TILTS the index: the high-r edge droops more than low-r.
    assert L[2]["dk_tilt"] < -0.05, L[2]
    assert L[2]["dk_hi"] < L[2]["dk_lo"], L[2]      # high-r loss > low-r loss


def test_scaling_ffag_pole_2d_step3_reshape():
    """Step 3 (reshape): at the super-ferric design excitation (with iron
    saturation), a 2-parameter pole reshape (the log-chart gamma, gamma2; the
    single-valued von Mises chart) flattens the SATURATED field index k(r) --
    restoring achromaticity that geometry + saturation broke.  A 2-D Newton on
    (tilt, curvature)=0 nulls both the linear tilt and the bow of k(r).

    Locks: the naive pole's saturated k(r) is clearly non-flat; the reshape
    drives both tilt and curvature to ~0 and shrinks the peak-to-peak field
    index variation several-fold; the reshape is non-trivial (gamma2 != 0)."""
    pytest.importorskip("ngsolve")
    pytest.importorskip("netgen.occ")
    import scaling_ffag_pole_2d as sf
    out = sf.run_step3(B_design=1.8, maxh=0.010)        # coarser for CI
    n, o = out["naive"], out["reshaped"]
    # the naive scaling pole's saturated index is clearly non-flat ...
    assert n["ptp"] > 0.05, n
    # ... the 2-param reshape nulls both the tilt and the curvature ...
    assert abs(o["tilt"]) < 6e-3 and abs(o["curv"]) < 6e-3, o
    # ... shrinking the field-index peak-to-peak several-fold ...
    assert o["ptp"] < 0.025, o
    assert out["ptp_improvement"] > 3.5, out
    # ... by a genuine 2-parameter (non-degenerate) reshape.
    assert abs(o["gamma2"]) > 1.0, o


def test_scaling_ffag_pole_2d_saturated_bracket():
    """Complementary (A vs phi) certification of the SATURATED field index: the
    same nonlinear operating point solved both ways -- phi (Dirichlet on the
    poles) and A (Dirichlet on the flux walls, driven to the phi-solve's median
    flux so both sit at the SAME saturation state).  The nonlinear analogue of
    Step 1's linear bracket (monotone BH => convex energy => the bracket survives
    into saturation): k_phi(r) and k_A(r) converge from discretisation-
    complementary sides, so a TIGHT gap certifies the saturated k(r) is physics,
    not mesh -- for BOTH the naive pole (a droop) and the reshaped pole (flat)."""
    pytest.importorskip("ngsolve")
    pytest.importorskip("netgen.occ")
    import scaling_ffag_pole_2d as sf
    # naive pole: the bracket certifies the saturation droop is real.
    bn = sf.bracket_saturated(B_design=1.8, maxh=0.010)
    assert bn["B_gap_max"] > 2.0, bn                 # genuinely saturated
    assert bn["iters_phi"] < 40 and bn["iters_A"] < 40, bn   # both converged
    assert bn["bracket_gap_max"] < 5e-3, bn          # A and phi agree on k(r)
    assert 4.6 < bn["k_mid_mean"] < 4.9, bn
    # reshaped pole: the bracket certifies the FLATTENED k(r) is real (not mesh).
    br = sf.bracket_saturated(B_design=1.8, gamma=-0.85, gamma2=42.9, maxh=0.010)
    assert br["bracket_gap_max"] < 5e-3, br


def test_scaling_ffag_pole_2d_pullback_solver():
    """Hodograph AS THE SOLVER (not just framing): the linear scaling pole is
    solved on a FIXED computational mesh with the pole shape entering as a
    pullback DEFORMATION (mesh.SetDeformation), so a reshape is a new WEIGHT on
    the same mesh -- Netgen runs ONCE.  This realises the genuine no-remesh win
    the physical-coordinate solves lack.

    Locks: (i) the pullback solve reproduces the physical-remesh field index
    k(r) (the deformation == physical, the lab's verified pullback identity);
    (ii) the whole pole-shape sweep uses a SINGLE mesh generation; (iii) the
    reshape still bites on the fixed mesh (the index tilt moves with gamma)."""
    pytest.importorskip("ngsolve")
    pytest.importorskip("netgen.occ")
    import scaling_ffag_pole_2d as sf
    out = sf.run_pullback()
    # (i) pullback (fixed mesh + deformation) == physical remesh, on k(r).
    assert out["k_def_vs_physical_max"] < 5e-3, out
    assert abs(out["k_def_mean"] - out["k_phys_mean"]) < 5e-3, out
    # (ii) ONE Netgen mesh for every pole shape (the no-remesh win).
    assert out["n_mesh_generations"] == 1, out
    # (iii) the reshape moves the field-index tilt on the SAME mesh
    #       (more negative gamma -> the tilt falls), monotonically.
    tilts = [s["k_tilt"] for s in out["sweep"]]
    assert tilts[0] > tilts[1] > tilts[2], tilts


def test_scaling_ffag_pole_2d_isochronous():
    """ISOCHRONOUS design (Step 4): a DIFFERENT achromaticity -- constant
    revolution TIME, not constant tune.  The isochronous law <B>(r) = B0 gamma(r)
    needs a RISING field index k_iso(r) = (beta gamma)^2 (opposite of the scaling
    k = const).  The high-r (highest-B) edge -- the NONLINEAR END PACK -- must
    deliver the steepest rise AND saturates first, so the linear-theory
    isochronous pole loses isochronism there; the SAME 2-parameter pole reshape
    drives the SATURATED <B>(r) back onto B0 gamma(r), A/phi-certified.

    Locks: (i) k_iso(r) genuinely RISES across the aperture; (ii) the end pack is
    genuinely saturated (B_gap > knee); (iii) saturation breaks the naive iso
    pole's field shape; (iv) the reshape restores it (smaller residual, real
    improvement); (v) the saturated reshaped design is A/phi-bracket certified."""
    pytest.importorskip("ngsolve")
    pytest.importorskip("netgen.occ")
    import scaling_ffag_pole_2d as sf
    out = sf.run_isochronous(maxh=0.012)
    n, o = out["naive"], out["reshaped"]
    # (i) the isochronous index RISES (not the scaling k = const).
    assert out["k_iso_max"] - out["k_iso_min"] > 0.8, out
    assert out["k_iso_min"] > 0.0, out
    # (ii) the end pack genuinely saturates (gap field crosses the iron knee).
    assert n["_s"]["B_gap_max"] > 1.25 > sf.BK_IRON - 0.1, n["_s"]["B_gap_max"]
    # (iii) saturation breaks the naive (linear-theory) isochronous field shape.
    assert n["iso_resid"] > 0.012, n
    # (iv) the 2-parameter reshape restores isochronism into saturation.
    assert o["iso_resid"] < 0.013, o
    assert out["iso_improvement"] > 2.0, out
    # (v) the saturated reshaped <B>(r) is A/phi-bracket certified.
    rmin_i, rmax_i = out["aperture"]
    bk = sf.bracket_saturated(B_design=out["B_design"], k=out["k_iso0"],
                              gamma=o["gamma"], gamma2=o["gamma2"],
                              r_min=rmin_i, r_max=rmax_i, maxh=0.012)
    assert bk["bracket_gap_max"] < 5e-3, bk


@pytest.mark.filterwarnings("ignore:Gimbal lock detected:UserWarning")
def test_leaf_coupling_perturbation_3d():
    """Foliate-and-perturb diagnostic for a straight dipole: the 3-D magnet is
    sliced into 2-D (x,z) LEAVES along the beam (y).  For a constant-gap magnet
    the BODY slice IS the 2-D infinite-long leaf, so delta(y) = ||B_perp(.,y) -
    B_perp(.,body)|| is the 0th-order leaf-stacking error and the fringe excess
    (L_eff - L_iron)/L_iron is the 1st-order (inter-leaf) correction.

    Locks the SCALING -- the headline result: the leaf coupling decays as
    ~ gap/L (a log-log slope near -1), so a COMPACT magnet (L/gap ~ 2) is
    strongly NON-perturbative and the foliate-and-perturb scheme lands only for
    LONG (L/gap >> 1) dipoles.  Two-point sweep (L = 80, 200 mm; gap 40 mm =>
    L/gap = 2, 5) to keep the 3-D solve cost bounded; the 4-point scaling is in
    the committed leaf_coupling_perturbation_3d_sweep.json."""
    pytest.importorskip("ngsolve")
    pytest.importorskip("netgen.occ")
    pytest.importorskip("radia")
    import leaf_coupling_perturbation_3d as lc
    sw = lc.aspect_sweep(Ls=(0.08, 0.20))
    fr = sw["fringe_excess"]
    # (i) the leaf coupling DECREASES with aspect ratio (longer magnet = more 2-D).
    assert sw["monotone_decay"], fr
    assert fr[0] > fr[1], fr
    # (ii) the compact magnet (L/gap=2) is strongly NON-perturbative (>100% fringe).
    # band re-centred 2026-07-11: the CoilBuilder.mirror() straight-heading fix
    # restored the symmetric coil pair (CI mesh measures fr = [1.084, 0.385]).
    assert fr[0] > 1.0, fr
    assert fr[1] < 1.1, fr
    # (iii) the coupling scales as ~ gap/L (log-log slope near -1).
    assert -1.5 < sw["fringe_scaling_exponent"] < -0.6, sw["fringe_scaling_exponent"]
    # (iv) the ENDS are genuinely 3-D while the body is roughly 2-D (compact case).
    r0 = sw["rows"][0]
    assert r0["delta_farend_max"] > 0.3, r0["delta_farend_max"]
    assert r0["delta_body_max"] < 0.15, r0["delta_body_max"]


def test_ffag_sector_two_plane():
    """The two-plane -> 3-D method on the FFAG scaling sector (rung 1, ngsolve
    only -- no radia).  Plane A (r,z) = the scaling field index; Plane B (s,z) =
    the sector ENDS.  Locks: Plane A recovers k ~ 5 with a tight A/phi bracket;
    Plane B's sector ends add ~0.75 g each (L_eff = L_sector + ~1.5 g) so the
    fringe excess falls as ~ gap/L (the leaf-coupling law on the azimuthal
    plane, slope ~ -1)."""
    pytest.importorskip("ngsolve")
    pytest.importorskip("netgen.occ")
    import ffag_sector_two_plane as fs
    d = fs.design_two_plane(dtheta=0.30)
    A, C = d["plane_A"], d["compose"]
    # Plane A: the scaling index is recovered near the design (the naive-pole
    # droop), and the A/phi bracket is tight (the index is physics, not mesh).
    assert 4.7 < A["k_interior_mean"] < 5.0, A
    assert A["k_interior_dev_from_design"] < 0.30, A
    assert A["bracket_gap_max"] < 1e-5, A
    # Plane B compose: gap at r0 is g0; the aspect is L_sector / g(r0).
    assert abs(C["g_r0"] - fs.G0) < 1e-9, C
    assert abs(C["aspect_L_over_g"] - 3.0) < 1e-6, C            # dtheta 0.3, r0 1, g 0.1
    # each sector end adds ~0.75 g -> L_eff = L_sector + ~1.5 g -> ~+50% at L/g=3.
    assert 0.40 < C["fringe_excess"] < 0.60, C
    # the AZIMUTHAL leaf coupling falls as ~ gap/L (log-log slope near -1).
    sw = fs.aspect_sweep(dthetas=(0.20, 0.35, 0.60, 1.00))
    assert sw["monotone_decay"], sw["rows"]
    assert -1.15 < sw["fringe_vs_aspect_slope"] < -0.80, sw["fringe_vs_aspect_slope"]
    fr = [row["fringe_excess"] for row in sw["rows"]]
    assert fr[0] > fr[-1], fr                                   # compact -> more fringe
    assert fr[0] > 0.5, fr                                      # L/g=2 strongly non-perturbative


def test_ffag_sector_two_plane_rung2_3d():
    """Rung 2: the 3-D REFLECTION.  Revolve the (r,z) scaling gap profile around
    the sector arc into a 3-D iron pole and forward-solve (iron-pole equipotential
    drive).  The orbit must see B_z(r) ~ r^k -- the swept g(r) ~ r^(-k) pole
    reproduces the designed field index in full 3-D.  Cross-checks Plane B's
    azimuthal end (L_eff > L_sector).  ngsolve only."""
    pytest.importorskip("ngsolve")
    pytest.importorskip("netgen.occ")
    import ffag_sector_two_plane as fs
    r2 = fs.solve_sector_field_index(dtheta=0.30)
    # the field index is recovered near the design (the naive-pole droop + mesh
    # scatter); the swept-gap pole gives B_z(r) ~ r^k along the 3-D orbit.
    assert 4.5 < r2["k_mean"] < 5.2, r2["k_mean"]
    assert r2["k_min"] > 3.5 and r2["k_max"] < 6.6, (r2["k_min"], r2["k_max"])
    # the mmf calibration lands the body field near B_design (1 T).
    assert 0.8 < abs(r2["Bz_body_T"]) < 1.2, r2["Bz_body_T"]
    # the azimuthal sector ends ADD effective length (the fringe; positive excess,
    # the same non-perturbative regime as Plane B at L/g=3).
    assert r2["L_eff_arc"] > r2["L_sector"], (r2["L_eff_arc"], r2["L_sector"])
    excess = (r2["L_eff_arc"] - r2["L_sector"]) / r2["L_sector"]
    assert 0.20 < excess < 0.70, excess
    assert r2["ne"] > 3000, r2["ne"]


def test_scaling_ffag_sector_saturation():
    """The scaling-FFAG SECTOR body driven into SATURATION: the azimuthal (s,z) end
    solve made NONLINEAR (Froehlich mu_r(|B|)).  At the high-r aperture edge (smallest
    gap, highest B) the iron SATURATES hard (its <mu_r> collapses by ~3x), yet the
    azimuthal effective length L_eff is ROBUST (drift < 2 %) -- the sector end is
    gap-reluctance-dominated (the same honest scope as clebsch_dipole_saturation_3d).
    This contrasts with the RADIAL field index k(r), which IS fragile under the same
    high-r saturation (it droops -- golden-locked in test_scaling_ffag_pole_2d_step2_
    saturation): the two sector planes respond OPPOSITELY to saturation.  ngsolve
    only; the azimuthal solve here, the radial droop reused/locked separately."""
    pytest.importorskip("ngsolve")
    pytest.importorskip("netgen.occ")
    import scaling_ffag_sector_saturation as ss
    d = ss.sector_saturation(dtheta=0.30)

    hi = d["radii"]["high_r_edge"]
    lo = d["radii"]["low_r_body"]
    # the high-r edge iron SATURATES hard (its <mu_r> collapses below half).
    assert d["high_r_iron_saturates"] is True, d
    assert d["high_r_mur_collapse_factor"] < 0.5, d           # <mu_r> falls > 2x
    assert hi["mur_mean_linear"] > 800, hi                    # high before saturation
    assert hi["mur_mean_saturated"] < 1000, hi                # collapsed after
    assert hi["B_local_saturated_T"] > d["B_K_iron_T"], hi    # above the iron knee

    # YET the azimuthal L_eff is ROBUST (gap-reluctance-dominated): drift < 2 %.
    assert d["L_eff_robust_under_saturation"] is True, d
    assert abs(d["high_r_L_eff_drift_rel"]) < 0.02, d
    assert abs(lo["L_eff_drift_rel"]) < 0.02, lo
    # the fringe is ~one gap at both radii, and stable under saturation.
    assert 1.0 < hi["fringe_per_gap_saturated"] < 2.5, hi
    assert d["fringe_per_gap_stable"] is True, d
    """The beam-referenced equipotential surface as the design primitive + the
    TWIST (the curved-orbit / combined-function axis).  The quad pole = the
    hyperbola equipotential (xy = r0^2/2); a 2-D Laplace solve recovers a clean
    quad, and rotating the pole by phi rotates the recovered orientation by
    exactly phi (the n-fold law: surface twist phi <=> multipole phase 2 phi).
    ngsolve only."""
    pytest.importorskip("ngsolve")
    pytest.importorskip("netgen.occ")
    import twisting_quadrupole_pole as tq
    base = tq.solve_quad(0.0)
    # a clean quad: skew ~0, forbidden harmonics at the floor, the leading
    # allowed spurious the finite-pole 12-pole b_6.
    assert abs(base["a2"]) / base["main"] < 1e-3, base
    assert base["forbidden_max_rel"] < 1e-3, base
    assert 1e-3 < base["b6_rel"] < 2e-2, base
    # the TWIST: recovered pole orientation tracks the prescribed phi (slope 1).
    sw = tq.twist_sweep(phis_deg=(0.0, 20.0, 40.0, 60.0))
    assert abs(sw["tracking_slope"] - 1.0) < 0.05, sw["tracking_slope"]
    assert sw["tracking_err_deg"] < 1.5, sw["tracking_err_deg"]
    # the finite-pole spurious b_6 is rotation-INVARIANT (the twist is clean).
    b6 = [r["b6_rel"] for r in sw["rows"]]
    assert max(b6) - min(b6) < 5e-4, b6


def test_combined_function_frenet_sweep():
    """The confluence (rung 1-2 + rung 3): a COMBINED-FUNCTION magnet (dipole +
    quad gradient in ONE cross-section) swept along its CURVED orbit.  In the
    Frenet frame the cross-section is fixed; the Frenet rotation theta(s) twists
    the lab pole, and the n-fold law gives dipole phase theta, quad phase 2 theta
    (so both orientations roll with the frame, the phase CHANGE ratio is 2).
    ngsolve only."""
    pytest.importorskip("ngsolve")
    pytest.importorskip("netgen.occ")
    import combined_function_frenet_sweep as cf
    base = cf.solve_combined(roll_deg=0.0)
    # the combined-function cross-section: a dipole AND a real gradient (quad).
    assert base["b1"] > 1.0, base
    assert 0.02 < base["b2_rel"] < 0.12, base["b2_rel"]        # ~6% gradient
    assert base["b3_rel"] < 0.02, base["b3_rel"]               # small sextupole
    # the Frenet sweep: BOTH harmonics roll with the frame (slope 1)...
    sw = cf.frenet_sweep(rolls_deg=(0.0, 15.0, 30.0, 45.0))
    assert abs(sw["slope_dipole"] - 1.0) < 0.03, sw["slope_dipole"]
    assert abs(sw["slope_quad"] - 1.0) < 0.03, sw["slope_quad"]
    assert sw["track_err_dipole_deg"] < 1.0, sw["track_err_dipole_deg"]
    assert sw["track_err_quad_deg"] < 1.0, sw["track_err_quad_deg"]
    # ...and the n-fold law: the quad phase CHANGE is 2x the dipole's.
    assert abs(sw["phase_ratio_n2_over_n1"] - 2.0) < 0.05, sw["phase_ratio_n2_over_n1"]


def test_twist_rate_leaf_coupling():
    """The fast-twist leaf coupling: when does the per-station 2-D twist design
    break?  The exact helical multipole (Phi = I_n(n k r) sin n(theta - k s))
    deviates from the 2-D stack as eps ~ (ka)^2 (transverse, 2nd order) with a
    longitudinal B_s ~ ka (1st order); the per-station 2-D holds for
    pitch/aperture >> 1 -- the twist analogue of rung-1's L/gap ~ 40.  scipy
    only (analytic, no FEM)."""
    pytest.importorskip("scipy")
    import twist_rate_leaf_coupling as tw
    sw = tw.twist_sweep(n=2)
    # the transverse focusing error is 2nd order in ka; the longitudinal field 1st.
    assert abs(sw["eps_slope"] - 2.0) < 0.15, sw["eps_slope"]
    assert abs(sw["bs_slope"] - 1.0) < 0.15, sw["bs_slope"]
    # monotone growth with the twist-per-aperture.
    eps = sw["eps_transverse"]
    assert all(eps[i] < eps[i + 1] for i in range(len(eps) - 1)), eps
    # the threshold: per-station 2-D good only for pitch/aperture of order tens.
    assert 30.0 < sw["pitch_over_aperture_star"] < 70.0, sw["pitch_over_aperture_star"]
    assert 0.08 < sw["ka_star"] < 0.20, sw["ka_star"]


def test_endpack_two_plane():
    """The END PACK in two planes -> 3-D.  Design the magnet END in the x-y
    cross-section (the transverse multipole + the shim that zeroes b_3) AND the
    s-y longitudinal plane (a standalone 2-D Laplace fringe -> the Rogowski end
    chamfer + L_eff), then REFLECT into one 3-D pole (equipotential-pole drive,
    pure Laplace -- no coil) and verify.  Locks: Plane-1 the flat-pole droop +
    the shim; Plane-2 L_eff excess ~+26%; the 3-D reflection's chamfer-depth
    sweep drives the pole-tip corner over-field through zero; the cheap 2-D s-y
    chamfer SHAPE predicts the 3-D end equipotential to a few %.  ngsolve only."""
    pytest.importorskip("ngsolve")
    pytest.importorskip("netgen.occ")
    import endpack_two_plane as ep
    d = ep.design_two_plane(fast=True)

    # Plane 1 (x-y): the finite flat pole droops (b_3 < 0), the shim zeroes it.
    p1 = d["plane1_xy"]
    assert -6e-5 < p1["b3_over_b1_flat_body"] < -1e-5, p1
    assert 2e-4 < p1["shim_delta_opt_m"] < 7e-4, p1               # ~0.4 mm concavity
    assert p1["spurious_at_shim_opt"] < 1e-3, p1                  # residual quality at b_3=0

    # Plane 2 (s-y): a standalone 2-D design -> a real end fringe (L_eff > L).
    p2 = d["plane2_sy"]
    assert 0.15 < p2["L_eff_excess_2d"] < 0.40, p2               # each end ~0.75 g
    assert p2["end_lift_m"] > 0.005, p2                          # a real Rogowski bow-out

    # Reflection (3-D): the hard-cut pole tip OVER-fields (corner enhancement),
    # and the chamfer-depth sweep drives it through 1 (zero over-field).
    r3 = d["reflect_3d"]
    assert 1.05 < r3["flat_tip_enhancement"] < 1.25, r3          # +5..25% corner over-field
    tip = [s["tip_enhancement"] for s in r3["depth_sweep"]]
    assert all(tip[i] > tip[i + 1] for i in range(len(tip) - 1)), tip   # monotone down
    assert 0.03 < r3["designed_depth_frac_zero"] < 0.20, r3      # a few-mm designed taper
    assert r3["integrated_spurious_flat"] < 1e-2, r3            # clean integrated dipole
    assert r3["ne"] > 5000, r3

    # the transverse b_3,5 is a body/cross-section (Plane-1) lever -- the END
    # shape barely moves it (both small, same order).
    tl = d["transverse_lever_consistency"]
    assert tl["3d_integrated_spurious_flat"] < 1e-2, tl

    # CROSS-CHECK: the cheap 2-D s-y chamfer SHAPE predicts the 3-D end
    # equipotential bow-out (both normalized) to a few percent rms.
    assert d["crosscheck_2d_vs_3d_contour_rms_rel"] < 0.20, d


def test_endpack_spectrometer_saturation():
    """The SPECTROMETER end pack, NONLINEAR: the pole-tip corner is a saturable
    throat.  The linear corner concentration kappa = tip_enhancement (~1.13) means
    the corner reaches the iron knee FIRST -- it saturates at B_gap = B_K/kappa
    (~1.33 T, ~12% BELOW the bulk knee B_K=1.5 T), so the EFB / edge focusing
    drifts before the bulk saturates.  The Rogowski chamfer is the corner-throat
    width knob (kappa -> knee = B_K/kappa); the SAME chamfer that zeroes the linear
    over-field clears the premature corner saturation.  The whole nonlinear map is
    the linear equipotential sweep + a Froehlich-BH overlay (Chaplygin
    'nonlinear-done-linearly' on the END corner).  ngsolve only (the design map; the
    A-formulation FEM validation is gated behind --fem, not run here)."""
    pytest.importorskip("ngsolve")
    pytest.importorskip("netgen.occ")
    import endpack_spectrometer_saturation as es
    d = es.design(B_op=1.45, fast=True)

    # the FLAT corner concentrates flux and saturates BEFORE the bulk iron.
    assert 1.05 < d["flat_corner_kappa"] < 1.25, d
    assert 1.25 < d["flat_corner_knee_Bgap_T"] < 1.45, d           # ~1.33 T
    assert d["flat_corner_knee_Bgap_T"] < d["B_K_T"], d           # below the bulk knee
    assert 0.05 < d["corner_premature_fraction"] < 0.20, d        # ~12% early
    assert d["flat_corner_saturates_below_Bop"] is True, d        # 1.33 < 1.45

    # the chamfer raises the corner knee (kappa decreases monotonically -> knee up).
    knee = [r["corner_knee_Bgap_T"] for r in d["sweep"]]
    assert all(knee[i] < knee[i + 1] for i in range(len(knee) - 1)), knee
    kap = [r["kappa"] for r in d["sweep"]]
    assert all(kap[i] > kap[i + 1] for i in range(len(kap) - 1)), kap

    # a finite chamfer clears the operating field; the linear cosmetic optimum
    # (kappa=1) is the SAME lever, with a hard saturation justification.
    assert 0.0005 < d["depth_required_for_Bop_m"] < 0.005, d      # ~1-2 mm
    assert d["depth_linear_cosmetic_m"] > 0.0, d
    assert d["n_linear_solves"] >= 4, d


def test_endpack_cobake():
    """The completion of endpack_two_plane: BOTH the x-y shim (delta) AND the s-y
    Rogowski chamfer (ghat) baked into ONE 3-D pole face z(x,s)=g/2-delta(x/w)^2+
    lift(s).  The CO-BAKED (both) pole achieves a clean integrated transverse b_3,5
    AND a rounded pole-tip corner at once -- the two cleanly-separated two-plane
    levers composed in 3-D.  (The per-lever causation is golden-locked separately;
    the delta-shim x-prism staircase makes the no-shim cases mesh coarser, so this
    locks the WELL-RESOLVED both pole + the robust per-lever directions, not the
    coarse-baseline absolute numbers.)  ngsolve only."""
    pytest.importorskip("ngsolve")
    pytest.importorskip("netgen.occ")
    import endpack_cobake as cb
    d = cb.cobake_design(fast=True)

    # the headline: the co-baked (both) pole -- clean transverse AND rounded corner.
    assert d["both_clean_transverse_rel"] < 1.5e-3, d            # b_3,5 ~ 0.07%
    assert 0.88 < d["both_corner_tip"] < 1.12, d                 # rounded near the body
    # both two-plane levers act (large, robust to the staircase mesh):
    assert d["chamfer_rounds_corner"] is True, d                 # s-y chamfer lowers the tip
    assert d["shim_cleans_transverse"] is True, d                # x-y shim lowers b_3,5
    # the chamfer-only corner is rounded below the flat-cut corner, below ~1.0:
    assert d["cases"]["chamfer_only"]["tip_enhancement"] < 1.0, d
    assert d["cases"]["both"]["tip_enhancement"] < d["cases"]["shim_only"]["tip_enhancement"], d
    assert 2e-4 < d["shim_delta_m"] < 7e-4, d                    # ~0.4 mm shim


def test_endpack_cobake_loft(monkeypatch):
    """The PRECISION construction of the co-bake: the pole gap face
    z(x,s)=g/2-delta(x/w)^2+lift(s) built as a SMOOTH OCC ThruSections loft
    through per-x-station cross-section wires, NOT the x-prism staircase of
    endpack_cobake.  The headline is MESH CONSISTENCY: the smooth loft meshes the
    baseline (delta=0) and the shim (delta>0) cases at the SAME density
    (ne(shim)/ne(baseline) ~ 1), whereas the staircase merges the delta=0 slabs
    (coarse) and steps the delta>0 slabs (fine) -> a large ratio.  The loft thus
    RESOLVES the documented staircase artifact, so the co-baked pole's transverse
    b_3,5 + corner are a precision claim.  Both two-plane levers still act on the
    consistent mesh: the chamfer rounds the corner, the shim removes the transverse
    content the chamfer introduces (both < chamfer_only) and returns the
    transverse content to the baseline mesh-noise floor.  ngsolve only."""
    pytest.importorskip("ngsolve")
    pytest.importorskip("netgen.occ")
    import endpack_cobake_loft as cl
    build_mesh = cl.build_cobake_loft

    def build_full_resolution_mesh(*args, **kwargs):
        # Use the full-mode loft mesh size. This does not establish mesh convergence.
        kwargs["maxh_air"] = 0.04
        return build_mesh(*args, **kwargs)

    monkeypatch.setattr(cl, "build_cobake_loft", build_full_resolution_mesh)
    d = cl.cobake_loft_design(fast=True, with_staircase=True)

    # the headline: the smooth loft meshes shim & baseline at the SAME density,
    # the staircase does NOT -> the loft is more consistent (resolves the artifact).
    assert 0.5 < d["loft_ne_ratio_shim_over_baseline"] < 2.0, d   # ~1 (smooth face)
    assert d["staircase"]["ne_ratio_shim_over_baseline"] > 5.0, d  # staircase blow-up
    assert d["loft_more_consistent_than_staircase"] is True, d

    # the co-baked (both) pole on the consistent mesh: clean transverse AND rounded.
    assert d["both_clean_transverse_rel"] < 1.0e-2, d            # b_3,5 ~ 0.5%
    assert 0.88 < d["both_corner_tip"] < 1.12, d                 # rounded near the body

    # both two-plane levers act (robust, large effects on the consistent mesh):
    assert d["chamfer_rounds_corner"] is True, d                 # s-y chamfer lowers the tip
    assert d["shim_cleans_chamfer_transverse"] is True, d        # shim removes chamfer's b_3,5
    assert d["cases"]["both"]["integrated_spurious_rel"] < d["cases"]["shim_only"]["integrated_spurious_rel"], d
    assert d["cases"]["both"]["integrated_spurious_rel"] <= 1.2 * d["cases"]["baseline"]["integrated_spurious_rel"], d
    assert d["cases"]["chamfer_only"]["tip_enhancement"] < 1.0, d
    assert d["cases"]["both"]["tip_enhancement"] < d["cases"]["shim_only"]["tip_enhancement"], d
    assert 2e-4 < d["shim_delta_m"] < 7e-4, d                    # ~0.4 mm shim
    assert d["n_station"] >= 5, d
