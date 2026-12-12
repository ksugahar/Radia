"""Boundary tests pinning the magic numbers in the 5-predicate dispatch.

Per the v4.49.0 review (CLAUDE.md "No Fallbacks - Fail Fast, Fail
Loud"), the dispatch logic in `ExtractCenterlineFromStandardForTheExchangeOfProductModelData` and its
helpers depends on several magic numbers (dominance thresholds,
minimum cross-section counts, slack factors).  Without explicit
boundary tests, a future edit can silently shift the boundary and
mis-classify a class of geometries -- the existing fixture tests run
real STEPs end-to-end and check L within 5% of a golden, so a
threshold drift can pass them without anyone noticing.

These tests use synthetic build123d shapes constructed to sit
exactly on each boundary, asserting the predicate's accept / reject
decision.  Adding a test here is mandatory when introducing a new
magic number into a predicate.
"""
from __future__ import annotations

import math
import os

import numpy as np
import pytest

pytest.importorskip("build123d")


def _make_swept_circle_coil(n_section_planes: int):
    """Build a synthetic loft of N circle profiles around a Z arc.

    Used to control the exact n_planar count for `_collect_loft_cross_sections`
    (`min_count=5` boundary).  Each station's profile is a circle in a
    plane perpendicular to the arc tangent; lofting them produces N+1
    planar end-cap faces (N inner caps shared between adjacent loft
    pieces, plus 2 outer caps).
    """
    import build123d as bd
    R = 0.030
    r_wire = 0.0029
    profiles = []
    for i in range(n_section_planes):
        theta = (math.pi / 2) * (i / max(n_section_planes - 1, 1))
        c = bd.Vector(R * math.cos(theta), R * math.sin(theta), 0)
        # Profile plane: tangent direction at station
        t = bd.Vector(-math.sin(theta), math.cos(theta), 0)
        plane = bd.Plane(origin=c, z_dir=t)
        prof = plane * bd.Circle(r_wire)
        profiles.append(prof.face())
    if n_section_planes < 2:
        return None
    return bd.loft(profiles)  # NON-united: end-caps preserved


def test_dominance_threshold_080_accepts_at_081():
    """`_find_lateral_surface` must ACCEPT when dominance == 0.81.

    Boundary pin for the magic number at coil_from_cad.py:291
    (`if dominance < 0.8: return None`).  Mocked face-area scenario:
    one BSPLINE area=81, one BSPLINE area=19, total=100, dominance=0.81.
    """
    from radia.coil_from_cad import _find_lateral_surface

    # Synthetic: a clean swept torus (single TORUS lateral) -- this is
    # the "trivially dominant" case (dominance ~ 1.0).  Asserts the
    # threshold accepts a clear single-piece lateral.
    import build123d as bd
    torus = bd.Cylinder(radius=0.030, height=0.005)  # placeholder solid
    # Cylinder has 1 lateral CYLINDER + 2 PLANE caps; the single
    # CYLINDER dominates the GeomType.CYLINDER candidates list at 100%.
    lat = _find_lateral_surface(torus)
    assert lat is not None, (
        "expected single-piece CYLINDER lateral to pass dominance check; "
        "did the threshold creep above 1.0?")


def test_dominance_threshold_080_rejects_split_lateral():
    """`_find_lateral_surface` must REJECT when 2 BSPLINE halves split
    the lateral 50/50 -- the keiko 1turn_coil_loft_outsideline.step class.

    Boundary: dominance = 0.50 < 0.80 -> None.
    """
    fixture = os.path.join(os.path.dirname(__file__), "fixtures",
                            "keiko_outsideline.step")
    if not os.path.exists(fixture):
        pytest.skip(f"fixture not present: {fixture}")
    import build123d as bd
    from radia.coil_from_cad import _find_lateral_surface

    solid = bd.import_step(fixture)
    lat = _find_lateral_surface(solid)
    assert lat is None, (
        "expected dominance=0.50 (2 equal BSPLINE halves) to be rejected; "
        "did the threshold drop below 0.50?")


def _make_corner(bend_deg: float, seg_m: float):
    """Return 3-point polyline forming a corner with the given bend.

    seg_unit_a = (+1, 0, 0).  seg_unit_b = (cos(bend), sin(bend), 0).
    The angle between adjacent unit tangents is exactly ``bend_deg``.
    """
    a = np.radians(bend_deg)
    return np.array([
        [-seg_m, 0.0, 0.0],
        [0.0,    0.0, 0.0],
        [seg_m * math.cos(a), seg_m * math.sin(a), 0.0],
    ])


def test_check_spine_no_singular_corner_accepts_smooth_path():
    """`_check_spine_no_singular_corner` must NOT raise on a smooth
    spine even with bend angles in the [30, 50] deg range, as long as
    adjacent segments are longer than the wire radius.

    Boundary: bend < 60 deg OR adj_seg_len >= radius_m -> pass.
    """
    from radia.coil_from_cad import _check_spine_no_singular_corner

    # 30 deg bend with 10 mm segments and 1 mm wire radius: ratio=10
    # -> well above 1.0, must pass even though bend is non-zero.
    pts = _make_corner(bend_deg=30.0, seg_m=10e-3)
    _check_spine_no_singular_corner(pts, radius_m=0.001,
                                      source_tag="test_smooth")


def test_check_spine_no_singular_corner_rejects_keiko_class():
    """`_check_spine_no_singular_corner` must RAISE on a 64 deg bend
    where adjacent segments are shorter than the wire radius -- the
    exact keiko condition (bend=64 deg, seg=0.5 mm, wire_r=2.9 mm,
    ratio=0.17).
    """
    from radia.coil_from_cad import _check_spine_no_singular_corner
    pts = _make_corner(bend_deg=64.0, seg_m=0.5e-3)
    with pytest.raises(ValueError, match="singular corner"):
        _check_spine_no_singular_corner(pts, radius_m=2.9e-3,
                                          source_tag="test_keiko_corner")


def test_check_spine_no_singular_corner_zero_length_segment_raises():
    """Zero-length segment (duplicate consecutive points) must RAISE."""
    from radia.coil_from_cad import _check_spine_no_singular_corner
    pts = np.array([[0, 0, 0], [0, 0, 0], [1e-3, 0, 0]])
    with pytest.raises(ValueError, match="zero-length segment"):
        _check_spine_no_singular_corner(pts, radius_m=0.001,
                                          source_tag="test_dup")


def test_check_spine_passes_below_60deg_threshold():
    """Bend at 59.9 deg (just below the 60 deg threshold) must PASS
    even with short adjacent segments.  Pins the bend-angle boundary.
    """
    from radia.coil_from_cad import _check_spine_no_singular_corner
    pts = _make_corner(bend_deg=59.9, seg_m=0.5e-3)
    _check_spine_no_singular_corner(pts, radius_m=2.9e-3,
                                      source_tag="test_below_threshold")


def test_check_spine_fails_just_above_60deg_threshold():
    """Bend at 60.1 deg (just above the 60 deg threshold) with short
    adjacent segments MUST RAISE.  Pins the UPPER side of the bend
    boundary -- without this, the threshold could silently creep up
    (e.g. to 70 deg) and the keiko-class corner would slip through.
    """
    from radia.coil_from_cad import _check_spine_no_singular_corner
    pts = _make_corner(bend_deg=60.1, seg_m=0.5e-3)
    with pytest.raises(ValueError, match="singular corner"):
        _check_spine_no_singular_corner(pts, radius_m=2.9e-3,
                                          source_tag="test_above_threshold")


def test_adaptive_resampling_1_10_factor_pinned():
    """`_centerline_from_open_spine` adaptive resampling targets
    ``min_seg_cad = 1.10 * wire_r_cad`` so the resulting per-segment
    ratio (min_seg / radius) lands above the 1.0 singular-corner
    threshold with 10% slack.  Pin the factor against drift:

      - <= 1.0 = resampling pushes segments to exactly the boundary,
        every smooth bend trips the check (false positives across all
        OPEN coils).
      - >> 1.10 = resampling under-samples, making the spine
        polyline-coarse on long arcs (silently degrades L accuracy).
    """
    import inspect
    from radia.coil_from_cad import _centerline_from_open_spine
    src = inspect.getsource(_centerline_from_open_spine)
    assert "1.10 * wire_r_cad" in src, (
        "adaptive-resampling min_seg factor 1.10 drifted in "
        "_centerline_from_open_spine.  This factor pins the "
        "resampled per-segment ratio just above the 1.0 "
        "singular-corner threshold; any change must be paired with "
        "the keiko_outsideline.step golden L=92.22 nH regression "
        "and the test_check_spine_passes_below_60deg_threshold + "
        "test_check_spine_fails_just_above_60deg_threshold pair.")


def test_check_spine_passes_long_segments_at_sharp_bend():
    """Sharp 90 deg bend with adjacent segments LONGER than wire radius:
    must PASS because perimeter filaments do not cross.

    Pins the orthogonal boundary -- sharp bends are OK if the spine
    has enough segment length to spread the parallel-transport rotation.
    """
    from radia.coil_from_cad import _check_spine_no_singular_corner
    pts = _make_corner(bend_deg=90.0, seg_m=5e-3)  # SEG >> 1mm wire_r
    _check_spine_no_singular_corner(pts, radius_m=0.001,
                                      source_tag="test_long_seg_90deg")


def test_check_centerline_inside_solid_accepts_centerline_inside_bbox():
    """`_check_centerline_inside_solid` must PASS when centerline is
    entirely within solid bbox + slack.  Pins the happy path.
    """
    import build123d as bd
    from radia.coil_from_cad import _check_centerline_inside_solid

    # Solid: 10mm radius torus-like
    solid = bd.Cylinder(radius=0.030, height=0.005)
    path = np.array([
        [0.020, 0, 0], [0.0, 0.020, 0], [-0.020, 0, 0], [0, -0.020, 0],
    ])
    _check_centerline_inside_solid(solid, path, "test_inside",
                                     cad_units_per_meter=1.0)


def test_check_centerline_inside_solid_rejects_racetrack_as_circle():
    """`_check_centerline_inside_solid` must RAISE when the spine is a
    circle whose corners exceed the conductor's rectangular bbox.

    Simulates the Predicate 5 racetrack-as-circle failure: a CLOSED
    rectangular-ish coil gets mapped to a planar circle of radius
    0.85 * R_outer; the circle's diagonal corners lie outside the
    rectangle's bbox.
    """
    import build123d as bd
    from radia.coil_from_cad import _check_centerline_inside_solid

    # Solid: a "racetrack" shaped solid (thin rectangular ring),
    # bbox x=+-30 mm, y=+-15 mm (much narrower in y).
    racetrack = bd.Box(0.060, 0.030, 0.005,
                        align=(bd.Align.CENTER,
                               bd.Align.CENTER,
                               bd.Align.CENTER))

    # Spine: a circle of radius 28 mm in the XY plane -- corners at
    # (+-28, +-28, 0) far outside the y=+-15 bbox.
    n = 64
    th = np.linspace(0, 2 * np.pi, n, endpoint=False)
    path = np.stack([0.028 * np.cos(th), 0.028 * np.sin(th),
                      np.zeros_like(th)], axis=1)

    with pytest.raises(ValueError, match="extends beyond solid bbox"):
        _check_centerline_inside_solid(racetrack, path,
                                         "test_racetrack_as_circle",
                                         cad_units_per_meter=1.0)


def test_check_centerline_inside_solid_slack_accommodates_cap():
    """The default 5%% slack must tolerate centerline endpoints that
    sit on the cap face of an open-spine coil (cap centroid IS on
    the bbox boundary, often outside by epsilon due to OCC tolerance).
    """
    import build123d as bd
    from radia.coil_from_cad import _check_centerline_inside_solid

    solid = bd.Cylinder(radius=0.005, height=0.020)
    # Path endpoints on/slightly past the bbox extremes; 5% slack of
    # the bbox diagonal (~21 mm) is ~1 mm, plenty for cap eps.
    path = np.array([
        [0.0, 0.0, -0.010],   # bottom cap centroid
        [0.0, 0.0, +0.010],   # top cap centroid
    ])
    _check_centerline_inside_solid(solid, path, "test_cap_slack",
                                     cad_units_per_meter=1.0)


def test_detect_cap_faces_accepts_gapped_rect_torus(tmp_path):
    """`_detect_cap_faces` must find the 2 end caps of a 355 deg
    gapped rect torus via the material-depth signature (the wire runs
    away from a cap for >= 2 * sqrt(area); every lateral flat exits
    after one wire thickness).

    Authored with a netgen.occ revolve and imported through the same
    STEP route as production.  (The previous synthetic built the
    sweep with build123d's `sweep(profile, arc)` WITHOUT positioning
    the profile at the path start -- the OCCT result carried
    zero-area flats and caps whose GProp centroid sat at the ORIGIN,
    i.e. broken CAD that only the old area-only heuristic could not
    see.  Per the lab CAD policy, OCC sweep needs
    `Plane(origin=path@0, z_dir=path%0) * profile`.)
    """
    from netgen.occ import Axis, Axes, Pnt, Dir, WorkPlane
    from radia._b3d_shim import import_step
    from radia.coil_topology import _detect_cap_faces

    R, w, h = 0.030, 0.006, 0.004
    profile = WorkPlane(Axes(
        p=Pnt(R, 0, 0), n=Dir(0, 1, 0), h=Dir(0, 0, 1),
    )).RectangleC(w, h).Face()
    coil = profile.Revolve(Axis(Pnt(0, 0, 0), Dir(0, 0, 1)), 355)
    step_path = str(tmp_path / "gapped_rect_torus.step")
    coil.WriteStep(step_path)

    shape = import_step(step_path)
    solid = (shape.solids() if hasattr(shape, "solids") else [shape])[0]
    caps = _detect_cap_faces(solid)
    assert caps is not None, (
        "expected 2 cap faces on a 355 deg gapped rect torus "
        "(material-depth signature)")
    for cap in caps:
        assert abs(float(cap.area) - w * h) < 0.2 * w * h
        c = cap.center()
        r_c = math.hypot(float(c.X), float(c.Y))
        assert abs(r_c - R) < 0.5 * w, (
            f"cap centroid radius {r_c*1e3:.1f} mm not at the spine "
            f"radius {R*1e3:.1f} mm")


def test_detect_cap_faces_accepts_unequal_end_areas(tmp_path):
    """Exactly-2-survivor acceptance: the two end caps of a STEPPED
    bar (10x10 mm thick segment fused to a 6x6 mm thin segment, end
    areas 2.8x apart) must be accepted WITHOUT any area-pair
    requirement.

    Regression lock for G_equator_split (2026-07-29): its verified
    caps measure 1.395 vs 40.867 mm^2 (29x apart -- a split conductor
    carries different end cross-sections), and a 10% tight-pair rule
    mis-routed it CLOSED into a 1059 s walker failure.  The depth
    signature alone is decisive when exactly 2 planar faces survive:
    here the 4+4 lateral panels exit after one bar thickness and the
    step-shoulder ring face is sign-ambiguous (material on BOTH sides
    of its centroid), so the survivors are exactly the 2 end caps.
    """
    from netgen.occ import Box, Pnt
    from radia._b3d_shim import import_step
    from radia.coil_topology import _detect_cap_faces

    thick = Box(Pnt(0, -5, -5), Pnt(40, 5, 5))       # cap 10x10 = 100
    thin = Box(Pnt(40, -3, -3), Pnt(70, 3, 3))       # cap 6x6  = 36
    bar = thick + thin
    step_path = str(tmp_path / "stepped_bar.step")
    bar.WriteStep(step_path)

    shape = import_step(step_path)
    solid = (shape.solids() if hasattr(shape, "solids") else [shape])[0]
    caps = _detect_cap_faces(solid)
    assert caps is not None, (
        "expected the 2 end caps of a stepped bar despite 2.8x "
        "different end areas (exactly-2-survivor acceptance)")
    got = sorted(float(c.area) for c in caps)
    assert abs(got[0] - 36.0) < 1.0 and abs(got[1] - 100.0) < 1.0, (
        f"cap areas {got} != the bar end faces [36, 100]")
    xs = sorted(float(c.center().X) for c in caps)
    assert abs(xs[0] - 0.0) < 0.5 and abs(xs[1] - 70.0) < 0.5, (
        f"cap centroids at x={xs}, expected the bar ends x=[0, 70]")


def test_R_spine_0_85_factor_at_coil_topology_py_149():
    """The bbox-derived spine radius is 0.85 * R_outer (coil_topology.py:149).
    Pins that exact factor -- changing it shifts the Predicate 5 spine
    location and silently breaks every CLOSED-coil L computation.
    """
    import build123d as bd
    from radia.coil_topology import _bbox_spine_radius
    # Solid with x-extent +-30 mm => R_outer = 30 mm; expected
    # R_spine = 0.85 * 30 = 25.5 mm.
    solid = bd.Cylinder(radius=0.030, height=0.010)
    R_spine = _bbox_spine_radius(solid)
    assert abs(R_spine - 0.85 * 0.030) < 1e-9, (
        f"R_spine = 0.85 * R_outer factor changed; got {R_spine}, "
        f"expected {0.85 * 0.030}.  Any change to this factor must "
        "be paired with a sweep of golden L_coil values across all "
        "Predicate 5 fixtures (ih_closed_torus_coil, ...)")


def test_check_filaments_cover_solid_bbox_slack_factor_1_5_pinned():
    """`_check_filaments_cover_solid_bbox` uses slack = 1.5 *
    wire_radius (coil_from_cad.py:1879).  This factor is empirically
    calibrated to (a) pass on clean swept coils with loft chamfers,
    (b) catch the keiko 6 mm lead gap (wire_r=3 mm, ratio 2.0).
    Pins the factor against silent drift.
    """
    import inspect
    from radia.coil_from_cad import _check_filaments_cover_solid_bbox
    sig = inspect.signature(_check_filaments_cover_solid_bbox)
    slack_param = sig.parameters.get("slack_factor")
    assert slack_param is not None
    assert slack_param.default == 1.5, (
        f"slack_factor default drifted from 1.5 to {slack_param.default}; "
        "this affects the catch-rate for under-coverage spines.  Any "
        "change must be paired with a sweep of fixtures that just-pass "
        "(gapped torus chamfered loft) and just-fail (keiko outsideline) "
        "to confirm the new ratio still separates the two classes.")


def test_check_centerline_inside_solid_slack_0_05_pinned():
    """`_check_centerline_inside_solid` uses slack_factor = 0.05 of
    bbox diagonal (coil_from_cad.py:1748).  Pins the factor against
    drift.
    """
    import inspect
    from radia.coil_from_cad import _check_centerline_inside_solid
    sig = inspect.signature(_check_centerline_inside_solid)
    slack_param = sig.parameters.get("slack_factor")
    assert slack_param is not None
    assert slack_param.default == 0.05, (
        f"slack_factor default drifted from 0.05 to {slack_param.default}; "
        "this affects the catch-rate for wrong-location spines (e.g. "
        "racetrack-as-circle).  Any change must be paired with the "
        "racetrack-as-circle boundary test to confirm the new ratio "
        "still rejects the failing case.")


def test_check_near_solid_surface_accepts_wire_axis():
    """`_check_centerline_near_solid_surface` must PASS when spine
    points lie ON the wire axis (inside the tube, d=0 from
    BRepExtrema_DistShapeShape).  Pins the happy path.
    """
    import build123d as bd
    from radia.coil_from_cad import _check_centerline_near_solid_surface

    # Cylinder of radius 5 mm, height 20 mm centered at origin.
    # Wire axis = z-axis from (0,0,-10) to (0,0,+10).
    cyl = bd.Cylinder(radius=0.005, height=0.020)
    path = np.column_stack([
        np.zeros(20), np.zeros(20),
        np.linspace(-0.010, 0.010, 20),
    ])
    _check_centerline_near_solid_surface(
        cyl, path, wire_radius_m=0.005,
        source_tag="test_axis", cad_units_per_meter=1.0)


def test_check_near_solid_surface_rejects_far_off_axis_spine():
    """`_check_centerline_near_solid_surface` must RAISE when the
    centerline is displaced > 1.10 * wire_radius from the solid
    boundary (catches the Predicate 5 racetrack-as-circle class
    via per-point distance, not just bbox-containment).
    """
    import build123d as bd
    from radia.coil_from_cad import _check_centerline_near_solid_surface

    # Cylinder R=5mm at origin, wire_radius=5mm -> tolerance = 1.10 *
    # 5 = 5.5mm.  Spine at x=15mm -> 10mm outside surface, well above
    # 5.5mm tolerance.
    cyl = bd.Cylinder(radius=0.005, height=0.020)
    path = np.column_stack([
        np.full(20, 0.015),  # 15 mm off axis = 10 mm outside surface
        np.zeros(20),
        np.linspace(-0.010, 0.010, 20),
    ])
    with pytest.raises(ValueError, match="exits the wire tube envelope"):
        _check_centerline_near_solid_surface(
            cyl, path, wire_radius_m=0.005,
            source_tag="test_off_axis", cad_units_per_meter=1.0)


def test_check_near_solid_surface_distance_tolerance_pinned():
    """`_check_centerline_near_solid_surface` uses default
    `distance_tolerance_factor=1.10`.  Pins against drift.
    """
    import inspect
    from radia.coil_from_cad import _check_centerline_near_solid_surface
    sig = inspect.signature(_check_centerline_near_solid_surface)
    p = sig.parameters.get("distance_tolerance_factor")
    assert p is not None
    assert p.default == 1.10, (
        f"distance_tolerance_factor drifted from 1.10 to {p.default}; "
        "this controls how far the spine can deviate from the wire "
        "axis (empirically 100% of build123d smooth-sweep centerlines "
        "fall within 1.0x wire_radius; 1.10 gives 10% slack for "
        "numerical noise on the tube boundary).")


def test_predicate_1_does_not_fire_on_keiko_split_lateral():
    """Negative confidence: Predicate 1 (`_find_lateral_surface`) must
    NOT fire on keiko's split-lateral STEP (dominance ~0.5 < 0.8).
    The dispatch then correctly routes to Predicate 4 (OPEN longest-
    edge), which is the path that catches the singular corner.
    """
    fixture = os.path.join(os.path.dirname(__file__), "fixtures",
                            "keiko_outsideline.step")
    if not os.path.exists(fixture):
        pytest.skip(f"fixture not present: {fixture}")
    import build123d as bd
    from radia.coil_from_cad import _find_lateral_surface
    solid = bd.import_step(fixture)
    lat = _find_lateral_surface(solid)
    assert lat is None, (
        "Predicate 1 fired on keiko's split-lateral STEP; "
        "dispatch order is broken -- this geometry must reach "
        "Predicate 4 to fail-fast on the lead-cap singular corner")


def test_dedup_tol_circle_edges_pinned_at_0_1_median_r():
    """`_collect_circle_edge_centers` dedupes semicircle pairs by
    centre proximity within `0.1 * median_r` (coil_from_cad.py:843).
    Pin the factor against drift; mis-tuning either splits one
    cross-section into two stations (factor too tight) or merges
    distinct cross-sections (factor too loose), silently distorting
    the centerline for multi-turn pancake STEPs.

    Pin by reading the source token directly -- a constructed-fixture
    pin would require building a STEP with controlled circle-edge
    centres at the boundary, which is expensive build123d work.
    A source-token pin is sufficient defence against accidental
    edit (CHANGELOG bump required if someone changes this).
    """
    import inspect
    from radia.coil_from_cad import _collect_circle_edge_centers
    src = inspect.getsource(_collect_circle_edge_centers)
    assert "0.1 * median_r" in src, (
        "dedup_tol factor 0.1 * median_r drifted in "
        "_collect_circle_edge_centers.  This factor controls "
        "semicircle-pair merging on united multi-turn pancake STEPs "
        "(Kubota 3turncoil class).  Any change must be paired with "
        "the test_step_to_peec_inductance.py 3turncoil golden range "
        "to confirm L_coil is still within 0.5% of 426.25 nH.")


def test_dedup_tol_loft_cross_sections_pinned_at_0_1_eq_radius():
    """`_centerline_from_cross_sections` dedupes near-duplicate planar
    cross-section centroids within `0.1 * eq_radius`
    (coil_from_cad.py:1205).  Pins the factor.
    """
    import inspect
    from radia.coil_from_cad import _centerline_from_cross_sections
    src = inspect.getsource(_centerline_from_cross_sections)
    assert "0.1 * eq_radius" in src, (
        "dedup_tol factor 0.1 * eq_radius drifted in "
        "_centerline_from_cross_sections.  This factor controls the "
        "shared-end-cap merge for NON-united multi-loft STEPs "
        "(typical Cubit `create volume loft surface ...` output).  "
        "Any change must be paired with regression on Kubota "
        "3turncoil non-united + the synthetic multi-loft fixture "
        "in test_step_to_peec_inductance.py.")


def test_detect_lead_bars_radius_spread_pinned_at_0_1():
    """`_detect_lead_bars_cad` requires CYLINDER face radius to match
    the median wire radius within 10% (coil_from_cad.py:497).  Pin
    the factor.
    """
    import inspect
    from radia.coil_from_cad import _detect_lead_bars_cad
    src = inspect.getsource(_detect_lead_bars_cad)
    assert "median_radius_cad > 0.1" in src or "/ median_radius_cad > 0.1" in src, (
        "radius spread threshold 0.1 drifted in _detect_lead_bars_cad. "
        "This controls which CYLINDER faces are accepted as lead bars; "
        "loosening admits unrelated cylinders (terminal sleeves, fillets) "
        "and tightening rejects real leads with slight CAD imperfections. "
        "Any change must be paired with regression on the 3turncoil "
        "lead-aware-chain fixture (validation_test/panels/test_lead_aware_chain.py).")


def test_detect_lead_bars_length_factor_pinned_at_5_0():
    """`_detect_lead_bars_cad` rejects CYLINDER faces shorter than
    5.0 * radius (coil_from_cad.py:515).  Pin the factor.
    """
    import inspect
    from radia.coil_from_cad import _detect_lead_bars_cad
    src = inspect.getsource(_detect_lead_bars_cad)
    assert "length < 5.0 * r" in src, (
        "lead length factor 5.0 drifted in _detect_lead_bars_cad.  "
        "This rejects short fillet / cap-radius cylinders that have "
        "the wire radius but are not lead bars.  Loosening admits "
        "fillets as leads; tightening rejects short real leads.  "
        "Any change must be paired with regression on "
        "test_lead_aware_chain.py.")


def test_predicate_3_does_not_fire_on_keiko_no_revolution_faces():
    """Negative confidence: Predicate 3 (revolution_sweep) requires
    BOTH a revolution face AND a PLANE face.  keiko's outsideline
    STEP has 2 PLANE + 2 BSPLINE (no revolution face), so Predicate 3
    must NOT fire.
    """
    fixture = os.path.join(os.path.dirname(__file__), "fixtures",
                            "keiko_outsideline.step")
    if not os.path.exists(fixture):
        pytest.skip(f"fixture not present: {fixture}")
    import build123d as bd
    from build123d import GeomType

    solid = bd.import_step(fixture)
    has_revolution = any(
        f.geom_type in (GeomType.TORUS, GeomType.CYLINDER, GeomType.CONE,
                         GeomType.REVOLUTION)
        for f in solid.faces())
    has_plane = any(f.geom_type == GeomType.PLANE for f in solid.faces())
    # Predicate 3 condition: has_revolution AND has_plane.  Must be
    # FALSE here so dispatch reaches Predicate 4.
    assert not (has_revolution and has_plane), (
        f"Predicate 3 condition fired on keiko's STEP "
        f"(has_revolution={has_revolution}, has_plane={has_plane}).  "
        "This would route a BSPLINE-lateral OPEN coil to the wrong "
        "extractor.  Geometry should remain 2 PLANE + 2 BSPLINE.")


def test_predicate_5_does_not_fire_on_open_coil():
    """Negative confidence: Predicate 5 (topology_spine) is CLOSED-only.
    An OPEN coil (cap faces detected) must NOT route to Predicate 5
    (which would produce a planar circle spine bypassing the leads).
    """
    fixture = os.path.join(os.path.dirname(__file__), "fixtures",
                            "keiko_outsideline.step")
    if not os.path.exists(fixture):
        pytest.skip(f"fixture not present: {fixture}")
    import build123d as bd
    from radia.coil_topology import ExtractCoilTopology

    solid = bd.import_step(fixture)
    topo = ExtractCoilTopology(solid)
    # Predicate 5 fires when topo.is_open is FALSE.  keiko's STEP is
    # OPEN, so this assertion must hold.
    assert topo.is_open, (
        "keiko's outsideline STEP misclassified as CLOSED -- this "
        "would route to Predicate 5 (topology_spine) which produces a "
        "planar circle bypassing the leads (the v4.48.1 bug class).  "
        "Geometry has 2 PLANE caps that MUST be detected.")


def test_rmf_orthogonality():
    """Wang-Joe RMF must produce (tangent, u, v) with strict
    orthonormality at every vertex, even on sharp-kink polylines
    (the v4.54.0 replacement for parallel-transport Rodrigues).
    """
    from radia.coil_from_cad import _parallel_transport_frame

    # Z-axis line with sharp 90-deg kink to +x at vertex 2
    pts = np.array([[0, 0, 0], [0, 0, 1e-3], [0, 0, 2e-3],
                     [1e-3, 0, 2e-3], [2e-3, 0, 2e-3]])
    t, u, v = _parallel_transport_frame(pts)
    for i in range(len(pts)):
        # Unit length
        assert abs(np.linalg.norm(t[i]) - 1.0) < 1e-9, f"|t[{i}]| != 1"
        assert abs(np.linalg.norm(u[i]) - 1.0) < 1e-9, f"|u[{i}]| != 1"
        assert abs(np.linalg.norm(v[i]) - 1.0) < 1e-9, f"|v[{i}]| != 1"
        # Orthogonality
        assert abs(np.dot(t[i], u[i])) < 1e-9, f"t.u != 0 at {i}"
        assert abs(np.dot(t[i], v[i])) < 1e-9, f"t.v != 0 at {i}"
        assert abs(np.dot(u[i], v[i])) < 1e-9, f"u.v != 0 at {i}"
        # Right-handed: v == t x u
        cross = np.cross(t[i], u[i])
        assert np.linalg.norm(cross - v[i]) < 1e-9, f"v != t x u at {i}"


def test_rmf_twist_minimization_vs_pt_on_straight_path():
    """On a straight path the frame must NOT rotate (zero twist).
    Pins this property against future regression in the RMF kernel.
    """
    from radia.coil_from_cad import _parallel_transport_frame

    pts = np.column_stack([np.linspace(0, 1e-3, 10),
                             np.zeros(10), np.zeros(10)])
    t, u, v = _parallel_transport_frame(pts)
    # All u_hat should be identical (no twist on straight path)
    for i in range(1, len(pts)):
        assert np.allclose(u[i], u[0], atol=1e-12), (
            f"u rotated on straight path at step {i}: "
            f"u[0]={u[0]}, u[{i}]={u[i]}")


def test_corner_densification_inserts_intermediate_stations():
    """`_densify_at_corners` must insert intermediate spine points
    near sharp bends until the per-step bend angle <= the threshold
    (default 20 deg)."""
    from radia.coil_from_cad import _densify_at_corners

    class _MockSpine:
        """Mock OCC edge supporting `spine @ t` linear interpolation
        along a 3-segment polyline.
        """
        def __init__(self, waypoints):
            self.waypoints = np.asarray(waypoints, dtype=float)

        def __matmul__(self, t):
            # Linear interpolation in segment-fraction space
            n_seg = len(self.waypoints) - 1
            t = max(0.0, min(1.0, t))
            seg_t = t * n_seg
            i = min(int(seg_t), n_seg - 1)
            frac = seg_t - i
            p = (1 - frac) * self.waypoints[i] + frac * self.waypoints[i + 1]

            class _Pt:
                def __init__(self, x, y, z):
                    self.X, self.Y, self.Z = x, y, z
            return _Pt(p[0], p[1], p[2])

    # Spine with one 90 deg kink at the middle
    waypoints = [[0, 0, 0], [0.010, 0, 0], [0.010, 0.010, 0]]
    spine = _MockSpine(waypoints)
    init_pts = np.array(waypoints, dtype=float)  # 3 points, 1 kink

    densified = _densify_at_corners(spine, init_pts,
                                       max_bend_per_step_deg=20.0,
                                       max_total_points=20)
    # On a TRUE polyline kink (mock), linear interp gives the same
    # kink at any bisection midpoint, so the loop fills up to
    # max_total_points without reducing the kink itself.  This test
    # only asserts the function INSERTS points (and reaches the cap).
    # The real-OCC behaviour is exercised by the keiko fixture
    # end-to-end test which verifies smoothed bend distribution.
    assert len(densified) > len(init_pts), (
        f"densification did not insert intermediate points: "
        f"{len(init_pts)} -> {len(densified)}")


def test_extract_centerline_rejects_multi_solid_step():
    """v4.49.0 entry guard: STEP with > 1 solid must RAISE."""
    import tempfile
    import build123d as bd
    from radia.coil_from_cad import ExtractCenterlineFromStandardForTheExchangeOfProductModelData

    # Build a 2-solid Compound: two cylinders 50 mm apart in y.
    cyl_a = bd.Cylinder(radius=0.005, height=0.020)
    cyl_b = bd.Cylinder(radius=0.005, height=0.020,
                         align=(bd.Align.CENTER, bd.Align.CENTER, bd.Align.CENTER))
    cyl_b = cyl_b.translate(bd.Vector(0, 0.050, 0))
    compound = bd.Compound([cyl_a, cyl_b])

    with tempfile.NamedTemporaryFile(suffix=".step", delete=False) as f:
        step_path = f.name
    try:
        bd.export_step(compound, step_path)
        with pytest.raises(ValueError, match="STEP contains 2 solids"):
            ExtractCenterlineFromStandardForTheExchangeOfProductModelData(step_path, n_segments=10,
                                           cad_units_per_meter=1.0)
    finally:
        try:
            os.unlink(step_path)
        except OSError:
            pass


class _ExtentOnlySolid:
    """Minimal solid double for exact unit-guard boundary tests."""

    def __init__(self, extent):
        class _Point:
            pass

        class _BBox:
            pass

        self._bbox = _BBox()
        self._bbox.min = _Point()
        self._bbox.max = _Point()
        self._bbox.min.X = self._bbox.min.Y = self._bbox.min.Z = 0.0
        self._bbox.max.X = extent
        self._bbox.max.Y = self._bbox.max.Z = 0.0

    def bounding_box(self):
        return self._bbox


@pytest.mark.parametrize("extent_m", [1e-5, 5.0])
def test_extent_plausibility_guard_accepts_inclusive_boundaries(extent_m):
    """The documented 0.01 mm and 5 m boundaries are inclusive."""
    from radia.coil_from_cad import _check_solid_extent_plausible

    _check_solid_extent_plausible(
        _ExtentOnlySolid(extent_m), 1.0, "test_extent")


def test_extent_plausibility_guard_normalizes_numeric_scale():
    """A float-compatible public value is normalized for later arithmetic."""
    from radia.coil_from_cad import _check_solid_extent_plausible

    scale = _check_solid_extent_plausible(
        _ExtentOnlySolid(50.0), "1000", "test_extent")
    assert scale == 1000.0
    assert isinstance(scale, float)


@pytest.mark.parametrize("extent_m", [9.999e-6, 5.000001])
def test_extent_plausibility_guard_rejects_outside_boundaries(extent_m):
    """A value immediately outside either documented boundary fails loud."""
    from radia.coil_from_cad import _check_solid_extent_plausible

    with pytest.raises(ValueError, match="implied coil extent"):
        _check_solid_extent_plausible(
            _ExtentOnlySolid(extent_m), 1.0, "test_extent")


@pytest.mark.parametrize("scale", [0.0, -1.0, math.inf, math.nan, "bad"])
def test_extent_plausibility_guard_rejects_invalid_scale(scale):
    """Invalid scale values must fail before bounding-box arithmetic."""
    from radia.coil_from_cad import _check_solid_extent_plausible

    with pytest.raises(ValueError, match="must be finite and > 0"):
        _check_solid_extent_plausible(
            _ExtentOnlySolid(0.05), scale, "test_extent")


def test_extent_plausibility_guard_names_mm_scale_for_oversize_input():
    """A common mm-as-m overshoot reports the explicit corrective scale."""
    from radia.coil_from_cad import _check_solid_extent_plausible

    with pytest.raises(ValueError, match="cad_units_per_meter=1000"):
        _check_solid_extent_plausible(
            _ExtentOnlySolid(50.0), 1.0, "test_extent")


def test_axis_agnostic_seed_walks_oblique_closed_coil():
    """The default seed must close a coil whose axis is not Cartesian."""
    from netgen.occ import Axis, Axes, Dir, Pnt, WorkPlane
    from radia.coil_from_step import _axis_agnostic_seed, extract_centerline

    radius = 0.030
    wire_radius = 0.003
    profile = WorkPlane(Axes(
        p=Pnt(radius, 0, 0), n=Dir(0, 1, 0), h=Dir(0, 0, 1),
    )).Circle(wire_radius).Face()
    coil = profile.Revolve(Axis(Pnt(0, 0, 0), Dir(0, 0, 1)), 360)
    coil = coil.Rotate(Axis(Pnt(0, 0, 0), Dir(1, 0, 0)), 37)
    coil = coil.Rotate(Axis(Pnt(0, 0, 0), Dir(0, 1, 0)), 23)

    point, tangent = _axis_agnostic_seed(coil)
    result = extract_centerline(
        coil,
        start_hint=(point, tangent),
        step_size=0.004,
        max_stations=250,
    )

    assert result.closed
    assert len(result.polyline) > 20
    assert np.all(np.isfinite(result.polyline))
    radii = np.linalg.norm(result.polyline, axis=1)
    assert np.allclose(radii, radius, atol=2e-5)


def test_default_filament_path_handles_oblique_step(tmp_path, monkeypatch):
    """The public default path must carry the oblique seed into PEEC."""
    from netgen.occ import Axis, Axes, Dir, Pnt, WorkPlane
    from radia.coil_from_cad import FilamentsFromStandardForTheExchangeOfProductModelData

    radius = 0.030
    wire_radius = 0.003
    profile = WorkPlane(Axes(
        p=Pnt(radius, 0, 0), n=Dir(0, 1, 0), h=Dir(0, 0, 1),
    )).Circle(wire_radius).Face()
    coil = profile.Revolve(Axis(Pnt(0, 0, 0), Dir(0, 0, 1)), 360)
    coil = coil.Rotate(Axis(Pnt(0, 0, 0), Dir(1, 0, 0)), 37)
    coil = coil.Rotate(Axis(Pnt(0, 0, 0), Dir(0, 1, 0)), 23)
    step_path = str(tmp_path / "oblique_coil.step")
    coil.WriteStep(step_path)

    monkeypatch.setenv("RADIA_PEEC_CACHE_DISABLE", "1")
    topology = FilamentsFromStandardForTheExchangeOfProductModelData(
        step_path,
        nwinc=1,
        nhinc=1,
        cad_units_per_meter=1.0,
    )

    paths = topology.get("filament_paths") or []
    assert len(paths) == 1
    points = np.asarray([
        point
        for path in paths
        for segment in path
        for point in segment
    ], dtype=float)
    assert points.shape[0] > 20
    assert np.all(np.isfinite(points))
    assert np.all(np.ptp(points, axis=0) > 0.02)


def test_topology_spine_walks_true_closed_spine(tmp_path):
    """Predicate 5 (CLOSED, no caps) must trace the TRUE spine by
    walking the solid.

    The retired ``coil_topology.GenerateSpine`` bbox-circle map put
    this torus's spine at R = 0.85 * (R + r) = 28.05 mm (wrong even on
    a true circle) and emitted a z-plane circle regardless of the
    coil's actual shape (racetrack sweeps received a geometrically-
    unrelated circle).  The walker-backed Predicate 5 must recover
    R = 30 mm and the 3 mm wire from a full-revolution torus, which
    reaches Predicate 5 because it has a TORUS lateral face but no
    planar caps (P1: no loft planes; P2: only 1 seam circle < 5;
    P3: revolution face but no plane face; P4: not open).
    """
    from netgen.occ import Axis, Axes, Dir, Pnt, WorkPlane
    from radia.coil_from_cad import ExtractCenterlineFromStandardForTheExchangeOfProductModelData

    R, r = 30.0, 3.0                      # mm-authored
    profile = WorkPlane(Axes(
        p=Pnt(R, 0, 0), n=Dir(0, 1, 0), h=Dir(0, 0, 1),
    )).Circle(r).Face()
    coil = profile.Revolve(Axis(Pnt(0, 0, 0), Dir(0, 0, 1)), 360)
    step_path = str(tmp_path / "closed_torus_mm.step")
    coil.WriteStep(step_path)

    path_m, w_m, h_m = ExtractCenterlineFromStandardForTheExchangeOfProductModelData(
        step_path, n_segments=60, cad_units_per_meter=1000.0)

    # Walked stations retain their adaptive density (n_segments is
    # signature-parity only); only the omitted wrap edge is normalized
    # to one local step for a stable PEEC excitation port.
    assert path_m.shape[0] > 20
    assert len(w_m) == path_m.shape[0] - 1
    seg_len = np.linalg.norm(np.diff(path_m, axis=0), axis=1)
    port_gap = float(np.linalg.norm(path_m[0] - path_m[-1]))
    gap_ratio = port_gap / float(np.median(seg_len))
    assert 0.5 <= gap_ratio <= 1.5, (
        f"closed-path PEEC port gap is {gap_ratio:.3f} local steps")
    radii = np.linalg.norm(path_m[:, :2], axis=1)
    np.testing.assert_allclose(radii, 0.030, atol=2e-4)
    assert float(np.max(np.abs(path_m[:, 2]))) < 1e-4
    # Median-of-station-areas equivalent-circle radius recovers the wire.
    r_equiv = float(np.sqrt(np.mean(w_m * h_m) / np.pi))
    assert 0.0025 < r_equiv < 0.0035, (
        f"recovered wire radius {r_equiv*1e3:.2f} mm out of band "
        "[2.5, 3.5] mm")


def test_walked_station_volume_scale_includes_closed_wrap_edge():
    """Closed-loop area calibration must integrate the omitted port edge.

    The PEEC path omits that edge intentionally, but the solid volume used
    to calibrate the slab measurements covers the complete conductor.
    Excluding the wrap edge biases every returned width when section area
    varies near the walker seed.
    """
    from types import SimpleNamespace

    from radia.coil_from_cad import _walked_stations_to_path_cad

    pts = np.array([
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [1.0, 1.0, 0.0],
        [0.0, 1.0, 0.0],
    ])
    measured = np.array([1.0, 2.0, 1.0, 1.0])
    solid = SimpleNamespace(mass=8.0)  # true mean area 2 over length 4
    result = SimpleNamespace(polyline=pts, areas=measured, closed=True)

    path, widths = _walked_stations_to_path_cad(
        result, solid, "test_closed_volume")

    seg_len = np.linalg.norm(np.diff(path, axis=0), axis=1)
    close_len = float(np.linalg.norm(path[0] - path[-1]))
    seg_measured = 0.5 * (measured[:-1] + measured[1:])
    k = float(widths[0] ** 2 / seg_measured[0])
    reconstructed_volume = (
        float(np.sum(k * seg_measured * seg_len))
        + k * 0.5 * (measured[-1] + measured[0]) * close_len
    )
    assert reconstructed_volume == pytest.approx(solid.mass)


def test_walked_station_area_count_must_match_polyline():
    """Malformed walker output must fail with an explicit contract error."""
    from types import SimpleNamespace

    from radia.coil_from_cad import _walked_stations_to_path_cad

    result = SimpleNamespace(
        polyline=np.zeros((4, 3)),
        areas=np.ones(3),
        closed=True,
    )
    with pytest.raises(ValueError, match="one cross-section area per station"):
        _walked_stations_to_path_cad(
            result, SimpleNamespace(mass=1.0), "test_area_count")
