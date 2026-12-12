"""Regression gates for CoilBuilder field fidelity and yoke clearance."""

import radia
from netgen.occ import Box, Pnt

from radia.coil_builder import (
    CoilBuilder,
    AuditCoilFieldConsistency,
    AuditCoilYokeClearance,
)


def _racetrack(current=1000.0, width=0.004):
    radius = 0.02
    return (
        CoilBuilder(current=current)
        .SetStart([0.08, -0.10, 0.05])
        .SetCrossSection(width, 0.004)
        .AddStraight(0.20)
        .AddArc(radius, 90)
        .AddStraight(0.12)
        .AddArc(radius, 90)
        .AddStraight(0.20)
        .AddArc(radius, 90)
        .AddStraight(0.12)
        .AddArc(radius, 90)
    )


def test_adaptive_radia_arc_matches_finite_filament_field():
    radia._test_reset_registry()
    try:
        report = AuditCoilFieldConsistency(
            _racetrack(),
            [[0.0, 0.0, 0.0]],
            n_arc=400,
            relative_tolerance=1.0e-3,
        )
        assert report["passed"]
        assert report["closed"]
        assert report["field_consistent"]
        assert report["max_relative_error"] < 1.0e-3
    finally:
        radia._test_reset_registry()


def test_coil_yoke_clearance_passes_separation_and_rejects_overlap():
    coil = _racetrack()
    separated_yoke = Box(Pnt(-0.01, -0.01, -0.01), Pnt(0.01, 0.01, 0.01))
    separated = AuditCoilYokeClearance(
        coil, separated_yoke, minimum_clearance=0.02
    )
    assert separated["passed"]
    assert separated["no_overlap"]
    assert separated["measured_clearance"] > 0.07

    intersecting_yoke = Box(
        Pnt(0.075, -0.02, 0.045), Pnt(0.085, 0.02, 0.055)
    )
    intersecting = AuditCoilYokeClearance(coil, intersecting_yoke)
    assert not intersecting["passed"]
    assert not intersecting["no_overlap"]
    assert intersecting["intersection_volume"] > 0.0


def test_rounded_rectangle_racetrack_has_closed_digest_bound_si_identity():
    coil = CoilBuilder.RoundedRectangleRacetrack(
        250.0,
        corner_centerline_radius=0.012,
        straight_x=0.08,
        straight_y=0.12,
        width=0.004,
        height=0.006,
        centre=(0.01, -0.02, 0.03),
    )
    manifest = coil.ToIdentityManifest(turns=8, region_label="drive_coil")

    assert manifest["closed"] is True
    assert manifest["closure_error_m"] < 1.0e-12
    assert manifest["ampere_turns_A"] == 2000.0
    assert [item["kind"] for item in manifest["segments"]] == [
        "straight", "arc", "straight", "arc",
        "straight", "arc", "straight", "arc",
    ]
    assert len(manifest["identity_sha256"]) == 64


def test_coil_identity_changes_with_current_orientation_and_cross_section():
    base = _racetrack().ToIdentityManifest(region_label="coil")
    changed_current = _racetrack(current=1001.0)
    assert changed_current.ToIdentityManifest()["identity_sha256"] != base["identity_sha256"]

    changed_section = _racetrack(width=0.00404)
    assert changed_section.ToIdentityManifest()["identity_sha256"] != base["identity_sha256"]
