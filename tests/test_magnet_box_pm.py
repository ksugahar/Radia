"""Regression checks for fixed-magnetization hexahedral sources."""
from pathlib import Path
import sys
import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
import radia
from radia.magnet import _box_vertices

# Canonical box: 20x20x10 mm, M = 954930 A/m (Br = 1.2 T) along +z.
CENTER = [0.0, 0.0, 0.0]
DIMS = [0.02, 0.02, 0.01]
MAGN = [0.0, 0.0, 954930.0]

# Reference B (Tesla), magnet_box, captured + RecMag-cross-validated (rel ~1e-7) 2026-06-28.
REF = {
    (0.0, 0.0, 0.02): [0.0, 0.0, 0.06661383297],
    (0.015, 0.01, 0.012): [0.04986655, 0.030685837, 0.009070943],
    (0.0, 0.0, 0.1): [0.0, 0.0, 7.525758956e-04],
}


def test_magnet_box_reproduces_reference_field():
    """A fixed-M hexahedron gives the stored permanent-magnet field."""
    radia._test_reset_registry()
    pm = radia.Hexahedron(_box_vertices(CENTER, DIMS), MAGN)
    for pt, b_ref in REF.items():
        b = np.array(radia.Field(pm, "b", list(pt)))
        ref = np.array(b_ref)
        assert np.linalg.norm(b - ref) <= 1e-5 * np.linalg.norm(ref) + 1e-6, (
            f"magnet_box B{pt} = {b} != reference {ref}"
        )
    radia._test_reset_registry()


def test_magnet_box_no_solve_needed():
    """A permanent magnet magnetizes without Solve (fixed M; sigma==0 -> analytic field branch)."""
    radia._test_reset_registry()
    pm = radia.Hexahedron(_box_vertices(CENTER, DIMS), MAGN)
    bz = radia.Field(pm, "b", [0.0, 0.0, 0.02])[2]
    radia._test_reset_registry()
    assert bz > 0.05, f"on-axis Bz above a +z magnet should be ~0.067 T, got {bz}"


def test_magnet_box_on_axis_symmetry():
    """On the magnetization axis the transverse field vanishes by symmetry (surface-charge model OK)."""
    radia._test_reset_registry()
    pm = radia.Hexahedron(_box_vertices(CENTER, DIMS), MAGN)
    b = radia.Field(pm, "b", [0.0, 0.0, 0.05])
    radia._test_reset_registry()
    assert abs(b[0]) < 1e-9 and abs(b[1]) < 1e-9, f"transverse field should vanish on axis: {b}"


if __name__ == "__main__":
    raise SystemExit(pytest.main([__file__, "-v"]))
