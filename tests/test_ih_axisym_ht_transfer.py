"""Transfer the PEEC-BEM field moment onto a checked meridian mesh."""

import os

import pytest

if os.environ.get("RADIA_SOURCE_ONLY_CONTRACTS") == "1":
    pytest.skip("requires the native NGSolve runtime", allow_module_level=True)

import numpy as np

from radia import ih_thermal

pytestmark = pytest.mark.usefixtures("ngsolve_taskmanager")


def test_meridian_bins_preserve_squared_field_moment():
    theta = np.arange(64) * (2 * np.pi / 64)
    ring = np.column_stack((np.cos(theta), np.sin(theta), np.zeros_like(theta)))
    points = np.concatenate([ring, ring + [0, 0, 2]])
    left = np.arange(len(ring))
    right = np.roll(left, -1)
    top = left + len(ring)
    next_top = right + len(ring)
    tris = np.concatenate([np.column_stack([left, right, top]),
                           np.column_stack([right, next_top, top])])
    amplitude = 3 + points[:, 0]
    profile = ih_thermal.AxisymmetricSurfaceProfile(
        points, tris, amplitude**2, bin_width=2)
    values, _ = profile.evaluate([[1, 1]])
    assert values[0] == pytest.approx(9.5)
    faceted_area = 4 * len(ring) * np.sin(np.pi / len(ring))
    assert profile.power == pytest.approx(9.5 * faceted_area)
