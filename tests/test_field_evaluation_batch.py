"""Guards: batch field selectors agree with single-point evaluation.

Assumes: a magnet and filament provide regular interior and exterior probes.
"""

import ngsolve as ng
import numpy as np
import pytest

import radia


@pytest.mark.parametrize("selector", ["b", "h", "a", "phi", "m", "mx", "bx", "bh", "bzax"])
def test_batch_matches_scalar(selector):
    magnet = radia.magnet_box([0., 0., 0.], [0.2, 0.3, 0.4], [3e4, 1e4, 2e5])
    coil = radia.ObjFlmCur([[0.4, -0.1, -0.1], [0.4, 0.1, 0.1]], 25.)
    source = magnet if selector == "phi" else radia.ObjCnt([magnet, coil])
    points = np.random.default_rng(2048).uniform(-0.5, 0.5, (3, 128)).T
    points[:4] *= 0.1
    expected = np.asarray([radia.Field(source, selector, p) for p in points])
    with ng.TaskManager():
        actual = radia.Field(source, selector, points)
    assert actual.shape == expected.shape
    difference = np.linalg.norm(actual - expected)
    reference = np.linalg.norm(expected)
    assert difference <= 1e-14 * reference, (
        f"{selector}: difference {difference:.3e}, reference norm {reference:.3e}"
    )
    assert radia.Field(source, selector, points[:0]).shape == expected[:0].shape
