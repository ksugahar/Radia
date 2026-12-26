"""Guards: a compound of translated magnets sums their individual fields."""

import numpy as np
import radia


def test_compound_magnet_fields_superpose():
    magnets = [
        radia.MagnetBox([x, 0.0, 0.0], [0.02, 0.02, 0.02], [0.0, 0.0, 1e5])
        for x in (0.0, 0.05, 0.10)
    ]
    points = [[0.0, 0.0, 0.10], [0.05, 0.05, 0.0], [0.10, 0.0, 0.10]]
    expected = sum(np.asarray(radia.Field(magnet, "b", points)) for magnet in magnets)
    assert np.all(np.linalg.norm(expected, axis=1) > 0)
    actual = radia.Field(radia.Compound(magnets), "b", points)
    np.testing.assert_allclose(actual, expected, rtol=1e-13, atol=1e-15)
