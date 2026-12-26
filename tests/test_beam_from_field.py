"""Guards field-to-map assembly on exact uniform magnetic orbits.

Assumes the FieldDerivatives-enabled build and a current-free background field.
"""
import numpy as np
import pytest
import radia
from radia import beam


@pytest.fixture
def vertical_field():
    if not hasattr(radia, "FieldDerivatives"):
        pytest.skip("requires the FieldDerivatives-enabled build")
    return radia.BackgroundField(lambda point: (0., 0., 1.))


def test_curved_points_and_breaks(vertical_field):
    orbit = beam.DesignOrbit(vertical_field, (0., 0., 0.), (1., 0., 0.),
                             1., .2, 8)
    direct = beam.LieMapFromField(vertical_field, orbit, order=2, radius=.01)
    points = beam.LieMapFromField(vertical_field, orbit.positions, order=2,
                                  radius=.01, magnetic_rigidity=1.)
    split = beam.LieMapFromField(vertical_field, orbit, order=2, radius=.01,
                                 breaks=(.1,))
    assert points.path_length == pytest.approx(.2, abs=1e-9)
    np.testing.assert_allclose(direct.map.matrix, points.map.matrix, atol=1e-9)
    np.testing.assert_allclose(direct.map.coefficients, split.map.coefficients,
                               atol=1e-8, rtol=1e-8)
    assert direct.field_taylor.shape == (17, 3, 3, 3)
    assert direct.residual.shape == direct.stations.shape
    assert len(direct.uncertainty) == 3


def test_periodic_orbit_composes(vertical_field):
    orbit = beam.PeriodicDesignOrbit(vertical_field, -1., np.pi / 4, 1., steps=8)
    cell = beam.LieMapFromField(vertical_field, orbit, order=1, radius=.01).map
    np.testing.assert_allclose(orbit.positions[-1], [2**-.5, -2**-.5, 0.],
                               atol=1e-9)
    turn = cell @ cell
    turn = turn @ turn
    turn = turn @ turn
    assert np.all(np.isfinite(turn.matrix))
    np.testing.assert_allclose(turn.matrix, np.linalg.matrix_power(cell.matrix, 8),
                               atol=1e-12)


def test_rejects_invalid_orbits_and_breaks(vertical_field):
    with pytest.raises(ValueError, match="plane"):
        beam.DesignOrbit(vertical_field, (0., 0., 0.), (1., 0., .1), 1., .2, 8)
    orbit = beam.DesignOrbit(vertical_field, (0., 0., 0.), (1., 0., 0.),
                             1., .2, 8)
    with pytest.raises(ValueError, match="breaks"):
        beam.LieMapFromField(vertical_field, orbit, breaks=(.15, .1))
    points = orbit.positions.copy()
    points[8, 1] += .001
    with pytest.raises(ValueError, match="departs"):
        beam.LieMapFromField(vertical_field, points, magnetic_rigidity=1.)


def test_rejects_field_jump_at_break():
    if not hasattr(radia, "FieldDerivatives"):
        pytest.skip("requires the FieldDerivatives-enabled build")
    field = radia.BackgroundField(lambda point: (float(point[0] > .1), 0., 0.))
    orbit = beam.DesignOrbit(field, (0., 0., 0.), (1., 0., 0.), 1., .2, 8)
    with pytest.raises(ValueError, match="discontinuous"):
        beam.LieMapFromField(field, orbit, order=1, radius=.01, breaks=(.1,))
