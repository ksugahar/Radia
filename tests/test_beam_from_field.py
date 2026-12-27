"""Guards: field-to-map assembly on exact uniform magnetic orbits.

Assumes: the FieldDerivatives-enabled build and a current-free background field.
"""
import numpy as np
import pytest
import radia
from radia import beam


@pytest.fixture
def vertical_field():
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
    shifted = beam.LieMapFromField(vertical_field, orbit, order=2, radius=.01,
                                   breaks=(.093,))
    assert .093 in shifted.stations
    np.testing.assert_array_equal(direct.stations, orbit.path_length_stations)
    np.testing.assert_allclose(shifted.map.matrix, direct.map.matrix, atol=1e-9)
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


def test_rejects_amplified_supplied_orbit_error():
    from radia.accelerator_magnet_topopt import PlanarDesignOrbit

    field = radia.BackgroundField(lambda p: (0., -100*p[2], -100*p[1]))
    s = np.linspace(0., 1., 41)
    u = 10 * np.maximum(s - s[1], 0.)
    x = 1e-8 * np.cosh(u)
    x[0] = 0.
    orbit = PlanarDesignOrbit(
        np.c_[s, x, np.zeros_like(s)],
        np.c_[np.ones_like(s), 1e-7*np.sinh(u), np.zeros_like(s)],
        1., (0., 0., 1.), s, charge_sign=1.)
    with pytest.raises(ValueError, match="departs"):
        beam.LieMapFromField(field, orbit, order=1, radius=.005)


def test_rejects_field_jump_at_break():
    field = radia.BackgroundField(lambda point: (float(point[0] > .1), 0., 0.))
    orbit = beam.DesignOrbit(field, (0., 0., 0.), (1., 0., 0.), 1., .2, 8)
    with pytest.raises(ValueError, match="discontinuous"):
        beam.LieMapFromField(field, orbit, order=1, radius=.01, breaks=(.1,))


@pytest.mark.parametrize("route", [
    "PlanarTransferMatrixObjective",
    "PlanarSecondOrderTaylorMapObjective",
    "PlanarThirdOrderTaylorMapObjective",
    "FourthOrderLieMapFromHCurlTransverse",
    "TrackHCurlVectorPotentialCanonicalArcLength",
    "TrackFluxDensityCoefficientCartesianArcLength",
    "TrackCanonicalHamiltonianArcLength",
    "FourthOrderLieMapFromTrackedOrbit",
    "HCurlTransverseFourthOrderLieMap",
    "TrackedOrbitFourthOrderLieMap",
])
def test_conflicting_charge_sign(vertical_field, route):
    import inspect
    from radia import accelerator_lie_topopt, accelerator_magnet_topopt
    from radia import accelerator_taylor_topopt

    orbit = beam.DesignOrbit(vertical_field, (0., 0., 0.), (1., 0., 0.),
                             -1., .2, 8)
    modules = (accelerator_lie_topopt, accelerator_magnet_topopt,
               accelerator_taylor_topopt)
    entry = next(getattr(module, route) for module in modules
                 if hasattr(module, route))
    arguments = {
        name: None for name, parameter in inspect.signature(entry).parameters.items()
        if parameter.default is inspect.Parameter.empty
    }
    arguments["orbit"] = orbit
    if route == "PlanarTransferMatrixObjective":
        arguments.update(target_matrix=np.eye(6), transfer_matrix_band=1.,
                         bend_field_band=1.)
    if route == "TrackedOrbitFourthOrderLieMap":
        arguments["field_fit"] = {"lie_curvature_sign": 1.}
    else:
        arguments["curvature_sign"] = 1.
    with pytest.raises(ValueError, match="orbit charge_sign conflicts"):
        entry(**arguments)


def test_periodic_stalled_closure_reports_signed_rigidity():
    field = radia.BackgroundField(lambda point: (0., 0., 0.))
    with pytest.raises(RuntimeError, match="signed magnetic_rigidity=1"):
        beam.PeriodicDesignOrbit(field, 1., np.pi / 4, 1., steps=8)


def test_point_fit_resolves_short_magnet_after_straight():
    from scipy.integrate import quad
    from radia.beam_from_field import _fit_points

    start, stop = .362, .378
    width = stop - start

    def field(point):
        u = (point[0] - start) / width
        return (0., 0., .18 * u * (1. - u) / width if 0. < u < 1. else 0.)

    def sine(x):
        u = np.clip((x - start) / width, 0., 1.)
        return -.03 * u**2 * (3. - 2. * u)

    def slope(x):
        value = sine(x)
        return value / np.sqrt(1. - value**2)

    points = np.array([
        (x, quad(slope, 0., x, points=[start, stop], epsabs=1e-13)[0], 0.)
        for x in np.linspace(0., 1., 201)
    ])
    length, curve = _fit_points(
        radia.BackgroundField(field), points, np.array([0., 0., 1.]), 1., 1e-7)
    np.testing.assert_allclose(curve(length)[:3], points[-1], atol=1e-9)

def test_periodic_recovery_rejects_nonunit_charge():
    from radia.ffag_topopt import RecoverPeriodicPlanarClosedOrbit

    def field(points):
        return np.tile([0., 0., 1.], (len(points), 1))

    with pytest.raises(ValueError, match="curvature_sign"):
        RecoverPeriodicPlanarClosedOrbit(
            field, magnetic_rigidity=2., cell_angle_rad=np.pi / 4,
            initial_radius_m=1., curvature_sign=-2., n_segments=16,
            compute_transfer=False)

def test_step_comparison_detects_aliased_gradient():
    k = 2 * np.pi

    def field(point):
        s, x, y = point
        return (np.cos(k*s)*np.sinh(k*x)*y,
                np.sin(k*s)*np.cosh(k*x)*y,
                np.sin(k*s)*np.sinh(k*x)/k)

    obj = radia.BackgroundField(field)
    orbit = beam.DesignOrbit(obj, [0, 0, 0], [1, 0, 0], 1., 1., 1)
    result = beam.LieMapFromField(obj, orbit, order=2, radius=.005,
                                  compare_steps=True)
    assert result.map.matrix[0, 0] == pytest.approx(1.)
    comparison = result.step_difference
    assert abs(comparison.matrix[0, 0]) > .01
    assert comparison.nonlinear_coefficients.shape[0] == 5
    np.testing.assert_allclose(comparison.exit_position, 0., atol=1e-12)
    np.testing.assert_allclose(comparison.exit_tangent, 0., atol=1e-12)
