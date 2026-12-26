import numpy as np
import pytest


import radia._radia_pybind as native
from radia.beam import LieMap, PropagateVariationalMap


def _zero_jets(count):
    return (
        np.zeros((count, 6, 6), dtype=float),
        np.zeros((count, 6, 6, 6), dtype=float),
        np.zeros((count, 6, 6, 6, 6), dtype=float),
    )


def test_native_variational_map_attributes_ordered_nonlinear_regions():
    lengths = np.array([0.3, 0.4, 0.2])
    a, f2, f3 = _zero_jets(3)
    f2[0, 1, 0, 0] = 2.0
    f2[1, 2, 0, 1] = 1.5
    f2[1, 2, 1, 0] = 1.5
    f3[2, 3, 0, 0, 0] = -0.7

    report = PropagateVariationalMap(
        lengths,
        a,
        f2,
        f3,
        ["upstream_sextupole", "downstream_sextupole", "direct_octupole"],
        maximum_order=3,
        maximum_step_m=1.0,
    )

    assert report["backend"] == "native-cpp"
    assert report["R"].shape == (6, 6)
    assert report["T"].shape == (6, 6, 6)
    assert report["U"].shape == (6, 6, 6, 6)
    assert report["station_R"].shape == (4, 6, 6)
    assert report["region_T"].shape == (3, 6, 6, 6)
    np.testing.assert_allclose(report["T"][1, 0, 0], 0.6, atol=2e-14)
    np.testing.assert_allclose(report["U"][2, 0, 0, 0], 1.08, atol=3e-14)
    np.testing.assert_allclose(report["U"][3, 0, 0, 0], -0.14, atol=2e-14)
    np.testing.assert_array_equal(report["pair_regions"], [[0, 1]])
    np.testing.assert_allclose(
        report["pair_U_cascade"][0, 2, 0, 0, 0], 1.08, atol=3e-14
    )
    assert report["diagnostics"]["T_reconstruction_error"] < 3e-14
    assert report["diagnostics"]["U_reconstruction_error"] < 4e-14
    assert report["diagnostics"]["T_symmetry_defect"] < 1e-14
    assert report["diagnostics"]["U_symmetry_defect"] < 1e-14


def test_native_variational_map_matches_normal_quadrupole_matrix():
    strength = 1.7
    length = 0.8
    root = np.sqrt(strength)
    a, _, _ = _zero_jets(1)
    a[0, 0, 1] = 1.0
    a[0, 1, 0] = -strength
    a[0, 2, 3] = 1.0
    a[0, 3, 2] = strength

    report = PropagateVariationalMap(
        [length], a, maximum_order=1, maximum_step_m=0.001
    )
    phase = root * length
    expected_x = np.array(
        [
            [np.cos(phase), np.sin(phase) / root],
            [-root * np.sin(phase), np.cos(phase)],
        ]
    )
    expected_y = np.array(
        [
            [np.cosh(phase), np.sinh(phase) / root],
            [root * np.sinh(phase), np.cosh(phase)],
        ]
    )
    np.testing.assert_allclose(report["R"][:2, :2], expected_x, atol=8e-13)
    np.testing.assert_allclose(report["R"][2:4, 2:4], expected_y, atol=8e-13)
    assert report["diagnostics"]["R_composition_error"] < 1e-12


def test_native_variational_map_rejects_nonsymmetric_f2():
    a, f2, _ = _zero_jets(1)
    f2[0, 0, 0, 1] = 1.0
    with pytest.raises(ValueError, match="F2 input indices must be symmetric"):
        PropagateVariationalMap([1.0], a, f2, maximum_order=2)


def test_native_variational_map_keeps_substep_cascade_in_one_region():
    a, f2, _ = _zero_jets(1)
    f2[0, 1, 0, 0] = 2.0
    f2[0, 2, 0, 1] = 1.5
    f2[0, 2, 1, 0] = 1.5

    report = PropagateVariationalMap(
        [1.0], a, f2, maximum_order=3, maximum_step_m=0.1
    )

    np.testing.assert_allclose(report["U"][2, 0, 0, 0], 4.5, atol=2e-13)
    np.testing.assert_allclose(
        report["region_U_local_cascade"][0, 2, 0, 0, 0], 4.5, atol=2e-13
    )
    assert report["pair_regions"].shape == (0, 2)
    assert report["pair_U_cascade"].shape == (0, 6, 6, 6, 6)
    assert report["diagnostics"]["U_reconstruction_error"] < 3e-13


def _constant_field(order, entries, stations=121):
    field = np.zeros((stations, 3, order + 1, order + 1))
    for component, i, j, value in entries:
        field[:, component, i, j] = value
    return field


_LIE_STATE = np.array([[0.05, 0.03, 0.04, -0.02, 0.0, 0.03]])


def test_lie_map_of_a_uniform_field_sector_converges_with_its_order():
    """Guards: LieMap on a curved design orbit, every order, Evaluate and Track.
    Assumes: the reference is the intersection of a helix with the exit plane."""
    rigidity, by, length = 2.0, 1.4, 0.6
    curvature, angle = by / rigidity, by / rigidity * length

    def exact(state):
        x, px, y, py, _, delta = state
        momentum = 1 + delta
        # Design orbit: circle about the origin, radius 1/h; angle grows along s.
        radius = momentum / curvature * np.sqrt(1 - (py / momentum) ** 2)
        slope = np.arcsin(px / np.sqrt(momentum**2 - py**2))
        start = np.array([1 / curvature + x, 0.0])
        center = start - radius * np.array([np.cos(slope), -np.sin(slope)])
        # Intersection of the shifted circle with the exit plane.
        normal = np.array([np.cos(angle), np.sin(angle)])
        along = center @ normal
        r = along + np.sqrt(along**2 - center @ center + radius**2)
        point = r * normal - center
        final = np.arctan2(point[1], point[0])
        turn = final + slope
        horizontal = np.sqrt(momentum**2 - py**2) * np.sin(angle - final)
        path = turn * radius * momentum / np.sqrt(momentum**2 - py**2)
        return np.array([r - 1 / curvature, horizontal, y + py / momentum * path,
                         py, path - length, delta])

    for order in range(1, 7):
        lie_map = LieMap(_constant_field(order, [(1, 0, 0, by)]), length, rigidity,
                         order=order)
        states = np.concatenate([_LIE_STATE, _LIE_STATE / 2])
        reference = np.array([exact(state) for state in states])
        for result in (lie_map.Evaluate(states), lie_map.Track(states, midpoint_steps=16)):
            errors = np.abs(result - reference).max(axis=1)
            slope = np.log2(errors[0] / errors[1])
            assert slope > order + 0.5, f"order {order}: errors {errors}, slope {slope}"


def test_lie_map_reads_each_field_component_and_exponent():
    """Guards: the layout (station, component, x power, y power) and the sign of the rigidity."""
    length, rigidity, gradient = 0.7, -2.0, 3.0
    normal = LieMap(_constant_field(2, [(1, 1, 0, gradient), (0, 0, 1, gradient)]),
                    length, rigidity, order=2).matrix
    skew = LieMap(_constant_field(2, [(0, 1, 0, gradient), (1, 0, 1, -gradient)]),
                  length, rigidity, order=2).matrix
    k = np.sqrt(-gradient / rigidity)
    c, s, ch, sh = np.cos(k * length), np.sin(k * length), np.cosh(k * length), np.sinh(k * length)
    focus = np.array([[c, s / k], [-k * s, c]])
    defocus = np.array([[ch, sh / k], [k * sh, ch]])
    np.testing.assert_allclose(normal[:2, :2], defocus, rtol=1e-9)
    np.testing.assert_allclose(normal[2:4, 2:4], focus, rtol=1e-9)
    np.testing.assert_array_equal(normal[4:, 4:], np.eye(6)[4:, 4:])
    # x'' = -By/(B rho), y'' = Bx/(B rho): coupled by a = Bx1/(B rho) both ways.
    a = gradient / rigidity
    w = np.sqrt(abs(a))
    cw, chw = np.cos(w * length), np.cosh(w * length)
    np.testing.assert_allclose(skew[0, 0], (cw + chw) / 2, rtol=1e-9)
    np.testing.assert_allclose(skew[0, 2], np.sign(a) * (chw - cw) / 2, rtol=1e-9)
    np.testing.assert_allclose(skew[2, 0], np.sign(a) * (chw - cw) / 2, rtol=1e-9)


def test_lie_map_of_a_longitudinal_field_and_composition():
    """Guards: Bs, the canonical momenta of the gauge Ax = 0, and the order of the @ product."""
    rigidity, bs, length = 2.0, 1.5, 0.4
    state = _LIE_STATE[0] / 100
    x, px, y, py, _, delta = state
    ky = py - bs / rigidity * x
    ks = np.sqrt((1 + delta) ** 2 - px**2 - ky**2)
    turn = bs / rigidity * length / ks
    # dk/dl = k x B / (B rho): px' = ky b, ky' = -px b.
    kx1 = px * np.cos(turn) + ky * np.sin(turn)
    ky1 = ky * np.cos(turn) - px * np.sin(turn)
    x1 = x - (ky1 - ky) * rigidity / bs
    y1 = y + (kx1 - px) * rigidity / bs
    reference = np.array([[x1, kx1, y1, ky1 + bs / rigidity * x1,
                           length * (1 + delta) / ks - length, delta]])
    solenoid = LieMap(_constant_field(6, [(2, 0, 0, bs)]), length, rigidity)
    np.testing.assert_allclose(solenoid.Evaluate(state[None]), reference, atol=1e-13)

    sector = LieMap(_constant_field(6, [(1, 0, 0, 1.0)]), length, rigidity)
    states = _LIE_STATE / 20
    np.testing.assert_allclose((sector @ solenoid).Evaluate(states),
                               sector.Evaluate(solenoid.Evaluate(states)), atol=1e-13)


def test_lie_map_rejects_unusable_input():
    good = _constant_field(3, [(1, 0, 0, 1.0)], stations=5)
    with pytest.raises(ValueError, match="2\\*steps\\+1"):
        LieMap(good[:4], 1.0, 2.0, order=3)
    with pytest.raises(ValueError, match="2\\*steps\\+1"):
        LieMap(good, 1.0, 2.0, order=2)
    with pytest.raises(ValueError, match="order must be"):
        LieMap(good, 1.0, 2.0, order=7)
    with pytest.raises(ValueError, match="rigidity"):
        LieMap(good, 1.0, 0.0, order=3)
    with pytest.raises(ValueError, match="fixed trajectory"):
        LieMap(_constant_field(3, [(0, 0, 0, 1.0)], stations=5), 1.0, 2.0, order=3)
    lie_map = LieMap(good, 1.0, 2.0, order=3)
    with pytest.raises(ValueError, match="states"):
        lie_map.Evaluate(np.zeros(6))
    with pytest.raises(ValueError, match="same order"):
        lie_map @ LieMap(good[:, :, :3, :3], 1.0, 2.0, order=2)
