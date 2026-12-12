"""Tests for radia.analytical_formulas.ac_locus (Part 5, eq 29-37)."""

import math

import numpy as np
import pytest

from radia.analytical_formulas import AlternatingCurrentLocusAxes, AlternatingCurrentLocusAxesBatch


def test_zero_phasor():
    Bmax, Bmin = AlternatingCurrentLocusAxes([0.0, 0.0, 0.0])
    assert Bmax == 0.0
    assert Bmin == 0.0


def test_linear_polarisation_along_x():
    Bmax, Bmin = AlternatingCurrentLocusAxes([1.0, 0.0, 0.0])
    assert Bmax == pytest.approx(1.0, abs=1e-12)
    assert Bmin == pytest.approx(0.0, abs=1e-12)


def test_linear_polarisation_arbitrary_phase():
    # Same phase on each component -- still linear, length |B|.
    phase = np.exp(1j * 0.7)
    B = phase * np.array([0.6, -0.5, 0.4])
    Bmax, Bmin = AlternatingCurrentLocusAxes(B)
    expected = np.linalg.norm([0.6, -0.5, 0.4])
    assert Bmax == pytest.approx(expected, abs=1e-12)
    assert Bmin == pytest.approx(0.0, abs=1e-12)


def test_circular_polarisation_in_xy_plane():
    Bmax, Bmin = AlternatingCurrentLocusAxes([1.0, 1j, 0.0])
    assert Bmax == pytest.approx(1.0, abs=1e-12)
    assert Bmin == pytest.approx(1.0, abs=1e-12)


def test_elliptical_polarisation_in_xy_plane():
    Bmax, Bmin = AlternatingCurrentLocusAxes([2.0, 1j, 0.0])
    assert Bmax == pytest.approx(2.0, abs=1e-12)
    assert Bmin == pytest.approx(1.0, abs=1e-12)


def test_axis_invariant_under_unitary_rotation():
    # Rotating B in physical space leaves the locus (an ellipse) congruent;
    # major / minor axes are unchanged.
    rng = np.random.default_rng(seed=1234)
    B = rng.standard_normal(3) + 1j * rng.standard_normal(3)
    Bmax_ref, Bmin_ref = AlternatingCurrentLocusAxes(B)

    # Rotate by a random rotation matrix.
    theta, phi, psi = rng.uniform(0, 2 * np.pi, size=3)
    Rx = np.array([[1, 0, 0], [0, math.cos(theta), -math.sin(theta)],
                   [0, math.sin(theta), math.cos(theta)]])
    Ry = np.array([[math.cos(phi), 0, math.sin(phi)], [0, 1, 0],
                   [-math.sin(phi), 0, math.cos(phi)]])
    Rz = np.array([[math.cos(psi), -math.sin(psi), 0],
                   [math.sin(psi), math.cos(psi), 0], [0, 0, 1]])
    R = Rz @ Ry @ Rx
    Bmax_rot, Bmin_rot = AlternatingCurrentLocusAxes(R @ B)
    assert Bmax_rot == pytest.approx(Bmax_ref, rel=1e-12)
    assert Bmin_rot == pytest.approx(Bmin_ref, rel=1e-12)


def test_axes_match_brute_force_time_sweep():
    # Compare against |b(t)| evaluated on a dense time grid.
    rng = np.random.default_rng(seed=42)
    B = rng.standard_normal(3) + 1j * rng.standard_normal(3)
    Bmax_an, Bmin_an = AlternatingCurrentLocusAxes(B)

    omega_t = np.linspace(0.0, 2 * np.pi, 4001, endpoint=False)
    bt = np.real(B[None, :] * np.exp(1j * omega_t)[:, None])  # (N, 3)
    mag = np.linalg.norm(bt, axis=1)
    assert mag.max() == pytest.approx(Bmax_an, rel=1e-4)
    assert mag.min() == pytest.approx(Bmin_an, rel=1e-3, abs=1e-4)


def test_batch_matches_loop():
    rng = np.random.default_rng(seed=7)
    B = rng.standard_normal((20, 3)) + 1j * rng.standard_normal((20, 3))
    Bmax_b, Bmin_b = AlternatingCurrentLocusAxesBatch(B)
    for k, (mx, mn) in enumerate(zip(Bmax_b, Bmin_b)):
        a, b = AlternatingCurrentLocusAxes(B[k])
        assert mx == pytest.approx(a, rel=1e-12)
        assert mn == pytest.approx(b, rel=1e-12)


def test_batch_higher_rank():
    rng = np.random.default_rng(seed=2)
    B = rng.standard_normal((4, 5, 3)) + 1j * rng.standard_normal((4, 5, 3))
    Bmax, Bmin = AlternatingCurrentLocusAxesBatch(B)
    assert Bmax.shape == (4, 5)
    assert Bmin.shape == (4, 5)
    # Spot-check one element.
    mx, mn = AlternatingCurrentLocusAxes(B[2, 3])
    assert Bmax[2, 3] == pytest.approx(mx, rel=1e-12)


def test_batch_validates_shape():
    with pytest.raises(ValueError):
        AlternatingCurrentLocusAxesBatch(np.zeros((4, 2), dtype=complex))


def test_invalid_shape():
    with pytest.raises(ValueError):
        AlternatingCurrentLocusAxes([1.0, 0.0])


# ---------------------------------------------------------------------------
# Pathological phasors
# ---------------------------------------------------------------------------


def test_pure_imaginary_phasor():
    # Multiplying a real phasor by j is a 90 deg time shift; locus unchanged.
    Bmax_re, Bmin_re = AlternatingCurrentLocusAxes([1.0 + 0j, 0.0 + 0j, 0.0 + 0j])
    Bmax_im, Bmin_im = AlternatingCurrentLocusAxes([0.0 + 1j, 0.0 + 0j, 0.0 + 0j])
    assert Bmax_re == pytest.approx(Bmax_im, abs=1e-12)
    assert Bmin_re == pytest.approx(Bmin_im, abs=1e-12)


def test_circular_left_vs_right_handed():
    # Left- and right-circular (B_y = +- j B_x) must give identical (max, min).
    Bmax_l, Bmin_l = AlternatingCurrentLocusAxes([1.0 + 0j, 0.0 + 1j, 0.0])
    Bmax_r, Bmin_r = AlternatingCurrentLocusAxes([1.0 + 0j, 0.0 - 1j, 0.0])
    assert Bmax_l == pytest.approx(Bmax_r, abs=1e-12)
    assert Bmin_l == pytest.approx(Bmin_r, abs=1e-12)


def test_two_orthogonal_in_phase_components_is_linear():
    # Two real components in phase -> oscillates along a fixed direction.
    Bmax, Bmin = AlternatingCurrentLocusAxes([3.0 + 0j, 4.0 + 0j, 0.0])
    assert Bmax == pytest.approx(5.0, abs=1e-12)
    assert Bmin == pytest.approx(0.0, abs=1e-12)


def test_3d_circular_polarisation_in_arbitrary_plane():
    # n x m circular: orthonormal n, m with phase j between them.
    n = np.array([1.0, 0.5, 0.3])
    n /= np.linalg.norm(n)
    # construct m perpendicular to n
    tmp = np.array([0.0, 1.0, 0.0])
    m = tmp - (tmp @ n) * n
    m /= np.linalg.norm(m)
    R = 1.7   # radius
    B = R * (n + 1j * m)
    Bmax, Bmin = AlternatingCurrentLocusAxes(B)
    assert Bmax == pytest.approx(R, abs=1e-12)
    assert Bmin == pytest.approx(R, abs=1e-12)
