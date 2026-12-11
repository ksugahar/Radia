"""Common observation-tube contracts for ESRF/FFAG field comparisons."""

from __future__ import annotations

import numpy as np
import pytest

from radia.accelerator_field_validation import (
    CurvilinearObservationTube,
    MagnetFieldEngine,
    MagnetFieldSample,
    circular_transverse_offsets,
    compare_magnetic_flux_density,
    radial_field_index,
    sample_field_engine,
    transverse_multipole_spectrum,
)


def _straight_tube(offsets: np.ndarray) -> CurvilinearObservationTube:
    s = np.linspace(0.0, 0.2, 5)
    return CurvilinearObservationTube(
        station_s=s,
        center=np.column_stack((np.zeros_like(s), np.zeros_like(s), s)),
        tangent=np.tile([0.0, 0.0, 1.0], (s.size, 1)),
        normal=np.tile([1.0, 0.0, 0.0], (s.size, 1)),
        binormal=np.tile([0.0, 1.0, 0.0], (s.size, 1)),
        transverse_offsets=offsets,
    )


def test_common_tube_pairwise_b_residual_is_gauge_independent():
    tube = _straight_tube(circular_transverse_offsets(0.02, 16))

    def exact(points):
        return np.column_stack((points[:, 1], points[:, 0], 1.5 + 0 * points[:, 2]))

    def shifted(points):
        value = exact(points)
        value[:, 1] += 2.0e-4
        return value

    left = sample_field_engine(MagnetFieldEngine("native_radia", exact), tube)
    right = sample_field_engine(
        MagnetFieldEngine("hdiv_mmm", shifted, vector_potential=lambda p: 0 * p), tube)
    result = compare_magnetic_flux_density((left, right))
    assert result["raw_vector_potential_compared"] is False
    assert result["pairs"][0]["maximum_vector_error_t"] == pytest.approx(2.0e-4)


def test_manual_field_sample_validates_shape_finiteness_and_a_pair():
    tube = _straight_tube(circular_transverse_offsets(0.02, 8))
    expected = (tube.station_count, tube.transverse_point_count, 3)
    values = np.zeros(expected)
    sample = MagnetFieldSample("checked", tube, values, values)
    assert not sample.b_global.flags.writeable
    with pytest.raises(ValueError, match="b_local must have shape"):
        MagnetFieldSample("bad-shape", tube, values, values[:, :-1])
    nonfinite = values.copy()
    nonfinite[0, 0, 0] = np.nan
    with pytest.raises(ValueError, match="b_global must be finite"):
        MagnetFieldSample("bad-value", tube, nonfinite, values)
    with pytest.raises(ValueError, match="supplied together"):
        MagnetFieldSample("half-a", tube, values, values, a_global=values)


def test_quadrupole_multipole_is_recovered_in_local_frame():
    gradient = 7.5
    tube = _straight_tube(circular_transverse_offsets(0.01, 24))

    def quadrupole(points):
        return np.column_stack((gradient * points[:, 1],
                                gradient * points[:, 0],
                                np.zeros(points.shape[0])))

    sample = sample_field_engine(MagnetFieldEngine("quadrupole", quadrupole), tube)
    coefficients = transverse_multipole_spectrum(sample, maximum_order=4)
    np.testing.assert_allclose(coefficients[:, 1], gradient, atol=2.0e-13)
    np.testing.assert_allclose(coefficients[:, [0, 2, 3]], 0.0, atol=3.0e-12)


def test_multipole_fit_accepts_nonuniform_circle_samples():
    radius = 0.01
    angles = np.array([
        0.00, 0.17, 0.61, 1.04, 1.77, 2.11,
        2.83, 3.42, 4.08, 4.71, 5.29, 5.91,
    ])
    offsets = radius * np.column_stack((np.cos(angles), np.sin(angles)))
    tube = _straight_tube(offsets)
    expected = np.array([0.2 + 0.1j, 7.5 - 0.3j, -12.0 + 2.0j])

    def field(points):
        coordinate = points[:, 0] + 1j * points[:, 1]
        value = sum(
            coefficient * coordinate ** power
            for power, coefficient in enumerate(expected)
        )
        return np.column_stack((value.imag, value.real, np.zeros(value.size)))

    sample = sample_field_engine(MagnetFieldEngine("nonuniform", field), tube)
    coefficients = transverse_multipole_spectrum(sample, maximum_order=3)
    np.testing.assert_allclose(
        coefficients,
        np.tile(expected, (tube.station_count, 1)),
        atol=2.0e-12,
    )


def test_multipole_fit_rejects_rank_deficient_circle_samples():
    offsets = np.tile([[0.01, 0.0]], (8, 1))
    tube = _straight_tube(offsets)
    values = np.zeros((tube.station_count, tube.transverse_point_count, 3))
    sample = MagnetFieldSample("rank-deficient", tube, values, values)
    with pytest.raises(ValueError, match="full-rank"):
        transverse_multipole_spectrum(sample, maximum_order=4)


def test_radial_field_index_recovers_power_law():
    radius = np.geomspace(0.01, 0.1, 21)
    sampled_radius, index = radial_field_index(radius, 3.0 * radius ** 2.5)
    np.testing.assert_allclose(sampled_radius, radius[1:-1])
    np.testing.assert_allclose(index, 2.5, atol=2.0e-14)


def test_left_handed_observation_frame_is_rejected():
    offsets = circular_transverse_offsets(0.01, 8)
    s = np.array([0.0])
    with pytest.raises(ValueError, match="tangent x normal"):
        CurvilinearObservationTube(
            station_s=s, center=np.zeros((1, 3)), tangent=np.array([[0., 0., 1.]]),
            normal=np.array([[1., 0., 0.]]), binormal=np.array([[0., -1., 0.]]),
            transverse_offsets=offsets,
        )
