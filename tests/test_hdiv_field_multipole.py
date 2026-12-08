"""Guards: mixed near/far routing and direct agreement on a small affine witness."""

import os

import numpy as np
import pytest


native = pytest.mark.skipif(os.environ.get("RADIA_SOURCE_ONLY_CONTRACTS") == "1",
                            reason="requires the compiled Radia field evaluator")

_TETRAHEDRON = np.array([[0., 0., 0.], [1., 0., 0.], [0., 1., 0.], [0., 0., 1.]])
_PROBES = np.array([[.3, .3, -.2], [4.5, 2.7, 1.9], [4.8, 3., 1.7]])


@native
def test_affine_field_multipole_orders_match_direct():
    from radia._radia_pybind import _HDivFieldEvaluator

    volume = np.array([np.r_[_TETRAHEDRON.ravel(), 1., .3, -.2, .5]])
    evaluator = _HDivFieldEvaluator.from_tet(volume, np.empty((0, 22)), [], [])
    probes = _PROBES
    direct = evaluator.field(probes, "direct")
    field = evaluator.field(probes, "multipole")
    assert evaluator.field_pair_counts(probes) == {
        "field_rule": "multipole", "far_pairs": 2, "exact_pairs": 1,
    }
    assert evaluator.field_pair_counts(probes, "direct")["exact_pairs"] == 3
    np.testing.assert_array_equal(field[0], direct[0])
    np.testing.assert_array_less(
        np.linalg.norm(field-direct, axis=1)/np.linalg.norm(direct, axis=1), 1e-6)
    assert np.linalg.norm(field-direct)/np.linalg.norm(direct) <= 1e-7


@native
def test_cloud_uses_exact_pairs_under_multipole_rule():
    from radia._radia_pybind import _HDivFieldEvaluator

    cloud = _HDivFieldEvaluator.from_cloud(_TETRAHEDRON, np.array([1., .3, -.2, .5]), [], [])
    np.testing.assert_array_equal(cloud.field(_PROBES, "multipole"), cloud.field(_PROBES, "direct"))
    assert cloud.field_pair_counts(_PROBES) == {
        "field_rule": "multipole", "far_pairs": 0, "exact_pairs": 12,
    }
