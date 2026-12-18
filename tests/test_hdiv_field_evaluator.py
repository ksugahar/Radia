"""Fast contracts for the persistent C++ HDiv exterior-field evaluator."""

from itertools import combinations
import json
from pathlib import Path

import numpy as np
import pytest

rp = pytest.importorskip("radia._radia_pybind")


def _empty_images():
    return np.empty(0, dtype=np.int32), np.empty(0, dtype=float)


def _cloud(xyz, strength, *, masks=None, signs=None, theta=0.05,
           tree_rtol=1.0e-5):
    if masks is None:
        masks, signs = _empty_images()
    return rp._HDivFieldEvaluator.from_cloud(
        np.ascontiguousarray(xyz, dtype=float),
        np.ascontiguousarray(strength, dtype=float),
        np.ascontiguousarray(masks, dtype=np.int32),
        np.ascontiguousarray(signs, dtype=float),
        16, theta, 2, 1, tree_rtol, 8,
    )


def test_numpy_direct_buffer_and_ima_one_call_match_reference():
    rng = np.random.default_rng(12)
    xyz = rng.uniform(-0.5, 0.5, (80, 3))
    strength = rng.normal(size=80)
    obs = rng.uniform(1.0, 2.0, (12, 3))
    plain = _cloud(xyz, strength)
    direct = np.asarray(plain.field(obs, "direct"))

    delta = obs[:, None, :] - xyz[None, :, :]
    r2 = np.einsum("nqi,nqi->nq", delta, delta)
    reference = np.einsum("q,nqi,nq->ni", strength, delta, r2**-1.5)
    assert np.allclose(direct, reference, rtol=2e-14, atol=2e-14)

    masks = np.array([1, 4, 5], dtype=np.int32)
    signs = np.array([1.0, -1.0, -1.0])
    images = _cloud(xyz, strength, masks=masks, signs=signs)
    got = np.asarray(images.field(obs, "direct"))
    expected = direct.copy()
    for mask, sign in zip(masks, signs):
        axes = [axis for axis in range(3) if mask & (1 << axis)]
        reflected = obs.copy()
        reflected[:, axes] *= -1.0
        contribution = np.asarray(plain.field(reflected, "direct"))
        contribution[:, axes] *= -1.0
        expected += sign*contribution
    assert np.allclose(got, expected, rtol=2e-14, atol=2e-14)
    assert images.stats()["image_count"] == 3
    assert images.candidate_algorithm_for(10_000_000) == "direct"


def test_quadrupole_tree_matches_direct_for_far_cloud():
    rng = np.random.default_rng(8)
    xyz = rng.uniform(-0.5, 0.5, (2000, 3))
    strength = rng.uniform(0.1, 1.0, 2000)
    obs = rng.uniform(2.0, 3.0, (200, 3))*rng.choice([-1.0, 1.0], (200, 3))
    evaluator = _cloud(xyz, strength)
    direct = np.asarray(evaluator.field(obs, "direct"))
    tree = np.asarray(evaluator.field(obs, "tree"))
    relative = np.linalg.norm(tree-direct, axis=1)/np.linalg.norm(direct, axis=1)
    assert relative.max() < 5.0e-6
    assert evaluator.stats()["tree_nodes"] > 1


def test_auto_rejects_inaccurate_signed_tree():
    rng = np.random.default_rng(2)
    xyz = rng.uniform(-0.5, 0.5, (1200, 3))
    strength = rng.normal(size=1200)
    strength -= strength.mean()
    obs = rng.uniform(1.5, 2.5, (64, 3))*rng.choice([-1.0, 1.0], (64, 3))
    # Deliberately loose geometry opening plus strict probe tolerance: forced
    # tree is inaccurate for this cancellation-heavy cloud, so auto must use
    # the exact direct path.
    evaluator = _cloud(xyz, strength, theta=0.2, tree_rtol=1.0e-10)
    direct = np.asarray(evaluator.field(obs, "direct"))
    tree = np.asarray(evaluator.field(obs, "tree"))
    automatic = np.asarray(evaluator.field(obs, "auto"))
    assert np.linalg.norm(tree-direct) > 1.0e-8*np.linalg.norm(direct)
    assert np.array_equal(automatic, direct)


def test_large_cloud_parallel_batch_matches_serial_sized_chunks():
    rng = np.random.default_rng(17)
    xyz = rng.uniform(-0.5, 0.5, (500, 3))
    strength = rng.normal(size=500)
    obs = rng.uniform(1.0, 2.0, (2100, 3))
    evaluator = _cloud(
        xyz, strength,
        masks=np.array([1, 2, 4], dtype=np.int32),
        signs=np.array([1.0, -1.0, 1.0]),
    )

    # 500 sources * 2100 targets * (physical + 3 images) exceeds the
    # production parallel threshold.  Chunks of 100 targets take the serial
    # cloud path.  Each target retains the same source summation order, so the
    # two execution policies must be bitwise identical.
    bulk = np.asarray(evaluator.field(obs, "direct"))
    chunked = np.vstack([
        np.asarray(evaluator.field(obs[start:start+100], "direct"))
        for start in range(0, len(obs), 100)
    ])
    assert np.array_equal(bulk, chunked)


def test_large_cloud_one_point_direct_matches_reference():
    """Orbit tracking keeps a large direct cloud numerically exact."""
    rng = np.random.default_rng(91)
    xyz = rng.uniform(-0.5, 0.5, (5000, 3))
    strength = rng.normal(size=5000)
    observation = np.array([[1.8, -1.6, 1.4]])
    evaluator = _cloud(xyz, strength)

    direct = np.asarray(evaluator.field(observation, "direct"))
    delta = observation[:, None, :] - xyz[None, :, :]
    r2 = np.einsum("nqi,nqi->nq", delta, delta)
    reference = np.einsum("q,nqi,nq->ni", strength, delta, r2**-1.5)

    assert np.allclose(direct, reference, rtol=2.0e-13, atol=2.0e-13)


def test_field_input_shape_is_checked():
    evaluator = _cloud(np.array([[0.0, 0.0, 0.0]]), np.array([1.0]))
    with pytest.raises(RuntimeError, match="shape"):
        evaluator.field(np.zeros(3), "direct")


def test_affine_fields_near_source_edges_and_vertices():
    """Guards: constant and linear simplex fields retain FP64 near-edge accuracy.

    Assumes: one affine source per field evaluation, so the local field norm
    equals the sum of source field norms. The reference integrates the original
    Coulomb kernel independently at 55-digit working precision.
    """
    fixture = Path(__file__).parent / "fixtures" / "generate_hdiv_near_field_reference.json"
    rows = json.loads(fixture.read_text(encoding="utf-8"))
    simplex = [[0., 0., 0.], [1., 0., 0.], [0., 1., 0.], [0., 0., 1.]]
    evaluators = {}
    for row in rows:
        kind, gradient = row["kind"], tuple(row["gradient"])
        vertices = np.asarray(row.get("vertices", simplex[:3] if kind == "tri" else simplex))
        key = kind, gradient, tuple(vertices.ravel())
        if key not in evaluators:
            volume = np.empty((0, 16))
            surface = np.empty((0, 22))
            if kind == "tet":
                volume = np.array([[*np.ravel(vertices), 1., *gradient]])
            else:
                surface = np.array([[*np.ravel(vertices[:3]), 1., *gradient, *np.zeros(9)]])
            evaluators[key] = rp._HDivFieldEvaluator.from_tet(volume, surface)
        point = row["observation"]
        actual = np.asarray(evaluators[key].field(np.array([point]), "direct"))[0]
        expected = np.asarray(row["field"], dtype=float)
        relative_error = np.linalg.norm(actual - expected) / np.linalg.norm(expected)
        edges = np.array(list(combinations(vertices, 2)))
        directions = edges[:, 1] - edges[:, 0]
        lengths = np.linalg.norm(directions, axis=1)
        offsets = point - edges[:, 0]
        fraction = np.clip(np.einsum("ij,ij->i", offsets, directions) / lengths**2, 0, 1)
        distance = np.min(np.linalg.norm(offsets - fraction[:, None] * directions, axis=1))
        bound = max(1e-13, 10 * np.finfo(float).eps * np.max(lengths) / distance)
        assert relative_error <= bound, (
            f"{kind} gradient {gradient} at {point}: got {actual}, expected {expected}, "
            f"relative error {relative_error:.3e}"
        )
