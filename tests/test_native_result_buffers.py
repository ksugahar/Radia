"""Regression checks for shape-dependent native result buffers."""
import os

import numpy as np
import pytest

source_only = os.environ.get("RADIA_SOURCE_ONLY_CONTRACTS") == "1"
pytestmark = pytest.mark.skipif(source_only, reason="requires the native Radia extension")
if not source_only:
    import radia
    from radia import _radia_pybind as native


@pytest.fixture(autouse=True)
def clean_registry():
    radia._test_reset_registry()
    yield
    radia._test_reset_registry()


@pytest.mark.parametrize("layout", ["fixed", "mixed", "single", "nested"])
def test_object_magnetization_matches_individual_objects(layout):
    """Guards: the native magnetization buffer sizes its result by output rows, including zero-DOF objects."""
    magnets = [
        radia.magnet_box([3 * i, 0, 0], [1, 1, 1], [0, 0, 1e5 + i])
        for i in range(5)
    ]
    if layout == "mixed":
        magnets[0].mat = radia.LinearMaterial(1.5)
    else:
        assert magnets[0].ndof == 0
    results = [native._test_native_object_magnetization(magnet) for magnet in magnets]
    if layout == "single":
        assert native._test_native_object_magnetization(radia.Compound(magnets[:1])) == results[0]
        return
    if layout == "nested":
        group = radia.Compound([radia.Compound(magnets[:2]), radia.Compound(magnets[2:])])
    else:
        group = radia.Compound(magnets)
    expected = [(row["center"], row["magnetization"]) for row in results]
    np.testing.assert_allclose(native._test_native_object_magnetization(group), expected, rtol=1e-8, atol=1e-10)


def test_center_field_handles_group_output():
    """Guards: the native center-field buffer holds all rows before selecting the first."""
    first = radia.magnet_box([0, 0, 0], [1, 1, 1], [0, 0, 1e5])
    second = radia.magnet_box([3, 0, 0], [1, 1, 1], [0, 0, 2e5])
    group = radia.Compound([first, second])
    actual = native._test_native_center_field(group, "m")
    np.testing.assert_allclose(actual["center"], first.center, atol=1e-10)
    np.testing.assert_allclose(actual["field"], first.magnetization, rtol=1e-8)


@pytest.mark.parametrize("repeats", [1, 2])
def test_field_integral_handles_multiple_vector_selectors(repeats):
    """Guards: a combined integral selector can return more than three values."""
    magnet = radia.magnet_box([0, 0, 0], [1, 1, 1], [0, 0, 1e5])
    start, stop = [2, 0, 1], [3, 0, 1]
    expected = radia.IntegrateField(magnet, "b", start, stop) + radia.IntegrateField(
        magnet, "h", start, stop
    )
    actual = radia.IntegrateField(magnet, "bh" * repeats, start, stop)
    np.testing.assert_allclose(actual, expected * repeats, rtol=1e-7, atol=1e-10)

def test_material_response_handles_repeated_components():
    """Guards: the output can contain more than three selected components."""
    material = radia.LinearMaterial(1.5)
    field = [1.0, 2.0, 3.0]
    expected = material.Magnetization(field, component="mxmymz")
    np.testing.assert_allclose(
        material.Magnetization(field, component="mxmymz" * 4), np.tile(expected, 4)
    )


def test_interaction_matrix_requires_build_matrix_handle():
    """Guards: zero is rejected even with an interaction matrix in the cache."""
    target = native._analytic_extrusion(0, 1, [[0, 0], [1, 0], [0, 1]], "z", [0, 0, 0])
    native._test_native_apply_material(target, radia.LinearMaterial(1.5))
    interaction = radia.InteractionMatrix(target)
    matrix, dof = interaction.ToDense(), interaction.ndof
    assert matrix.shape == (dof, dof)
    assert matrix.flags.c_contiguous
    with pytest.raises(RuntimeError, match="Element with that key does not exist"):
        native._test_interaction_matrix_to_dense(0)
