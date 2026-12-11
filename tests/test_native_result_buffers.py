"""Regression checks for shape-dependent native result buffers."""
import os

import numpy as np
import pytest

source_only = os.environ.get("RADIA_SOURCE_ONLY_CONTRACTS") == "1"
pytestmark = pytest.mark.skipif(source_only, reason="requires the native Radia extension")
if not source_only:
    import radia


@pytest.fixture(autouse=True)
def clean_registry():
    radia.UtiDelAll()
    yield
    radia.UtiDelAll()


@pytest.mark.parametrize("layout", ["fixed", "mixed", "single", "nested"])
def test_object_magnetization_matches_individual_objects(layout):
    """Guards: ObjM sizes its result by output rows, including zero-DOF objects."""
    magnets = [
        radia.ObjRecMag([3 * i, 0, 0], [1, 1, 1], [0, 0, 1e5 + i])
        for i in range(5)
    ]
    if layout == "mixed":
        radia.MatApl(magnets[0], radia.MatLin(1.5))
    else:
        assert radia.ObjDegFre(magnets[0]) == 0
    results = [radia.ObjM(magnet) for magnet in magnets]
    if layout == "single":
        assert radia.ObjM(radia.ObjCnt(magnets[:1])) == results[0]
        return
    if layout == "nested":
        group = radia.ObjCnt([radia.ObjCnt(magnets[:2]), radia.ObjCnt(magnets[2:])])
    else:
        group = radia.ObjCnt(magnets)
    expected = [(row["center"], row["magnetization"]) for row in results]
    np.testing.assert_allclose(radia.ObjM(group), expected, rtol=1e-8, atol=1e-10)


def test_center_field_handles_group_output():
    """Guards: ObjCenFld can receive every native row before returning the first."""
    first = radia.ObjRecMag([0, 0, 0], [1, 1, 1], [0, 0, 1e5])
    second = radia.ObjRecMag([3, 0, 0], [1, 1, 1], [0, 0, 2e5])
    group = radia.ObjCnt([first, second])
    magnetization = radia.ObjM(first)
    actual = radia.ObjCenFld(group, "m")
    np.testing.assert_allclose(actual["center"], magnetization["center"], atol=1e-10)
    np.testing.assert_allclose(actual["field"], magnetization["magnetization"], rtol=1e-8)


def test_field_line_uses_native_default_point_count():
    """Guards: the native 101-point default cannot overflow a one-point buffer."""
    magnet = radia.ObjRecMag([0, 0, 0], [1, 1, 1], [0, 0, 1e5])
    start, stop = [2, 0, 1], [3, 0, 1]
    actual = radia.FldLst(magnet, "bz", start, stop, 1)
    expected = radia.FldLst(magnet, "bz", start, stop, 101)
    np.testing.assert_allclose(actual, expected, rtol=1e-7, atol=1e-10)


@pytest.mark.parametrize("repeats", [1, 2])
def test_field_integral_handles_multiple_vector_selectors(repeats):
    """Guards: a combined integral selector can return more than three values."""
    magnet = radia.ObjRecMag([0, 0, 0], [1, 1, 1], [0, 0, 1e5])
    start, stop = [2, 0, 1], [3, 0, 1]
    expected = radia.FldInt(magnet, "fin", "ib", start, stop) + radia.FldInt(
        magnet, "fin", "ih", start, stop
    )
    actual = radia.FldInt(magnet, "fin", "ibih" * repeats, start, stop)
    np.testing.assert_allclose(actual, expected * repeats, rtol=1e-7, atol=1e-10)

def test_material_response_handles_repeated_components():
    """Guards: the output can contain more than three selected components."""
    material = radia.MatLin(1.5)
    field = [1.0, 2.0, 3.0]
    expected = radia.MatMvsH(material, "mxmymz", field)
    np.testing.assert_allclose(
        radia.MatMvsH(material, "mxmymz" * 4, field), np.tile(expected, 4)
    )


def test_line_serializer_handles_multiple_vectors():
    """Guards: combined selectors can emit more than 14 values per sample."""
    magnet = radia.ObjRecMag([0, 0, 0], [1, 1, 1], [0, 0, 1e5])
    first, last = [2, 0, 1], [3, 0, 1]
    selectors = "bhamj"
    expected = np.concatenate(
        [radia.FldLst(magnet, selector, first, last, 3) for selector in selectors], axis=1
    )
    np.testing.assert_allclose(radia.FldLst(magnet, selectors, first, last, 3), expected)


def test_interaction_matrix_requires_build_matrix_handle():
    """Guards: zero is rejected even with an interaction matrix in the cache."""
    target = radia.ObjThckPgn(0, 1, [[0, 0], [1, 0], [0, 1]], "z", [0, 0, 0])
    radia.MatApl(target, radia.MatLin(1.5))
    handle = radia.BuildMatrix(target)
    matrix, dof = radia.GetInteractMatrix(handle)
    assert matrix.shape == (dof, dof)
    assert matrix.flags.c_contiguous
    with pytest.raises(RuntimeError, match="Element with that key does not exist"):
        radia.GetInteractMatrix(0)
