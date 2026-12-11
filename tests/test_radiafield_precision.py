"""FieldCoefficient(precision=...) configures Radia's B/A precision instead of failing."""
import numpy as np
import pytest

ng = pytest.importorskip("ngsolve")
import radia  # noqa: E402

DEFAULT = "PrcB->0.0001,PrcA->0.001"  # radTCompCriterium defaults


@pytest.fixture(autouse=True)
def restore_precision():
    radia.SetLengthRandomization(False)
    yield
    radia.SetFieldPrecision(DEFAULT)
    radia.SetLengthRandomization(True)


def arc():
    radia._test_reset_registry()
    return radia.ArcCurrent([0, 0, 0], [0.035, 0.070], [0.2, 1.8], 0.105, 4, "man", "z", 1e6)


@pytest.mark.parametrize("precision", [1e-4, 1e-6, 1e-9, 2.5e-13])
def test_precision_is_accepted_at_any_positive_magnitude(precision):
    field = radia.FieldCoefficient(arc(), "b", precision=precision)
    assert field.precision == precision
    with ng.TaskManager():
        mesh = ng.Mesh(ng.unit_cube.GenerateMesh(maxh=0.5))
        value = np.asarray(field(mesh(0.5, 0.5, 0.5)))
    assert np.all(np.isfinite(value)) and np.linalg.norm(value) > 0


@pytest.mark.parametrize("field_type", ["b", "h", "a", "m", "phi"])
def test_precision_works_for_every_field_type(field_type):
    radia.FieldCoefficient(arc(), field_type, precision=1e-7)


def test_precision_does_not_change_the_arc_field():
    with ng.TaskManager():
        mesh = ng.Mesh(ng.unit_cube.GenerateMesh(maxh=0.5))
        point = mesh(0.2, 0.3, 0.4)
        plain = np.asarray(radia.FieldCoefficient(arc(), "b")(point))
        radia.SetFieldPrecision(DEFAULT)
        tight = np.asarray(radia.FieldCoefficient(arc(), "b", precision=1e-9)(point))
    np.testing.assert_array_equal(plain, tight)


@pytest.mark.parametrize("precision", [0.0, -1e-6, float("nan"), float("inf")])
def test_invalid_precision_fails_before_touching_radia(precision):
    with pytest.raises(ValueError, match="precision"):
        radia.FieldCoefficient(arc(), "b", precision=precision)
