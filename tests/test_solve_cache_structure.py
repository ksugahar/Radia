"""Regressions for the native Solve interaction cache."""
import os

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


@pytest.mark.parametrize("mutation", ["membership", "transform", "material"])
def test_solve_rebuilds_interaction_after_structure_change(mutation):
    """Guards: solving after a nested edit uses the final model's interaction."""
    target = native._analytic_extrusion(0, 1, [[0, 0], [1, 0], [0, 1]], "z", [0, 0, 0])
    native._test_native_apply_material(target, radia.LinearMaterial(1.5))
    source = radia.magnet_box([2, 0, 0], [1, 1, 1], [0, 0, 2e5])
    members = [target] if mutation == "membership" else [target, source]
    inner = native._test_native_compound(members)
    model = native._test_native_compound([inner])
    radia.Solve(model, 1e-9, 200)

    if mutation == "membership":
        native._test_native_add_to_container(inner, [source])
    elif mutation == "transform":
        source.Move([3, 0, 0])
    else:
        source.mat = radia.LinearMaterial(1.7)
        with pytest.raises(RuntimeError, match="Mesh-less soft iron"):
            radia.Solve(model, 1e-9, 200)
        fresh = native._test_native_compound([inner])
        with pytest.raises(RuntimeError, match="Mesh-less soft iron"):
            radia.Solve(fresh, 1e-9, 200)
        return

    radia.Solve(model, 1e-9, 200)
    actual = native._test_native_object_magnetization(target)["magnetization"][2]
    fresh = native._test_native_compound([inner])
    radia.Solve(fresh, 1e-9, 200)
    expected = native._test_native_object_magnetization(target)["magnetization"][2]
    assert actual == pytest.approx(expected, rel=1e-7, abs=1e-8)


def test_solve_reuses_interaction_after_fixed_source_magnetization_change():
    """Guards: updating a fixed source refreshes its field and keeps the matrix."""
    target = native._analytic_extrusion(0, 1, [[0, 0], [1, 0], [0, 1]], "z", [0, 0, 0])
    native._test_native_apply_material(target, radia.LinearMaterial(1.5))
    source = radia.magnet_box([2, 0, 0], [1, 1, 1], [0, 0, 2e5])
    model = native._test_native_compound([target, source])
    radia.Solve(model, 1e-9, 200)
    original = native._test_native_object_magnetization(target)["magnetization"][2]

    source.magnetization = [0, 0, 4e5]
    radia.Solve(model, 1e-9, 200)
    assert radia.GetSolveStats()["t_matrix_build"] == 0
    assert native._test_native_object_magnetization(target)["magnetization"][2] != pytest.approx(original)
