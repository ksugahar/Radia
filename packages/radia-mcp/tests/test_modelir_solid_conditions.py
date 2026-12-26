"""Guards for solid-condition semantics and USD law validation."""

import numpy as np
import pytest

from test_modelir_laws import stage
from pxr import Gf
from radia_mcp.modelir.laws import validate_laws
from radia_mcp.modelir.names import require_known_names


@pytest.fixture
def solid(stage):
    stage.GetDefaultPrim().GetAttribute("model:irVersion").Set("1.2.0")
    boundary = stage.DefinePrim("/Model/SolidBoundary", "Scope")
    assert boundary.AddAppliedSchema("BoundaryConditionAPI")
    for name, paths in (
        ("field", ["/Model/Elastic"]),
        ("supports", ["/Model/Support"]),
        ("pairedSupport", ["/Model/Other"]),
    ):
        assert boundary.GetRelationship("boundary:" + name).SetTargets(paths)
    return stage, boundary


@pytest.fixture
def spring(solid):
    stage, boundary = solid
    for name, value in (
        ("kind", "paired_spring"), ("pairedSpringLaw", "distributed_point_pairs"),
        ("pairedSpringDirection", "longitudinal"), ("pairedSpringStiffness", Gf.Vec3d(8, 0, 0)),
    ):
        assert boundary.GetAttribute("boundary:" + name).Set(value)
    return stage, boundary


def test_spring_law(spring):
    stage, _ = spring
    require_known_names(stage)
    validate_laws(stage)
    stiffness = 8
    direction = np.array([3, 4, 0]) / 5
    weights_a, weights_b = np.array([1, 3]) / 4, np.array([2, 3]) / 5

    def energy(a, b):
        elongation = (b[None, :, :] - a[:, None, :]) @ direction
        return stiffness / 2 * (weights_a @ elongation**2 @ weights_b)

    translation = np.array([2, -1, 3])
    a = np.zeros((2, 3))
    b = np.tile(translation, (2, 1))
    step = 1e-4
    pull = (energy(a, b + step * direction) - energy(a, b - step * direction)) / (2 * step)
    assert pull == pytest.approx(stiffness * (translation @ direction))
    assert energy(b, b) == 0
    varying = np.outer([-3, 1], direction)
    assert energy(varying, a) > 0


@pytest.mark.parametrize("name,value", [
    ("kind", "fixed_displacement"), ("pairedSpringLaw", "other"),
    ("pairedSpringDirection", "global_xyz"), ("pairedSpringDirection", None),
    ("pairedSpringStiffness", Gf.Vec3d(8, 1, 0)), ("pairedSpringStiffness", Gf.Vec3d(0)),
    ("pairedSpringStiffness", Gf.Vec3d(float("inf"), 0, 0)), ("pairedSpringStiffness", None),
])
def test_spring_attribute_refusals(spring, name, value):
    stage, boundary = spring
    attr = boundary.GetAttribute("boundary:" + name)
    assert attr.Clear() if value is None else attr.Set(value)
    with pytest.raises(ValueError, match="boundary:"):
        validate_laws(stage)


@pytest.mark.parametrize("name,paths", [
    ("supports", []), ("pairedSupport", []), ("pairedSupport", ["/Model/Support"]),
    ("pairedSupport", ["/Model/Missing"]), ("field", []),
])
def test_spring_target_refusals(spring, name, paths):
    stage, boundary = spring
    assert boundary.GetRelationship("boundary:" + name).SetTargets(paths)
    with pytest.raises(ValueError, match="boundary:"):
        validate_laws(stage)


def test_spring_version_and_unspecified_law(spring):
    stage, boundary = spring
    stage.GetDefaultPrim().GetAttribute("model:irVersion").Set("1.1.0")
    with pytest.raises(ValueError, match="boundary:pairedSpringLaw"):
        require_known_names(stage)
    assert boundary.RemoveProperty("boundary:pairedSpringLaw")
    require_known_names(stage)
    validate_laws(stage)
