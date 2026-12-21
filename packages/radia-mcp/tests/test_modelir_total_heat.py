"""Guards: total heat power is one power over all supports, never mixed with a density.

Assumes: the reader divides by the volume of its own mesh.
"""
import pytest

pytest.importorskip("pxr")
from pxr import Usd

from radia_mcp.modelir import usd_io  # noqa: F401  (registers the schema)
from radia_mcp.modelir.laws import heat_power_density, validate_laws
from radia_mcp.modelir.names import require_known_names


@pytest.fixture
def heat():
    stage = Usd.Stage.CreateInMemory()
    root = stage.DefinePrim("/Model", "Scope")
    stage.SetDefaultPrim(root)
    root.AddAppliedSchema("ModelSpaceAPI")
    root.GetAttribute("space:kind").Set("three_dimensional")
    field = stage.DefinePrim("/Model/Field", "Scope")
    field.AddAppliedSchema("FieldAPI")
    field.GetAttribute("field:formulation").Set("thermal")
    support = stage.DefinePrim("/Model/Part", "Scope")
    source = stage.DefinePrim("/Model/Heat", "Scope")
    for api in ("SourceAPI", "DistributedSourceAPI"):
        source.AddAppliedSchema(api)
    source.GetRelationship("source:field").SetTargets([field.GetPath()])
    source.GetRelationship("source:supports").SetTargets([support.GetPath()])
    source.GetAttribute("distributedSource:totalHeatPower").Set(10.0)
    return stage, root, field, source


def test_shared_power_uses_the_summed_volume():
    assert heat_power_density(8, [1, 3]) == 2
    coarse = [0.975]
    assert heat_power_density(10, coarse) * sum(coarse) == pytest.approx(10, rel=1e-15)
    for power, volumes in ((float("nan"), [1]), (1, []), (1, [0])):
        with pytest.raises(ValueError):
            heat_power_density(power, volumes)


@pytest.mark.parametrize("power", [10.0, 0.0, -3.0])
def test_total_heat_accepts_heat_and_sink(heat, power):
    stage, _, _, source = heat
    source.GetAttribute("distributedSource:totalHeatPower").Set(power)
    require_known_names(stage)
    validate_laws(stage)


def test_total_heat_rejects_density_wrong_field_and_missing_support(heat):
    stage, _, field, source = heat
    density = source.GetAttribute("distributedSource:volumetricHeating")
    density.Set(1.0)
    with pytest.raises(ValueError, match="incompatible"):
        validate_laws(stage)
    density.Clear()
    field.GetAttribute("field:formulation").Set("elastic")
    with pytest.raises(ValueError, match="source:field"):
        validate_laws(stage)
    field.GetAttribute("field:formulation").Set("thermal")
    source.GetRelationship("source:supports").ClearTargets(True)
    with pytest.raises(ValueError, match="source:supports"):
        validate_laws(stage)


def test_planar_total_heat_needs_thickness(heat):
    stage, root, _, _ = heat
    root.GetAttribute("space:kind").Set("planar")
    with pytest.raises(ValueError, match="space:thickness"):
        validate_laws(stage)
    root.GetAttribute("space:thickness").Set(0.01)
    validate_laws(stage)
