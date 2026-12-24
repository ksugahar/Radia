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


@pytest.mark.parametrize("space,depth,rule,error", [
    ("planar", .01, "edge_midpoints", None),
    ("planar", -.01, "edge_midpoints", "field:thickness"),
    ("planar", float("inf"), "edge_midpoints", "field:thickness"),
    ("three_dimensional", .01, "edge_midpoints", "planar"),
    ("planar", .01, "unknown", "field:surfaceQuadrature"),
])
def test_field_depth_and_surface_rule(heat, space, depth, rule, error):
    """Guards: field depth replaces required space depth, and surface rule is typed.

    Assumes: a planar heat source needs depth to turn total power into density.
    """
    from pxr import Sdf

    from test_modelir_acoustic_laws import round_trip

    stage, root, field, _ = heat
    root.CreateAttribute("model:irVersion", Sdf.ValueTypeNames.String).Set("1.1.0")
    root.GetAttribute("space:kind").Set(space)
    assert field.GetAttribute("field:thickness").Set(depth)
    assert field.GetAttribute("field:surfaceQuadrature").Set(rule)
    stage = round_trip(stage, check_names=not error)
    if error:
        with pytest.raises(ValueError, match=error):
            validate_laws(stage)
    else:
        validate_laws(stage)
    root = stage.GetDefaultPrim()
    root.GetAttribute("model:irVersion").Set("1.0.0")
    root.GetAttribute("space:thickness").Set(.02)
    validate_laws(stage)


def test_region_depth_precedence(heat):
    """Guards: a region's depth overrides its field and space depths.

    Assumes: all thicknesses are authored on the same planar model.
    """
    from radia_mcp.modelir.field_geometry import field_thickness

    stage, root, field, _ = heat
    root.GetAttribute("space:kind").Set("planar")
    root.GetAttribute("space:thickness").Set(.03)
    field.GetAttribute("field:thickness").Set(.02)
    region = stage.DefinePrim("/Model/Region")
    region.AddAppliedSchema("RegionAPI")
    region.GetAttribute("region:thickness").Set(.01)
    assert field_thickness(field, root, region=region) == .01
    assert field_thickness(field, root) == .02
