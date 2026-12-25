"""Guards: inlet state records and inlet-outlet gauge pressure.
Assumes: the dynamic pressure uses the full velocity vector.
"""
import pytest
from pxr import Sdf, Usd

from radia_mcp.modelir import usd_io  # Register the USD schemas before authoring records.
from radia_mcp.modelir.flow_laws import inlet_outlet_static_pressure, validate_flow_laws
from radia_mcp.modelir.names import require_known_names


def test_inlet_outlet_pressure():
    assert inlet_outlet_static_pressure(100, 2, (3, 4, 0), entering=True) == 75
    assert inlet_outlet_static_pressure(100, 2, (3, 4, 0), entering=False) == 100


@pytest.mark.parametrize("kind, regime, intensity, length, ratio, temperature, error", [
    ("inlet_outlet", "turbulent", .1, 1., None, 300., None),
    ("inlet_outlet", "laminar", None, None, None, None, None),
    ("solid_wall", "laminar", None, None, None, 300., "admit flow"),
    ("inlet_outlet", "laminar", .1, 1., None, None, "turbulent"),
    ("inlet_outlet", "turbulent", .1, 1., 2., None, "exactly one"),
    ("inlet_outlet", "turbulent", None, 1., None, None, "exactly one"),
    ("inlet_outlet", "turbulent", .1, None, None, None, "exactly one"),
    ("inlet_outlet", "laminar", None, None, None, 0., "positive"),
])
def test_inflow_record(kind, regime, intensity, length, ratio, temperature, error):
    stage = Usd.Stage.CreateInMemory()
    root = stage.DefinePrim("/Model")
    stage.SetDefaultPrim(root)
    root.CreateAttribute("model:irVersion", Sdf.ValueTypeNames.String).Set("1.1.0")
    field = stage.DefinePrim("/Model/Flow")
    field.AddAppliedSchema("FieldAPI")
    field.GetAttribute("field:formulation").Set("fluid")
    field.GetAttribute("field:flowRegime").Set(regime)
    boundary = stage.DefinePrim("/Model/Inlet")
    boundary.AddAppliedSchema("BoundaryConditionAPI")
    boundary.GetAttribute("boundary:kind").Set(kind)
    boundary.GetRelationship("boundary:field").SetTargets([field.GetPath()])
    for name, value in zip(("inletTurbulenceIntensity", "inletTurbulenceMixingLength",
                            "inletTurbulentViscosityRatio", "inflowTemperature"),
                           (intensity, length, ratio, temperature)):
        if value is not None:
            boundary.GetAttribute("boundary:" + name).Set(value)
    if error:
        with pytest.raises(ValueError, match=error):
            validate_flow_laws(stage)
        return
    layer = Sdf.Layer.CreateAnonymous(".usda")
    assert layer.ImportFromString(stage.GetRootLayer().ExportToString())
    reopened = Usd.Stage.Open(layer)
    require_known_names(reopened)
    validate_flow_laws(reopened)


def test_inflow_loss_uses_boundary_mean_speed():
    data = dict(loss_coefficient=4.5, mean_speed=.167)
    assert inlet_outlet_static_pressure(0, 1.184, (.2, 0, 0), entering=True,
                                       **data) == pytest.approx(-.097976296)
    with pytest.raises(ValueError, match="requires inflow"):
        inlet_outlet_static_pressure(0, 1.184, (.2, 0, 0), entering=False, **data)


@pytest.mark.parametrize("version, kind, coefficient, error", [
    ("1.1.0", "inlet_outlet", 4.5, None),
    ("1.1.0", "inlet_outlet", 0., None),
    ("1.1.0", "inlet_outlet", -1., "nonnegative"),
    ("1.1.0", "inlet_outlet", float("inf"), "finite"),
    ("1.1.0", "solid_wall", 1., "requires inlet_outlet"),
    ("1.0.0", "solid_wall", 1., None),
])
def test_inflow_loss_record(version, kind, coefficient, error):
    stage = Usd.Stage.CreateInMemory()
    root = stage.DefinePrim("/Model")
    stage.SetDefaultPrim(root)
    root.CreateAttribute("model:irVersion", Sdf.ValueTypeNames.String).Set(version)
    field = stage.DefinePrim("/Model/Flow")
    field.AddAppliedSchema("FieldAPI")
    field.GetAttribute("field:formulation").Set("fluid")
    boundary = stage.DefinePrim("/Model/Opening")
    boundary.AddAppliedSchema("BoundaryConditionAPI")
    boundary.GetAttribute("boundary:kind").Set(kind)
    boundary.GetRelationship("boundary:field").SetTargets([field.GetPath()])
    assert boundary.GetAttribute("boundary:inflowLossCoefficient").Set(coefficient)
    if error:
        with pytest.raises(ValueError, match=error):
            validate_flow_laws(stage)
    else:
        layer = Sdf.Layer.CreateAnonymous(".usda")
        assert layer.ImportFromString(stage.GetRootLayer().ExportToString())
        reopened = Usd.Stage.Open(layer)
        require_known_names(reopened)
        validate_flow_laws(reopened)
