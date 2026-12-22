"""Guards: prescribed outlet records and the sign of fan pressure rise.
Assumes: volume flow is outward positive and fan pressure is face-average static.
"""
import pytest
from pxr import Sdf, Usd

from radia_mcp.modelir.flow_laws import fan_outlet_static_pressure, validate_flow_laws
from radia_mcp.modelir.names import require_known_names


def test_fan_pressure_drop():
    rows = [(0, .2), (2e-4, 0)]
    assert fan_outlet_static_pressure(rows, 8.702e-5) == pytest.approx(-.11298)
    assert fan_outlet_static_pressure(rows, 6.247e-5) == pytest.approx(-.13753)
    with pytest.raises(ValueError, match="outside"):
        fan_outlet_static_pressure(rows, 3e-4)


@pytest.mark.parametrize("kind, attributes, error", [
    ("prescribed_normal_outlet_speed", {"outletNormalSpeed": 2.}, None),
    ("prescribed_normal_outlet_speed", {}, "outletNormalSpeed"),
    ("prescribed_normal_outlet_speed", {"outletNormalSpeed": 0.}, "positive"),
    ("prescribed_normal_outlet_speed", {"outletNormalSpeed": 2., "inflowTemperature": 300.}, "admit flow"),
    ("solid_wall", {"outletNormalSpeed": 2.}, "requires prescribed_normal_outlet_speed"),
    ("solid_wall", {"flowDistribution": "uniform_normal_speed"}, "requires prescribed_volume_flow_rate"),
    ("prescribed_volume_flow_rate", {"volumeFlowRate": 1.}, None),
    ("prescribed_volume_flow_rate", {"volumeFlowRate": -1., "inflowTemperature": 300.}, None),
    ("prescribed_volume_flow_rate", {"volumeFlowRate": 1., "inflowTemperature": 300.}, "admit flow"),
    ("prescribed_volume_flow_rate", {"volumeFlowRate": 0.}, "nonzero"),
    ("prescribed_volume_flow_rate", {}, "volumeFlowRate"),
    ("prescribed_volume_flow_rate", {"volumeFlowRate": 1., "flowDistribution": "other"}, "flowDistribution"),
    ("fan_outlet", {"fanPressureFlowTable": [(0, .2), (1, 0)],
                    "pressureFlowInterpolation": "linear", "flowDistribution": "uniform_normal_speed"}, None),
    ("fan_outlet", {"fanPressureFlowTable": [(0, .2), (1, 0)]}, "pressureFlowInterpolation"),
    ("fan_outlet", {"fanPressureFlowTable": [(0, .2)]}, "two"),
    ("fan_outlet", {"fanPressureFlowTable": [(0, .2), (0, .1)]}, "increasing"),
    ("fan_outlet", {"fanPressureFlowTable": [(0, .1), (1, .2)]}, "nonincreasing"),
    ("fan_outlet", {"fanPressureFlowTable": [(-1, .2), (1, .1)]}, "nonnegative"),
    ("fan_outlet", {"fanPressureFlowTable": [(0, .2), (1, -.1)]}, "nonnegative"),
    ("fan_outlet", {"fanPressureFlowTable": [(0, .2), (1, float("nan"))]}, "finite"),
    ("fan_inlet", {"fanPressureFlowTable": [(0, .1)]}, None),
    ("legacy", {"outletNormalSpeed": -1.}, None),
    ("nonfluid", {"outletNormalSpeed": 2.}, "fluid"),
])
def test_outlet_records(kind, attributes, error):
    stage = Usd.Stage.CreateInMemory()
    field = stage.DefinePrim("/Flow")
    stage.SetDefaultPrim(field)
    version = "1.0.0" if kind == "legacy" else "1.1.0"
    field.CreateAttribute("model:irVersion", Sdf.ValueTypeNames.String).Set(version)
    field.AddAppliedSchema("FieldAPI")
    field.GetAttribute("field:formulation").Set("thermal" if kind == "nonfluid" else "fluid")
    boundary = stage.DefinePrim("/Flow/Boundary")
    boundary.AddAppliedSchema("BoundaryConditionAPI")
    if kind in ("legacy", "nonfluid"):
        kind = "prescribed_normal_outlet_speed"
    boundary.GetAttribute("boundary:kind").Set(kind)
    boundary.GetRelationship("boundary:field").SetTargets([field.GetPath()])
    for name, value in attributes.items():
        assert boundary.GetAttribute("boundary:" + name).Set(value)
    if error:
        with pytest.raises(ValueError, match=error):
            validate_flow_laws(stage)
    else:
        layer = Sdf.Layer.CreateAnonymous(".usda")
        assert layer.ImportFromString(stage.GetRootLayer().ExportToString())
        reopened = Usd.Stage.Open(layer)
        require_known_names(reopened)
        validate_flow_laws(reopened)
