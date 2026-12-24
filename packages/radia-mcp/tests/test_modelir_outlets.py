"""Guards: prescribed outlet records and the sign of fan pressure rise.
Assumes: volume flow is outward positive and fan pressure is face-average static.
"""
import pytest
from pxr import Sdf, Usd

from radia_mcp.modelir import usd_io  # Register the USD schemas before authoring records.
from radia_mcp.modelir.flow_laws import (
    fan_outlet_static_pressure, internal_fan_return_pressure,
    internal_fan_return_value, internal_fan_uniform_transfer, validate_flow_laws,
)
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
    layer = Sdf.Layer.CreateAnonymous(".usda")
    assert layer.ImportFromString(stage.GetRootLayer().ExportToString())
    reopened = Usd.Stage.Open(layer)
    if error:
        with pytest.raises(ValueError, match=error):
            validate_flow_laws(reopened)
    else:
        require_known_names(reopened)
        validate_flow_laws(reopened)


def test_internal_fan_reference_values():
    """Guards: the pressure-rise sign and the suction flow weights.
    Assumes: tabulated pressure rise is positive and suction speeds are outward.
    """
    assert internal_fan_return_pressure([(0, 20), (8, 0)], 4, 100) == 110
    assert internal_fan_return_value((1, 1), (1, 3), (300, 320)) == 315
    assert internal_fan_uniform_transfer(4, (1, 3), (2,), (300, 320)) == (1, -2, 315)


@pytest.mark.parametrize("mode, error", [
    ("rate", None), ("planar", None), ("axisymmetric", None), ("table", None), ("no_distribution", None), ("legacy", None),
    ("no_rate_or_table", "exactly one"), ("both", "exactly one"),
    ("zero_rate", "positive"), ("negative_rate", "positive"),
    ("no_interpolation", "pressureFlowInterpolation"),
    ("overlap", "disjoint"), ("no_return", "pairedSupport"),
    ("no_suction", "supports"), ("nonfluid", "fluid"),
    ("bad_distribution", "flowDistribution"),
])
def test_internal_fan_usd(mode, error):
    """Guards: the internal fan record contract after USDA round-trip.
    Assumes: explicit face supports and one linked fluid field.
    """
    stage = Usd.Stage.CreateInMemory()
    field = stage.DefinePrim("/Flow")
    stage.SetDefaultPrim(field)
    field.CreateAttribute("model:irVersion", Sdf.ValueTypeNames.String).Set(
        "1.0.0" if mode == "legacy" else "1.1.0"
    )
    field.AddAppliedSchema("FieldAPI")
    field.GetAttribute("field:formulation").Set("thermal" if mode == "nonfluid" else "fluid")
    boundary = stage.DefinePrim("/Flow/Fan")
    boundary.AddAppliedSchema("BoundaryConditionAPI")
    boundary.GetAttribute("boundary:kind").Set("internal_fan")
    boundary.GetRelationship("boundary:field").SetTargets([field.GetPath()])
    if mode in ("planar", "axisymmetric"):
        field.AddAppliedSchema("ModelSpaceAPI")
        field.GetAttribute("space:kind").Set(mode)
    suction = stage.DefinePrim("/Flow/Suction")
    returns = stage.DefinePrim("/Flow/Return")
    for support in (suction, returns):
        support.AddAppliedSchema("SupportDescriptorAPI")
        support.GetAttribute("support:kind").Set("edge" if mode in ("planar", "axisymmetric") else "face")
    if mode != "no_suction":
        boundary.GetRelationship("boundary:supports").SetTargets([suction.GetPath()])
    if mode != "no_return":
        partner = suction if mode == "overlap" else returns
        boundary.GetRelationship("boundary:pairedSupport").SetTargets([partner.GetPath()])
    if mode != "no_distribution":
        boundary.GetAttribute("boundary:flowDistribution").Set(
            "bad" if mode == "bad_distribution" else "uniform_normal_speed"
        )
    if mode in ("table", "both", "no_interpolation"):
        boundary.GetAttribute("boundary:fanPressureFlowTable").Set([(0, 20), (8, 0)])
        if mode != "no_interpolation":
            boundary.GetAttribute("boundary:pressureFlowInterpolation").Set("linear")
    if mode not in ("table", "no_interpolation", "no_rate_or_table", "legacy"):
        boundary.GetAttribute("boundary:volumeFlowRate").Set(
            {"zero_rate": 0., "negative_rate": -1.}.get(mode, 4.)
        )
    layer = Sdf.Layer.CreateAnonymous(".usda")
    assert layer.ImportFromString(stage.GetRootLayer().ExportToString())
    reopened = Usd.Stage.Open(layer)
    if error:
        with pytest.raises(ValueError, match=error):
            require_known_names(reopened)
            validate_flow_laws(reopened)
    else:
        require_known_names(reopened)
        validate_flow_laws(reopened)
