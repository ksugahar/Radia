"""Guards: wall-function branches and contextual wall constants.
Assumes: ModelIR 1.1.0 describes separate viscous and log branches.
"""
import pytest
from pxr import Sdf, Usd

from radia_mcp.modelir import usd_io  # Register the USD schemas before authoring records.
from radia_mcp.modelir.flow_laws import (
    jayatilleke_shift, thermal_wall_heat_flux, thermal_wall_t_plus, validate_flow_laws,
    wall_function_u_plus,
)
from test_modelir_acoustic_laws import api, record, round_trip
from radia_mcp.modelir.names import require_known_names


def test_wall_function_branches():
    for y_plus, expected in [(3, 3), (5, 5), (30, 13.996055), (200, 18.738855)]:
        assert wall_function_u_plus(y_plus, 9, .4) == pytest.approx(expected)
    with pytest.raises(ValueError, match="undefined"):
        wall_function_u_plus(15, 9, .4)


@pytest.mark.parametrize("version, treatment, formulation, log_constant, karman, error", [
    ("1.1.0", True, "fluid", 9., .4, None),
    ("1.1.0", True, "fluid", None, None, None),
    ("1.1.0", False, "fluid", 9., None, "requires"),
    ("1.1.0", True, "electrostatic", None, .4, "requires"),
    ("1.1.0", True, "fluid", 0., .4, "positive"),
    ("1.1.0", True, "fluid", 9., float("inf"), "finite"),
    ("1.0.0", False, "fluid", 9., None, None),
    (None, False, "fluid", 9., None, "requires"),
])
def test_wall_constant_context(version, treatment, formulation, log_constant, karman, error):
    stage = Usd.Stage.CreateInMemory()
    field = stage.DefinePrim("/Flow")
    stage.SetDefaultPrim(field)
    if version:
        field.CreateAttribute("model:irVersion", Sdf.ValueTypeNames.String).Set(version)
    field.AddAppliedSchema("FieldAPI")
    field.GetAttribute("field:formulation").Set(formulation)
    if treatment:
        field.GetAttribute("field:wallTreatment").Set("two_layer_wolfshtein_wall_function")
    for name, value in [("field:wallLogConstant", log_constant), ("field:wallKarmanConstant", karman)]:
        if value is not None:
            assert field.GetAttribute(name).Set(value)
    if error:
        with pytest.raises(ValueError, match=error):
            validate_flow_laws(stage)
    else:
        layer = Sdf.Layer.CreateAnonymous(".usda")
        assert layer.ImportFromString(stage.GetRootLayer().ExportToString())
        reopened = Usd.Stage.Open(layer)
        require_known_names(reopened)
        validate_flow_laws(reopened)



def test_power_mean_wall_function():
    for y_plus, expected in [(0.9, .9), (1, .9943991728), (5, 4.6482045659),
                             (11, 8.5142692229), (30, 13.2412250505), (100, 16.9255306026)]:
        assert wall_function_u_plus(y_plus, 9, .4, blending_exponent=2.5) == pytest.approx(expected)
    with pytest.raises(ValueError, match="wall log constant"):
        wall_function_u_plus(5, 1, .4, blending_exponent=2.5)


@pytest.mark.parametrize("prandtl,shift,expected", [
    (.71, -1.4914608448, (.7093535142, 5.7933295222, 13.1780117009)),
    (7, 45.1096645749, (6.9027391257, 44.6027239862, 52.7945325650)),
])
def test_kader_wall_function(prandtl, shift, expected):
    assert jayatilleke_shift(prandtl, .85) == pytest.approx(shift)
    actual = [thermal_wall_t_plus(y, prandtl, .85, 9, .4, blending="kader") for y in (1, 10, 100)]
    assert actual == pytest.approx(expected)
    assert thermal_wall_t_plus(0, prandtl, .85, 9, .4, blending="kader") == 0


def test_unblended_thermal_branches_and_viscous_flux_limit():
    assert thermal_wall_t_plus(1, .71, .85, 9, .4) == pytest.approx(.71)
    assert thermal_wall_t_plus(100, .71, .85, 9, .4) == pytest.approx(13.1873471540)
    with pytest.raises(ValueError, match="transition"):
        thermal_wall_t_plus(10, .71, .85, 9, .4)
    args = (1.2, 1000, 1.5e-5, .71, .85, 9, .4)
    expected = 1.2 * 1000 * (1.5e-5 / .71) * 10 / .01
    for energy in (0, 1e-16):
        assert thermal_wall_heat_flux(310, 300, .01, energy, *args, blending="kader") == pytest.approx(expected)
    with pytest.raises(ValueError, match="distance"):
        thermal_wall_heat_flux(310, 300, 0, 0, *args, blending="kader")


@pytest.mark.parametrize("case,error", [
    ("power_mean", None), ("exponent_zero", "wallBlendingExponent"),
    ("exponent_missing", "wallBlendingExponent"), ("exponent_only", "wallBlending"),
    ("wrong_wall", "wallBlending"), ("bad_blend", "wallBlending"),
    ("kader", None), ("unblended_thermal", None), ("scalar", "thermal field"),
    ("no_advection", "advectingField"), ("no_treatment", "thermalWallTreatment"),
    ("bad_thermal_blend", "thermalWallBlending"), ("bad_thermal_treatment", "thermalWallTreatment"),
    ("legacy", None),
])
def test_wall_blending_usd(case, error):
    stage = record()
    flow = api(stage, "Flow", "FieldAPI", [("field:formulation", "fluid")])
    if case in {"power_mean", "exponent_zero", "exponent_missing", "exponent_only",
                "wrong_wall", "bad_blend", "legacy"}:
        if case not in {"wrong_wall", "legacy"}:
            flow.GetAttribute("field:wallTreatment").Set("two_layer_wolfshtein_wall_function")
        if case != "exponent_only":
            flow.GetAttribute("field:wallBlending").Set("invalid" if case == "bad_blend" else "power_mean")
        if case != "exponent_missing":
            flow.GetAttribute("field:wallBlendingExponent").Set(0 if case == "exponent_zero" else 2.5)
        if case == "legacy":
            stage.GetDefaultPrim().GetAttribute("model:irVersion").Set("1.0.0")
    else:
        thermal = api(stage, "Thermal", "FieldAPI",
                      [("field:formulation", "passive_scalar" if case == "scalar" else "thermal")])
        if case != "no_advection":
            thermal.GetRelationship("field:advectingField").SetTargets([flow.GetPath()])
        if case != "no_treatment":
            thermal.GetAttribute("field:thermalWallTreatment").Set(
                "invalid" if case == "bad_thermal_treatment" else "jayatilleke_wall_function"
            )
        if case != "unblended_thermal":
            thermal.GetAttribute("field:thermalWallBlending").Set(
                "invalid" if case == "bad_thermal_blend" else "kader"
            )
    reopened = round_trip(stage, check_names=not error)
    if error:
        with pytest.raises(ValueError, match=error):
            validate_flow_laws(reopened)
    else:
        validate_flow_laws(reopened)
