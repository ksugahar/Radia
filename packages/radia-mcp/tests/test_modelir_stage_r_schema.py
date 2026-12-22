"""Neutral schedules and interface laws have no implicit defaults."""
import pytest

pytest.importorskip("pxr")

from radia_mcp.modelir import usd_io
from pxr import Usd


def test_schedule_and_boundary_schema():
    stage = Usd.Stage.CreateInMemory()
    for api, values in [
        ("StudyAPI", {"study:loadSequence": "temperature_stages",
                      "study:loadStepTemperatureMode": "uniform_absolute",
                      "study:mechanicalTemperatureRole": "ignored",
                      "study:loadStepOutput": "every_stage",
                      "study:loadStepState": "continue_previous",
                      "study:timeStepPolicy": "prescribed"}),
        ("BoundaryConditionAPI", {"boundary:convectionModel": "natural_plate",
                                  "boundary:plateFactor": 0.52,
                                  "boundary:characteristicLength": 0.01,
                                  "boundary:normalParticleVelocityMagnitude": 1.0}),
    ]:
        prim = stage.DefinePrim("/" + api)
        assert prim.ApplyAPI(api)
        for name, value in values.items():
            prop = prim.GetAttribute(name)
            assert prop and not prop.IsCustom() and prop.Get() is None
            if isinstance(value, str):
                assert value in prop.GetMetadata("allowedTokens")
            assert prop.Set(value)
    assert prim.GetRelationship("boundary:conductorBodies").SetTargets(["/A", "/B"])
    kinds = prim.GetAttribute("boundary:kind").GetMetadata("allowedTokens")
    assert {"interface_contact", "uniform_displacement", "discontinuity", "sound_hard"} <= set(kinds)
    assert prim.ApplyAPI("ContactAPI")
    assert prim.GetAttribute("contact:frictionCoefficient").Set(0.4)
    restored = Usd.Stage.CreateInMemory()
    assert restored.GetRootLayer().ImportFromString(stage.GetRootLayer().ExportToString())
    assert restored.GetPrimAtPath(prim.GetPath()).GetAttribute("contact:frictionCoefficient").Get() == 0.4
    study = restored.GetPrimAtPath("/StudyAPI")
    for prop in stage.GetPrimAtPath("/StudyAPI").GetAuthoredAttributes():
        assert study.GetAttribute(prop.GetName()).Get() == prop.Get()


@pytest.mark.parametrize("version", ["1.0.0", "1.1.0"])
def test_uniform_mechanical_temperature_record(version):
    """Guards: both versions preserve the authored uniform temperature fields.
    Assumes: reader requirements place no new restrictions on validation.
    """
    from pxr import Sdf
    from radia_mcp.modelir.laws import validate_laws
    from radia_mcp.modelir.names import require_known_names

    stage = Usd.Stage.CreateInMemory()
    study = stage.DefinePrim("/Study")
    stage.SetDefaultPrim(study)
    study.CreateAttribute("model:irVersion", Sdf.ValueTypeNames.String).Set(version)
    study.AddAppliedSchema("StudyAPI")
    for name, value in [("mechanicalConstantTemperature", True),
                        ("mechanicalTemperature", 350.),
                        ("stressFreeTemperature", 293.)]:
        assert study.GetAttribute("study:" + name).Set(value)
    layer = Sdf.Layer.CreateAnonymous(".usda")
    assert layer.ImportFromString(stage.GetRootLayer().ExportToString())
    reopened = Usd.Stage.Open(layer)
    require_known_names(reopened)
    validate_laws(reopened)
    assert reopened.GetDefaultPrim().GetAttribute("study:mechanicalTemperature").Get() == 350.
