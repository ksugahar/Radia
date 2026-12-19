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
