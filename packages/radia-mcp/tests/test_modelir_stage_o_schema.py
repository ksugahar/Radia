"""Stage O fields are available from the USD schema registry."""
import pytest

pytest.importorskip("pxr")

from radia_mcp.modelir import usd_io  # Registers the schemas.
from pxr import Gf, Sdf, Usd


def test_sheet_conduction_and_active_body_scope():
    stage = Usd.Stage.CreateInMemory()
    sheet = stage.DefinePrim("/Sheet")
    current = stage.DefinePrim("/Current")
    assert sheet.ApplyAPI("GeometryBindingAPI") and current.ApplyAPI("FieldAPI")
    assert sheet.GetAttribute("geometry:sheetThickness").Set(1e-4)
    assert sheet.GetRelationship("geometry:sheetConductionFields").SetTargets([current.GetPath()])
    assert current.GetRelationship("field:bodies").SetTargets([sheet.GetPath()])


def test_unresolved_and_value_fields_stay_typed():
    stage = Usd.Stage.CreateInMemory()
    boundary = stage.DefinePrim("/Boundary")
    assert boundary.ApplyAPI("BoundaryConditionAPI")
    assert boundary.GetAttribute("boundary:selectorStatus").Set("unresolved")
    assert not boundary.GetRelationship("boundary:supports").HasAuthoredTargets()
    assert boundary.GetAttribute("boundary:edgeLoad").Set(Gf.Vec3d(1,0,0))
    assert boundary.GetAttribute("boundary:rotationAngle").GetTypeName() == Sdf.ValueTypeNames.Double
    assert boundary.GetAttribute("boundary:fanPressureFlowTable").Set([(0.,4.9),(0.008,0.)])


def test_electrode_owner_relation_round_trips():
    stage = Usd.Stage.CreateInMemory()
    boundary = stage.DefinePrim("/Boundary")
    body = stage.DefinePrim("/Bodies/Conductor")
    assert boundary.ApplyAPI("BoundaryConditionAPI")
    owner = boundary.GetRelationship("boundary:ownerBodies")
    assert owner and not owner.IsCustom() and not owner.HasAuthoredTargets()
    assert owner.SetTargets([body.GetPath()])
    assert not boundary.GetRelationship("boundary:supports").HasAuthoredTargets()
    layer = Sdf.Layer.CreateAnonymous(".usda")
    assert layer.ImportFromString(stage.GetRootLayer().ExportToString())
    reopened = Usd.Stage.Open(layer)
    assert reopened.GetPrimAtPath("/Boundary").GetRelationship(
        "boundary:ownerBodies").GetTargets() == [body.GetPath()]
