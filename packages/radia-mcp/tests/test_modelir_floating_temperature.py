"""Guards: floating thermal boundary records and outward heat balance.
Assumes: signed heat flows integrated over face supports.
"""
import pytest
from pxr import Sdf, Usd

from radia_mcp.modelir.laws import floating_temperature_residual, validate_laws
from radia_mcp.modelir.names import require_known_names


def test_outward_heat_balance():
    assert floating_temperature_residual([8, -3], 5) == 0
    assert floating_temperature_residual([8, -3]) == 5


@pytest.mark.parametrize("invalid", [None, "no_faces", "edge", "default", "duplicate", "planar", "nonthermal"])
def test_floating_temperature_record(invalid):
    stage = Usd.Stage.CreateInMemory()
    root = stage.DefinePrim("/Model")
    stage.SetDefaultPrim(root)
    root.CreateAttribute("model:irVersion", Sdf.ValueTypeNames.String).Set("1.1.0")

    def make(name, api):
        prim = stage.DefinePrim("/Model/" + name)
        prim.AddAppliedSchema(api + "API")
        return prim

    field = make("Thermal", "Field")
    field.GetAttribute("field:formulation").Set("heat_transfer" if invalid != "nonthermal" else "elasticity")
    boundary = make("Floating", "BoundaryCondition")
    boundary.GetAttribute("boundary:kind").Set("floating_temperature")
    boundary.GetAttribute("boundary:totalHeatFlow").Set(5.)
    boundary.GetRelationship("boundary:field").SetTargets([field.GetPath()])
    faces = [make(name, "SupportDescriptor") for name in ("Face1", "Face2")]
    if invalid == "edge":
        faces[0].GetAttribute("support:dimension").Set(1)
    if invalid != "no_faces":
        boundary.GetRelationship("boundary:supports").SetTargets([face.GetPath() for face in faces])
    if invalid == "default":
        field.GetRelationship("field:defaultBoundaryCondition").SetTargets([boundary.GetPath()])
    if invalid == "duplicate":
        other = make("Other", "BoundaryCondition")
        other.GetRelationship("boundary:field").SetTargets([field.GetPath()])
        other.GetRelationship("boundary:supports").SetTargets([faces[0].GetPath()])
    if invalid == "planar":
        make("Space", "ModelSpace").GetAttribute("space:kind").Set("planar")
    if invalid:
        with pytest.raises(ValueError):
            validate_laws(stage)
    else:
        layer = Sdf.Layer.CreateAnonymous(".usda")
        assert layer.ImportFromString(stage.GetRootLayer().ExportToString())
        reopened = Usd.Stage.Open(layer)
        require_known_names(reopened)
        validate_laws(reopened)
