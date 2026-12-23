"""Guards: floating thermal boundary records and outward heat balance.
Assumes: signed heat flows integrated over face supports.
"""
import pytest
from pxr import Sdf, Usd

from radia_mcp.modelir import usd_io  # Register the USD schemas before authoring records.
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


@pytest.mark.parametrize("case,error", [
    ("different_study", None), ("different_field", None), ("overlap", "shared support"),
    ("empty", "distinct StudyAPI"), ("wrong_kind", "distinct StudyAPI"),
    ("wrong_field", "each target must solve"), ("default", "default boundary"),
    ("legacy", None),
])
def test_boundary_study_applies_per_field(case, error):
    stage = Usd.Stage.CreateInMemory()
    root = stage.DefinePrim("/Model")
    stage.SetDefaultPrim(root)
    root.CreateAttribute("model:irVersion", Sdf.ValueTypeNames.String).Set(
        "1.0.0" if case == "legacy" else "1.1.0"
    )

    def make(name, api):
        prim = stage.DefinePrim("/Model/" + name)
        prim.AddAppliedSchema(api + "API")
        return prim

    first, second = (make(name, "Field") for name in ("First", "Second"))
    for field in (first, second):
        field.GetAttribute("field:formulation").Set("thermal")
    study_a, study_b = (make(name, "Study") for name in ("StudyA", "StudyB"))
    for study, field in ((study_a, first), (study_b, second)):
        study.GetAttribute("study:kind").Set("stationary")
        study.GetRelationship("study:fields").SetTargets([field.GetPath()])
    support = make("Face", "SupportDescriptor")
    floating = make("Floating", "BoundaryCondition")
    floating.GetAttribute("boundary:kind").Set("floating_temperature")
    floating.GetRelationship("boundary:field").SetTargets(
        [first.GetPath()] if case == "wrong_field" else [first.GetPath(), second.GetPath()]
    )
    floating.GetRelationship("boundary:supports").SetTargets([support.GetPath()])
    targets = {"empty": [], "wrong_kind": [support], "wrong_field": [study_b],
               "legacy": [support]}
    floating.GetRelationship("boundary:studies").SetTargets(
        [target.GetPath() for target in targets.get(case, [study_a])]
    )
    other = make("Other", "BoundaryCondition")
    other.GetRelationship("boundary:supports").SetTargets([support.GetPath()])
    fields = [first] if case == "overlap" else [second]
    other.GetRelationship("boundary:field").SetTargets([field.GetPath() for field in fields])
    if case == "different_study":
        other.GetRelationship("boundary:field").SetTargets([first.GetPath(), second.GetPath()])
        other.GetRelationship("boundary:studies").SetTargets([study_b.GetPath()])
    if case == "default":
        first.GetRelationship("field:defaultBoundaryCondition").SetTargets([floating.GetPath()])
    layer = Sdf.Layer.CreateAnonymous(".usda")
    assert layer.ImportFromString(stage.GetRootLayer().ExportToString())
    reopened = Usd.Stage.Open(layer)
    require_known_names(reopened)
    if error:
        with pytest.raises(ValueError, match=error):
            validate_laws(reopened)
    else:
        validate_laws(reopened)
