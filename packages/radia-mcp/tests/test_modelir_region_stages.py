"""Guards: stage activity length and inactive stiffness rules.
Assumes: each structural study supplies its own load step count.
"""
import pytest
from pxr import Sdf, Usd

from radia_mcp.modelir import usd_io  # Register the USD schemas before authoring records.
from radia_mcp.modelir.names import require_known_names
from radia_mcp.modelir.stage_laws import validate_stage_laws


@pytest.mark.parametrize("count, method, factor, error", [
    (3, "soft_material", .01, None),
    (3, "excluded", None, None),
    (2, None, None, "length"),
    (3, "soft_material", None, "inactiveStiffnessFactor"),
    (3, "soft_material", 0., "positive"),
    (3, "soft_material", 1., "less than one"),
    (3, "excluded", .01, "requires soft_material"),
])
def test_structural_region_schedule(count, method, factor, error):
    stage = Usd.Stage.CreateInMemory()
    root = stage.DefinePrim("/Model")
    stage.SetDefaultPrim(root)
    root.CreateAttribute("model:irVersion", Sdf.ValueTypeNames.String).Set("1.1.0")
    field = stage.DefinePrim("/Model/Field")
    field.AddAppliedSchema("FieldAPI")
    field.GetAttribute("field:formulation").Set("elastic")
    region = stage.DefinePrim("/Model/Region")
    region.AddAppliedSchema("RegionAPI")
    region.GetAttribute("region:stageActive").Set([True, False, True])
    study = stage.DefinePrim("/Model/Study")
    study.AddAppliedSchema("StudyAPI")
    study.GetAttribute("study:loadStepCount").Set(count)
    if method is not None:
        study.GetAttribute("study:inactiveRegionMethod").Set(method)
    if factor is not None:
        study.GetAttribute("study:inactiveStiffnessFactor").Set(factor)
    if error:
        with pytest.raises(ValueError, match=error):
            validate_stage_laws(stage)
        return
    layer = Sdf.Layer.CreateAnonymous(".usda")
    assert layer.ImportFromString(stage.GetRootLayer().ExportToString())
    reopened = Usd.Stage.Open(layer)
    require_known_names(reopened)
    validate_stage_laws(reopened)
