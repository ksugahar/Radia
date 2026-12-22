"""Guards: wall-function branches and contextual wall constants.
Assumes: ModelIR 1.1.0 describes separate viscous and log branches.
"""
import pytest
from pxr import Sdf, Usd

from radia_mcp.modelir.flow_laws import validate_flow_laws, wall_function_u_plus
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
