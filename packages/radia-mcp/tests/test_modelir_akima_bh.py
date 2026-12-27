"""Guards: Akima B-H slopes, samples, derivative and authored context.
Assumes: the two abscissa choices represent the same ordered B-H rows.
"""
import pytest
from pxr import Sdf, Usd

from radia_mcp.modelir import usd_io  # Register the USD schemas before authoring records.
from radia_mcp.modelir.bh_laws import akima_node_slopes, evaluate_akima_bh
from radia_mcp.modelir.laws import validate_laws
from radia_mcp.modelir.names import require_known_names


B = [0, .5, 1, 1.4, 1.6, 1.8]
H = [0, 100, 250, 800, 2500, 9000]


def test_akima_reference_values():
    assert akima_node_slopes(B, H) == pytest.approx(
        [150, 208.5106383, 314.8788927, 1680.4586241, 13993.9759036, 44500],
        rel=1e-9,
    )
    for position, expected in [(.25, 46.3430851), (1.2, 456.7210134), (1.7, 4987.3493976)]:
        assert evaluate_akima_bh(B, H, position) == pytest.approx(expected, rel=1e-9)
    assert evaluate_akima_bh([0, 1, 2], [0, 2, 4], 1.5) == 3


@pytest.mark.parametrize("ordinates", [[0, 1, 101], [0, 1, 2, 102, 202]])
def test_akima_refuses_nonpositive_derivative(ordinates):
    with pytest.raises(ValueError, match="derivative must be positive"):
        evaluate_akima_bh(list(range(len(ordinates))), ordinates, .5)


@pytest.mark.parametrize("version, interpolation, variable, b, h, error", [
    ("1.1.0", "akima", "flux_density", B, H, None),
    ("1.1.0", "akima", "field_strength", B, H, None),
    ("1.1.0", "akima", None, B, H, None),
    ("1.1.0", "linear", "field_strength", B, H, "requires BHCurveAPI and akima"),
    ("1.1.0", None, "field_strength", B, H, "requires BHCurveAPI and akima"),
    ("1.1.0", "akima", "other", B, H, "expected one of"),
    ("1.1.0", "akima", None, B[:1], H[:1], "at least three"),
    ("1.1.0", "akima", None, B[:2], H[:2], "at least three"),
    ("1.1.0", "akima", None, B[:-1], H, "one finite ordinate"),
    ("1.1.0", "akima", None, B, [0, 1, 1, 2, 3, 4], "abscissas"),
    ("1.1.0", "akima", None, [0, 1, 1, 2, 3, 4], H, "ordinates"),
    ("1.1.0", "akima", None, B, [0, 1, 2, 3, 4, float("inf")], "finite"),
    ("1.1.0", "akima", None, [0, 1, 2, 3, 4, float("nan")], H, "finite"),
    ("1.0.0", "akima", "flux_density", B[:2], H[:2], None),
])
def test_akima_records(version, interpolation, variable, b, h, error):
    stage = Usd.Stage.CreateInMemory()
    curve = stage.DefinePrim("/Curve")
    stage.SetDefaultPrim(curve)
    curve.CreateAttribute("model:irVersion", Sdf.ValueTypeNames.String).Set(version)
    curve.AddAppliedSchema("BHCurveAPI")
    for name, value in [("fieldStrengths", h), ("fluxDensities", b),
                        ("interpolation", interpolation), ("interpolationVariable", variable)]:
        if value is not None:
            assert curve.GetAttribute("bh:" + name).Set(value)
    layer = Sdf.Layer.CreateAnonymous(".usda")
    assert layer.ImportFromString(stage.GetRootLayer().ExportToString())
    reopened = Usd.Stage.Open(layer)
    if error:
        with pytest.raises(ValueError, match=error):
            validate_laws(reopened)
    else:
        require_known_names(reopened)
        validate_laws(reopened)


def test_akima_reflected_lower_secants():
    """Guards the two prescribed secants even when their weights blend equal slopes."""
    from radia_mcp.modelir.bh_laws import _akima_lower_slopes

    assert _akima_lower_slopes(2, 3, "odd_reflection") == (3, 2)


@pytest.mark.parametrize("x,y,expected", [
    (B, H, ("0x1.2c00000000000p+7", "0x1.a10572620ae4dp+7", "0x1.3ae0ff1d3b597p+8",
            "0x1.a41d5a1903516p+10", "0x1.b54fcea68de0cp+13", "0x1.5ba8000000002p+15")),
    (H, B, ("0x1.7e4b17e4b17e5p-8", "0x1.1d12e80ee982cp-8", "0x1.759c953eec690p-10",
            "0x1.1ff81c3363d1ap-13", "0x1.5d03ecd6fcf94p-15", "-0x1.a91fc01fe876cp-17")),
])
def test_akima_reflected_node_slopes(x, y, expected):
    default = akima_node_slopes(x, y)
    assert tuple(slope.hex() for slope in default) == expected
    assert default == akima_node_slopes(x, y, start_slope_rule="extrapolated")
    reflected = akima_node_slopes(x, y, start_slope_rule="odd_reflection")
    mirrored_x = [-value for value in reversed(x[1:])] + x
    mirrored_y = [-value for value in reversed(y[1:])] + y
    assert reflected == akima_node_slopes(mirrored_x, mirrored_y)[-len(x):]
    assert reflected[2:] == default[2:]


@pytest.mark.parametrize("x,y", [([0, 1, 2], [0, 2, 5]), ([0, 2, 5], [0, 1, 2])])
def test_akima_reflected_evaluation(x, y):
    midpoint = x[1] / 2
    mirrored_x = [-x[2], -x[1], *x]
    mirrored_y = [-y[2], -y[1], *y]
    assert evaluate_akima_bh(x, y, midpoint, start_slope_rule="odd_reflection") == (
        evaluate_akima_bh(mirrored_x, mirrored_y, midpoint)
    )


@pytest.mark.parametrize("api,interpolation,rule,b0,h0,error", [
    (True, "akima", "extrapolated", 0.1, 20., None),
    (True, "akima", "odd_reflection", 0., 0., None),
    (False, "akima", "odd_reflection", 0., 0., "requires BHCurveAPI"),
    (True, None, "odd_reflection", 0., 0., "requires BHCurveAPI and akima"),
    (True, "linear", "odd_reflection", 0., 0., "requires BHCurveAPI and akima"),
    (True, "akima", "unknown", 0., 0., "expected one of"),
    (True, "akima", "odd_reflection", 0.1, 0., "first row"),
    (True, "akima", "odd_reflection", 0., 20., "first row"),
])
def test_akima_authored_start_rule(api, interpolation, rule, b0, h0, error):
    stage = Usd.Stage.CreateInMemory()
    curve = stage.DefinePrim("/Curve")
    stage.SetDefaultPrim(curve)
    curve.CreateAttribute("model:irVersion", Sdf.ValueTypeNames.String).Set("1.2.0")
    if api:
        curve.ApplyAPI("BHCurveAPI")
        curve.GetAttribute("bh:fluxDensities").Set([b0, *B[1:]])
        curve.GetAttribute("bh:fieldStrengths").Set([h0, *H[1:]])
    if interpolation is not None:
        curve.CreateAttribute("bh:interpolation", Sdf.ValueTypeNames.Token).Set(interpolation)
    curve.CreateAttribute("bh:startSlopeRule", Sdf.ValueTypeNames.Token).Set(rule)
    if error:
        with pytest.raises(ValueError, match=f"bh:startSlopeRule.*{error}"):
            validate_laws(stage)
    else:
        require_known_names(stage)
        validate_laws(stage)


@pytest.mark.parametrize("rule,variable,columns,accepted", [
    ("extrapolated", "field_strength", ([0, 1, 1.1], [0, 1, 2]), False),
    ("odd_reflection", "field_strength", ([0, 1, 1.1], [0, 1, 2]), False),
    ("odd_reflection", "flux_density", ([0, 1, 1.1], [0, 1, 2]), True),
    # The extrapolated start slope is the mean of -8 and 1.
    ("extrapolated", "flux_density", ([0, 1, 1.1], [0, 1, 2]), False),
    ("odd_reflection", None, ([0, 1, 1.1], [0, 1, 2]), True),
])
def test_akima_validation_refuses_a_falling_curve(rule, variable, columns, accepted):
    """Guards the derivative check, its start rule and the choice of abscissa."""
    stage = Usd.Stage.CreateInMemory()
    curve = stage.DefinePrim("/Curve")
    curve.ApplyAPI("BHCurveAPI")
    values = {"fluxDensities": columns[0], "fieldStrengths": columns[1], "interpolation": "akima",
              "interpolationVariable": variable, "startSlopeRule": rule}
    for name, value in values.items():
        if value is not None:
            assert curve.GetAttribute("bh:" + name).Set(value)
    if accepted:
        validate_laws(stage)
    else:
        with pytest.raises(ValueError, match="bh:startSlopeRule.*derivative must be positive"):
            validate_laws(stage)


@pytest.mark.parametrize("rule,refused", [("odd_reflection", True), ("extrapolated", True), (None, False)])
@pytest.mark.parametrize("column", ["bh:fluxDensities", "bh:fieldStrengths"])
def test_akima_start_rule_needs_constant_columns(rule, refused, column):
    """Guards the first-row condition against rows authored only at USD times."""
    stage = Usd.Stage.CreateInMemory()
    curve = stage.DefinePrim("/Curve")
    curve.ApplyAPI("BHCurveAPI")
    for name, value in {"bh:fluxDensities": [0, .1, .2], "bh:fieldStrengths": [0, 1, 2],
                        "bh:interpolation": "akima", "bh:startSlopeRule": rule}.items():
        if value is not None:
            assert curve.GetAttribute(name).Set(value)
    assert curve.GetAttribute(column).Set([.05, .1, .2], 1.)
    if refused:
        with pytest.raises(ValueError, match=f"bh:startSlopeRule.*{column}"):
            validate_laws(stage)
    else:
        validate_laws(stage)
