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
