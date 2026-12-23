"""Guards: irreversible recoil and demagnetization records.
Assumes: accepted-step minima and a linear H-to-B table.
"""

from math import pi

import pytest
from pxr import Sdf, Usd

from radia_mcp.modelir import usd_io  # Register the USD schemas.
from radia_mcp.modelir.demagnetization import demagnetization_response
from radia_mcp.modelir.laws import validate_interpolation_and_magnets
from radia_mcp.modelir.materials import material_completeness

H = (-900e3, -600e3, 0)
B = (-.5, .45, 1.2)
AXIS = (1, 0, 0)


def test_irreversible_recoil():
    flux, minimum, ratio = demagnetization_response(H, B, 1.05, (-750e3, 0, 0), AXIS)
    assert minimum == -750e3
    assert flux[0] == pytest.approx(-.025)
    assert ratio == pytest.approx(.1961652618)
    flux, minimum, ratio = demagnetization_response(H, B, 1.05, (0, 0, 0), AXIS, lowest=minimum)
    assert flux[0] == pytest.approx(.9646016859)
    flux, retained, _ = demagnetization_response(H, B, 1.05, (-300e3, 0, 0), AXIS, lowest=minimum)
    assert retained == minimum
    assert flux[0] == pytest.approx(.5687610115)
    with pytest.raises(ValueError, match="below the table"):
        demagnetization_response(H, B, 1.05, (-901e3, 0, 0), AXIS)


def test_magnitude_with_transverse_field_and_undamaged_positive_h():
    recoil = 4e-7 * pi * 1.05
    flux, minimum, _ = demagnetization_response(H, B, 1.05, (-450e3, 600e3, 0), AXIS,
                                               measure="magnitude")
    assert minimum == -750e3
    assert flux == pytest.approx((-.025 + recoil*300e3, recoil*600e3, 0))
    flux, minimum, ratio = demagnetization_response(H, B, 1.05, (20, 0, 0), AXIS)
    assert flux[0] == pytest.approx(1.2 + recoil*20)
    assert minimum == ratio == 0
    _, _, ratio = demagnetization_response((-10, 0), (1.2, 1.2), 1.05, (-10, 0, 0), AXIS)
    assert ratio < 0


@pytest.mark.parametrize("mode, error", [
    ("full", None), ("optional", None), ("legacy", None),
    ("missing_model_curve", "requires magnet:demagnetizationModel"),
    ("missing_model_state", "requires magnet:demagnetizationModel"),
    ("missing_model_field", "requires magnet:demagnetizationModel"),
    ("bad_model", "demagnetizationModel"), ("bad_state", "demagnetizationState"),
    ("bad_field", "demagnetizationField"), ("remanence", "remanentFluxDensityNorm"),
    ("no_recoil", "recoilRelativePermeability"), ("bad_table", "property table"),
    ("missing_zero", "H = 0"), ("nonpositive_zero", "positive flux density"),
    ("decreasing_b", "nondecreasing"), ("duplicate_h", "strictly increasing"),
])
def test_demagnetization_usd(mode, error):
    stage = Usd.Stage.CreateInMemory()
    root = stage.DefinePrim("/Model")
    stage.SetDefaultPrim(root)
    root.CreateAttribute("model:irVersion", Sdf.ValueTypeNames.String).Set(
        "1.0.0" if mode == "legacy" else "1.1.0"
    )
    magnet = stage.DefinePrim("/Model/Magnet")
    magnet.AddAppliedSchema("PermanentMagnetAPI")
    without_model = mode.startswith("missing_model")
    if not without_model:
        magnet.GetAttribute("magnet:demagnetizationModel").Set(
            "other" if mode == "bad_model" else "recoil_from_lowest_point"
        )
    if mode not in ("optional", "missing_model_curve", "missing_model_field"):
        magnet.GetAttribute("magnet:demagnetizationState").Set(
            "other" if mode == "bad_state" else "element"
        )
    if mode not in ("optional", "missing_model_curve", "missing_model_state"):
        magnet.GetAttribute("magnet:demagnetizationField").Set(
            "other" if mode == "bad_field" else "magnitude"
        )
    if mode in ("remanence", "legacy"):
        magnet.GetAttribute("magnet:remanentFluxDensityNorm").Set(1.2)
    if mode != "no_recoil":
        magnet.GetAttribute("magnet:recoilRelativePermeability").Set(1.05)
    if mode not in ("optional", "missing_model_state", "missing_model_field"):
        table = stage.DefinePrim("/Model/Curve")
        table.AddAppliedSchema("PropertyTableAPI")
        for name, value in {
            "independentQuantity": "magnetic_field_strength",
            "independentUnit": "K" if mode == "bad_table" else "A/m",
            "dependentUnit": "T",
            "inputs": (-900e3, -600e3, -1) if mode == "missing_zero" else
                      (-900e3, -900e3, 0) if mode == "duplicate_h" else H,
            "values": (-.5, -.4, 0) if mode == "nonpositive_zero" else
                      (.5, .45, 1.2) if mode == "decreasing_b" else B,
        }.items():
            table.GetAttribute("table:" + name).Set(list(value) if isinstance(value, tuple) else value)
        magnet.GetRelationship("magnet:demagnetizationCurve").SetTargets([table.GetPath()])
    layer = Sdf.Layer.CreateAnonymous(".usda")
    assert layer.ImportFromString(stage.GetRootLayer().ExportToString())
    reopened = Usd.Stage.Open(layer)
    if error:
        with pytest.raises(ValueError, match=error):
            validate_interpolation_and_magnets(reopened)
    else:
        validate_interpolation_and_magnets(reopened)
        if mode == "full":
            region = reopened.DefinePrim("/Model/Regions/Body")
            region.ApplyAPI("RegionAPI")
            region.GetRelationship("region:material").SetTargets([magnet.GetPath()])
            field = reopened.DefinePrim("/Model/Fields/Field")
            field.ApplyAPI("FieldAPI")
            field.GetAttribute("field:formulation").Set("magnetostatic")
            study = reopened.DefinePrim("/Model/Study")
            study.ApplyAPI("StudyAPI")
            study.GetAttribute("study:kind").Set("stationary")
            findings = material_completeness(reopened)
            assert len(findings) == 1
            assert findings[0]["missing"] == []
