"""Guards: per-face natural convection and optional USD model inputs.
Assumes: geometrical area, perimeter and outward mean normals.
"""

from math import pi, sqrt

import pytest
from pxr import Sdf, Usd

from radia_mcp.modelir import usd_io  # Register the USD schemas.
from radia_mcp.modelir.plate_convection import (
    natural_plate_flux, plate_acceleration_agrees, plate_characteristic_length,
    plate_inclination, plate_inclination_factor,
)
from radia_mcp.modelir.thermal_laws import validate_thermal_laws


@pytest.mark.parametrize("normal, expected", [
    ((sqrt(3), 0, 1), .5466666667), ((0, 0, 1), .52),
    ((sqrt(3), 0, -1), .46), ((0, 0, -1), .26),
])
def test_signed_plate_factor(normal, expected):
    angle = plate_inclination(normal, (0, 0, 2))
    assert plate_inclination_factor(angle, .56, .52, .26) == pytest.approx(expected)


def test_vertical_face_and_horizontal_face_with_hole():
    vertical = plate_inclination((1, 0, 0), (0, 0, 1))
    length = plate_characteristic_length(vertical, 5, .1, .2, 1)
    assert length == .1
    assert natural_plate_flux(320, 300, .56, length) == pytest.approx(105.71807415)
    horizontal = plate_inclination((0, 0, 1), (0, 0, 1))
    area = 4*3 - 2*1
    perimeter = 2*(4 + 3) + 2*(2 + 1)
    assert plate_characteristic_length(horizontal, 5, 0, area, perimeter) == 2


def test_face_mean_normal_and_acceleration():
    # Integrals of cos and sin over a quarter revolution are each one.
    mean = (2/pi, 2/pi, 0)
    assert sqrt(sum(component**2 for component in mean)) == pytest.approx(.9003163162)
    assert plate_inclination(mean, (0, 0, 1)) == 0
    with pytest.raises(ValueError, match="no direction"):
        plate_inclination((0, 0, .09), (0, 0, 1))
    assert plate_acceleration_agrees((0, 0, 2), (0, 0, -9.81))
    assert plate_acceleration_agrees((0, 0, 1), (.9e-6, 0, -1))
    assert not plate_acceleration_agrees((0, 0, 1), (1.1e-6, 0, -1))
    assert not plate_acceleration_agrees((0, 0, 1), (0, 0, 1))


@pytest.mark.parametrize("mode, error", [
    ("both", None), ("prescribed", None), ("planar_factor", None),
    ("missing_up", None), ("missing_limit", None), ("legacy", None),
    ("other_convection", "natural_plate"), ("invalid_factor_model", "plateFactorModel"),
    ("invalid_length_model", "characteristicLengthModel"), ("missing_factor", "plateFactorDown"),
    ("nonpositive_factor", "positive"), ("explicit_factor", "incompatible"),
    ("explicit_length", "incompatible"), ("negative_limit", "angle"),
    ("over_limit", "angle"), ("zero_up", "nonzero"), ("bad_up", "nonzero"),
    ("up_without_models", "requires a geometric"), ("limit_without_model", "requires vertical"),
    ("factors_without_model", "requires linear"), ("planar_length", "three-dimensional"),
    ("axisymmetric_length", "three-dimensional"),
])
def test_plate_convection_usd(mode, error):
    stage = Usd.Stage.CreateInMemory()
    root = stage.DefinePrim("/Model")
    stage.SetDefaultPrim(root)
    root.CreateAttribute("model:irVersion", Sdf.ValueTypeNames.String).Set(
        "1.0.0" if mode == "legacy" else "1.1.0"
    )
    root.ApplyAPI("ModelSpaceAPI")
    space = ("planar" if mode.startswith("planar") else
             "axisymmetric" if mode.startswith("axisymmetric") else "three_dimensional")
    root.GetAttribute("space:kind").Set(space)
    plate = stage.DefinePrim("/Model/Plate")
    plate.ApplyAPI("BoundaryConditionAPI")
    plate.GetAttribute("boundary:kind").Set("convection")
    plate.GetAttribute("boundary:convectionModel").Set(
        "linear_film" if mode in ("other_convection", "legacy") else "natural_plate"
    )
    factor = mode not in ("prescribed", "up_without_models", "factors_without_model")
    length = mode not in ("prescribed", "up_without_models", "limit_without_model", "planar_factor")
    if factor or mode == "prescribed":
        plate.GetAttribute("boundary:plateFactorModel").Set(
            "other" if mode == "invalid_factor_model" else
            "linear_inclination" if factor else "prescribed"
        )
    if factor or mode == "factors_without_model":
        for suffix, value in (("Vertical", .56), ("Up", .52), ("Down", .26)):
            if suffix == "Down" and mode == "missing_factor":
                continue
            plate.GetAttribute("boundary:plateFactor" + suffix).Set(
                0. if mode == "nonpositive_factor" else value
            )
    if length or mode == "prescribed":
        plate.GetAttribute("boundary:characteristicLengthModel").Set(
            "other" if mode == "invalid_length_model" else
            "vertical_height_or_4a_over_p" if length else "prescribed"
        )
    if (length or mode == "limit_without_model") and mode != "missing_limit":
        plate.GetAttribute("boundary:verticalAngleLimit").Set(
            {"negative_limit": -1., "over_limit": 91.}.get(mode, 5.)
        )
    if mode not in ("missing_up", "prescribed"):
        plate.GetAttribute("boundary:upDirection").Set(
            (0, 0, 0) if mode == "zero_up" else (0, 0, float("inf")) if mode == "bad_up" else (0, 0, 1)
        )
    if mode in ("prescribed", "explicit_factor"):
        plate.GetAttribute("boundary:plateFactor").Set(.56)
    if mode in ("prescribed", "explicit_length"):
        plate.GetAttribute("boundary:characteristicLength").Set(.1)
    layer = Sdf.Layer.CreateAnonymous(".usda")
    assert layer.ImportFromString(stage.GetRootLayer().ExportToString())
    reopened = Usd.Stage.Open(layer)
    if error:
        with pytest.raises(ValueError, match=error):
            validate_thermal_laws(reopened)
    else:
        validate_thermal_laws(reopened)
