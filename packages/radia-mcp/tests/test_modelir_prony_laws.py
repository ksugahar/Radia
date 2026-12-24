"""Guards: instantaneous Prony ratios and shift-law data ownership.
Assumes: synthetic isotropic elastic moduli and absolute temperatures.
"""
import pytest
from pxr import Sdf

from radia_mcp.modelir import usd_io  # Register the typed APIs before creating a stage.
from radia_mcp.modelir.prony_laws import (
    arrhenius_log_shift, relaxation_modulus, validate_prony_laws, wlf_log_shift,
    wlf_two_branch_log_shift,
)
from test_modelir_acoustic_laws import api, record, round_trip


def test_reference_values():
    assert relaxation_modulus(1e6, [.25, .25], [1, 10], 1) == pytest.approx(818179.214802)
    assert relaxation_modulus(1e6, [1], [1], 0) == 1e6
    assert relaxation_modulus(1e6, [1], [1], 1000) == 0
    assert wlf_log_shift(17.44, 51.6, 310, 300) == pytest.approx(-2.831168831)
    assert arrhenius_log_shift(1000, 300, 300) == 0


@pytest.mark.parametrize("overrides,error", [
    ({}, None),
    ({"prony:deviatoricRatios": [1., 1.]}, "sum"),
    ({"prony:deviatoricRatios": [0., .25]}, "positive ratios"),
    ({"prony:deviatoricRatios": [.25]}, "equal length"),
    ({"prony:deviatoricTimes": [2., 1.]}, "strictly increasing"),
    ({"prony:deviatoricTimes": [0., 1.]}, "positive"),
    ({"prony:bulkTimes": [1.]}, "bulkRatios"),
    ({"elastic:stiffnessTensor": [1.] * 36}, "isotropic stiffness"),
    ({"elastic:poissonRatio": .5}, "poissonRatio"),
    ({"elastic:youngModulus": None}, "youngModulus"),
    ({"prony:referenceTemperature": 300.}, None),
    ({"prony:shiftLaw": "none"}, None),
    ({"prony:shiftLaw": "other"}, "shiftLaw"),
    ({"prony:shiftLaw": "none", "prony:referenceTemperature": 300.}, "referenceTemperature"),
    ({"prony:shiftLaw": "wlf"}, "referenceTemperature"),
    ({"prony:shiftLaw": "wlf", "prony:referenceTemperature": 300.,
      "prony:wlfC1": 17.44, "prony:wlfC2": 51.6}, None),
    ({"prony:shiftLaw": "wlf", "prony:referenceTemperature": 300.,
      "prony:wlfC1": 17.44, "prony:wlfC2": 0.}, "wlfC2"),
    ({"prony:shiftLaw": "arrhenius", "prony:referenceTemperature": 300.}, "activationEnergy"),
    ({"prony:shiftLaw": "table", "prony:referenceTemperature": 300.}, "shiftTable"),
])
def test_record(overrides, error):
    stage = record()
    material = api(stage, "Material", "MaterialAPI", [
        ("prony:deviatoricRatios", [.25, .25]), ("prony:deviatoricTimes", [1., 10.]),
    ])
    material.AddAppliedSchema("ElasticMaterialAPI")
    defaults = {"elastic:youngModulus": 2.5e6, "elastic:poissonRatio": .25}
    for name, value in (defaults | overrides).items():
        if value is not None:
            assert material.GetAttribute(name).Set(value)
    stage = round_trip(stage, check_names=not error)
    if error:
        with pytest.raises(ValueError, match=error):
            validate_prony_laws(stage)
        stage.GetDefaultPrim().GetAttribute("model:irVersion").Set("1.0.0")
    validate_prony_laws(stage)


@pytest.mark.parametrize("delta,expected", [
    (10, -2.8311688), (-10, 3.0034479), (-50, 10.3892097), (0, 0),
])
def test_two_branch_reference(delta, expected):
    actual = wlf_two_branch_log_shift(17.44, 51.6, -26.9691, -79.7938, 300 + delta, 300)
    if delta == 0:
        assert actual == 0
    else:
        assert actual == pytest.approx(expected)


_TWO_BRANCH = {
    "prony:shiftLaw": "wlf_two_branch", "prony:referenceTemperature": 300.,
    "prony:wlfC1": 17.44, "prony:wlfC2": 51.6,
    "prony:wlfC1Below": -26.9691, "prony:wlfC2Below": -79.7938,
}


def two_branch_record():
    stage = record()
    api(stage, "Material", "MaterialAPI", [
        ("prony:deviatoricRatios", [.3]), ("prony:deviatoricTimes", [2.]),
        *_TWO_BRANCH.items(),
    ])
    material = api(stage, "Material", "ElasticMaterialAPI", [
        ("elastic:youngModulus", 2.5e6), ("elastic:poissonRatio", .25),
    ])
    return stage, material


def test_two_branch_round_trip_and_legacy():
    stage, material = two_branch_record()
    validate_prony_laws(round_trip(stage))
    material.GetAttribute("prony:wlfC1Below").Set(1.)
    stage.GetDefaultPrim().GetAttribute("model:irVersion").Set("1.0.0")
    validate_prony_laws(stage)


@pytest.mark.parametrize("name,value", [
    *((name, None) for name in _TWO_BRANCH if name != "prony:shiftLaw"),
    ("prony:referenceTemperature", 0.),
    ("prony:wlfC1", -1.),
    ("prony:wlfC2", 0.),
    ("prony:wlfC1Below", 0.),
    ("prony:wlfC2Below", 1.),
    ("prony:wlfC1Below", float("-inf")),
    ("prony:wlfC2Below", float("nan")),
])
def test_two_branch_requires_all_coefficients_and_signs(name, value):
    stage, material = two_branch_record()
    attr = material.GetAttribute(name)
    attr.Clear() if value is None else attr.Set(value)
    with pytest.raises(ValueError, match=name):
        validate_prony_laws(stage)


@pytest.mark.parametrize("law", [None, "none", "wlf", "arrhenius", "table"])
@pytest.mark.parametrize("below", ["prony:wlfC1Below", "prony:wlfC2Below"])
def test_lower_coefficients_only_belong_to_two_branch(law, below):
    stage, material = two_branch_record()
    for name in _TWO_BRANCH:
        material.RemoveProperty(name)
    material.GetAttribute(below).Set(-10.)
    if law is not None:
        material.GetAttribute("prony:shiftLaw").Set(law)
    if law in ("wlf", "arrhenius", "table"):
        material.GetAttribute("prony:referenceTemperature").Set(300.)
    if law == "wlf":
        material.GetAttribute("prony:wlfC1").Set(-17.44)
        material.GetAttribute("prony:wlfC2").Set(51.6)
    with pytest.raises(ValueError, match=below):
        validate_prony_laws(stage)


def test_lower_coefficient_on_nonmaterial_without_version():
    stage = record()
    stage.GetDefaultPrim().RemoveProperty("model:irVersion")
    prim = stage.DefinePrim("/Model/Other")
    prim.CreateAttribute("prony:wlfC1Below", Sdf.ValueTypeNames.Double).Set(-5.)
    with pytest.raises(ValueError, match="requires MaterialAPI"):
        validate_prony_laws(stage)


@pytest.mark.parametrize("temperature", [249, 250])
def test_wlf_rejects_temperatures_at_or_below_the_pole(temperature):
    """Guards: WLF evaluates only above the active temperature limit."""
    with pytest.raises(ValueError, match="250 K"):
        wlf_log_shift(10, 50, temperature, 300)
