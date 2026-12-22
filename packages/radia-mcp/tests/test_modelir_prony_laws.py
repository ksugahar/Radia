"""Guards: instantaneous Prony ratios and shift-law data ownership.
Assumes: synthetic isotropic elastic moduli and absolute temperatures.
"""
import pytest

from radia_mcp.modelir.prony_laws import (
    arrhenius_log_shift, relaxation_modulus, validate_prony_laws, wlf_log_shift,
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
    stage = round_trip(stage)
    if error:
        with pytest.raises(ValueError, match=error):
            validate_prony_laws(stage)
        stage.GetDefaultPrim().GetAttribute("model:irVersion").Set("1.0.0")
    validate_prony_laws(stage)
