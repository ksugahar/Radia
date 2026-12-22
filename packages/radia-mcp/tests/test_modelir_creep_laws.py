"""Guards: power-law creep coefficients, independent tables and hardening rates.
Assumes: synthetic equivalent stress and accumulated creep strain.
"""
import pytest

from radia_mcp.modelir.creep_laws import (
    equivalent_creep_strain, strain_hardening_rate, time_hardening_rate, validate_creep_laws,
)
from test_modelir_acoustic_laws import api, record, round_trip


def test_linear_time_power():
    coefficients = (1e-5, 2, 1, 20e6, 1e6)
    assert equivalent_creep_strain(*coefficients, 7200, 3600) == pytest.approx(.008)
    assert time_hardening_rate(*coefficients, 7200, 3600) == pytest.approx(1.111111111e-6)
    assert strain_hardening_rate(*coefficients, .008, 3600) == pytest.approx(1.111111111e-6)


def test_stress_step():
    # Before the step eps=2 sqrt(t), so eps=4 and d(eps)/dt=1/2 at t=4.
    assert time_hardening_rate(1, 1, .5, 2, 1, 4, 1) == .5
    assert strain_hardening_rate(1, 1, .5, 2, 1, 4, 1) == .5
    # After doubling stress, time hardening differentiates 4 sqrt(t) at t=4.
    # The same strain of 4 lies at t=1 on the new constant-stress curve.
    assert time_hardening_rate(1, 1, .5, 4, 1, 4, 1) == 1
    assert strain_hardening_rate(1, 1, .5, 4, 1, 4, 1) == 2


@pytest.mark.parametrize("updates,rows,error", [
    ({}, None, None),
    ({"creep:a0": -1.}, None, "creep:a0"),
    ({"creep:a1": 0.}, None, "creep:a1"),
    ({"creep:a2": .5}, None, "creep:hardening"),
    ({"creep:a2": .5, "creep:hardening": "strain"}, None, None),
    ({"creep:referenceStress": None}, None, "referenceStress"),
    ({"creep:referenceTime": 0.}, None, "referenceTime"),
    ({}, [1., 1.], "constant or a table"),
    ({"creep:a2": None}, [1., 1.], None),
    ({"creep:a2": None}, [1., 2.], "creep:hardening"),
    ({"creep:a2": None}, [0., 1.], "creep coefficient"),
])
def test_record(updates, rows, error):
    stage = record()
    values = {"creep:a0": 1e-5, "creep:a1": 2., "creep:a2": 1.,
              "creep:referenceStress": 1e6, "creep:referenceTime": 3600.}
    api(stage, "Material", "MaterialAPI",
        [(name, value) for name, value in (values | updates).items() if value is not None])
    if rows is not None:
        api(stage, "Table", "PropertyTableAPI", [
            ("table:independentQuantity", "temperature"), ("table:independentUnit", "K"),
            ("table:interpolation", "cubic_spline"), ("table:inputs", [300., 400.]),
            ("table:values", rows),
        ], [("table:dependentProperty", ["/Model/Material.creep:a2"])])
    stage = round_trip(stage)
    if error:
        with pytest.raises(ValueError, match=error):
            validate_creep_laws(stage)
        stage.GetDefaultPrim().GetAttribute("model:irVersion").Set("1.0.0")
    validate_creep_laws(stage)
