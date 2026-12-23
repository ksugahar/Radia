"""Guards: diode sign and switch transitions, context, row and period validation.
Assumes: synthetic diode data and a mechanical rotor angle in radians.
"""

from math import pi

import pytest

from radia_mcp.modelir.laws import validate_laws
from radia_mcp.modelir.machine_laws import diode_current, switch_state
from test_modelir_acoustic_laws import api, record, round_trip


def test_diode_current():
    assert diode_current(.828230896, 1e-14, 1, 298.15) == pytest.approx(1)
    assert diode_current(.887390245, 1e-14, 1, 298.15) == pytest.approx(10)


@pytest.mark.parametrize("angle,state", [(.1999, 1), (.2, 0), (.7, 1), (1.2, 0), (-.5, 0)])
def test_switch_transition(angle, state):
    assert switch_state(angle, [0, .2, .7], [1, 0, 1], 1) == state


@pytest.mark.parametrize("kind,attr,value,error", [
    ("switch", "single row", None, None),
    ("diode", None, None, None),
    ("diode", "circuit:saturationCurrent", 0, "saturationCurrent"),
    ("diode", "circuit:idealityFactor", None, "idealityFactor"),
    ("diode", "circuit:junctionTemperature", float("inf"), "junctionTemperature"),
    ("diode", "circuit:switchAnglePeriod", 1, "switchAnglePeriod"),
    ("switch", None, None, None),
    ("switch", "circuit:switchTable", None, "switchTable"),
    ("switch", "circuit:switchAnglePeriod", .7, "switchAnglePeriod"),
    ("switch", "circuit:offResistance", -1, "offResistance"),
    ("switch", "circuit:saturationCurrent", 1, "saturationCurrent"),
    ("switch", "table:independentQuantity", "speed", "independentQuantity"),
    ("switch", "table:independentUnit", "deg", "independentUnit"),
    ("switch", "table:interpolation", "linear", "interpolation"),
    ("switch", "table:inputs", [.1, .2, .7], "table:inputs"),
    ("switch", "table:inputs", [0, .2, .2], "table:inputs"),
    ("switch", "table:values", [1, .2, 1], "table:values"),
])
def test_circuit_record(kind, attr, value, error):
    stage = record()
    branch = api(stage, "Branch", "CircuitBranchAPI", [("circuit:kind", kind)])
    properties = branch
    if kind == "diode":
        for name, number in (("saturationCurrent", 1e-14), ("idealityFactor", 1),
                             ("junctionTemperature", 298.15)):
            branch.GetAttribute("circuit:" + name).Set(number)
    else:
        table = api(stage, "Table", "PropertyTableAPI", [
            ("table:independentQuantity", "rotor_angle"), ("table:independentUnit", "rad"),
            ("table:interpolation", "previous"), ("table:inputs", [0, .2, .7]),
            ("table:values", [1, 0, 1]),
        ])
        branch.GetRelationship("circuit:switchTable").SetTargets([table.GetPath()])
        branch.GetAttribute("circuit:switchAnglePeriod").Set(1)
        if attr and attr.startswith("table:"):
            properties = table
    if attr == "single row":
        table.GetAttribute("table:inputs").Set([0])
        table.GetAttribute("table:values").Set([1])
    elif attr == "circuit:switchTable":
        branch.GetRelationship(attr).ClearTargets(True)
    elif attr:
        attribute = properties.GetAttribute(attr)
        attribute.Clear() if value is None else attribute.Set(value)
    stage = round_trip(stage)
    if error:
        with pytest.raises(ValueError, match=error):
            validate_laws(stage)
        stage.GetDefaultPrim().GetAttribute("model:irVersion").Set("1.0.0")
    validate_laws(stage)


@pytest.mark.parametrize("period", [1, 0.1, 2 * pi / 3, 2 * pi / 7])
def test_switch_at_period_multiples(period):
    """Guards: each repeated origin selects the first row.
    Assumes: the query uses the same floating-point product as the origin.
    """
    for k in range(-300, 300):
        assert switch_state(k * period, [0, .3 * period, .6 * period], [1, 0, 0], period) == 1


@pytest.mark.parametrize("angle", [1e30, -1e30])
def test_switch_at_large_angle(angle):
    """Guards: cycle correction terminates when consecutive origins coincide.
    Assumes: the period is smaller than the spacing between adjacent floats.
    """
    states = [1, 0, 0]
    assert switch_state(angle, [0, .3, .6], states, 1.0) in states


def test_stationary_capacitor_start_legacy():
    stage = record()
    stage.GetDefaultPrim().GetAttribute("model:irVersion").Set("1.0.0")
    capacitor = api(stage, "Capacitor", "CircuitBranchAPI", [
        ("circuit:kind", "capacitor"), ("circuit:capacitance", 1e-3),
        ("circuit:initialVoltage", 0.0),
    ])
    validate_laws(stage)
    voltage = capacitor.GetAttribute("circuit:initialVoltage").Get()
    assert (10.0 - voltage) / 10.1 == pytest.approx(0.990099)
