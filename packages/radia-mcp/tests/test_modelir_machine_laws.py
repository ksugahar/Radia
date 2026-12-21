"""Guards: machine record validation and reference laws.
Assumes: analytic trigonometry and piecewise linear interpolation.
"""

from math import pi

import pytest

pytest.importorskip("pxr")
from pxr import Sdf, Usd

from radia_mcp.modelir import usd_io
from radia_mcp.modelir.laws import validate_laws
from radia_mcp.modelir.machine_laws import evaluate_time_function
from radia_mcp.modelir.names import require_known_names


@pytest.fixture
def machine():
    stage = Usd.Stage.CreateInMemory()
    root = stage.DefinePrim("/Model", "Scope")
    stage.SetDefaultPrim(root)
    root.CreateAttribute("model:irVersion", Sdf.ValueTypeNames.String).Set("1.1.0")

    def make(name, api, **fields):
        prim = stage.DefinePrim("/Model/" + name, "Scope")
        prim.AddAppliedSchema(api + "API")
        for key, value in fields.items():
            attr = key.replace("_", ":", 1)
            assert prim.GetAttribute(attr).Set(value)
        return prim

    return stage, make


def test_periodic_closing_segment():
    record = dict(times=(0, 1, 3), multipliers=(0, 2, -1), period=4)
    assert [evaluate_time_function(t, **record) for t in (5, 3.5, -1)] == [2, -.5, -1]


def test_analytic_time_functions():
    assert evaluate_time_function(.0025, kind="cosine", frequency=50, phase=pi / 3) == pytest.approx(-.2588190451)
    assert evaluate_time_function(.005, kind="sine", frequency=50) == pytest.approx(1)


def test_time_function_roundtrip(machine):
    stage, make = machine
    make("Periodic", "TimeFunction", function_times=[0, 1, 3],
         function_multipliers=[0, 2, -1], function_period=4)
    make("Sine", "TimeFunction", function_kind="sine", function_frequency=50)
    layer = Sdf.Layer.CreateAnonymous(".usda")
    assert layer.ImportFromString(stage.GetRootLayer().ExportToString())
    reopened = Usd.Stage.Open(layer)
    require_known_names(reopened)
    validate_laws(reopened)


@pytest.mark.parametrize("updates, error", [
    ({"function_times": [0, 2, 1]}, "increasing"),
    ({"function_period": 0}, "positive"),
    ({"function_period": 2}, "span"),
    ({"function_period": 3}, "endpoints"),
    ({"function_extrapolation": "linear"}, "forbidden"),
    ({"function_frequency": 50}, "forbidden"),
    ({"function_kind": "cosine", "function_frequency": 50}, "forbidden"),
])
def test_time_function_rejections(machine, updates, error):
    stage, make = machine
    fields = dict(function_times=[0, 1, 3], function_multipliers=[0, 2, -1],
                  function_period=4)
    make("Invalid", "TimeFunction", **(fields | updates))
    with pytest.raises(ValueError, match=error):
        validate_laws(stage)
    stage.GetDefaultPrim().GetAttribute("model:irVersion").Set("1.0.0")
    validate_laws(stage)

def test_winding_resistance_scaling():
    from radia_mcp.modelir.machine_laws import assembled_winding_resistance

    assert assembled_winding_resistance(.2, 4, 2) == pytest.approx(.4)


def test_circuit_winding_and_capacitor(machine):
    stage, make = machine
    winding = make("Winding", "Winding", winding_seriesCount=4, winding_parallelCount=2,
                   winding_resistance=.2, winding_resistanceBasis="drawn_section")
    source = make("Coil", "Coil")
    winding.GetRelationship("winding:sources").SetTargets([source.GetPath()])
    winding.GetAttribute("winding:signs").Set([-1])
    branch = make("Branch", "CircuitBranch", circuit_capacitance=.2, circuit_initialVoltage=-3)
    time = make("Time", "TimeFunction", function_kind="cosine", function_frequency=50)
    branch.GetRelationship("circuit:timeFunction").SetTargets([time.GetPath()])
    branch.GetRelationship("circuit:winding").SetTargets([winding.GetPath()])
    require_known_names(stage)
    validate_laws(stage)
    branch.GetRelationship("circuit:winding").SetTargets([time.GetPath()])
    with pytest.raises(ValueError, match="WindingAPI"):
        validate_laws(stage)


@pytest.mark.parametrize("api, fields, error", [
    ("Winding", {"winding_signs": [0]}, "one"),
    ("Winding", {"winding_seriesCount": 2}, "parallelCount"),
    ("Winding", {"winding_seriesCount": -2, "winding_parallelCount": 1}, "positive"),
    ("Winding", {"winding_resistance": -1}, "nonnegative"),
    ("Winding", {"winding_resistance": 1}, "resistanceBasis"),
    ("CircuitBranch", {"circuit_capacitance": 0}, "positive"),
    ("CircuitBranch", {"circuit_initialVoltage": float("inf")}, "finite"),
])
def test_winding_circuit_rejections(machine, api, fields, error):
    stage, make = machine
    make("Invalid", api, **fields)
    with pytest.raises(ValueError, match=error):
        validate_laws(stage)
