"""Guards: initial velocity table completeness, exclusivity and supported interpolation.
Assumes: synthetic points and velocities in model axes.
"""
import pytest

from radia_mcp.modelir.initial_velocity import validate_initial_velocity_tables
from test_modelir_acoustic_laws import api, record, round_trip


@pytest.mark.parametrize("problem,error", [
    (None, None), ("length", "equal nonzero"), ("empty", "equal nonzero"),
    ("missing values", "equal nonzero"), ("missing points", "equal nonzero"),
    ("duplicate", "distinct"), ("point nan", "finite distinct"),
    ("value nan", "finite velocities"), ("scalar", "incompatible"),
    ("missing interpolation", "velocityInterpolation"), ("linear", "velocityInterpolation"),
])
def test_velocity_table(problem, error):
    stage = record()
    points = [(0, 0, 0), (1, 0, 0)]
    values = [(1, 2, 3), (4, 5, 6)]
    if problem == "length":
        values.pop()
    elif problem == "empty":
        points, values = [], []
    elif problem == "duplicate":
        points[1] = points[0]
    elif problem == "point nan":
        points[1] = (float("nan"), 0, 0)
    elif problem == "value nan":
        values[1] = (float("nan"), 0, 0)
    initial = api(stage, "Initial", "InitialConditionAPI", [
        ("initial:velocityPoints", points), ("initial:velocityValues", values),
        ("initial:velocityInterpolation", "linear" if problem == "linear" else "nearest"),
    ])
    if problem == "scalar":
        initial.GetAttribute("initial:velocity").Set((0, 0, 0))
    if problem in {"missing points", "missing values", "missing interpolation"}:
        attribute = "initial:velocity" + problem.split()[1].capitalize()
        initial.GetAttribute(attribute).Clear()
    if error:
        with pytest.raises(ValueError, match=error):
            validate_initial_velocity_tables(stage)
        stage.GetDefaultPrim().GetAttribute("model:irVersion").Set("1.0.0")
    validate_initial_velocity_tables(round_trip(stage))
