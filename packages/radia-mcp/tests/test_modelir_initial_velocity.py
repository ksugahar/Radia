"""Guards: initial velocity table completeness, exclusivity and supported interpolation.
Assumes: synthetic points and velocities in model axes.
"""
import pytest

from radia_mcp.modelir.initial_velocity import linear_initial_velocity, validate_initial_velocity_tables
from test_modelir_acoustic_laws import api, record, round_trip


@pytest.mark.parametrize("problem,error", [
    (None, None), ("length", "equal nonzero"), ("empty", "equal nonzero"),
    ("missing values", "equal nonzero"), ("missing points", "equal nonzero"),
    ("duplicate", "distinct"), ("point nan", "finite distinct"),
    ("value nan", "finite velocities"), ("scalar", "incompatible"),
    ("missing interpolation", None), ("linear", "velocityInterpolation"), ("token only", "equal nonzero"),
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
    if problem == "token only":
        initial.GetAttribute("initial:velocityPoints").Clear()
        initial.GetAttribute("initial:velocityValues").Clear()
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



@pytest.mark.parametrize("points,error", [
    ([(2, 0, 0), (0, 0, 0), (1, 0, 0)], None),
    ([(0, 0, 0)], "at least two"),
    ([(0, 0, 0), (2, 0, 0), (1, 1, 0)], "collinear"),
])
def test_linear_velocity_record(points, error):
    stage = record()
    api(stage, "Initial", "InitialConditionAPI", [
        ("initial:velocityPoints", points),
        ("initial:velocityValues", [(0, 0, 0)] * len(points)),
        ("initial:velocityInterpolation", "linear_along_line"),
    ])
    stage = round_trip(stage)
    if error:
        with pytest.raises(ValueError, match=error):
            validate_initial_velocity_tables(stage)
    else:
        validate_initial_velocity_tables(stage)


def test_linear_velocity_projection():
    points = [(0, 0, 0), (2, 0, 0)]
    values = [(0, 0, 0), (4, 2, 0)]
    assert linear_initial_velocity(points, values, (.5, 7, 0)) == (1, .5, 0)
    with pytest.raises(ValueError, match="outside"):
        linear_initial_velocity(points, values, (3, 0, 0))
    assert linear_initial_velocity(points[::-1], values[::-1], (.5, 7, 0)) == (1, .5, 0)
    assert linear_initial_velocity(points, values, (2, 0, 0)) == values[-1]
