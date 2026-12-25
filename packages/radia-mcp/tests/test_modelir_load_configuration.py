"""Guards: previous-step traction validation and reference area factors.
Assumes: a flat unit face with prescribed displacement gradients.
"""

import numpy as np
import pytest
from pxr import Sdf

from radia_mcp.modelir import usd_io
from radia_mcp.modelir.laws import validate_laws
from test_modelir_acoustic_laws import api, record, round_trip


@pytest.mark.parametrize("target,name,value", [
    (None, None, None),
    ("load", "boundary:loadConfiguration", "current_step"),
    ("load", "boundary:kind", "edge_load"),
    ("load", "boundary:kind", "fixed_displacement"),
    ("source", "boundary:loadConfiguration", "previous_step"),
    ("load", "boundary:traction", None),
    ("load", "boundary:pressure", 0.0),
    ("study", "study:kind", "stationary"),
    ("study", "study:geometricNonlinearity", None),
    ("study", "study:geometricNonlinearity", True),
    ("study", "study:timeSteps", None),
    ("study", "study:timeSteps", []),
    ("study", "study:timeStepPolicy", "adaptive"),
])
def test_previous_step_context(target, name, value):
    stage = record()
    stage.GetDefaultPrim().GetAttribute("model:irVersion").Set("1.2.0")
    api(stage, "Solid", "FieldAPI", [("field:formulation", "elastic")])
    load = api(stage, "Load", "BoundaryConditionAPI", [
        ("boundary:kind", "mechanical_surface_load"),
        ("boundary:loadConfiguration", "previous_step"),
        ("boundary:traction", (0., 0., 2.)),
    ], [("boundary:field", ["/Model/Solid"])])
    study = api(stage, "Run", "StudyAPI", [
        ("study:kind", "transient"), ("study:geometricNonlinearity", False),
        ("study:timeSteps", [0.1, 0.2]),
    ])
    if target is None:
        validate_laws(round_trip(stage))
        return
    prim = {"load": load, "study": study}.get(target)
    if target == "source":
        load.GetAttribute(name).Block()
        prim = api(stage, "Force", "SourceAPI", [("source:kind", "body_force")])
        prim.CreateAttribute(name, Sdf.ValueTypeNames.Token)
    attr = prim.GetAttribute(name)
    attr.Block() if value is None else attr.Set(value)
    match = "boundary:loadConfiguration" if name == "boundary:kind" else name
    with pytest.raises(ValueError, match=match):
        validate_laws(stage)


def test_resultant_over_moved_face():
    t = np.array([0., 1., 2.])
    e, w = 0.2, 0.3
    rotation = np.array([[1., 0., 0.], [0., np.cos(w), -np.sin(w)],
                         [0., np.sin(w), np.cos(w)]])
    linearised = np.array([[1., 0., 0.], [0., 1., -w], [0., w, 1.]])
    for gradient, factor in (
        (np.diag([1 + e, 1 + e, 1]), (1 + e)**2),
        (rotation, 1),
        (linearised, np.sqrt(1 + w*w)),
    ):
        area = np.linalg.norm(np.cross(gradient[:, 0], gradient[:, 1]))
        assert area * t == pytest.approx(factor * t)

    times = [0., 0.5]
    configurations = [np.diag([1 + e, 1 + e, 1]), np.eye(3)]
    n = 1
    gradient = configurations[n - 1]
    area = np.linalg.norm(np.cross(gradient[:, 0], gradient[:, 1]))
    assert area * times[n] * t == pytest.approx((1 + e)**2 * 0.5 * t)
