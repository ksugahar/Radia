"""Guards: ordered sides, field scope, phase and partner stress scaling.
Assumes: synthetic periodic pairs and a peak phasor convention.
"""

import pytest

from radia_mcp.modelir.laws import validate_laws
from radia_mcp.modelir.periodic_laws import periodic_partner
from test_modelir_acoustic_laws import api, record, round_trip


def test_periodic_partner():
    assert periodic_partner(2j, 3, 4) == (6j, 8j, -.5j)


@pytest.mark.parametrize("case,error", [
    ("real", None), ("frequency", None), ("eigenfrequency", None), ("default", None),
    ("stationary", "complex factors"), ("zero", "nonzero"), ("infinite", "finite"),
    ("missing real", "periodicFactorReal"), ("missing imaginary", "periodicFactorImaginary"),
    ("missing partner", "pairedSupport"), ("same side", "distinct"), ("missing field", "one field"),
    ("antiperiodic", "requires a periodic"), ("free", "requires a periodic"),
])
def test_periodic_record(case, error):
    stage = record()
    field = api(stage, "Field", "FieldAPI", [("field:formulation", "elastic")])
    own = stage.DefinePrim("/Model/Own")
    partner = own if case == "same side" else stage.DefinePrim("/Model/Partner")
    study_kind = case if case in {"frequency", "eigenfrequency"} else "stationary"
    api(stage, "Study", "StudyAPI", [("study:kind", study_kind)])
    boundary = api(stage, "Pair", "BoundaryConditionAPI", [
        ("boundary:kind", case if case in {"antiperiodic", "free"} else "periodic")
    ], [("boundary:supports", [own.GetPath()])])
    if case != "missing field":
        boundary.GetRelationship("boundary:field").SetTargets([field.GetPath()])
    if case != "missing partner":
        boundary.GetRelationship("boundary:pairedSupport").SetTargets([partner.GetPath()])
    if case not in {"default", "missing real"}:
        real = 0 if case == "zero" else float("inf") if case == "infinite" else 2
        boundary.GetAttribute("boundary:periodicFactorReal").Set(real)
    if case not in {"default", "missing imaginary"}:
        imaginary = 1 if case in {"frequency", "eigenfrequency", "stationary"} else 0
        boundary.GetAttribute("boundary:periodicFactorImaginary").Set(imaginary)
    stage = round_trip(stage)
    if error:
        with pytest.raises(ValueError, match=error):
            validate_laws(stage)
        stage.GetDefaultPrim().GetAttribute("model:irVersion").Set("1.0.0")
    validate_laws(stage)
