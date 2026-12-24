"""Guards: explicit deformed-state study links and imported geometry exclusion.
Assumes: synthetic stationary and eigenfrequency studies.
"""

import pytest
from pxr import Sdf

from radia_mcp.modelir.laws import validate_laws
from test_modelir_acoustic_laws import api, record, round_trip
from test_modelir_hyperelastic_laws import rubber_record


STATE = "study:linearizationState"
BASE = "study:linearizationStudy"


def eigen_study(stage):
    return api(stage, "Modes", "StudyAPI", [
        ("study:kind", "eigenfrequency"), (STATE, "deformed_state"),
    ], [(BASE, ["/Model/Static"])])


def test_hyperelastic_base():
    stage, _, base = rubber_record()
    eigen_study(stage)
    validate_laws(round_trip(stage))
    base.GetRelationship("study:fields").SetTargets(["/Model/OtherField"])
    base.GetAttribute("study:geometricNonlinearity").Set(False)
    with pytest.raises(ValueError, match="/Model/Static.*geometricNonlinearity"):
        validate_laws(stage)


@pytest.mark.parametrize("scenario,match", [
    ("missing_state", STATE),
    ("wrong_state", STATE),
    ("missing_base", BASE),
    ("two_bases", BASE),
    ("self", BASE),
    ("absent", BASE),
    ("nonstudy", BASE),
    ("transient_base", BASE),
    ("base_has_state", BASE),
    ("base_has_link", BASE),
    ("stationary_eigen", BASE),
    ("wrong_api", BASE),
])
def test_invalid_link(scenario, match):
    stage = record()
    eigen = eigen_study(stage)
    base = api(stage, "Static", "StudyAPI", [("study:kind", "stationary")])
    if scenario == "missing_state":
        eigen.GetAttribute(STATE).Clear()
    elif scenario == "wrong_state":
        eigen.GetAttribute(STATE).Set("other")
    elif scenario == "missing_base":
        eigen.GetRelationship(BASE).ClearTargets(True)
    elif scenario in {"two_bases", "self", "absent", "nonstudy"}:
        stage.DefinePrim("/Model/Other")
        targets = {
            "two_bases": ["/Model/Static", "/Model/Other"],
            "self": ["/Model/Modes"], "absent": ["/Model/Absent"], "nonstudy": ["/Model/Other"],
        }
        eigen.GetRelationship(BASE).SetTargets(targets[scenario])
    elif scenario == "transient_base":
        base.GetAttribute("study:kind").Set("transient")
    elif scenario == "base_has_state":
        base.GetAttribute(STATE).Set("deformed_state")
    elif scenario == "base_has_link":
        base.GetRelationship(BASE).SetTargets(["/Model/Modes"])
    elif scenario == "stationary_eigen":
        eigen.GetAttribute("study:kind").Set("stationary")
    else:
        stage.DefinePrim("/Model/Wrong").CreateAttribute(STATE, Sdf.ValueTypeNames.Token).Set(
            "deformed_state"
        )
    with pytest.raises(ValueError, match=match):
        validate_laws(stage)


def test_imported_deformed_geometry_and_legacy():
    stage, _, _ = rubber_record()
    eigen_study(stage)
    imported = api(stage, "Shape", "ImportedStateAPI",
                   [("importedState:role", "deformed_geometry")],
                   [("importedState:study", ["/Model/Static"])])
    validate_laws(stage)
    imported.GetRelationship("importedState:study").SetTargets(["/Model/Modes"])
    with pytest.raises(ValueError, match="deformed_geometry"):
        validate_laws(stage)
    stage.GetDefaultPrim().GetAttribute("model:irVersion").Set("1.0.0")
    validate_laws(stage)


def test_piezoelectric_material_is_accepted_by_validator():
    stage = record()
    api(stage, "Static", "StudyAPI", [("study:kind", "stationary")])
    api(stage, "Piezo", "MaterialAPI")
    api(stage, "Piezo", "PiezoelectricAPI")
    api(stage, "Solid", "RegionAPI", targets=[("region:material", ["/Model/Piezo"])])
    field = api(stage, "Field", "FieldAPI", [("field:formulation", "piezoelectric")],
                [("field:regions", ["/Model/Solid"])])
    eigen_study(stage).GetRelationship("study:fields").SetTargets([field.GetPath()])
    validate_laws(round_trip(stage))


@pytest.mark.parametrize("measure", ["green_lagrange", "small_strain_deformed_geometry", "invalid"])
def test_strain_measure_usd(measure):
    """Guards: strain measure vocabulary, deformed state, and legacy acceptance.

    Assumes: no hyperelastic material is used by these studies.
    """
    stage = record()
    api(stage, "Static", "StudyAPI", [("study:kind", "stationary")])
    study = eigen_study(stage)
    word = "study:linearizationStrainMeasure"
    assert study.GetAttribute(word).Set(measure)
    if measure == "invalid":
        with pytest.raises(ValueError, match=word):
            validate_laws(round_trip(stage))
    else:
        validate_laws(round_trip(stage))
    if measure == "invalid":
        study.GetAttribute(word).Set("green_lagrange")
    study.GetAttribute(STATE).Clear()
    with pytest.raises(ValueError, match=STATE):
        validate_laws(round_trip(stage))
    stage.GetDefaultPrim().GetAttribute("model:irVersion").Set("1.0.0")
    validate_laws(round_trip(stage))


def test_hyperelastic_strain_measure_rejected():
    """Guards: the hyperelastic energy is the source of the strain measure.

    Assumes: the eigenstudy includes the hyperelastic field.
    """
    stage, _, _ = rubber_record()
    study = eigen_study(stage)
    study.GetAttribute("study:linearizationStrainMeasure").Set("green_lagrange")
    with pytest.raises(ValueError, match="hyperelastic energy"):
        validate_laws(round_trip(stage))


def test_green_lagrange_bar_tangent():
    """Guards: tangent integrated over the undeformed volume.

    Assumes: a homogeneous bar with a prescribed stretch.
    """
    from radia_mcp.modelir.linearization import green_lagrange_bar_tangent

    stretch, modulus, volume, step = 1.4, 3, 2, 1e-4

    def energy(stretch):
        return volume * modulus * (stretch**2 - 1)**2 / 8

    difference = (energy(stretch + step) - 2 * energy(stretch) + energy(stretch - step)) / step**2
    assert green_lagrange_bar_tangent(stretch, modulus, reference_volume=volume) == pytest.approx(
        difference, rel=1e-7
    )
