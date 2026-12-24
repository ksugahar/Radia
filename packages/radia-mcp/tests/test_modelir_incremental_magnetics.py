"""Guards: use of separate incremental B-H rows and study-scoped DC bias.
Assumes: synthetic SI rows and magnetic field tags.
"""
import pytest

from radia_mcp.modelir.incremental_magnetics import (
    incremental_permeability, validate_incremental_magnetics,
)
from test_modelir_acoustic_laws import api, record, round_trip


@pytest.mark.parametrize("lookup,value,expected", [
    ("H", 150, .0005), ("B", .05, .001), ("H", 100, .0005), ("B", .1, .0005),
])
def test_slope(lookup, value, expected):
    assert incremental_permeability(
        [0, 100, 200], [0, .1, .15], value, lookup
    ) == pytest.approx(expected)


def test_plateau():
    assert incremental_permeability([0, 1, 2, 3], [0, 1, 1, 2], 1, "B") == 1
    assert incremental_permeability([0, 1, 2, 3], [0, 1, 1, 2], 1.5, "H") == 0
    with pytest.raises(ValueError, match="no segment"):
        incremental_permeability([0, 1, 2, 3], [0, 1, 1, 2], 2, "B")


@pytest.mark.parametrize("problem,error", [
    (None, None), ("missing words", None),
    ("no main", "main magnetic:bhCurve"),
    ("no increment", "incrementalLookup"),
    ("direction only", "incrementalDirection"),
    ("wrong lookup", "incrementalLookup"),
    ("wrong direction", "incrementalDirection"),
    ("missing table", "separate linear PropertyTableAPI"),
    ("wrong unit", "separate linear PropertyTableAPI"),
    ("same curve", "separate linear PropertyTableAPI"),
    ("decreasing B", "nondecreasing"),
    ("repeated H", "strictly increasing"),
    ("single row", "at least two abscissas"),
])
def test_curve_record(problem, error):
    stage = record()
    api(stage, "Main", "BHCurveAPI", [
        ("bh:fieldStrengths", [0., 100., 200.]), ("bh:fluxDensities", [0., .4, .8]),
    ])
    table = api(stage, "Increment", "PropertyTableAPI", [
        ("table:independentQuantity", "magnetic_field_strength"),
        ("table:independentUnit", "A/m"), ("table:dependentUnit", "K" if problem == "wrong unit" else "T"),
        ("table:inputs", [0., 100., 100. if problem == "repeated H" else 200.]),
        ("table:values", [0., .1, .05 if problem == "decreasing B" else .15]),
    ])
    if problem == "single row":
        table.GetAttribute("table:inputs").Set([0])
        table.GetAttribute("table:values").Set([0])
    attrs = []
    if problem not in ("missing words", "direction only"):
        attrs.append(("magnetic:incrementalLookup", "other" if problem == "wrong lookup" else "H"))
    if problem != "missing words":
        attrs.append(("magnetic:incrementalDirection",
                      "other" if problem == "wrong direction" else "isotropic"))
    targets = [] if problem == "no main" else [("magnetic:bhCurve", ["/Model/Main"])]
    if problem not in ("no increment", "direction only"):
        target = {"missing table": "/Model/Missing", "same curve": "/Model/Main"}.get(problem, table.GetPath())
        targets.append(("magnetic:incrementalBHCurve", [target]))
    api(stage, "Material", "MagneticMaterialAPI", attrs, targets)
    stage = round_trip(stage, check_names=not error)
    if error:
        with pytest.raises(ValueError, match=error):
            validate_incremental_magnetics(stage)
        stage.GetDefaultPrim().GetAttribute("model:irVersion").Set("1.0.0")
    validate_incremental_magnetics(stage)


@pytest.mark.parametrize("kind,field_list,error", [
    ("frequency", [], None),
    ("frequency", ["/Model/Field"], None),
    ("frequency", ["/Model/Other"], "frequency study"),
    ("stationary", [], "frequency study"),
])
def test_coil_bias(kind, field_list, error):
    from radia_mcp.modelir.materials import FORMULATIONS_BY_PHYSICS

    stage = record()
    api(stage, "Field", "FieldAPI", [
        ("field:formulation", FORMULATIONS_BY_PHYSICS["magnetodynamics"][0]),
    ])
    coil = api(stage, "Coil", "CoilAPI", [("coil:biasCurrent", -2.), ("coil:turnCount", 10.)])
    coil.AddAppliedSchema("SourceAPI")
    assert coil.GetRelationship("source:field").SetTargets(["/Model/Field"])
    api(stage, "Study", "StudyAPI", [("study:kind", kind)], [("study:fields", field_list)])
    stage = round_trip(stage, check_names=not error)
    if error:
        with pytest.raises(ValueError, match=error):
            validate_incremental_magnetics(stage)
    else:
        validate_incremental_magnetics(stage)


@pytest.mark.parametrize("distribution, cut, surfaces, error", [
    ("stationary_conduction", "equipotential", True, None),
    ("stationary_conduction", "equipotential", False, "cutSurfaces"),
    ("stationary_conduction", "constant_jump", False, None),
    ("stationary_conduction", None, False, None),
    ("stationary_conduction", "bad", False, "cutCondition"),
    ("bad", None, False, "currentDistribution"),
    (None, "constant_jump", False, "currentDistribution"),
    (None, None, True, "currentDistribution"),
])
def test_closed_coil_current_usd(distribution, cut, surfaces, error):
    """Guards: stationary-conduction words and equipotential cut targets.

    Assumes: the cut geometry is interpreted by the reader.
    """
    from radia_mcp.modelir.incremental_magnetics import validate_incremental_magnetics
    from test_modelir_acoustic_laws import api, record, round_trip

    stage = record()
    stage.DefinePrim("/Model/Cut")
    values = [(name, value) for name, value in (
        ("coil:currentDistribution", distribution), ("coil:cutCondition", cut)
    ) if value is not None]
    targets = [("coil:cutSurfaces", ["/Model/Cut"])] if surfaces else []
    api(stage, "Coil", "CoilAPI", values, targets)
    stage = round_trip(stage, check_names=not error)
    if error:
        with pytest.raises(ValueError, match=error):
            validate_incremental_magnetics(stage)
    else:
        validate_incremental_magnetics(stage)
    stage.GetDefaultPrim().GetAttribute("model:irVersion").Set("1.0.0")
    validate_incremental_magnetics(stage)
