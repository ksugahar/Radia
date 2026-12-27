"""Guards: use of separate incremental B-H rows and study-scoped DC bias.
Assumes: synthetic SI rows and magnetic field tags.
"""
import pytest

pytest.importorskip("pxr")

import radia_mcp.modelir.usd_io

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
    ("missing table", "separate PropertyTableAPI"),
    ("wrong unit", "separate PropertyTableAPI"),
    ("same curve", "separate PropertyTableAPI"),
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


SPLINE = "cubic_bspline_control_points"


def test_incremental_spline_slopes():
    from radia_mcp.modelir.laws import evaluate_bspline_table

    x = [0, 1, 2, 3]
    y = [0, 1, 3, 6]
    for value in (0, 1.5, 3):
        assert incremental_permeability(x, [0, 2, 4, 6], value, "H",
                                        interpolation=SPLINE) == pytest.approx(2)
    h = 1.5
    b = evaluate_bspline_table(x, y, h)
    slope = incremental_permeability(x, y, h, "H", interpolation=SPLINE)
    # The four controls give x=3u and y=3u+3u².
    assert slope == pytest.approx(2)
    eps = 1e-5
    assert slope == pytest.approx((evaluate_bspline_table(x, y, h + eps)
                                  - evaluate_bspline_table(x, y, h - eps)) / (2 * eps))
    assert incremental_permeability(x, y, b, "B", interpolation=SPLINE) == pytest.approx(slope)
    errors = []
    for count in (10, 100):
        xs = [3 * i / count for i in range(count + 1)]
        ys = [evaluate_bspline_table(x, y, v) for v in xs]
        errors.append(abs(incremental_permeability(xs, ys, h, "H") - slope))
    assert errors[1] < errors[0] / 5
    with pytest.raises(ValueError, match="unique parameter"):
        incremental_permeability([0, 1, 2, 3, 4], [0, 0, 0, 0, 1], 0, "B",
                                 interpolation=SPLINE)
    with pytest.raises(ValueError, match="inside the table"):
        incremental_permeability(x, y, -1, "H", interpolation=SPLINE)


def test_incremental_spline_version_and_rows():
    stage = record()
    version = stage.GetDefaultPrim().GetAttribute("model:irVersion")
    version.Set("1.2.0")
    api(stage, "Main", "BHCurveAPI", [
        ("bh:fieldStrengths", [0, 1]), ("bh:fluxDensities", [0, 1]),
    ])
    table = api(stage, "Increment", "PropertyTableAPI", [
        ("table:independentQuantity", "magnetic_field_strength"),
        ("table:independentUnit", "A/m"), ("table:dependentUnit", "T"),
        ("table:interpolation", SPLINE),
        ("table:inputs", [0, 1, 2, 3]), ("table:values", [0, 1, 1, 2]),
    ])
    api(stage, "Material", "MagneticMaterialAPI", [], [
        ("magnetic:bhCurve", ["/Model/Main"]),
        ("magnetic:incrementalBHCurve", ["/Model/Increment"]),
    ])
    validate_incremental_magnetics(stage)
    version.Set("1.1.0")
    with pytest.raises(ValueError, match="cubic_bspline_control_points.*requires ModelIR 1.2.0"):
        validate_incremental_magnetics(stage)
    version.Set("1.2.0")
    table.GetAttribute("table:inputs").Set([0, 1, 2])
    table.GetAttribute("table:values").Set([0, 1, 2])
    with pytest.raises(ValueError, match="two or at least four"):
        validate_incremental_magnetics(stage)


@pytest.mark.parametrize("formulation", [None, "magnetostatic_A", "magnetodynamic_A", "magnetic_scalar", "thermal"])
def test_centroid_evaluation_conformance(formulation):
    from radia_mcp.modelir.names import scan_names

    stage = record()
    version = stage.GetDefaultPrim().GetAttribute("model:irVersion")
    version.Set("1.2.0")
    word = "field:incrementalPermeabilityEvaluation"
    attrs = [(word, "element_centroid")]
    if formulation:
        attrs.append(("field:formulation", formulation))
    api(stage, "Field", "FieldAPI", attrs)
    if formulation in ("magnetic_scalar", "thermal"):
        with pytest.raises(ValueError, match=f"{formulation}.*expected one of magnetostatic"):
            validate_incremental_magnetics(stage)
    else:
        validate_incremental_magnetics(stage)
        assert not scan_names(stage)["rejected"]
    version.Set("1.1.0")
    assert any(word in name and "requires ModelIR 1.2.0" in name
               for _, name in scan_names(stage)["rejected"])


def test_centroid_uses_main_curve_after_flux_interpolation():
    from statistics import mean
    from radia_mcp.modelir.laws import _linear_table_value

    # Collinear nodal B on two affine tetrahedra, with main H(B) kink at B=1.
    for flux, expected_h in [([0, 0, 2, 2], 1), ([0, 2, 2, 2], 2)]:
        def main_h(b):
            return _linear_table_value([0, 1, 2], [0, 1, 3], b)

        h = main_h(mean(flux))
        assert h == expected_h
        assert h != mean(map(main_h, flux))
        assert incremental_permeability([0, 1.25, 2.1, 4], [0, 1.25, 2.95, 8.65],
                                        h, "H") == pytest.approx(expected_h)


@pytest.mark.parametrize("name,value,relationship,error", [
    (None, None, False, None),
    ("coil:windingAxisPoint", (1., 2., 3.), False, None),
    ("coil:windingAxisDirection", (0., 0., 2.), False, None),
    ("coil:windingAxisPoint", (float("inf"), 0., 0.), False, "finite"),
    ("coil:windingAxisDirection", (0., 0., 0.), False, "nonzero"),
    ("coil:windingAxisDirection", (0., float("nan"), 1.), False, "finite"),
    ("coil:cutSurfaces", None, True, "incompatible"),
    ("coil:cutCondition", "constant_jump", False, "incompatible"),
    ("coil:positiveTerminal", None, True, "incompatible"),
    ("coil:negativeTerminal", None, True, "incompatible"),
    ("coil:windingDirection", None, True, "incompatible"),
    ("coil:sheetCurrentQuadrature", "edge_midpoints", False, "incompatible"),
    ("coil:returnConvention", "closed_loop", False, None),
    ("coil:returnConvention", "terminal_fed", False, "closed_loop"),
    ("space:kind", "planar", False, "three_dimensional"),
    ("space:kind", "axisymmetric", False, "three_dimensional"),
])
def test_projected_angle_distribution(name, value, relationship, error):
    stage = record()
    stage.GetDefaultPrim().GetAttribute("model:irVersion").Set("1.2.0")
    values = [("coil:currentDistribution", "projected_angle_gradient")]
    targets = []
    if relationship:
        targets.append((name, ["/Model/Target"]))
    elif name and name != "space:kind":
        values.append((name, value))
    if name == "coil:windingAxisDirection" and not error:
        values.append(("coil:windingAxisPoint", (1., 2., 3.)))
    api(stage, "Coil", "CoilAPI", values, targets)
    if name == "space:kind":
        space = stage.GetDefaultPrim()
        space.AddAppliedSchema("ModelSpaceAPI")
        assert space.GetAttribute(name).Set(value)
    if error:
        with pytest.raises(ValueError, match=f"{name}.*{error}"):
            validate_incremental_magnetics(stage)
    else:
        validate_incremental_magnetics(round_trip(stage))


@pytest.mark.parametrize("name", ["coil:windingAxisPoint", "coil:windingAxisDirection"])
def test_axis_requires_distribution(name):
    stage = record()
    stage.GetDefaultPrim().GetAttribute("model:irVersion").Set("1.2.0")
    api(stage, "Coil", "CoilAPI", [(name, (1., 0., 0.))])
    with pytest.raises(ValueError, match=f"{name}.*requires"):
        validate_incremental_magnetics(stage)


def test_projected_angle_requires_new_version():
    stage = record()
    stage.GetDefaultPrim().GetAttribute("model:irVersion").Set("1.1.0")
    api(stage, "Coil", "CoilAPI", [("coil:currentDistribution", "projected_angle_gradient")])
    with pytest.raises(ValueError, match="projected_angle_gradient"):
        round_trip(stage)
