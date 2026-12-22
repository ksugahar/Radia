"""Guards: optional ModelIR descriptions, version gates and reference laws.
Assumes: model-axis vectors and hand-computed SI reference values.
"""

import pytest

pytest.importorskip("pxr")
from pxr import Gf, Sdf, Usd

from radia_mcp.modelir import usd_io
from radia_mcp.modelir.laws import (
    evaluate_bh_extrapolation, evaluate_film_heat_flux, point_load_per_vertex, validate_laws,
)
from radia_mcp.modelir.machine_laws import evaluate_time_function
from radia_mcp.modelir.stage_laws import stage_load_factor
from radia_mcp.modelir.names import require_known_names


def _stage(version="1.1.0"):
    stage = Usd.Stage.CreateInMemory()
    model = stage.DefinePrim("/Model")
    stage.SetDefaultPrim(model)
    model.CreateAttribute("model:irVersion", Sdf.ValueTypeNames.String).Set(version)
    return stage


def _node(stage, name, api, **values):
    prim = stage.DefinePrim("/Model/" + name)
    assert prim.ApplyAPI(api + "API")
    for name, value in values.items():
        _set(prim, name.replace("_", ":", 1), value)
    return prim


def _set(prim, name, value):
    attr = prim.GetAttribute(name)
    assert attr and (attr.Clear() if value is None else attr.Set(value))


def _link(prim, name, *targets):
    assert prim.GetRelationship(name).SetTargets([target.GetPath() for target in targets])


def _round_trip(stage):
    reopened = Usd.Stage.CreateInMemory()
    assert reopened.GetRootLayer().ImportFromString(stage.GetRootLayer().ExportToString())
    require_known_names(reopened, require_version=True)
    validate_laws(reopened)


@pytest.mark.parametrize("model", ["standard_k_epsilon", "sst_k_omega"])
def test_turbulence(model):
    stage = _stage()
    field = _node(stage, "Fluid", "Field", field_formulation="fluid",
                  field_flowRegime="turbulent", field_turbulenceModel=model)
    _round_trip(stage)
    _set(field, "field:flowRegime", "laminar")
    with pytest.raises(ValueError, match="field:turbulenceModel"):
        validate_laws(stage)
    _set(field, "field:flowRegime", "turbulent")
    _set(field, "field:formulation", "elastic")
    with pytest.raises(ValueError, match="field:turbulenceModel"):
        validate_laws(stage)


def test_bh_reference():
    H, B = [0, 1000, 3000], [0, 1.5, 1.7]
    assert evaluate_bh_extrapolation(H, B, 5000, "vacuum_permeability") == pytest.approx(
        1.702513274, abs=1e-9, rel=0)
    assert evaluate_bh_extrapolation(H, B, 5000, "linear_last_two_rows") == pytest.approx(1.9)
    assert evaluate_bh_extrapolation(H, B, -500) == pytest.approx(-0.75)
    assert evaluate_bh_extrapolation(H, B, -5000, "linear_last_two_rows") == pytest.approx(-1.9)
    for rule in (None, "reject", "other"):
        with pytest.raises(ValueError, match="above the last row"):
            evaluate_bh_extrapolation(H, B, 5000, rule)
    with pytest.raises(ValueError, match="below the first row"):
        evaluate_bh_extrapolation(H[1:], B[1:], 500)


@pytest.mark.parametrize("version", ["0.8", "1.0.0", "1.1.0"])
def test_bh_rule_versions(version):
    stage = _stage(version)
    curve = _node(stage, "BH", "BHCurve", bh_fieldStrengths=[0, 1000, 3000],
                  bh_fluxDensities=[0, 1.5, 1.7], bh_extrapolation="vacuum_permeability")
    _round_trip(stage)
    _set(curve, "bh:extrapolation", "other")
    if version == "1.1.0":
        with pytest.raises(ValueError, match="bh:extrapolation"):
            validate_laws(stage)
    else:
        _round_trip(stage)


def test_point_load_reference():
    force = (0, 0, -12)
    assert point_load_per_vertex(force, "total", 4) == (0, 0, -3)
    assert point_load_per_vertex(force, "per_point", 4) == force


@pytest.mark.parametrize("change,value,error", [
    ("boundary:pointLoad", None, "pointLoad"),
    ("boundary:pointLoadBasis", None, "pointLoadBasis"),
    ("boundary:pointLoadBasis", "other", "pointLoadBasis"),
    ("boundary:kind", "free", "pointLoad"),
    ("support:kind", "edge", "supports"),
    ("support:centroid", None, "supports"),
    ("field:formulation", "fluid", "boundary:field"),
    ("space:kind", "axisymmetric", "space:kind"),
    ("space:thickness", None, "space:thickness"),
    ("space:thickness", 0.0, "space:thickness"),
    ("field:defaultBoundaryCondition", True, "default boundary"),
])
def test_point_load_record(change, value, error):
    stage = _stage()
    space = stage.GetDefaultPrim()
    assert space.ApplyAPI("ModelSpaceAPI")
    _set(space, "space:kind", "planar")
    _set(space, "space:thickness", 0.2)
    field = _node(stage, "Elastic", "Field", field_formulation="elastic")
    support = _node(stage, "Vertex", "SupportDescriptor",
                    support_kind="vertex", support_centroid=Gf.Vec3d(0))
    boundary = _node(stage, "Load", "BoundaryCondition", boundary_kind="point_load",
                     boundary_pointLoad=Gf.Vec3d(0, 0, -12), boundary_pointLoadBasis="total")
    _link(boundary, "boundary:field", field)
    _link(boundary, "boundary:supports", support)
    _round_trip(stage)
    if change == "field:defaultBoundaryCondition":
        _link(field, change, boundary)
    else:
        _set({"boundary": boundary, "support": support, "field": field,
              "space": space}[change.split(":")[0]], change, value)
    with pytest.raises(ValueError, match=error):
        validate_laws(stage)


def _structural_stages():
    stage = _stage()
    field = _node(stage, "Elastic", "Field", field_formulation="elastic")
    study = _node(stage, "Study", "Study", study_loadStepCount=4)
    boundary = _node(stage, "Load", "BoundaryCondition", boundary_kind="mechanical_surface_load")
    _link(study, "study:fields", field)
    _link(boundary, "boundary:field", field)
    return stage, field, study, boundary


def test_stage_load_reference():
    activation = ["active", "zero", "active", "released"]
    for number, fraction, expected in [(1, .5, .5), (2, .5, .5), (2, 1, 0),
                                       (3, .5, .5), (3, 1, 1), (4, .001, 0),
                                       (4, .5, 0), (4, 1, 0), (4, 0, 1)]:
        assert stage_load_factor(activation, number, fraction) == expected
    assert stage_load_factor(["released", "active"], 2, .5) == .5
    assert stage_load_factor(None, 1, .5) == .5
    assert stage_load_factor(None, 2, .5) == 1


@pytest.mark.parametrize("times,count", [
    ([0, 1, 2, 3], 4), ([1, 2, 2, 4], 4), ([1, 3, 2, 4], 4),
    ([1, 2, 3], 4), ([1, 2, 3, float("inf")], 4), ([1, 2, 3, 4], None), ([], 0),
])
def test_stage_times(times, count):
    stage, _, study, _ = _structural_stages()
    _round_trip(stage)
    _set(study, "study:loadStepTimes", [1, 2, 3, 4])
    _round_trip(stage)
    _set(study, "study:loadStepTimes", times)
    _set(study, "study:loadStepCount", count)
    with pytest.raises(ValueError, match="study:loadStep"):
        validate_laws(stage)


@pytest.mark.parametrize("change,error", [
    ("other state", "active, zero or released"), ("short array", "length"),
    ("second study", "every applicable study"), ("fluid field", "boundary:field"),
    ("time function", "incompatible"), ("released displacement", "cannot be imposed again"),
    ("no study", "every applicable study"),
])
def test_stage_activation_record(change, error):
    stage, field, _, boundary = _structural_stages()
    activation = "boundary:stageActivation"
    _set(boundary, activation, ["active", "zero", "released", "active"])
    _round_trip(stage)
    if change == "other state":
        _set(boundary, activation, ["active", "other", "released", "active"])
    elif change == "short array":
        _set(boundary, activation, ["active"])
    elif change == "second study":
        _node(stage, "Second", "Study", study_loadStepCount=3)
    elif change == "fluid field":
        _set(field, "field:formulation", "fluid")
    elif change == "time function":
        function = _node(stage, "Function", "TimeFunction", function_kind="table",
                         function_times=[0, 1], function_multipliers=[0, 1])
        _link(boundary, "boundary:timeFunction", function)
    elif change == "released displacement":
        _set(boundary, "boundary:kind", "fixed_displacement")
    else:
        stage.RemovePrim("/Model/Study")
    with pytest.raises(ValueError, match=error):
        validate_laws(stage)


@pytest.mark.parametrize("states, accepted", [
    (["active", "active", "released", "released"], True),
    (["active", "released", "zero", "active"], False),
    (["active", "zero", "released", "zero"], False),
])
def test_released_displacement_stays_released(states, accepted):
    """Guards: a zero stage cannot smuggle a released displacement back in."""
    stage, _, _, boundary = _structural_stages()
    _set(boundary, "boundary:kind", "prescribed_normal_displacement")
    _set(boundary, "boundary:stageActivation", states)
    if accepted:
        validate_laws(stage)
    else:
        with pytest.raises(ValueError, match="cannot be imposed again"):
            validate_laws(stage)


def test_load_stage_function_reference():
    assert evaluate_time_function(2, times=[0, 1, 3], multipliers=[0, 1, .5]) == .75


@pytest.mark.parametrize("name,value,error", [
    ("function:kind", "cosine", "requires a table"),
    ("function:kind", "sine", "requires a table"),
    ("function:period", 5.0, "function:period"),
    ("function:times", [-1, 1, 3], "zero or later"),
    ("function:times", [0, 1, 2], "must reach"),
    ("function:interpolation", "other", "linear interpolation"),
    ("function:abscissa", "other", "function:abscissa"),
    ("study:loadStepCount", None, "applicable study"),
])
def test_load_stage_function_record(name, value, error):
    stage, _, study, boundary = _structural_stages()
    _set(study, "study:loadStepCount", 3)
    function = _node(stage, "Function", "TimeFunction", function_kind="table",
                     function_abscissa="load_stage", function_times=[0, 1, 3],
                     function_multipliers=[0, 1, .5])
    _link(boundary, "boundary:timeFunction", function)
    _round_trip(stage)
    _set(function if name.startswith("function:") else study, name, value)
    with pytest.raises(ValueError, match=error):
        validate_laws(stage)
    if error == "must reach":
        _set(function, "function:extrapolation", "constant")
        _round_trip(stage)


def test_film_reference():
    temperatures, coefficients = [300, 400], [5, 15]
    assert evaluate_film_heat_flux(350, 300, temperatures, coefficients) == 500
    for temperature in (290, 410):
        with pytest.raises(ValueError, match="outside its rows"):
            evaluate_film_heat_flux(temperature, 300, temperatures, coefficients)
    assert evaluate_film_heat_flux(290, 300, temperatures, coefficients,
                                   lower_extrapolation="constant") == -50
    assert evaluate_film_heat_flux(410, 300, temperatures, coefficients,
                                   upper_extrapolation="linear_last_two_rows") == 1760


@pytest.mark.parametrize("name,value,error", [
    ("boundary:heatTransferCoefficient", 5.0, "incompatible"),
    ("boundary:convectionModel", "natural_plate", "convectionModel"),
    ("field:formulation", "fluid", "boundary:field"),
    ("table:temperatureMeaning", None, "temperatureMeaning"),
    ("table:temperatureMeaning", "ambient", "temperatureMeaning"),
    ("table:independentQuantity", "pressure", "independentQuantity"),
    ("table:independentUnit", "degC", "independentUnit"),
    ("table:dependentUnit", "W", "dependentUnit"),
    ("table:inputs", [400, 300], "strictly increasing"),
    ("table:values", [5, -15], "nonnegative"),
    ("table:values", [5], "nonnegative"),
    ("targets", 2, "one PropertyTableAPI"),
    ("targets", 1, "one PropertyTableAPI"),
])
def test_film_record(name, value, error):
    stage = _stage()
    field = _node(stage, "Thermal", "Field", field_formulation="thermal")
    boundary = _node(stage, "Film", "BoundaryCondition", boundary_kind="convection",
                     boundary_convectionModel="linear_film", boundary_ambientTemperature=300.0)
    table = _node(stage, "Table", "PropertyTable", table_independentQuantity="temperature",
                  table_independentUnit="K", table_dependentUnit="W/(m^2*K)",
                  table_temperatureMeaning="surface", table_inputs=[300, 400],
                  table_values=[5, 15], table_interpolation="linear")
    rel = "boundary:heatTransferCoefficientTable"
    _link(boundary, "boundary:field", field)
    _link(boundary, rel, table)
    _round_trip(stage)
    _set(boundary, "boundary:convectionModel", None)
    _round_trip(stage)
    _link(boundary, rel)
    _set(boundary, "boundary:heatTransferCoefficient", 5.0)
    _round_trip(stage)
    _set(boundary, "boundary:heatTransferCoefficient", None)
    _link(boundary, rel, table)
    if name == "targets":
        _link(boundary, rel, *((table, field) if value == 2 else (field,)))
    else:
        _set({"boundary": boundary, "field": field, "table": table}[name.split(":")[0]], name, value)
    with pytest.raises(ValueError, match=error):
        validate_laws(stage)


def test_single_structural_stage():
    stage, _, study, boundary = _structural_stages()
    _set(study, "study:loadStepCount", 1)
    _set(study, "study:loadStepTimes", [1])
    _set(boundary, "boundary:kind", "prescribed_normal_displacement")
    _set(boundary, "boundary:stageActivation", ["released"])
    _round_trip(stage)


def test_single_load_stage_multiplier():
    stage, _, study, boundary = _structural_stages()
    _set(study, "study:loadStepCount", 1)
    function = _node(stage, "Function", "TimeFunction", function_kind="table",
                     function_abscissa="load_stage", function_times=[0],
                     function_multipliers=[1], function_extrapolation="constant")
    _link(boundary, "boundary:timeFunction", function)
    _round_trip(stage)


def test_single_film_row():
    stage = _stage()
    field = _node(stage, "Thermal", "Field", field_formulation="thermal")
    boundary = _node(stage, "Film", "BoundaryCondition", boundary_kind="convection",
                     boundary_ambientTemperature=300.0)
    table = _node(stage, "Table", "PropertyTable", table_independentQuantity="temperature",
                  table_independentUnit="K", table_dependentUnit="W/(m^2*K)",
                  table_temperatureMeaning="surface", table_inputs=[300],
                  table_values=[5], table_interpolation="linear")
    _link(boundary, "boundary:field", field)
    _link(boundary, "boundary:heatTransferCoefficientTable", table)
    _round_trip(stage)


def test_single_bh_row_extrapolation():
    stage = _stage()
    curve = _node(stage, "BH", "BHCurve", bh_fieldStrengths=[0], bh_fluxDensities=[0])
    reopened = Usd.Stage.CreateInMemory()
    assert reopened.GetRootLayer().ImportFromString(stage.GetRootLayer().ExportToString())
    curve = reopened.GetPrimAtPath(curve.GetPath())
    strengths = curve.GetAttribute("bh:fieldStrengths").Get()
    densities = curve.GetAttribute("bh:fluxDensities").Get()
    assert evaluate_bh_extrapolation(
        strengths, densities, 1, "vacuum_permeability"
    ) == pytest.approx(1.25663706e-6)
