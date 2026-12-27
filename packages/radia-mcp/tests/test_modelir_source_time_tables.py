"""Guards: source time-table side limits, validation and persistence.
Assumes: hand-evaluated linear interpolation and right-continuous step values.
"""

import math
from dataclasses import replace

import pytest

pytest.importorskip("pxr")
from pxr import Sdf, Usd

from radia_mcp.modelir import ModelIR, PropertyTable, Source, Study
from radia_mcp.modelir.laws import validate_laws
from radia_mcp.modelir.time_tables import evaluate_time_function, evaluate_time_table
from radia_mcp.modelir.usd_io import read_model, write_model


def table():
    return PropertyTable("time", "multiplier", [[0, 1], [20, 0]], "previous", "constant")


def test_reference_limits():
    pulse = table()
    assert evaluate_time_table(pulse, 19.999) == 1
    assert evaluate_time_table(pulse, 20) == 0
    assert evaluate_time_table(pulse, 20, side="left") == 1
    assert evaluate_time_table(pulse, 25) == 0
    with pytest.raises(ValueError, match="extrapolation"):
        evaluate_time_table(replace(pulse, extrapolation=None), 0, side="left")
    assert evaluate_time_table(replace(pulse, interpolation="linear"), 10) == .5
    periodic = dict(times=[0, 20], multipliers=[1, 0], period=30, interpolation="previous")
    assert evaluate_time_function(29, **periodic) == 0
    assert evaluate_time_function(30, side="left", **periodic) == 0
    assert evaluate_time_function(30, **periodic) == 1


@pytest.mark.parametrize("kind,field", [("transient", "time_multiplier"),
                                        ("frequency", "amplitude_envelope")])
@pytest.mark.parametrize("samples", [[[0, 1], [20, 0]], [[0, 1]]])
def test_record_roundtrip(tmp_path, kind, field, samples):
    source = Source("coil", "coil", "domain")
    old = ModelIR("pulse", sources=[source]).to_dict()["sources"][0]
    assert set(old) == {"name", "kind", "domain", "n_turns", "current", "j_density",
                        "direction", "magnitude", "geometry"}
    phase = .4 if kind == "frequency" else None
    source = replace(source, phase_rad=phase, **{field: replace(table(), samples=samples)})
    model = ModelIR("pulse", sources=[source], study=Study(kind, frequency=10_000 if phase else 0))
    path = tmp_path / "pulse.usda"
    write_model(path, model)
    assert read_model(path) == ModelIR.from_dict(model.to_dict()) == model
    assert read_model(path).sources[0].phase_rad == phase


@pytest.mark.parametrize("field,kind,phase,envelope,match", [
    ("time_multiplier", "stationary", None, None, "transient"),
    ("time_multiplier", "transient", 0, None, "phase_rad"),
    ("time_multiplier", "transient", None, table(), "amplitude_envelope"),
    ("amplitude_envelope", "transient", None, None, "frequency"),
])
def test_source_context(field, kind, phase, envelope, match):
    source = Source("coil", "coil", "domain", phase_rad=phase, amplitude_envelope=envelope)
    setattr(source, field, table())
    with pytest.raises(ValueError, match=match):
        ModelIR("pulse", sources=[source], study=Study(kind)).validate_source_time_tables()


@pytest.mark.parametrize("changes", [
    {"independent_quantity": "load_stage"}, {"dependent_quantity": "current"},
    {"samples": []}, {"samples": [[0]]}, {"samples": [[0, 1], [0, 0]]},
    {"samples": [[float("inf"), 1]]}, {"samples": [[0, float("nan")]]},
    {"samples": [[0, -1]]}, {"interpolation": "cubic"}, {"extrapolation": "linear"},
])
def test_invalid_envelope_rows(changes):
    source = Source("coil", "coil", "domain", amplitude_envelope=replace(table(), **changes))
    with pytest.raises(ValueError):
        ModelIR("pulse", sources=[source], study=Study("frequency")).validate_source_time_tables()


def test_typed_10_khz_pulse(tmp_path):
    stage = Usd.Stage.CreateInMemory()
    root = stage.DefinePrim("/Model", "Scope")
    stage.SetDefaultPrim(root)
    root.CreateAttribute("model:irVersion", Sdf.ValueTypeNames.String).Set("1.1.0")

    def make(name, api):
        prim = stage.DefinePrim(f"/Model/{name}", "Scope")
        prim.AddAppliedSchema(api)
        return prim

    field = make("Field", "FieldAPI")
    study = make("Carrier", "StudyAPI")
    study.GetAttribute("study:kind").Set("frequency")
    study.GetRelationship("study:fields").SetTargets([field.GetPath()])
    source = make("Coil", "SourceAPI")
    source.GetRelationship("source:field").SetTargets([field.GetPath()])
    envelope = make("Pulse", "TimeFunctionAPI")
    envelope.GetAttribute("function:times").Set([0, 20])
    envelope.GetAttribute("function:multipliers").Set([1, 0])
    envelope.GetAttribute("function:interpolation").Set("previous")
    envelope.GetAttribute("function:period").Set(30)
    source.GetRelationship("source:amplitudeEnvelope").SetTargets([envelope.GetPath()])
    path = tmp_path / "typed.usda"
    stage.GetRootLayer().Export(str(path))
    persisted = Usd.Stage.Open(str(path))
    validate_laws(persisted)
    assert persisted.GetPrimAtPath(source.GetPath()).GetRelationship(
        "source:amplitudeEnvelope").GetTargets() == [envelope.GetPath()]

    study.GetAttribute("study:kind").Set("transient")
    with pytest.raises(ValueError, match="frequency study"):
        validate_laws(stage)
    study.GetAttribute("study:kind").Set("frequency")
    source.GetRelationship("source:timeFunction").SetTargets([envelope.GetPath()])
    with pytest.raises(ValueError, match="incompatible"):
        validate_laws(stage)
    source.GetRelationship("source:timeFunction").ClearTargets(True)
    envelope.GetAttribute("function:multipliers").Set([1, -1])
    with pytest.raises(ValueError, match="nonnegative"):
        validate_laws(stage)
    envelope.GetAttribute("function:multipliers").Set([1, 0])
    envelope.GetAttribute("function:abscissa").Set("load_stage")
    with pytest.raises(ValueError, match="time table|load_stage"):
        validate_laws(stage)
    envelope.GetAttribute("function:abscissa").Set("time")
    source.GetRelationship("source:amplitudeEnvelope").SetTargets([field.GetPath()])
    with pytest.raises(ValueError, match="time table"):
        validate_laws(stage)
    root.GetAttribute("model:irVersion").Set("1.0.0")
    validate_laws(stage)
    root.RemoveProperty("model:irVersion")
    with pytest.raises(ValueError, match="time table"):
        validate_laws(stage)


def test_record_without_a_version_is_refused(tmp_path):
    path = tmp_path / "source.usda"
    write_model(path, ModelIR("source", sources=[Source("coil", "coil", "domain", time_multiplier=table())],
                              study=Study("transient")))
    stage = Usd.Stage.Open(str(path))
    stage.GetDefaultPrim().RemoveProperty("model:irVersion")
    stage.GetRootLayer().Save()
    with pytest.raises(ValueError, match="version"):
        read_model(path)


@pytest.mark.parametrize("field,kind", [("time_multiplier", "transient"), ("amplitude_envelope", "frequency")])
def test_time_laws_scale_currents_only(field, kind):
    source = Source("heater", "heat_source", "domain", magnitude=1)
    setattr(source, field, table())
    with pytest.raises(ValueError, match="coil or current_density"):
        ModelIR("heater", sources=[source], study=Study(kind)).validate_source_time_tables()


def test_step_mean_of_source_table():
    from fractions import Fraction

    from radia_mcp.modelir.time_tables import mean_time_function

    linear = dict(times=(0, Fraction(1, 8), 1), multipliers=(1, 0, 0))
    assert mean_time_function(0, 1, **linear) == pytest.approx(1 / 16)
    previous = dict(times=(0, Fraction(1, 4), 1), multipliers=(0, 2, 0),
                    interpolation="previous")
    assert mean_time_function(0, 1, **previous) == pytest.approx(3 / 2)
    assert mean_time_function(Fraction(3, 4), Fraction(5, 4), period=1,
                              **previous) == pytest.approx(1)
    # Two whole periods of area 3/2 lie between the partial ones.
    assert mean_time_function(Fraction(3, 4), Fraction(13, 4), period=1,
                              **previous) == pytest.approx(7 / 5)
    for cuts in ((0, Fraction(1, 4), 1), (0, Fraction(1, 16), Fraction(1, 2), 1)):
        assert sum((b - a) * mean_time_function(a, b, **linear)
                   for a, b in zip(cuts, cuts[1:])) == pytest.approx(1 / 16)
    with pytest.raises(ValueError, match="constant extrapolation"):
        mean_time_function(-1, 1, **linear)
    assert mean_time_function(-1, 1, **linear, extrapolation="constant") == pytest.approx(17 / 32)


@pytest.mark.parametrize("mode", ["step_end", "step_mean"])
def test_source_time_evaluation_conformance(mode):
    pytest.importorskip("pxr")
    import radia_mcp.modelir.usd_io
    from pxr import Sdf, Usd
    from radia_mcp.modelir.field_geometry import validate_field_geometry
    from radia_mcp.modelir.names import scan_names

    stage = Usd.Stage.CreateInMemory()
    model = stage.DefinePrim("/Model")
    stage.SetDefaultPrim(model)
    version = model.CreateAttribute("model:irVersion", Sdf.ValueTypeNames.String)
    version.Set("1.2.0")
    study = stage.DefinePrim("/Model/Study")
    study.ApplyAPI("StudyAPI")
    assert study.GetAttribute("study:sourceTimeEvaluation").Set(mode)
    kind = study.GetAttribute("study:kind")
    validate_field_geometry(stage)
    kind.Set("stationary")
    with pytest.raises(ValueError, match="stationary.*expected transient"):
        validate_field_geometry(stage)
    kind.Set("transient")
    field = stage.DefinePrim("/Model/Field")
    field.ApplyAPI("FieldAPI")
    study.GetRelationship("study:fields").SetTargets([field.GetPath()])
    field.GetAttribute("field:formulation").Set("elastic")
    with pytest.raises(ValueError, match="elastic.*expected first-order"):
        validate_field_geometry(stage)
    field.GetAttribute("field:formulation").Set("thermal")
    validate_field_geometry(stage)
    assert not scan_names(stage)["rejected"]
    version.Set("1.1.0")
    assert any("study:sourceTimeEvaluation" in name and "requires ModelIR 1.2.0" in name
               for _, name in scan_names(stage)["rejected"])


@pytest.mark.parametrize("word,token", [
    ("study:sourceTimeEvaluation", "step_end"),
    ("study:sourceTimeEvaluation", "step_mean"),
    ("study:timeIntegrationScheme", "backward_euler"),
    ("study:initialPrescribedValues", "prescribed"),
    ("study:boundaryCoefficientTime", "step_end"),
    ("field:inertia", "neglected"),
])
def test_solve_refuses_time_options_before_route(tmp_path, word, token):
    from radia_mcp.modelir.solve import SolveModelIR, SolveModelIRNative

    path = tmp_path / "transient.usda"
    write_model(path, ModelIR("transient", study=Study("transient")))
    stage = Usd.Stage.Open(str(path))
    stage.GetDefaultPrim().GetAttribute("model:irVersion").Set("1.2.0")
    study = stage.DefinePrim("/Model/TransientStudy")
    study.ApplyAPI("StudyAPI")
    study.GetAttribute("study:kind").Set("transient")
    for name in ("Heat", "Solid"):
        field = stage.DefinePrim(f"/Model/{name}")
        field.ApplyAPI("FieldAPI")
        field.GetAttribute("field:formulation").Set("thermal" if name == "Heat" else "elastic")
    owner = field if word.startswith("field:") else study
    assert owner.GetAttribute(word).Set(token)
    stage.GetRootLayer().Save()
    for solve in (SolveModelIR, SolveModelIRNative):
        with pytest.raises(ValueError, match=f"does not support ModelIR features.*{word}={token}"):
            solve(path)


@pytest.mark.parametrize("word,token,form,kind,error", [
    ("timeIntegrationScheme", "backward_euler", "thermal", "transient", None),
    ("timeIntegrationScheme", "backward_euler", "magnetodynamic_A", "transient", None),
    ("timeIntegrationScheme", "backward_euler", "magnetic_scalar+thermal", "transient", None),
    ("timeIntegrationScheme", "backward_euler", "electrostatic", "transient", "requires a thermal or magnetic"),
    ("timeIntegrationScheme", "backward_euler", "magnetostatic", "frequency", "transient"),
    ("timeIntegrationScheme", "backward_euler", "magnetodynamic", "transient", "newmarkBeta"),
    ("initialPrescribedValues", "prescribed", "magnetodynamic", "transient", "thermal"),
    ("timeIntegrationScheme", "backward_euler", "elastic", "transient", "requires a thermal"),
    ("timeIntegrationScheme", "backward_euler", "acoustic", "transient", "second-order.*Field"),
    ("timeIntegrationScheme", "backward_euler", "electric_currents", "transient", "thermal"),
    ("timeIntegrationScheme", "backward_euler", "thermal", "stationary", "transient"),
    ("initialPrescribedValues", "prescribed", "thermal", "transient", None),
    ("initialPrescribedValues", "prescribed", "elastic", "transient", "thermal"),
    ("massMatrix", "consistent", "thermal", "transient", None),
    ("massMatrix", "consistent", "thermal", "frequency", "requires"),
])
def test_thermal_time_options(word, token, form, kind, error):
    from radia_mcp.modelir.names import scan_names

    stage = Usd.Stage.CreateInMemory()
    model = stage.DefinePrim("/Model")
    stage.SetDefaultPrim(model)
    version = model.CreateAttribute("model:irVersion", Sdf.ValueTypeNames.String)
    version.Set("1.2.0")
    field = stage.DefinePrim("/Model/Field")
    field.ApplyAPI("FieldAPI")
    field.GetAttribute("field:formulation").Set(form.split("+")[0])
    if "+" in form:
        heat = stage.DefinePrim("/Model/Heat")
        heat.ApplyAPI("FieldAPI")
        heat.GetAttribute("field:formulation").Set("thermal")
    study = stage.DefinePrim("/Model/Study")
    study.ApplyAPI("StudyAPI")
    study.GetAttribute("study:kind").Set(kind)
    assert study.GetAttribute(f"study:{word}").Set(token)
    if error == "newmarkBeta":
        assert study.GetAttribute("study:newmarkBeta").Set(0.25)
    assert not scan_names(stage)["rejected"]
    if error:
        if "second-order" in error:
            thermal = stage.DefinePrim("/Model/Heat")
            thermal.ApplyAPI("FieldAPI")
            thermal.GetAttribute("field:formulation").Set("thermal")
        with pytest.raises(ValueError, match=error):
            validate_laws(stage)
    else:
        validate_laws(stage)
        version.Set("1.1.0")
        if word == "massMatrix":
            with pytest.raises(ValueError, match="structural"):
                validate_laws(stage)
        else:
            assert any("requires ModelIR 1.2.0" in name
                       for _, name in scan_names(stage)["rejected"])


def test_backward_euler_quadratic_chain():
    import sympy as sp

    x = sp.Symbol("x")
    basis = [(1 - x) * (1 - 2*x), 4*x*(1-x), x*(2*x-1)]
    capacity = sp.zeros(5)
    stiffness = sp.zeros(5)
    for offset in (0, 2):
        for i, test in enumerate(basis, offset):
            for j, trial in enumerate(basis, offset):
                capacity[i, j] += sp.integrate(test * trial, (x, 0, 1))
                stiffness[i, j] += sp.integrate(test.diff(x) * trial.diff(x), (x, 0, 1))
    operator = 2 * capacity + stiffness
    interior = [1, 2, 3]
    shift = operator.extract(interior, [0, 4]) * sp.ones(2, 1)
    first_steps = []
    for initial in (sp.Matrix([1, 0, 0, 0, 1]), sp.zeros(5, 1)):
        rhs = (2 * capacity * initial).extract(interior, [0]) - shift
        first_steps.append(operator.extract(interior, interior).inv() * rhs)
    # Symmetry reduces the exact equations to one midpoint and one vertex.
    exact_operator = sp.Matrix([[96, -38], [-76, 78]])
    for values, load in zip(first_steps, ([40, -10], [38, -8])):
        midpoint, vertex = exact_operator.inv() * sp.Matrix(load)
        assert values == sp.Matrix([midpoint, vertex, midpoint])
    assert first_steps[0] != first_steps[1]


@pytest.mark.parametrize("version,form,scheme,kind,extra,error", [
    ("1.2.0", "elastic", "backward_euler", "transient", {}, None),
    ("1.2.0", None, "backward_euler", None, {}, None),
    ("1.2.0", "elastic", None, "stationary", {}, "expected a transient study"),
    ("1.2.0", "elastic", "newmark", "transient", {}, "incompatible.*newmark"),
    ("1.2.0", "elastic", "backward_euler", "transient", {"field:massQuadrature": "eleven_point"}, "field:massQuadrature"),
    ("1.2.0", "fluid", "backward_euler", "transient", {}, "expected a structural formulation"),
    ("1.1.0", "elastic", None, "transient", {}, "names"),
])
@pytest.mark.parametrize("stated", [True, False])
def test_structural_inertia_beside_transient_heat(version, form, scheme, kind, extra, error, stated):
    from radia_mcp.modelir.names import scan_names

    stage = Usd.Stage.CreateInMemory()
    model = stage.DefinePrim("/Model")
    stage.SetDefaultPrim(model)
    model.CreateAttribute("model:irVersion", Sdf.ValueTypeNames.String).Set(version)
    for name, formulation in (("Heat", "thermal"), ("Solid", form)):
        field = stage.DefinePrim(f"/Model/{name}")
        field.ApplyAPI("FieldAPI")
        if formulation:
            field.GetAttribute("field:formulation").Set(formulation)
    if stated:
        assert field.GetAttribute("field:inertia").Set("neglected")
        for word, value in extra.items():
            assert field.GetAttribute(word).Set(value)
    study = stage.DefinePrim("/Model/Study")
    study.ApplyAPI("StudyAPI")
    for word, value in (("kind", kind), ("timeIntegrationScheme", scheme)):
        if value:
            assert study.GetAttribute(f"study:{word}").Set(value)
    rejected = scan_names(stage)["rejected"]
    if stated and error == "names":
        assert any("field:inertia" in name and "1.2.0" in name for _, name in rejected)
        return
    assert not rejected
    if stated and error:
        with pytest.raises(ValueError, match=error):
            validate_laws(stage)
    else:
        validate_laws(stage)


@pytest.mark.parametrize("token,scheme,kind,form,error", [
    ("step_end", "backward_euler", "transient", "thermal", None),
    ("step_end", None, None, None, None),
    ("unknown", None, None, None, "expected.*step_end"),
    ("step_end", "newmark", "transient", "thermal", "newmark"),
    ("step_end", None, "stationary", "thermal", "transient"),
    ("step_end", None, "transient", "electric_currents", "thermal"),
    ("step_end", "backward_euler", "transient", "magnetodynamic", "thermal"),
])
def test_boundary_coefficient_time(token, scheme, kind, form, error):
    from radia_mcp.modelir.names import scan_names

    stage = Usd.Stage.CreateInMemory()
    root = stage.DefinePrim("/Model")
    stage.SetDefaultPrim(root)
    version = root.CreateAttribute("model:irVersion", Sdf.ValueTypeNames.String)
    version.Set("1.2.0")
    study = stage.DefinePrim("/Model/Study")
    study.ApplyAPI("StudyAPI")
    field = stage.DefinePrim("/Model/Heat")
    field.ApplyAPI("FieldAPI")
    for prim, name, value in (
        (study, "study:boundaryCoefficientTime", token),
        (study, "study:timeIntegrationScheme", scheme),
        (study, "study:kind", kind),
        (field, "field:formulation", form),
    ):
        if value is not None:
            assert prim.GetAttribute(name).Set(value)
    if error:
        with pytest.raises(ValueError, match=f"boundaryCoefficientTime.*{error}"):
            validate_laws(stage)
    else:
        validate_laws(stage)
        assert not scan_names(stage)["rejected"]
        version.Set("1.1.0")
        assert any("boundaryCoefficientTime" in name and "requires ModelIR 1.2.0" in name
                   for _, name in scan_names(stage)["rejected"])


def test_power_law_film_step_end_root():
    # Unit capacity, film coefficient and step length, with zero ambient.
    initial = 2.0
    low, high = 0.0, initial
    for _ in range(55):
        middle = (low + high) / 2
        if middle - initial + abs(middle) * middle > 0:
            high = middle
        else:
            low = middle
    temperature = (low + high) / 2
    frozen = initial / (1 + abs(initial))
    one_correction = initial / (1 + abs(frozen))
    assert temperature == pytest.approx(1.0)
    assert temperature - initial + abs(temperature) * temperature == pytest.approx(0)
    assert temperature != pytest.approx(frozen)
    assert temperature != pytest.approx(one_correction)


@pytest.mark.parametrize("name,value", [
    ("study:timeIntegrationScheme", "backward_euler"),
    ("study:sourceTimeEvaluation", "step_end"),
    ("study:kind", "transient"),
])
def test_time_options_refuse_usd_samples(name, value):
    stage = Usd.Stage.CreateInMemory()
    study = stage.DefinePrim("/Study")
    study.ApplyAPI("StudyAPI")
    stage.SetDefaultPrim(study)
    study.CreateAttribute("model:irVersion", Sdf.ValueTypeNames.String).Set("1.2.0")
    assert study.GetAttribute(name).Set(value, 1.0)
    with pytest.raises(ValueError, match=f"{name}.*time samples"):
        validate_laws(stage)


@pytest.mark.parametrize("period,origin", [(0.1, 0.), (0.3, 0.17), (0.07, -0.23)])
@pytest.mark.parametrize("cycle", [-100_003, -5, 5, 100_003])
def test_periodic_switch_limits(period, origin, cycle):
    half = period / 2
    options = dict(times=[origin, origin + half], multipliers=[0, 1],
                   period=period, interpolation="previous")
    start = origin + cycle * period
    delta = period * 1e-9
    for time, left, right in ((start, 1, 0), (start + half, 0, 1)):
        assert evaluate_time_function(time, side="left", **options) == left
        assert evaluate_time_function(time, side="right", **options) == right
        assert evaluate_time_function(time - delta, **options) == left
        assert evaluate_time_function(time + delta, **options) == right


def test_periodic_means_at_rounded_switch():
    from radia_mcp.modelir.time_tables import mean_time_function

    options = dict(times=[0., 0.05], multipliers=[0, 1], period=0.1)
    start, end = 0.55, 0.575
    assert mean_time_function(start, end, interpolation="previous", **options) == pytest.approx(1)
    assert mean_time_function(start, end, interpolation="linear", **options) == pytest.approx(0.75)
    assert mean_time_function(start - 1e-10, end, interpolation="previous", **options) < 1


def test_periodic_snap_caps_large_time_error():
    from radia_mcp.modelir.time_tables import mean_time_function

    options = dict(times=[0., .5], multipliers=[0, 1], period=1.)
    for time in (2**49 + .375, -2**49 + .375):
        assert evaluate_time_function(time, interpolation="previous", **options) == 0
    assert evaluate_time_function(2**49 + .375, **options) == .75
    assert mean_time_function(2**49 + .375, 2**49 + .5, interpolation="previous", **options) == 0


@pytest.mark.parametrize("cycle", [1, 20000001, 3000000007])
def test_periodic_short_pulse_keeps_both_sides(cycle):
    """Guards a 100 ns pulse of a 10 kHz table after many periods."""
    period, times = 1e-4, [0., 5e-5, 5.01e-5]
    options = dict(times=times, multipliers=[0, 1, 0], period=period, interpolation="previous")
    for row, before, after in ((1, 0, 1), (2, 1, 0)):
        time = cycle * period + times[row]
        assert evaluate_time_function(time, side="left", **options) == before
        assert evaluate_time_function(time, side="right", **options) == after
        assert evaluate_time_function(time + 4 * math.ulp(time), side="left", **options) == after


@pytest.mark.parametrize("time,period,switch,width", [
    (1500000004 * 1e-4 + 5e-5, 1e-4, 5e-5, 1e-8),  # a 10 ns pulse after 42 hours
    (2.55, 0.1, 0.05, 0.01),  # the decimal time of 25 periods and 0.05
])
def test_periodic_switch_time_is_recognized(time, period, switch, width):
    options = dict(times=[0., switch, switch + width], multipliers=[0, 1, 0],
                   period=period, interpolation="previous")
    assert evaluate_time_function(time, side="left", **options) == 0
    assert evaluate_time_function(time, side="right", **options) == 1


def test_periodic_first_period_end_is_recognized():
    """Guards the computed end 0.7 + 0.1 against the decimal time 0.8."""
    options = dict(times=[0.7, 0.75], multipliers=[2, 5], period=0.1, interpolation="previous")
    assert 0.7 + 0.1 != 0.8
    assert evaluate_time_function(0.8, side="left", **options) == 5
    assert evaluate_time_function(0.8, side="right", **options) == 2


def test_periodic_first_cycle_preserves_time():
    from radia_mcp.modelir.time_tables import mean_time_function

    options = dict(times=[0., .5], multipliers=[0, 1], period=1.)
    assert mean_time_function(.5 - 2**-52, .5, interpolation="previous", **options) == 0
    assert evaluate_time_function(.5 + 2**-52, times=[0., .5, .5 + 2**-51],
                                  multipliers=[0, 1, 0], period=1.) == .5


@pytest.mark.parametrize("lower,period", [(1., 1e-18), (0., 1e-310)])
def test_periodic_mean_refuses_unrepresentable_cycles(lower, period):
    from radia_mcp.modelir.time_tables import mean_time_function

    with pytest.raises(ValueError, match="too short|finite"):
        mean_time_function(lower, lower + 1, times=[lower], multipliers=[1.], period=period)


def test_native_usd_visibility_can_be_sampled():
    stage = Usd.Stage.CreateInMemory()
    model = stage.DefinePrim("/Model", "Xform")
    stage.SetDefaultPrim(model)
    model.CreateAttribute("model:irVersion", Sdf.ValueTypeNames.String).Set("1.2.0")
    assert model.GetAttribute("visibility").Set("invisible", 1.0)
    # An applied native API also defines tokens.
    from pxr import UsdGeom
    draw_mode = UsdGeom.ModelAPI.Apply(model).CreateModelDrawModeAttr()
    assert draw_mode.Set("bounds", 1.0)
    validate_laws(stage)
