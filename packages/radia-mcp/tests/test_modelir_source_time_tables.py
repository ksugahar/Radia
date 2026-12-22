"""Guards: source time-table side limits, validation and persistence.
Assumes: hand-evaluated linear interpolation and right-continuous step values.
"""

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
