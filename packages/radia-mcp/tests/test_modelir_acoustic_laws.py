"""Guards: incident-wave sign, study and geometry requirements, complex table pairing.
Assumes: synthetic pressure and material data in SI units.
"""

import pytest
from pxr import Sdf, Usd

from radia_mcp.modelir.acoustic_laws import (
    acoustic_wavenumber, incident_plane_pressure, validate_acoustic_laws,
)
from radia_mcp.modelir.names import require_known_names


def record():
    stage = Usd.Stage.CreateInMemory()
    model = stage.DefinePrim("/Model")
    stage.SetDefaultPrim(model)
    model.CreateAttribute("model:irVersion", Sdf.ValueTypeNames.String).Set("1.1.0")
    return stage


def api(stage, path, name, values=(), targets=()):
    prim = stage.DefinePrim("/Model/" + path)
    prim.AddAppliedSchema(name)
    for attr, value in values:
        assert prim.GetAttribute(attr).Set(value), attr
    for rel, paths in targets:
        assert prim.GetRelationship(rel).SetTargets(paths), rel
    return prim


def round_trip(stage):
    layer = Sdf.Layer.CreateAnonymous(".usda")
    assert layer.ImportFromString(stage.GetRootLayer().ExportToString())
    reopened = Usd.Stage.Open(layer)
    require_known_names(reopened)
    return reopened


def test_plane_pressure_reference():
    args = 2, .3, (1, 0, 0), (.1, 0, 0), (.2, 0, 0), 1000, 343
    expected = .0779080 - 1.9984820j
    assert incident_plane_pressure(*args) == pytest.approx(expected)
    assert incident_plane_pressure(*args, convention="exp(-jwt)") == pytest.approx(expected.conjugate())
    assert acoustic_wavenumber(1, 1 + 1j) == pytest.approx(3.141592653589793 * (1 - 1j))


@pytest.mark.parametrize("attr,value,error", [
    (None, None, None),
    ("incidentWave:kind", "spherical", "kind"),
    ("incidentWave:pressureAmplitude", 0, "pressureAmplitude"),
    ("incidentWave:phase", None, "phase"),
    ("incidentWave:phaseOrigin", None, "phaseOrigin"),
    ("incidentWave:direction", (2, 0, 0), "unit vector"),
    ("incidentWave:direction", (0, 0, 1), "model plane"),
])
def test_plane_record(attr, value, error):
    stage = record()
    model = stage.GetDefaultPrim()
    model.AddAppliedSchema("ModelSpaceAPI")
    model.GetAttribute("space:kind").Set("planar")
    field = api(stage, "Field", "FieldAPI", [("field:formulation", "acoustic")])
    api(stage, "Study", "StudyAPI", [("study:kind", "frequency"), ("study:phasorAmplitude", "peak")])
    wave = api(stage, "Wave", "IncidentWaveAPI", [
        ("incidentWave:kind", "plane"), ("incidentWave:pressureAmplitude", 2),
        ("incidentWave:phase", .3), ("incidentWave:phaseOrigin", (.1, 0, 0)),
        ("incidentWave:direction", (1, 0, 0)),
    ], [("incidentWave:field", [field.GetPath()])])
    if error:
        property_ = wave.GetAttribute(attr)
        property_.Clear() if value is None else property_.Set(value)
        with pytest.raises(ValueError, match=error):
            validate_acoustic_laws(stage)
        model.GetAttribute("model:irVersion").Set("1.0.0")
    validate_acoustic_laws(round_trip(stage))


@pytest.mark.parametrize("quantity,unit", [("density", "kg/m^3"), ("soundSpeed", "m/s")])
@pytest.mark.parametrize("problem,error", [
    (None, None), ("scalar", "mutually exclusive"), ("missing", "distinct"),
    ("grid", "identical"), ("phasor", "phasorTimeConvention"),
])
def test_complex_material(quantity, unit, problem, error):
    stage = record()
    api(stage, "Field", "FieldAPI", [("field:formulation", "acoustic")])
    study = api(stage, "Study", "StudyAPI", [("study:kind", "frequency"),
                                            ("study:phasorTimeConvention", "exp(+jwt)")])
    material = api(stage, "Material", "MaterialAPI")
    name = "material:" + quantity
    for part in ("Real", "Imaginary"):
        table = api(stage, "Material/" + part, "PropertyTableAPI", [
            ("table:independentQuantity", "frequency"), ("table:independentUnit", "Hz"),
            ("table:dependentUnit", unit), ("table:inputs", [100, 200]),
            ("table:values", [1, 2]),
        ])
        if part == "Imaginary" and problem == "grid":
            table.GetAttribute("table:inputs").Set([100, 300])
        if part != "Imaginary" or problem != "missing":
            material.GetRelationship(name + part + "Table").SetTargets([table.GetPath()])
    if problem == "scalar":
        material.GetAttribute(name).Set(1)
    if problem == "phasor":
        study.GetAttribute("study:phasorTimeConvention").Clear()
    stage = round_trip(stage)
    if error:
        with pytest.raises(ValueError, match=error):
            validate_acoustic_laws(stage)
    else:
        validate_acoustic_laws(stage)
