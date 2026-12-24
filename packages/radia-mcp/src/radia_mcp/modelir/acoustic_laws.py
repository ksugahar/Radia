"""Incident acoustic waves and dispersive material descriptions."""

from .registration import require_schema_registration

from cmath import exp
from itertools import pairwise
from math import hypot, isfinite, pi

from .laws import (
    _attribute_number, _fail, _model_space, _plane_unit_normal, _prim, _require_fields,
    _targets, _token, _value, _vector,
)


_TIME_CONVENTIONS = ("exp(+jwt)", "exp(-jwt)")


def acoustic_wavenumber(frequency, sound_speed):
    """Return the complex wavenumber for a supplied sound speed."""
    return 2 * pi * frequency / sound_speed


def incident_plane_pressure(amplitude, phase, direction, origin, point, frequency,
                            sound_speed, *, convention="exp(+jwt)"):
    """Return the incident pressure phasor at a point in model axes."""
    projected_distance = sum(d * (x - x0) for d, x, x0 in zip(direction, point, origin))
    pressure = amplitude * exp(1j * (phase - acoustic_wavenumber(frequency, sound_speed)
                                    * projected_distance))
    if convention not in _TIME_CONVENTIONS:
        raise ValueError("unknown phasor time convention")
    return pressure if convention == _TIME_CONVENTIONS[0] else pressure.conjugate()


def _incident_wave(stage, wave, studies):
    field_name = "incidentWave:field"
    fields = _require_fields(stage, wave, field_name, ("acoustic",))
    if len(fields) != 1:
        _fail(wave, field_name, "requires exactly one acoustic field")
    field_path = fields[0].GetPath()
    applicable = [study for study in studies if not _targets(study, "study:fields")
                  or field_path in _targets(study, "study:fields")]
    if not applicable or any(_value(study, "study:kind") != "frequency" for study in applicable):
        _fail(wave, field_name, "requires frequency studies")
    for study in applicable:
        _token(study, "study:phasorAmplitude", ("peak", "rms"))
    _token(wave, "incidentWave:kind", ("plane",))
    _attribute_number(wave, "incidentWave:pressureAmplitude", positive=True)
    _attribute_number(wave, "incidentWave:phase")
    name = "incidentWave:direction"
    direction = _value(wave, name)
    if not _vector(direction, unit=True):
        _fail(wave, name, "requires a unit vector")
    origin_name = "incidentWave:phaseOrigin"
    if not _vector(_value(wave, origin_name)):
        _fail(wave, origin_name, "requires a finite point")
    space = _model_space(fields[0])
    if (_value(space, "space:kind") == "planar"
            and abs(sum(d * n for d, n in zip(direction, _plane_unit_normal(space)))) > 1e-9):
        _fail(wave, name, "planar propagation must lie in the model plane")
    if _value(space, "space:kind") == "axisymmetric":
        axis = _value(space, "space:axisDirection")
        if not _vector(axis, unit=True) or min(
                hypot(*(d - sign * a for d, a in zip(direction, axis)))
                for sign in (-1, 1)) > 1e-9:
            _fail(wave, name, "axisymmetric propagation must follow the model axis")


def _complex_table(stage, material, name, unit):
    names = [name + part + "Table" for part in ("Real", "Imaginary")]
    pairs = [_targets(material, rel) for rel in names]
    if not any(pairs):
        return False
    if _value(material, name) is not None:
        _fail(material, name, "scalar and complex table are mutually exclusive")
    if any(len(paths) != 1 for paths in pairs) or pairs[0] == pairs[1]:
        _fail(material, name, "requires distinct real and imaginary table targets")
    grids = []
    for rel, paths in zip(names, pairs):
        table = _prim(stage, paths[0])
        if not table or not table.HasAPI("PropertyTableAPI"):
            _fail(material, rel, "requires a PropertyTableAPI target")
        _token(table, "table:independentQuantity", ("frequency",))
        _token(table, "table:independentUnit", ("Hz",))
        _token(table, "table:dependentUnit", (unit,))
        inputs = _value(table, "table:inputs")
        values = _value(table, "table:values")
        if (not inputs or any(not isfinite(f) or f < 0 for f in inputs)
                or any(a >= b for a, b in pairwise(inputs))):
            _fail(table, "table:inputs", "requires increasing nonnegative finite frequencies")
        if values is None or len(values) != len(inputs) or not all(map(isfinite, values)):
            _fail(table, "table:values", "requires one finite value per frequency")
        grids.append(list(inputs))
    if grids[0] != grids[1]:
        _fail(material, name, "requires identical real and imaginary frequency grids")
    return True


def validate_acoustic_laws(stage):
    """Check version 1.1 incident waves and complex fluid properties."""
    require_schema_registration()
    from .usd_io import _stage_version

    version = _stage_version(stage, optional=True)
    if version is not None and version < (1, 1, 0):
        return
    prims = list(stage.Traverse())
    studies = [prim for prim in prims if prim.HasAPI("StudyAPI")]
    acoustic = {prim.GetPath() for prim in prims if _value(prim, "field:formulation") == "acoustic"}
    for prim in prims:
        if prim.HasAPI("IncidentWaveAPI"):
            _incident_wave(stage, prim, studies)
        if prim.HasAPI("MaterialAPI"):
            complex_properties = [_complex_table(stage, prim, name, unit) for name, unit in
                                  (("material:density", "kg/m^3"), ("material:soundSpeed", "m/s"))]
            if any(complex_properties):
                for study in studies:
                    paths = _targets(study, "study:fields")
                    if (acoustic and (not paths or acoustic.intersection(paths))
                            and _value(study, "study:kind") == "frequency"):
                        _token(study, "study:phasorTimeConvention", _TIME_CONVENTIONS)
