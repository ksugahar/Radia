"""Incident acoustic waves and dispersive material descriptions."""

from cmath import exp
from itertools import pairwise
from math import hypot, isfinite, pi

from .laws import (
    _PHASOR_AMPLITUDES, _attribute_number, _cross, _fail, _model_space, _plane_unit_normal, _prim, _require_fields,
    _targets, _token, _value, _vector,
)
from .registration import require_schema_registration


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


_ABSORBING_SPACES = {
    "plane": ("three_dimensional", "axisymmetric", "planar"),
    "outgoing_spherical": ("three_dimensional", "axisymmetric"),
    "outgoing_cylindrical": ("planar",),
}
_ABSORBING_LAW = "boundary:absorbingLaw"
_ABSORBING_ORDER = "boundary:absorbingOrder"
_ABSORBING_ORIGIN = "boundary:absorbingOrigin"
_ABSORBING_RADIUS_RULE = "boundary:absorbingRadiusRule"


def absorbing_coefficients(law, order, wavenumber, *, radius=None, normal_projection=None,
                           convention="exp(+jwt)"):
    """Return the strong-form coefficients of pressure and its surface Laplacian."""
    if law not in _ABSORBING_SPACES or order not in (1, 2):
        raise ValueError("unknown absorbing law or order")
    if convention not in _TIME_CONVENTIONS:
        raise ValueError("unknown phasor time convention")
    if order == 2 and law != "outgoing_spherical":
        raise ValueError("order two requires outgoing_spherical")
    jk = (1j if convention == _TIME_CONVENTIONS[0] else -1j) * wavenumber
    if law == "plane":
        return -jk, 0
    if radius is None or radius <= 0 or normal_projection is None or normal_projection <= 0:
        raise ValueError("requires positive radius and radial normal projection")
    radial = jk + (1 / radius if law == "outgoing_spherical" else 1 / (2 * radius))
    if order == 2:
        if not abs(normal_projection - 1) <= 1e-3:
            raise ValueError("order two requires a radial outward normal within 1e-3 in projection")
        return -radial, 1 / (2 * radial)
    return -radial * normal_projection, 0


def absorbing_local_point_coefficients(wavenumber, corner_points, point, origin, *,
                                       convention="exp(+jwt)"):
    """Return the pressure and tangential-gradient weak-form coefficients."""
    if convention not in _TIME_CONVENTIONS:
        raise ValueError("unknown phasor time convention")
    if not isfinite(wavenumber) or wavenumber < 0:
        raise ValueError("requires a finite nonnegative wavenumber")
    corners = tuple(corner_points)
    if len(corners) < 3:
        raise ValueError("requires at least three corners")
    if not all(_vector(vector) for vector in (*corners, point, origin)):
        raise ValueError("requires finite three-dimensional coordinates")
    distances = [hypot(*(x - x0 for x, x0 in zip(corner, origin))) for corner in corners]
    radius = max(distances)
    if not isfinite(radius) or radius == 0:
        raise ValueError("requires a finite positive sphere radius")
    if radius - min(distances) > 1e-6 * radius:
        raise ValueError("corners must lie on one sphere about the origin")
    local_radius = hypot(*(x - x0 for x, x0 in zip(point, origin)))
    if not isfinite(local_radius) or local_radius == 0:
        raise ValueError("requires a finite positive distance from the origin")
    jk = (1j if convention == _TIME_CONVENTIONS[0] else -1j) * wavenumber
    return jk + 1 / local_radius, local_radius / (2 * (1 + jk * radius))


def _absorbing_boundary(stage, boundary, studies, *, current_rules):
    words = {_ABSORBING_LAW, _ABSORBING_ORDER, _ABSORBING_ORIGIN,
             _ABSORBING_RADIUS_RULE}.intersection(
        prop.GetName() for prop in boundary.GetAuthoredProperties()
    )
    if not words:
        return
    if not boundary.HasAPI("BoundaryConditionAPI") or _value(boundary, "boundary:kind") != "absorbing":
        _fail(boundary, _ABSORBING_LAW, "requires an absorbing boundary")
    if current_rules:
        from .electromagnetic_wave_laws import validate_wave_absorbing_boundary

        if validate_wave_absorbing_boundary(stage, boundary, studies, words):
            return
    fields = _require_fields(stage, boundary, "boundary:field", ("acoustic",))
    law = _token(boundary, _ABSORBING_LAW, _ABSORBING_SPACES)
    order = _value(boundary, _ABSORBING_ORDER)
    if _ABSORBING_ORDER in words and (type(order) is not int or order not in (1, 2)):
        _fail(boundary, _ABSORBING_ORDER, "requires 1 or 2")
    if order == 2 and law != "outgoing_spherical":
        _fail(boundary, _ABSORBING_ORDER, "order two requires outgoing_spherical")
    radius_rule = None
    if _ABSORBING_RADIUS_RULE in words:
        radius_rule = _token(boundary, _ABSORBING_RADIUS_RULE, ("sphere", "local_point"))
        if law != "outgoing_spherical" or order != 2:
            _fail(boundary, _ABSORBING_RADIUS_RULE, "requires outgoing_spherical and order two")
    origin = _value(boundary, _ABSORBING_ORIGIN)
    if _ABSORBING_ORIGIN in words and (law == "plane" or not _vector(origin)):
        _fail(boundary, _ABSORBING_ORIGIN, "requires a finite origin and an outgoing law")
    for field in fields:
        space = _model_space(field)
        kind = _value(space, "space:kind")
        if radius_rule == "local_point" and kind == "axisymmetric":
            _fail(boundary, _ABSORBING_RADIUS_RULE, "requires three-dimensional space")
        if kind is not None and kind not in _ABSORBING_SPACES[law]:
            _fail(boundary, _ABSORBING_LAW, "incompatible with the model space")
        if order == 2 and any(
            _value(study, "study:kind") != "frequency"
            for study in studies
            if not _targets(study, "study:fields") or field.GetPath() in _targets(study, "study:fields")
        ):
            _fail(boundary, _ABSORBING_ORDER, "order two requires frequency studies")
        if origin is not None and kind == "axisymmetric":
            axis = _value(space, "space:axisDirection")
            base = _value(space, "space:axisOrigin")
            if _vector(axis, unit=True) and _vector(base):
                offset = tuple(x - x0 for x, x0 in zip(origin, base))
                if hypot(*_cross(offset, axis)) > 1e-9:
                    _fail(boundary, _ABSORBING_ORIGIN, "origin must lie on the model axis")


def _boundary_excitation(stage, boundary, studies):
    name = "boundary:excitationForm"
    if not boundary.HasAPI("BoundaryConditionAPI") or _value(boundary, name) is None:
        return
    mode = _token(boundary, name, ("incident_wave", "prescribed_motion"))
    if _value(boundary, "boundary:kind") not in (None, "normal_particle_velocity"):
        _fail(boundary, name, "requires normal_particle_velocity")
    if mode == "incident_wave":
        fields = _require_fields(stage, boundary, "boundary:field", ("acoustic",))
        paths = {field.GetPath() for field in fields}
        applicable = [study for study in studies if not _targets(study, "study:fields")
                      or paths.intersection(_targets(study, "study:fields"))]
        if any(_value(study, "study:kind") not in (None, "frequency") for study in applicable):
            _fail(boundary, name, "incident_wave requires frequency studies")
        if boundary.GetAttribute("boundary:normalParticleVelocity").HasAuthoredValueOpinion():
            _attribute_number(boundary, "boundary:normalParticleVelocity")


def _incident_wave(stage, wave, studies, *, current_rules):
    field_name = "incidentWave:field"
    fields = _require_fields(stage, wave, field_name, ("acoustic",))
    if len(fields) != 1:
        _fail(wave, field_name, "requires exactly one acoustic field")
    field_path = fields[0].GetPath()
    applicable = [study for study in studies if not _targets(study, "study:fields")
                  or field_path in _targets(study, "study:fields")]
    evaluation = "incidentWave:evaluation"
    interpolated = current_rules and wave.GetAttribute(evaluation).HasAuthoredValueOpinion()
    if interpolated:
        _token(wave, evaluation, ("nodal_interpolation",))
        space_kind = _value(_model_space(fields[0]), "space:kind")
        if space_kind not in (None, "planar"):
            _fail(wave, evaluation, f"got space {space_kind!r}; expected planar")
    allowed_kinds = (None, "frequency") if interpolated else ("frequency",)
    if (not applicable and (studies or not interpolated)
            or any(_value(study, "study:kind") not in allowed_kinds for study in applicable)):
        _fail(wave, evaluation if interpolated else field_name, "requires frequency studies")
    for study in applicable:
        if not interpolated or _value(study, "study:kind") is not None:
            _token(study, "study:phasorAmplitude", _PHASOR_AMPLITUDES)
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
    current_rules = version is None or version >= (1, 2, 0)
    for prim in prims:
        _absorbing_boundary(stage, prim, studies, current_rules=current_rules)
        if current_rules:
            _boundary_excitation(stage, prim, studies)
        if prim.HasAPI("IncidentWaveAPI"):
            _incident_wave(stage, prim, studies, current_rules=current_rules)
        if prim.HasAPI("MaterialAPI"):
            complex_properties = [_complex_table(stage, prim, name, unit) for name, unit in
                                  (("material:density", "kg/m^3"), ("material:soundSpeed", "m/s"))]
            if any(complex_properties):
                for study in studies:
                    paths = _targets(study, "study:fields")
                    if (acoustic and (not paths or acoustic.intersection(paths))
                            and _value(study, "study:kind") == "frequency"):
                        _token(study, "study:phasorTimeConvention", _TIME_CONVENTIONS)
