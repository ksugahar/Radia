"""Frequency-domain electromagnetic wave reference laws and validation."""

from cmath import sqrt as complex_sqrt
from math import isfinite, sqrt

from .electric_laws import _angular_frequency, _lossy_relative_permittivity
from .laws import _EPSILON_0, _attribute_number, _fail, _model_space, _prim, _require_fields, _targets, _value
from .machine_laws import _MU0


_WAVE = "electromagnetic_waves"
_WALL = "good_conductor_wall"
_WALL_MATERIAL = "boundary:wallMaterial"


def complex_relative_permittivity(frequency, conductivity, relative_permittivity, convention="exp(+jwt)", *,
                                  loss_tangent=0.0):
    """Return the complex relative permittivity at a frequency in Hz."""
    omega, sign = _angular_frequency(frequency, convention)
    if not isfinite(conductivity) or conductivity < 0:
        raise ValueError("conductivity must be finite and nonnegative")
    permittivity = _lossy_relative_permittivity(relative_permittivity, loss_tangent, sign)
    return complex(permittivity.real, permittivity.imag - sign * conductivity / (omega * _EPSILON_0))


def _positive_permeability(relative_permeability):
    if not isfinite(relative_permeability) or relative_permeability <= 0:
        raise ValueError("relative permeability must be finite and positive")


def plane_absorbing_coefficient(frequency, conductivity, relative_permittivity, relative_permeability,
                                convention="exp(+jwt)", *, loss_tangent=0.0):
    """Return the coefficient of the tangential field product on a plane face."""
    omega, sign = _angular_frequency(frequency, convention)
    _positive_permeability(relative_permeability)
    permittivity = complex_relative_permittivity(frequency, conductivity, relative_permittivity,
                                                 loss_tangent=loss_tangent)
    wavenumber = omega * sqrt(_EPSILON_0 * _MU0) * sqrt(relative_permeability) * complex_sqrt(permittivity)
    coefficient = 1j * wavenumber / relative_permeability
    return coefficient if sign == 1 else coefficient.conjugate()


def wall_surface_impedance(frequency, conductivity, relative_permeability, convention="exp(+jwt)"):
    """Return the surface impedance from the conductivity and permeability of the wall."""
    omega, sign = _angular_frequency(frequency, convention)
    _positive_permeability(relative_permeability)
    if not isfinite(conductivity) or conductivity <= 0:
        raise ValueError("wall conductivity must be finite and positive")
    return complex(1, sign) * sqrt(omega * _MU0 * relative_permeability / (2 * conductivity))


def wall_coefficient(frequency, conductivity, relative_permeability, convention="exp(+jwt)"):
    """Return the tangential surface coefficient using the wall impedance."""
    omega, sign = _angular_frequency(frequency, convention)
    impedance = wall_surface_impedance(frequency, conductivity, relative_permeability, convention)
    return sign * 1j * omega * _MU0 / impedance


def _validate_wave_fields(stage, boundary, studies, name):
    fields = _require_fields(stage, boundary, "boundary:field", (_WAVE,))
    paths = {field.GetPath() for field in fields}
    if any(_value(_model_space(field), "space:kind") not in (None, "three_dimensional")
           for field in fields):
        _fail(boundary, name, "requires three-dimensional space")
    for study in studies:
        targets = _targets(study, "study:fields")
        if (not targets or paths.intersection(targets)) and _value(study, "study:kind") not in (None, "frequency"):
            _fail(boundary, name, "requires frequency studies")


def validate_wave_absorbing_boundary(stage, boundary, studies, words):
    """Return whether the absorbing words were handled as a wave boundary."""
    if not any(_value(_prim(stage, path), "field:formulation") == _WAVE
               for path in _targets(boundary, "boundary:field")):
        return False
    law = "boundary:absorbingLaw"
    _validate_wave_fields(stage, boundary, studies, law)
    if _value(boundary, law) != "plane":
        _fail(boundary, law, "requires plane")
    order = "boundary:absorbingOrder"
    if _value(boundary, order) != 1:
        _fail(boundary, order, "requires order 1")
    for name in ("boundary:absorbingOrigin", "boundary:absorbingRadiusRule"):
        if name in words:
            _fail(boundary, name, "is incompatible with plane")
    return True


def validate_good_conductor_walls(stage):
    from .usd_io import _stage_version

    version = _stage_version(stage, optional=True)
    prims = list(stage.Traverse())
    studies = [prim for prim in prims if prim.HasAPI("StudyAPI")]
    for boundary in prims:
        relationship = boundary.GetRelationship(_WALL_MATERIAL)
        has_material = relationship and relationship.IsAuthored()
        is_wall = _value(boundary, "boundary:kind") == _WALL
        if not (has_material or is_wall):
            continue
        if version is not None and version < (1, 2, 0):
            _fail(boundary, "boundary:kind" if is_wall else _WALL_MATERIAL, "requires ModelIR 1.2.0")
        if not is_wall or not boundary.HasAPI("BoundaryConditionAPI"):
            _fail(boundary, _WALL_MATERIAL, "requires a good_conductor_wall boundary")
        _validate_wave_fields(stage, boundary, studies, "boundary:kind")
        if not has_material:
            continue
        targets = _targets(boundary, _WALL_MATERIAL)
        material = _prim(stage, targets[0]) if len(targets) == 1 else None
        if not material or not material.HasAPI("MaterialAPI"):
            _fail(boundary, _WALL_MATERIAL, "requires exactly one MaterialAPI target")
        for name in ("electricConductivity", "resistivity", "relativePermeability"):
            name = "material:" + name
            if _value(material, name) is not None:
                _attribute_number(material, name, positive=True)
        for name in ("material:electricConductivityTensor", "material:relativePermeabilityTensor"):
            if _value(material, name) is not None:
                _fail(material, name, "requires scalar wall properties")
        if _targets(material, "magnetic:bhCurve") or material.HasAPI("PermanentMagnetAPI"):
            _fail(material, _WALL_MATERIAL, "requires linear wall material without remanence")
