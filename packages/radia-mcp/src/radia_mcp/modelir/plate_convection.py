"""Geometric inputs to natural plate convection."""

from .registration import require_schema_registration

from math import atan2, degrees, hypot, isfinite

from .laws import _attribute_number, _cross, _fail, _model_space, _token, _value, _vector

_FACTOR = "boundary:plateFactorModel"
_LENGTH = "boundary:characteristicLengthModel"
_FACTORS = ("boundary:plateFactorVertical", "boundary:plateFactorUp", "boundary:plateFactorDown")
_LIMIT = "boundary:verticalAngleLimit"
_UP = "boundary:upDirection"


def _unit(vector):
    if not _vector(vector) or hypot(*vector) == 0:
        raise ValueError("requires a finite nonzero direction")
    norm = hypot(*vector)
    return tuple(a / norm for a in vector)


def plate_inclination(mean_normal, up):
    """Return signed inclination in degrees using the face's mean unit normal."""
    if not _vector(mean_normal) or hypot(*mean_normal) < .1:
        raise ValueError("the face mean normal has no direction")
    direction = _unit(up)
    return degrees(atan2(sum(n * u for n, u in zip(mean_normal, direction, strict=True)),
                         hypot(*_cross(mean_normal, direction))))


def plate_acceleration_agrees(up, acceleration):
    """Test whether the acceleration points opposite to up within one microradian."""
    upward = _unit(up)
    downward = tuple(-g for g in _unit(acceleration))
    dot = sum(a * b for a, b in zip(upward, downward, strict=True))
    return atan2(hypot(*_cross(upward, downward)), dot) <= 1e-6


def plate_inclination_factor(inclination, vertical, up, down):
    """Interpolate the plate factor at a signed inclination in degrees."""
    if (not all(isfinite(c) and c > 0 for c in (vertical, up, down))
            or not -90 <= inclination <= 90):
        raise ValueError("requires positive factors and an inclination in [-90, 90]")
    inclined = up if inclination >= 0 else down
    return vertical + (inclined - vertical) * abs(inclination) / 90


def plate_characteristic_length(inclination, vertical_limit, height, area, perimeter):
    """Use projected height near vertical and the area-to-perimeter rule otherwise."""
    if not 0 <= vertical_limit <= 90 or not -90 <= inclination <= 90:
        raise ValueError("invalid plate inclination or vertical limit")
    if abs(inclination) <= vertical_limit:
        if not isfinite(height) or height <= 0:
            raise ValueError("requires positive vertical height")
        return height
    if not all(isfinite(value) and value > 0 for value in (area, perimeter)):
        raise ValueError("requires positive area and perimeter")
    return 4 * area / perimeter


def natural_plate_flux(surface, ambient, factor, length):
    """Return the outward heat flux in W/m² for the natural plate law."""
    if (not all(map(isfinite, (surface, ambient, factor, length))) or
            surface < ambient or factor <= 0 or length <= 0):
        raise ValueError("requires surface at or above ambient, positive factor and positive length")
    return 2.51 * factor * length**(-.25) * (surface - ambient)**1.25


def nodal_plate_coefficients(face_values, node_faces):
    """Return separate factor and length maxima at each supplied node."""
    coefficients = {}
    for node, faces in node_faces.items():
        factors, lengths = zip(*(face_values[face] for face in faces), strict=True)
        coefficients[node] = max(factors), max(lengths)
    return coefficients


def validate_plate_convection(prim):
    """Check authored inputs for geometric plate models."""
    require_schema_registration()
    names = (_FACTOR, _LENGTH, *_FACTORS, _LIMIT, _UP)
    authored = {name for name in names if _value(prim, name) is not None}
    if not authored:
        return
    if _value(prim, "boundary:convectionModel") != "natural_plate":
        _fail(prim, next(name for name in names if name in authored), "requires natural_plate")
    if _FACTOR in authored:
        _token(prim, _FACTOR, ("prescribed", "linear_inclination"))
    if _LENGTH in authored:
        _token(prim, _LENGTH, ("prescribed", "vertical_height_or_4a_over_p"))
    inclination = _value(prim, _FACTOR) == "linear_inclination"
    geometry = _value(prim, _LENGTH) == "vertical_height_or_4a_over_p"
    if inclination:
        for name in _FACTORS:
            _attribute_number(prim, name, positive=True)
        if _value(prim, "boundary:plateFactor") is not None:
            _fail(prim, "boundary:plateFactor", "incompatible with linear_inclination")
    else:
        for name in _FACTORS:
            if name in authored:
                _fail(prim, name, "requires linear_inclination")
    if geometry:
        if _value(_model_space(prim), "space:kind") in ("planar", "axisymmetric"):
            _fail(prim, _LENGTH, "requires three-dimensional space")
        if _value(prim, "boundary:characteristicLength") is not None:
            _fail(prim, "boundary:characteristicLength", "incompatible with vertical_height_or_4a_over_p")
        if _LIMIT in authored and not 0 <= _attribute_number(prim, _LIMIT) <= 90:
            _fail(prim, _LIMIT, "requires an angle in [0, 90]")
    elif _LIMIT in authored:
        _fail(prim, _LIMIT, "requires vertical_height_or_4a_over_p")
    if _UP in authored:
        if not (inclination or geometry):
            _fail(prim, _UP, "requires a geometric plate factor or length model")
        up = _value(prim, _UP)
        if not _vector(up) or hypot(*up) == 0:
            _fail(prim, _UP, "requires a finite nonzero direction")
