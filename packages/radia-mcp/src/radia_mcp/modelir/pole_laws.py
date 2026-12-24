"""Alternating cylindrical and circular-arc remanence directions."""

from .registration import require_schema_registration
from math import atan2, cos, floor, hypot, isfinite, sin, tau

from .laws import (
    _attribute_number, _cross, _cylindrical_basis, _fail, _value, _vector, remanence_direction,
)

_POLE_WORDS = ("magnet:poleCount", "magnet:poleReferenceDirection",
               "magnet:firstPoleStartAngle", "magnet:firstPoleSign")
_ARC_RADIUS = "magnet:poleArcRadius"
_ANGULAR_TOLERANCE = 1e-12


def _dot(first, second):
    return sum(a * b for a, b in zip(first, second))


def _pole_error(axis, count, reference, start, sign):
    if isinstance(count, bool) or not isinstance(count, int) or count < 2 or count % 2:
        return 0, "requires an even integer of at least two"
    if not _vector(reference, unit=True) or abs(_dot(axis, reference)) > 1e-9:
        return 1, "requires a unit vector perpendicular to the magnet axis"
    if start is None or not isfinite(start):
        return 2, "requires a finite angle"
    if isinstance(sign, bool) or sign not in (-1, 1):
        return 3, "requires +1 or -1"
    return None


def validate_pole_words(prim, law):
    require_schema_registration()
    values = [_value(prim, name) for name in _POLE_WORDS]
    radius = _value(prim, _ARC_RADIUS)
    if radius is not None or law == "polar_arc":
        if law != "polar_arc":
            _fail(prim, _ARC_RADIUS, "requires polar_arc")
        _attribute_number(prim, _ARC_RADIUS, positive=True)
    if law != "polar_arc" and all(value is None for value in values):
        return
    if law not in ("cylindrical_components", "polar_arc") or not prim.HasAPI("PermanentMagnetAPI"):
        _fail(prim, _POLE_WORDS[0], "requires an axis-based permanent magnet direction law")
    axis = _value(prim, "magnet:directionAxis")
    if not _vector(axis, unit=True):
        _fail(prim, "magnet:directionAxis", "requires a finite unit vector")
    error = _pole_error(axis, *values)
    if error:
        index, message = error
        _fail(prim, _POLE_WORDS[index], message)


def _pole_angle(radial, axis, count, reference, start, sign):
    error = _pole_error(axis, count, reference, start, sign)
    if error:
        index, message = error
        raise ValueError(f"{_POLE_WORDS[index]}: {message}")
    azimuth = atan2(_dot(radial, _cross(axis, reference)), _dot(radial, reference))
    return (azimuth - start % tau) % tau, tau / count


def alternating_remanence_direction(point, origin, axis, coefficients, count, reference, start, sign):
    direction = remanence_direction(point, origin, axis, coefficients)
    radial, _, _ = _cylindrical_basis(point, origin, axis, axis_label="remanence")
    angle, width = _pole_angle(radial, axis, count, reference, start, sign)
    index = floor(angle / width)
    remainder = angle - index * width
    if min(remainder, width - remainder) <= _ANGULAR_TOLERANCE:
        raise ValueError("direction is undefined on a pole boundary")
    return tuple(sign * (-1)**index * component for component in direction)


def polar_arc_direction(point, origin, axis, count, reference, start, sign, arc_radius):
    if not (_vector(point) and _vector(origin) and _vector(axis, unit=True)):
        raise ValueError("requires finite point and origin and unit axis")
    if not isfinite(arc_radius) or arc_radius <= 0:
        raise ValueError("requires positive finite arc radius")
    radial, tangential, _ = _cylindrical_basis(point, origin, axis, axis_label="remanence")
    angle, width = _pole_angle(radial, axis, count, reference, start, sign)
    index = floor(angle / width + .5)
    delta = angle - index * width
    if abs(abs(delta) - width / 2) <= _ANGULAR_TOLERANCE:
        raise ValueError("direction is undefined at a pole middle")
    radius = _dot(radial, tuple(x - o for x, o in zip(point, origin)))
    d_radial = radius - arc_radius * cos(delta)
    d_tangential = arc_radius * sin(delta)
    length = hypot(d_radial, d_tangential)
    if length <= 1e-14 * max(radius, arc_radius):
        raise ValueError("direction is undefined at an arc centre")
    multiplier = sign * (-1)**index / length
    return tuple(multiplier * (d_tangential * r - d_radial * t)
                 for r, t in zip(radial, tangential))
