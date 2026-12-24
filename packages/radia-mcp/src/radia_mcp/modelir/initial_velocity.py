"""Position-dependent initial velocity in model axes."""

from .registration import require_schema_registration

from bisect import bisect_right
from math import dist, fsum, hypot, isfinite

from .laws import _fail, _require_fields, _token, _value, _vector


_INTERPOLATIONS = ("nearest", "linear_along_line")


def _line_coordinates(points):
    if len(points) < 2:
        raise ValueError("linear_along_line requires at least two points")
    origin = points[0]
    endpoint = max(points, key=lambda point: dist(point, origin))
    length = dist(endpoint, origin)
    if length == 0:
        raise ValueError("linear_along_line requires distinct points")
    axis = tuple((b - a) / length for a, b in zip(origin, endpoint))

    def project(point):
        offset = tuple(x - a for x, a in zip(point, origin))
        return sum(x * d for x, d in zip(offset, axis))

    coordinates = [project(point) for point in points]
    for point, coordinate in zip(points, coordinates):
        residual = hypot(*(x - a - coordinate * d for x, a, d in zip(point, origin, axis)))
        if residual > 1e-9 * dist(point, origin):
            raise ValueError("linear_along_line requires collinear points")
    if len(set(coordinates)) != len(points):
        raise ValueError("linear_along_line requires distinct projected coordinates")
    return coordinates, project


def linear_initial_velocity(points, values, point):
    """Interpolate velocity at the orthogonal projection of a model-axis point."""
    if (len(points) != len(values) or not _vector(point)
            or not all(map(_vector, points)) or not all(map(_vector, values))):
        raise ValueError("requires matching finite initial velocity rows and a finite point")
    coordinates, project = _line_coordinates(points)
    rows = sorted(zip(coordinates, values), key=lambda row: row[0])
    position = project(point)
    if not rows[0][0] <= position <= rows[-1][0]:
        raise ValueError("projection is outside the initial velocity table")
    if position == rows[-1][0]:
        return tuple(rows[-1][1])
    index = bisect_right(rows, position, key=lambda row: row[0])
    left, start = rows[index - 1]
    right, end = rows[index]
    weight = (position - left) / (right - left)
    return tuple((1 - weight) * a + weight * b for a, b in zip(start, end))


def check_potential_flow_regions(regions, *, flux_tolerance):
    """Check each connected region's opening pressures and outward fluxes."""
    if not isfinite(flux_tolerance) or flux_tolerance < 0:
        raise ValueError("requires a finite nonnegative flux tolerance")
    for opening_pressures, prescribed_fluxes in regions:
        if len(set(opening_pressures)) > 1:
            raise ValueError("pressure openings in a fluid region require equal pressures")
        if not opening_pressures and abs(fsum(prescribed_fluxes)) > flux_tolerance:
            raise ValueError("prescribed fluxes must balance in a fluid region without pressure openings")


def validate_initial_velocity_tables(stage):
    """Check version 1.1 position and velocity row pairs."""
    require_schema_registration()
    from .usd_io import _stage_version

    version = _stage_version(stage, optional=True)
    if version is not None and version < (1, 1, 0):
        return
    point_name, value_name = "initial:velocityPoints", "initial:velocityValues"
    interpolation = "initial:velocityInterpolation"
    for prim in stage.Traverse():
        points, values = _value(prim, point_name), _value(prim, value_name)
        law = "initial:velocityLaw"
        if _value(prim, law) is not None:
            from .flow_laws import _FLUID, _region_materials

            if not prim.HasAPI("InitialConditionAPI"):
                _fail(prim, law, "requires InitialConditionAPI")
            _token(prim, law, ("potential_flow",))
            if (_value(prim, "initial:velocity") is not None or points is not None
                    or values is not None or _value(prim, interpolation) is not None):
                _fail(prim, law, "incompatible with an initial velocity vector or table")
            fields = _require_fields(stage, prim, "initial:field", _FLUID)
            for field in fields:
                if _value(field, "field:multiphaseModel") is not None:
                    _fail(prim, law, "requires single-phase flow")
                if any(_value(material, "material:densityModel") == "ideal_gas"
                       for _, material in _region_materials(stage, field, stage.Traverse())):
                    _fail(prim, law, "requires incompressible flow")
            continue
        if points is None and values is None and _value(prim, interpolation) is None:
            continue
        if _value(prim, "initial:velocity") is not None:
            _fail(prim, point_name, "incompatible with initial:velocity")
        if not points or values is None or len(points) != len(values):
            _fail(prim, point_name, "requires equal nonzero point and value counts")
        if not all(map(_vector, points)) or len({tuple(point) for point in points}) != len(points):
            _fail(prim, point_name, "requires finite distinct points")
        if not all(map(_vector, values)):
            _fail(prim, value_name, "requires finite velocities")
        if _value(prim, interpolation) is None:
            continue
        if _token(prim, interpolation, _INTERPOLATIONS) == "linear_along_line":
            try:
                _line_coordinates(points)
            except ValueError as exc:
                _fail(prim, point_name, str(exc))
