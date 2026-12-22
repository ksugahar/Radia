"""Position-dependent initial velocity in model axes."""

from .laws import _fail, _token, _value, _vector


def validate_initial_velocity_tables(stage):
    """Check version 1.1 position and velocity row pairs."""
    from .usd_io import _stage_version

    version = _stage_version(stage, optional=True)
    if version is not None and version < (1, 1, 0):
        return
    point_name, value_name = "initial:velocityPoints", "initial:velocityValues"
    interpolation = "initial:velocityInterpolation"
    for prim in stage.Traverse():
        points, values = _value(prim, point_name), _value(prim, value_name)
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
        _token(prim, interpolation, ("nearest",))
