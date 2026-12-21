"""Compute and validate typed ModelIR exterior descriptions."""

from math import hypot, isfinite


def _reject(message):
    from radia_mcp.common.mcp_sdk import ToolInputError

    raise ToolInputError(message)


def _choice(name, value, options):
    if value not in options:
        _reject(f"{name} must be one of {', '.join(options)}")


def _positive(name, value):
    if value is None or not isfinite(value) or value <= 0:
        _reject(f"{name} must be finite and positive")
    return value


def _vector(name, value, dimensions):
    if value is None or len(value) != 3 or not all(isfinite(x) for x in value[:dimensions]):
        _reject(f"{name} must have three components with finite active coordinates")
    return tuple(value[:dimensions])


def _dimensions(geometry):
    if geometry == "axisymmetric":
        _reject("Automatic region extent is unsupported for axisymmetric geometry")
    _choice("geometry", geometry, ("3d", "planar"))
    return 2 if geometry == "planar" else 3


def _bounds(bounds, dimensions):
    if bounds is None or len(bounds) != 2:
        _reject("Reference bounds must supply a minimum and a maximum triple")
    low, high = (_vector("Reference bounds", point, dimensions) for point in bounds)
    lengths = tuple(b - a for a, b in zip(low, high))
    if any(not isfinite(length) or length < 0 for length in lengths):
        _reject("Reference bounds must have finite nonnegative side lengths")
    return low, high, lengths


def compute_generated_extent(
    reference_bounds, rule, *, geometry="3d", scale=None, axis=None,
    transverse_extents=None, front_scale=None, back_scale=None,
):
    """Return (minimum, maximum) or (centre, radius) in the supplied frame.

    Supply tight union bounds as two triples. For planar geometry the result
    coordinates have two components and the input z coordinates are ignored.
    """
    dimensions = _dimensions(geometry)
    _choice("region:generatedScaleRule", rule, ("centred_box", "centred_sphere", "directional_box"))
    low, high, lengths = _bounds(reference_bounds, dimensions)
    midpoint = tuple(a / 2 + b / 2 for a, b in zip(low, high))
    if rule != "directional_box":
        if any(value is not None for value in (axis, transverse_extents, front_scale, back_scale)):
            _reject("Centred rules forbid directional scale inputs")
        scale = _positive("region:generatedScale", scale)
        if rule == "centred_sphere":
            diameter = _positive("Reference bounds diagonal", hypot(*lengths))
            return midpoint, _positive("Generated radius", diameter * (scale / 2))
        half_widths = tuple(
            _positive("Generated box half width", _positive("Reference box side", length) * (scale / 2))
            for length in lengths
        )
        return _box(midpoint, half_widths, half_widths)

    if scale is not None:
        _reject("directional_box forbids region:generatedScale")
    direction = _vector("region:generatedAxis", axis, 3)
    axial = max(range(dimensions), key=lambda i: abs(direction[i]))
    if (abs(hypot(*direction) - 1) > 1e-9
            or any(x != 0 for i, x in enumerate(direction) if i != axial)):
        _reject("region:generatedAxis must be a unit vector parallel to an active frame axis")
    length = _positive("Directional reference interval", lengths[axial])
    front = _positive("region:generatedFrontScale", front_scale) * length
    back = _positive("region:generatedBackScale", back_scale) * length
    if transverse_extents is None or len(transverse_extents) != 2:
        _reject("region:generatedTransverseExtents requires two full lengths")
    if dimensions == 2 and transverse_extents[1] != 0:
        _reject("Planar region:generatedTransverseExtents requires a zero second entry")
    widths = iter(
        _positive("region:generatedTransverseExtents", extent) / 2
        for extent in transverse_extents[:dimensions - 1]
    )
    transverse = [0 if i == axial else next(widths) for i in range(dimensions)]
    lower, upper = transverse.copy(), transverse.copy()
    lower[axial], upper[axial] = (front, back) if direction[axial] > 0 else (back, front)
    return _box(midpoint, lower, upper)


def _box(midpoint, lower, upper):
    minimum = tuple(x - width for x, width in zip(midpoint, lower))
    maximum = tuple(x + width for x, width in zip(midpoint, upper))
    if any(not isfinite(a) or not isfinite(b) or a >= b for a, b in zip(minimum, maximum)):
        _reject("Generated box must have finite, strictly increasing bounds")
    return minimum, maximum


def _authored(prim, name):
    attr = prim.GetAttribute(name)
    return bool(attr and attr.HasAuthoredValueOpinion())


def _value(prim, name):
    attr = prim.GetAttribute(name)
    return attr.Get() if attr else None


def _relationship(prim, name):
    rel = prim.GetRelationship(name)
    return rel if rel and rel.IsAuthored() else None


def _target(prim, path):
    if path.IsPrimPath():
        return prim.GetStage().GetPrimAtPath(path)
    return None


def validate_region_extent(prim, reference_bounds=None, *, geometry="3d"):
    """Validate an automatic extent using caller-supplied region-frame bounds.

    Return its computed or authored geometry, or None if not automatic.
    """
    mode = _value(prim, "region:extentMode")
    if mode is None and not _authored(prim, "region:extentMode"):
        return None
    _choice("region:extentMode", mode, ("explicit", "automatic"))
    parts = _relationship(prim, "region:generatedReferenceParts")
    fields = {
        "rule": "ScaleRule", "scale": "Scale", "axis": "Axis",
        "transverse_extents": "TransverseExtents",
        "front_scale": "FrontScale", "back_scale": "BackScale",
    }
    inputs = {
        key: _value(prim, name)
        for key, suffix in fields.items()
        if _authored(prim, name := "region:generated" + suffix)
    }
    if mode == "explicit":
        if parts is not None or inputs:
            _reject("Explicit region extent forbids generated scale inputs")
        return None

    dimensions = _dimensions(geometry)
    shape = _value(prim, "region:generatedShape")
    _choice("region:generatedShape", shape, ("box", "sphere"))
    names = ("region:generatedBoundsMin", "region:generatedBoundsMax",
             "region:generatedCenter", "region:generatedRadius")
    needed, forbidden = (names[:2], names[2:]) if shape == "box" else (names[2:], names[:2])
    if any(_authored(prim, name) for name in forbidden):
        _reject(f"Computed region fields do not match generated shape {shape}")
    authored = None
    if any(_authored(prim, name) for name in needed):
        first, second = (_value(prim, name) for name in needed)
        if shape == "box":
            minimum = _vector(needed[0], first, dimensions)
            maximum = _vector(needed[1], second, dimensions)
            if any(a >= b for a, b in zip(minimum, maximum)):
                _reject("Computed box requires strictly increasing bounds")
            authored = minimum, maximum
        else:
            authored = _vector(needed[0], first, dimensions), _positive(needed[1], second)
    if parts is None and not inputs:
        if authored is None:
            _reject("Automatic region extent requires a complete scale rule or computed geometry")
        return authored

    targets = parts.GetTargets() if parts is not None else []
    if not targets or any(path == prim.GetPath() or not _target(prim, path) for path in targets):
        _reject("region:generatedReferenceParts must target resolved parts other than this region")
    rule = inputs.pop("rule", None)
    _choice("region:generatedScaleRule", rule, ("centred_box", "centred_sphere", "directional_box"))
    if (shape == "sphere") != (rule == "centred_sphere"):
        _reject("region:generatedShape and region:generatedScaleRule must agree")
    if reference_bounds is None:
        _reject("Supply tight reference bounds in the region frame for the scale rule")
    for key, value in inputs.items():
        if value is None:
            _reject(f"region:generated{fields[key]} requires a value")
    generated = compute_generated_extent(reference_bounds, rule, geometry=geometry, **inputs)
    if authored is not None:
        _, _, lengths = _bounds(reference_bounds, dimensions)
        tolerance = 1e-6 * hypot(*lengths)
        if shape == "sphere":
            actual = (*authored[0], authored[1])
            expected = (*generated[0], generated[1])
        else:
            actual = (*authored[0], *authored[1])
            expected = (*generated[0], *generated[1])
        if any(abs(a - b) > tolerance for a, b in zip(actual, expected)):
            _reject("Computed region geometry disagrees with its scale rule beyond 1e-6 of the reference diagonal")
    return generated


def _validate_schema_token(prim, name):
    definition = prim.GetPrimDefinition().GetAttributeDefinition(name)
    options = definition.GetMetadata("allowedTokens") if definition else ()
    _choice(name, _value(prim, name), options or ())


def validate_field_default(prim):
    """Validate the authored default boundary token or relationship."""
    name = "field:defaultBoundary"
    relationship = _relationship(prim, "field:defaultBoundaryCondition")
    if _authored(prim, name):
        if relationship is not None:
            _reject("Author only one of field:defaultBoundary and field:defaultBoundaryCondition")
        _validate_schema_token(prim, name)
    if relationship is None:
        return
    targets = relationship.GetTargets()
    target = _target(prim, targets[0]) if len(targets) == 1 else None
    if not target or "BoundaryConditionAPI" not in target.GetAppliedSchemas():
        _reject("field:defaultBoundaryCondition must target exactly one BoundaryConditionAPI prim")
    if _relationship(target, "boundary:supports") is not None:
        _reject("The default BoundaryConditionAPI prim must omit boundary:supports")
    _validate_schema_token(target, "boundary:kind")
