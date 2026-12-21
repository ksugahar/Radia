"""Validation and face coefficient for the ModelIR asymptotic boundary."""

from math import isfinite


def asymptotic_coefficient(point, normal, origin):
    """Return (n·r)/|r|² for a point and its unit outward normal."""
    r = tuple(x - o for x, o in zip(point, origin, strict=True))
    radius_squared = sum(x * x for x in r)
    if radius_squared == 0:
        raise ValueError("Quadrature point coincides with the asymptotic origin")
    projection = sum(n * x for n, x in zip(normal, r, strict=True))
    if projection < 0:
        raise ValueError("Outward normal has negative projection from the asymptotic origin")
    return projection / radius_squared


def _value(prim, name):
    attr = prim.GetAttribute(name)
    return attr.Get() if attr else None


def _targets(prim, name):
    rel = prim.GetRelationship(name)
    return set(rel.GetTargets()) if rel else set()


def _authored(prim, name):
    prop = prim.GetProperty(name)
    return bool(prop and prop.IsAuthored())


def validate_asymptotic_boundary(prim):
    """Validate a BoundaryConditionAPI record in its composed USD stage."""
    order_name = "boundary:asymptoticOrder"
    origin_name = "boundary:asymptoticOrigin"
    if _value(prim, "boundary:kind") != "asymptotic_open":
        if _authored(prim, order_name) or _authored(prim, origin_name):
            raise ValueError("Asymptotic order and origin require asymptotic_open")
        return

    if _value(prim, order_name) != 1:
        raise ValueError("boundary:asymptoticOrder must be 1")
    origin = _value(prim, origin_name)
    if origin is None or not all(isfinite(component) for component in origin):
        raise ValueError("boundary:asymptoticOrigin must be finite")

    stage = prim.GetStage()
    fields = _targets(prim, "boundary:field")
    field = stage.GetPrimAtPath(next(iter(fields))) if len(fields) == 1 else None
    if not field or "FieldAPI" not in field.GetAppliedSchemas() or (
        _value(field, "field:formulation") != "electrostatic"
    ):
        raise ValueError("boundary:field must target exactly one electrostatic field")

    space = field
    while space and not space.IsPseudoRoot() and not _authored(space, "space:kind"):
        space = space.GetParent()
    if not space or space.IsPseudoRoot():
        space = stage.GetDefaultPrim()
    if not space or _value(space, "space:kind") != "three_dimensional":
        raise ValueError("space:kind must be three_dimensional")

    path = prim.GetPath()
    defaults = _targets(field, "field:defaultBoundaryCondition")
    is_default = path in defaults
    supports = _targets(prim, "boundary:supports")
    if is_default:
        if _authored(field, "field:defaultBoundary"):
            raise ValueError("field:defaultBoundary is exclusive with field:defaultBoundaryCondition")
        if len(defaults) != 1 or _authored(prim, "boundary:supports"):
            raise ValueError("The default condition must be one prim and omit boundary:supports")
    elif not supports or any(not stage.GetPrimAtPath(face) for face in supports):
        raise ValueError("boundary:supports must identify resolved support faces")

    claimed = set()
    mapped = set()
    for other in stage.Traverse():
        schemas = other.GetAppliedSchemas()
        if "BoundaryConditionAPI" in schemas and other != prim and (
            field.GetPath() in _targets(other, "boundary:field")
        ):
            claimed.update(_targets(other, "boundary:supports"))
        if "OpenBoundaryAPI" in schemas:
            mapped.update(_targets(other, "openBoundary:outerBoundary"))
    if supports & claimed:
        raise ValueError("A support face is already claimed by a condition for this field")
    if (is_default and mapped - claimed) or supports & mapped:
        raise ValueError("OpenBoundaryAPI already maps the same outer boundary")
