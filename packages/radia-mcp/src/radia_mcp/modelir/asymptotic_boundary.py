"""Validation and face coefficient for the ModelIR asymptotic boundary."""

from .registration import require_schema_registration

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


def magnetostatic_return_ratio(degree):
    """Return the reflected-to-outgoing scalar potential ratio at the sphere."""
    if isinstance(degree, bool) or not isinstance(degree, int) or degree < 1:
        raise ValueError("requires an integer multipole degree of at least one")
    coefficient = degree * (degree + 1) / 2
    return ((degree + 1) / degree) * (coefficient - degree) / (degree + 1 + coefficient)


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
    require_schema_registration()
    order_name = "boundary:asymptoticOrder"
    origin_name = "boundary:asymptoticOrigin"
    if _value(prim, "boundary:kind") != "asymptotic_open":
        if _authored(prim, order_name) or _authored(prim, origin_name):
            raise ValueError("Asymptotic order and origin require asymptotic_open")
        return

    from .usd_io import _stage_version

    stage = prim.GetStage()
    version = _stage_version(stage, optional=True)
    formulations = {1: ("electrostatic",)}
    if version is None or version >= (1, 1, 0):
        from .materials import FORMULATIONS_BY_PHYSICS

        formulations[2] = FORMULATIONS_BY_PHYSICS["magnetostatics"]
    order = _value(prim, order_name)
    if order not in formulations:
        raise ValueError("boundary:asymptoticOrder must be " + " or ".join(map(str, formulations)))
    origin = _value(prim, origin_name)
    if origin is None or not all(isfinite(component) for component in origin):
        raise ValueError("boundary:asymptoticOrigin must be finite")

    fields = _targets(prim, "boundary:field")
    field = stage.GetPrimAtPath(next(iter(fields))) if len(fields) == 1 else None
    if not field or "FieldAPI" not in field.GetAppliedSchemas() or (
        _value(field, "field:formulation") not in formulations[order]
    ):
        physics = "electrostatic" if order == 1 else "magnetostatic"
        raise ValueError(f"boundary:field must target exactly one {physics} field for boundary:asymptoticOrder {order}")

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

    from .laws import _boundary_study_fields

    prims = list(stage.Traverse())
    studies = [item for item in prims if item.HasAPI("StudyAPI")]
    active = _boundary_study_fields(studies, prim)
    claimed = set()
    claimed_by_study = {study: set() for study in active}
    mapped = set()
    for other in prims:
        if other.HasAPI("BoundaryConditionAPI") and other != prim:
            own_supports = _targets(other, "boundary:supports")
            if not studies and field.GetPath() in _targets(other, "boundary:field"):
                claimed.update(own_supports)
            for study, fields in _boundary_study_fields(studies, other).items():
                if study in active and field.GetPath() in fields:
                    claimed_by_study[study].update(own_supports)
                    claimed.update(own_supports)
        if other.HasAPI("OpenBoundaryAPI"):
            mapped.update(_targets(other, "openBoundary:outerBoundary"))
    if supports & claimed:
        raise ValueError("A support face is already claimed by a condition for this field")
    if (is_default and (any(mapped - owned for owned in claimed_by_study.values())
                        if studies else mapped - claimed)) or supports & mapped:
        raise ValueError("OpenBoundaryAPI already maps the same outer boundary")
