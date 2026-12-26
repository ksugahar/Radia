"""Compute and validate typed ModelIR exterior descriptions."""

from .registration import require_schema_registration

import re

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
    _choice("geometry", geometry, ("3d", "planar", "axisymmetric"))
    return 3 if geometry == "3d" else 2


def _bounds(bounds, dimensions):
    if bounds is None or len(bounds) != 2:
        _reject("Reference bounds must supply a minimum and a maximum triple")
    low, high = (_vector("Reference bounds", point, dimensions) for point in bounds)
    lengths = tuple(b - a for a, b in zip(low, high))
    if any(not isfinite(length) or length < 0 for length in lengths):
        _reject("Reference bounds must have finite nonnegative side lengths")
    return low, high, lengths


_RULES = ("centred_cube", "centred_sphere", "directional_box")


def _reference_value(name, authored, exact):
    if exact is not None:
        _positive("Exact " + name, exact)
    if authored is None:
        return _positive(name, exact)
    _positive(name, authored)
    if exact is not None and abs(authored - exact) > 1e-6 * exact:
        _reject(f"{name} disagrees with the exact reference value")
    return authored


def compute_generated_extent(
    reference_bounds, rule, *, geometry="3d", center_rule=None, center=None,
    scale=None, axis=None, back_scale=None, reference_length=None,
    reference_radius=None, farthest_distance=None,
):
    """Return the uncut (minimum, maximum) or (centre, radius) in the region frame.

    Supply exact as-modelled bounds as two triples. Planar geometry uses x, y
    and axisymmetric geometry uses r, z. Farthest distance is measured from
    the selected centre to the exact reference shapes.
    """
    result, _ = _generated_extent(
        reference_bounds, rule, geometry=geometry, center_rule=center_rule,
        center=center, scale=scale, axis=axis, back_scale=back_scale,
        reference_length=reference_length, reference_radius=reference_radius,
        farthest_distance=farthest_distance,
    )
    return result


def _generated_extent(
    bounds, rule, *, geometry, center_rule=None, center=None, scale=None,
    axis=None, back_scale=None, reference_length=None, reference_radius=None,
    farthest_distance=None,
):
    dimensions = _dimensions(geometry)
    _choice("region:generatedScaleRule", rule, _RULES)
    axial_geometry = geometry == "axisymmetric"
    if axial_geometry and rule != "centred_cube":
        _reject("Only centred_cube is supported for axisymmetric geometry")
    _choice("region:generatedCenterRule", center_rule, ("bounds_midpoint", "explicit"))
    scale = _positive("region:generatedScale", scale)
    midpoint = None
    exact_length = None
    if bounds is not None:
        low, high, lengths = _bounds(bounds, dimensions)
        midpoint = tuple(a / 2 + b / 2 for a, b in zip(low, high))
        if axial_geometry:
            if low[0] < 0:
                _reject("Axisymmetric reference bounds require nonnegative radial coordinates")
            midpoint = (0, midpoint[1])
            lengths = (2 * high[0], lengths[1])
        exact_length = max(lengths)
    if center_rule == "explicit":
        selected_center = _vector("region:generatedCenter", center, dimensions)
    elif midpoint is None:
        _reject("Supply exact reference bounds for bounds_midpoint")
    else:
        selected_center = midpoint
    if axial_geometry and selected_center[0] != 0:
        _reject("Axisymmetric generated centre must lie on the axis")

    if rule != "directional_box" and (axis is not None or back_scale is not None):
        _reject("Centred rules forbid directional scale inputs")
    if rule == "centred_sphere":
        if reference_length is not None:
            _reject("centred_sphere forbids region:generatedReferenceLength")
        radius = _reference_value("region:generatedReferenceRadius", reference_radius, farthest_distance)
        return (selected_center, _positive("Generated radius", scale * radius)), radius

    if reference_radius is not None:
        _reject("Box rules forbid region:generatedReferenceRadius")
    length = _reference_value("region:generatedReferenceLength", reference_length, exact_length)
    half_width = _positive("Generated box half width", (scale / 2) * length)
    lower = [half_width] * dimensions
    upper = lower.copy()
    if axial_geometry:
        lower[0] = 0
    if rule == "directional_box":
        direction = _vector("region:generatedAxis", axis, 3)
        axial = max(range(dimensions), key=lambda i: abs(direction[i]))
        if (abs(hypot(*direction) - 1) > 1e-9
                or any(x != 0 for i, x in enumerate(direction) if i != axial)):
            _reject("region:generatedAxis must be a unit vector parallel to an active frame axis")
        extension = _positive("region:generatedBackScale", back_scale) * length
        (upper if direction[axial] > 0 else lower)[axial] += extension
    return _box(selected_center, lower, upper), length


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


_SURFACE_CELLS = frozenset(("tri3", "tri6", "quad4", "quad8"))
_VOLUME_CELLS = frozenset(("tet4", "tet10", "prism6", "prism15", "pyr5", "hex8", "hex20"))


def bound_element_kinds(prims, supports, *, surface):
    """Collect surface or volume cell kinds on bindings for the supplied paths."""
    cells = _SURFACE_CELLS if surface else _VOLUME_CELLS
    return {
        kind for binding in prims
        if binding.HasAPI("GeometryBindingAPI")
        and (binding.GetPath() in supports
             or supports.intersection(binding.GetRelationship("geometry:body").GetTargets()))
        and (kind := _value(binding, "geometry:elementKind")) in cells
    }


def validate_mesh_binding(prim):
    """Validate the optional artifact identity on a geometry binding."""
    require_schema_registration()
    asset_name, hash_name = "geometry:meshAsset", "geometry:meshSha256"
    format_name = "geometry:meshFormat"
    dataset_names = "geometry:meshElementDataset", "geometry:meshNodeDataset"
    authored = _authored(prim, asset_name), _authored(prim, hash_name)
    if not any(authored):
        if any(_authored(prim, name) for name in (format_name, *dataset_names)):
            _reject("geometry:meshFormat and the mesh datasets require geometry:meshAsset")
        return
    asset, digest = _value(prim, asset_name), _value(prim, hash_name)
    if not all(authored) or not asset or not asset.path or digest is None:
        _reject("geometry:meshAsset and geometry:meshSha256 must be supplied together")
    if not re.fullmatch("[0-9a-f]{64}", digest):
        _reject("geometry:meshSha256 must contain 64 lower-case hexadecimal digits")
    mesh_format = _value(prim, format_name)
    if mesh_format is not None and mesh_format not in ("netgen_vol", "msh", "hdf5"):
        _reject(f"geometry:meshFormat {mesh_format!r} must be netgen_vol, msh or hdf5")
    for name in dataset_names:
        dataset = _value(prim, name)
        if mesh_format == "hdf5" and not re.fullmatch("(/[^/]+)+", dataset or ""):
            _reject(f"hdf5 requires an absolute {name} path")
        if mesh_format != "hdf5" and dataset is not None:
            _reject(f"{name} requires geometry:meshFormat hdf5")


def _mesh_cell_selection(prim):
    if not prim.HasAPI("GeometryBindingAPI"):
        _reject("mesh_cells support requires GeometryBindingAPI")
    validate_mesh_binding(prim)
    if not _authored(prim, "geometry:meshAsset") or not _value(prim, "geometry:elementKind"):
        _reject("mesh_cells requires a mesh artifact and geometry:elementKind")
    if not _value(prim, "geometry:meshFormat"):
        _reject("mesh_cells requires geometry:meshFormat")
    indices = _value(prim, "geometry:elementIndices")
    if not indices or min(indices) < 0 or len(set(indices)) != len(indices):
        _reject("geometry:elementIndices must be non-empty, distinct and nonnegative")
    identity = tuple(_value(prim, "geometry:" + name) for name in
                     ("meshAsset", "meshSha256", "meshFormat", "meshNodeDataset"))
    kind = _value(prim, "geometry:elementKind")
    return identity, {(kind, index) for index in indices}


def validate_mesh_cell_region(prim):
    """Validate mesh-cell membership and disjoint outer boundary sets."""
    require_schema_registration()
    rel = _relationship(prim, "region:supports")
    paths = rel.GetForwardedTargets() if rel else []
    direct = prim.HasAPI("GeometryBindingAPI")
    if direct == bool(paths):
        _reject("mesh_cells requires exactly one of GeometryBindingAPI on the region or region:supports")
    if direct:
        _mesh_cell_selection(prim)
    else:
        identity = None
        cells = set()
        for path in paths:
            support = _target(prim, path)
            if not support:
                _reject(f"mesh_cells region:supports target {path} does not resolve")
            mesh, selection = _mesh_cell_selection(support)
            if identity is not None and mesh != identity:
                _reject("mesh_cells supports must share meshAsset, meshSha256, meshFormat and meshNodeDataset")
            if cells.intersection(selection):
                _reject("mesh_cells supports must select distinct (elementKind, index) pairs")
            identity = mesh
            cells.update(selection)
    forbidden = tuple("region:generated" + suffix for suffix in
                      ("Scale", "BackScale", "Radius", "Bounds", "Center", "Axis", "Reference"))
    for prop in prim.GetAuthoredProperties():
        if prop.GetName().startswith(forbidden):
            _reject(f"mesh_cells forbids {prop.GetName()}")
    seen = set()
    for name in ("contactBoundaries", "periodicBoundaries", "outerBoundaries", "generatedCutBoundaries"):
        rel = _relationship(prim, "region:" + name)
        if rel is None:
            continue
        supports = set()
        for path in rel.GetForwardedTargets():
            target = _target(prim, path)
            boundary_supports = _relationship(target, "boundary:supports") if target else None
            supports.update(boundary_supports.GetForwardedTargets() if boundary_supports else [path])
        if seen.intersection(supports):
            _reject("mesh_cells boundary support belongs to more than one set")
        seen.update(supports)


_CYLINDER_ENDS = ("region:generatedCylinderStart", "region:generatedCylinderEnd")
_CYLINDER_FORBIDDEN = tuple("region:generated" + name for name in (
    "Center", "BoundsMin", "BoundsMax", "ScaleRule", "Scale", "Axis", "CenterRule",
    "BackScale", "ReferenceLength", "ReferenceRadius", "ReferenceParts",
))


def _validate_generated_cylinder(prim, geometry):
    from .laws import _attribute_number, _fail, _model_space, _prim, _targets, _vector as finite_vector

    shape = _value(prim, "region:generatedShape")
    if shape != "cylinder":
        for name in _CYLINDER_ENDS:
            if _authored(prim, name):
                _fail(prim, name, "requires generatedShape cylinder")
        return None
    if not prim.HasAPI("RegionAPI"):
        _fail(prim, "region:generatedShape", "requires RegionAPI")
    space = _model_space(prim)
    kind = _value(space, "space:kind") if space else None
    if geometry != "3d" or kind not in (None, "three_dimensional"):
        _fail(prim, "region:generatedShape", "cylinder requires three-dimensional space")
    for name in _CYLINDER_FORBIDDEN:
        if _authored(prim, name) or _relationship(prim, name) is not None:
            _fail(prim, name, "incompatible with cylinder")
    cuts = "region:generatedCutBoundaries"
    if any(not _has_boundary_api(_prim(prim.GetStage(), path)) for path in _targets(prim, cuts)):
        _fail(prim, cuts, "requires resolved BoundaryConditionAPI prims")
    start, end = (_value(prim, name) for name in _CYLINDER_ENDS)
    for name, value in zip(_CYLINDER_ENDS, (start, end)):
        if not finite_vector(value):
            _fail(prim, name, "requires a finite endpoint")
    if start == end:
        _fail(prim, _CYLINDER_ENDS[1], "must differ from the start")
    return tuple(start), tuple(end), _attribute_number(prim, "region:generatedRadius", positive=True)


def validate_generated_cylinders(stage):
    require_schema_registration()
    from .usd_io import _stage_version

    version = _stage_version(stage, optional=True)
    if version is not None and version < (1, 1, 0):
        return
    for prim in stage.Traverse():
        _validate_generated_cylinder(prim, "3d")


def validate_region_extent(prim, reference_bounds=None, *, geometry="3d", farthest_distance=None):
    """Validate an automatic extent using caller-supplied region-frame bounds.

    Return its computed or authored geometry, or None for mesh cells or a nonautomatic extent.
    """
    require_schema_registration()
    if _value(prim, "region:generatedShape") == "cylinder" or any(
        _authored(prim, name) for name in _CYLINDER_ENDS
    ):
        from .usd_io import _stage_version

        version = _stage_version(prim.GetStage(), optional=True)
        if version is None or version >= (1, 1, 0):
            cylinder = _validate_generated_cylinder(prim, geometry)
            if cylinder is not None:
                return cylinder
    if _value(prim, "region:generatedShape") == "mesh_cells":
        validate_mesh_cell_region(prim)
        return None
    mode = _value(prim, "region:extentMode")
    if mode is None and not _authored(prim, "region:extentMode"):
        return None
    _choice("region:extentMode", mode, ("explicit", "automatic"))
    parts = _relationship(prim, "region:generatedReferenceParts")
    cuts = _relationship(prim, "region:generatedCutBoundaries")
    fields = {
        "rule": "ScaleRule", "scale": "Scale", "axis": "Axis",
        "center_rule": "CenterRule", "back_scale": "BackScale",
        "reference_length": "ReferenceLength", "reference_radius": "ReferenceRadius",
    }
    inputs = {
        key: _value(prim, name)
        for key, suffix in fields.items()
        if _authored(prim, name := "region:generated" + suffix)
    }
    if mode == "explicit":
        if parts is not None or cuts is not None or inputs:
            _reject("Explicit region extent forbids generated scale inputs")
        return None

    dimensions = _dimensions(geometry)
    shape = _value(prim, "region:generatedShape")
    _choice("region:generatedShape", shape, ("box", "sphere"))
    if cuts is not None:
        targets = cuts.GetTargets()
        if len(set(targets)) != len(targets) or any(
            not _has_boundary_api(_target(prim, path)) for path in targets
        ):
            _reject("region:generatedCutBoundaries requires distinct resolved BoundaryConditionAPI prims")
    center_name = "region:generatedCenter"
    center = _value(prim, center_name)
    names = ("region:generatedBoundsMin", "region:generatedBoundsMax",
             center_name, "region:generatedRadius")
    needed, forbidden = (names[:2], names[3:]) if shape == "box" else (names[2:], names[:2])
    if any(_authored(prim, name) for name in forbidden):
        _reject(f"Computed region fields do not match generated shape {shape}")
    if shape == "box" and _authored(prim, center_name) and inputs.get("center_rule") != "explicit":
        _reject("Box region:generatedCenter requires the explicit centre rule")
    authored = None
    if shape == "box" and any(_authored(prim, name) for name in needed):
        minimum, maximum = (_vector(name, _value(prim, name), dimensions) for name in needed)
        if any(a >= b for a, b in zip(minimum, maximum)):
            _reject("Computed box requires strictly increasing bounds")
        authored = minimum, maximum
    elif shape == "sphere" and (
        _authored(prim, names[3]) or (_authored(prim, center_name) and inputs.get("center_rule") != "explicit")
    ):
        authored = _vector(center_name, center, dimensions), _positive(names[3], _value(prim, names[3]))
    if parts is None and not inputs:
        if authored is None:
            _reject("Automatic region extent requires a complete scale rule or computed geometry")
        return authored

    targets = parts.GetTargets() if parts is not None else []
    if not targets or any(path == prim.GetPath() or not _target(prim, path) for path in targets):
        _reject("region:generatedReferenceParts must target resolved parts other than this region")
    rule = inputs.pop("rule", None)
    _choice("region:generatedScaleRule", rule, _RULES)
    if (shape == "sphere") != (rule == "centred_sphere"):
        _reject("region:generatedShape and region:generatedScaleRule must agree")
    for key, value in inputs.items():
        if value is None:
            _reject(f"region:generated{fields[key]} requires a value")
    generated, reference_size = _generated_extent(
        reference_bounds, rule, geometry=geometry, center=center,
        farthest_distance=farthest_distance, **inputs,
    )
    if authored is not None:
        tolerance = 1e-6 * reference_size
        if shape == "sphere":
            actual = (*authored[0], authored[1])
            expected = (*generated[0], generated[1])
        else:
            actual = (*authored[0], *authored[1])
            expected = (*generated[0], *generated[1])
        if any(abs(a - b) > tolerance for a, b in zip(actual, expected)):
            _reject("Computed region geometry disagrees with its scale rule beyond 1e-6 of the reference size")
    return generated


def _has_boundary_api(prim):
    return bool(prim and "BoundaryConditionAPI" in prim.GetAppliedSchemas())


def _validate_schema_token(prim, name):
    definition = prim.GetPrimDefinition().GetAttributeDefinition(name)
    options = definition.GetMetadata("allowedTokens") if definition else ()
    _choice(name, _value(prim, name), options or ())


def validate_field_default(prim):
    """Validate the authored default boundary token or relationship."""
    require_schema_registration()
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
    if not _has_boundary_api(target):
        _reject("field:defaultBoundaryCondition must target exactly one BoundaryConditionAPI prim")
    if _relationship(target, "boundary:supports") is not None:
        _reject("The default BoundaryConditionAPI prim must omit boundary:supports")
    _validate_schema_token(target, "boundary:kind")
