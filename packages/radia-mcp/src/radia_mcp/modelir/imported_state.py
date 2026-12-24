"""Validation and file input for the neutral imported-state schema."""

from .registration import require_schema_registration

from graphlib import CycleError, TopologicalSorter
from hashlib import sha256
from math import isfinite
from pathlib import Path
import re


_RULES = {
    ("displacement", "deformed_geometry"): ("regions", ("node",)),
    ("volumetric_heating", "load"): ("regions", ("node", "element")),
    ("temperature", "load"): ("regions", ("node",)),
    ("temperature", "initial_value"): ("regions", ("node",)),
    ("pressure", "load"): ("supports", ("node",)),
    ("velocity", "frozen_field"): ("regions", ()),
    ("velocity", "initial_value"): ("regions", ("node",)),
    ("pressure", "initial_value"): ("regions", ("node",)),
}


def _prims(stage):
    from pxr import Usd

    return Usd.PrimRange.Stage(stage, Usd.TraverseInstanceProxies(Usd.PrimAllPrimsPredicate))


def _value(prim, name):
    attr = prim.GetAttribute(name)
    return attr.Get() if attr else None


def _targets(prim, name):
    rel = prim.GetRelationship(name)
    return tuple(rel.GetTargets()) if rel else ()


def _legacy_input(prim):
    for prop in prim.GetAuthoredProperties():
        name = prop.GetName()
        if name.startswith(("study:predecessorResult", "study:restartInput", "boundary:result")):
            return name
    if _value(prim, "boundary:kind") == "referenced_field_load":
        return "boundary:kind"
    return None


def require_applicable_stage(stage):
    """Refuse imported state in readers that cannot apply it."""
    for prim in _prims(stage):
        if "ImportedStateAPI" in prim.GetAppliedSchemas():
            raise ValueError(f"{prim.GetPath()}: this reader cannot apply ImportedStateAPI")
    _reject_legacy_inputs(stage)


def _reject_legacy_inputs(stage):
    from .usd_io import _stage_version

    version = _stage_version(stage, optional=True)
    if version is not None and version >= (1, 1, 0):
        for prim in _prims(stage):
            name = _legacy_input(prim)
            if name:
                raise ValueError(f"{prim.GetPath()}: {name} requires a stage with ImportedStateAPI")


def _validate_state(prim, supports_frozen):
    stage = prim.GetStage()
    path = prim.GetPath()

    def fail(reason):
        raise ValueError(f"{path}: {reason}")

    def value(name):
        return _value(prim, "importedState:" + name)

    def authored(name):
        attr = prim.GetAttribute("importedState:" + name)
        return attr and attr.HasAuthoredValueOpinion()

    def targets(name, schema=None, *, count=None):
        paths = _targets(prim, "importedState:" + name)
        if count is not None and len(paths) != count:
            fail(f"{name} requires exactly {count} targets")
        for target in paths:
            resolved = stage.GetPrimAtPath(target) if target.IsPrimPath() else None
            if not resolved or (schema and schema not in resolved.GetAppliedSchemas()):
                fail(f"{name} target {target} does not resolve to {schema or 'a prim'}")
        return paths

    study, = targets("study", "StudyAPI", count=1)
    quantity, role = value("quantity"), value("role")
    if (quantity, role) not in _RULES or (role == "frozen_field" and not supports_frozen):
        fail(f"unsupported quantity and role: {quantity!r}, {role!r}")
    support_name, locations = _RULES[quantity, role]
    field = targets("field", "FieldAPI", count=0 if role == "deformed_geometry" else 1)
    regions = targets("regions", "RegionAPI")
    supports = targets("supports")
    acted_on = regions if support_name == "regions" else supports
    if not acted_on or (regions and supports):
        fail(f"requires nonempty {support_name} exclusively")

    source = targets("sourceStudy", "StudyAPI")
    values = value("values")
    has_values = bool(values and values.path)
    if len(source) > 1 or bool(source) == has_values or (source and authored("values")):
        fail("specify exactly one of values and a single sourceStudy")
    if role == "frozen_field":
        from .flow_laws import _FLUID

        if not source or _value(stage.GetPrimAtPath(source[0]), "study:kind") != "stationary":
            fail("frozen_field requires a stationary sourceStudy")
        if _value(stage.GetPrimAtPath(field[0]), "field:formulation") not in _FLUID:
            fail("frozen_field requires a fluid field")
        source_fields = _targets(stage.GetPrimAtPath(source[0]), "study:fields")
        if source_fields and field[0] not in source_fields:
            fail("sourceStudy does not solve the frozen field")
        receiving_fields = _targets(stage.GetPrimAtPath(study), "study:fields")
        if not receiving_fields or field[0] in receiving_fields:
            fail("receiving study must list study:fields and exclude the frozen field")
    if source:
        for name in ("location", "valuesSha256", "valuesMeshSha256"):
            if authored(name):
                fail(f"{name} requires values")
        if source[0] == study:
            fail("sourceStudy equals study")
        kind = _value(stage.GetPrimAtPath(source[0]), "study:kind")
        if kind in ("eigenfrequency", "linearized_buckling", "eigenvalue", "buckling"):
            fail(f"sourceStudy kind {kind} has undefined amplitude")
        if kind == "transient":
            if value("sourceTime") is None or not isfinite(value("sourceTime")):
                fail("transient sourceStudy requires finite sourceTime")
        elif authored("sourceTime"):
            fail("sourceTime requires a transient sourceStudy")
        identity = (source[0], value("sourceTime"))
    else:
        if authored("sourceTime"):
            fail("sourceTime requires a transient sourceStudy")
        if value("location") not in locations:
            fail(f"location must be one of {locations}")
        for name in ("valuesSha256", "valuesMeshSha256"):
            if not re.fullmatch("[0-9a-f]{64}", value(name) or ""):
                fail(f"{name} requires 64 lowercase hexadecimal digits")
        identity = (value("valuesMeshSha256"),)
    return study, field, quantity, role, frozenset(acted_on), source, identity


def _validate_deformed_materials(prim, regions, overrides):
    from pxr import Sdf

    stage = prim.GetStage()
    for path in sorted(regions):
        region = stage.GetPrimAtPath(path)
        materials = _targets(region, "region:material")
        if not materials:
            raise ValueError(f"{prim.GetPath()}: region {path} has no material in region:material")
        for material_path in materials:
            material = stage.GetPrimAtPath(material_path) if material_path.IsPrimPath() else None

            def reject(property_name):
                raise ValueError(
                    f"{prim.GetPath()}: region {path}, material {material_path}: "
                    f"{property_name} prevents deformed_geometry"
                )

            if not material:
                reject("unresolved region:material")
            for node in (region, material):
                if "PermanentMagnetAPI" in node.GetAppliedSchemas():
                    reject(f"PermanentMagnetAPI on {node.GetPath()}")
            if "PiezoelectricAPI" in material.GetAppliedSchemas():
                reject("PiezoelectricAPI")
            applicable = [
                override for override in overrides
                if path in _targets(override, "override:regions")
                or any(target.GetPrimPath() == material_path
                       for target in _targets(override, "override:property"))
            ]
            for node in (material, *applicable):
                for attr in node.GetAuthoredAttributes():
                    if not attr.HasAuthoredValueOpinion():
                        continue
                    name = attr.GetName()
                    if name in ("elastic:stiffnessTensor", "elastic:stiffnessTemperatureValues"):
                        reject(name)
                    if attr.GetTypeName() == Sdf.ValueTypeNames.Matrix3d:
                        matrices = [attr.Get(), *(attr.Get(time) for time in attr.GetTimeSamples())]
                        for matrix in matrices:
                            if matrix is not None and any(
                                matrix[i][j] != (matrix[0][0] if i == j else 0)
                                for i in range(3) for j in range(3)
                            ):
                                reject(f"{name} on {node.GetPath()}")


def validate_imported_states(stage):
    """Validate stage relationships and metadata. File and mesh checks are separate."""
    require_schema_registration()
    from .usd_io import _stage_version

    version = _stage_version(stage, optional=True)
    supports_frozen = version is None or version >= (1, 1, 0)
    prims = list(_prims(stage))
    states = [prim for prim in prims if "ImportedStateAPI" in prim.GetAppliedSchemas()]
    if not states:
        _reject_legacy_inputs(stage)
        return

    initial = [prim for prim in prims if "InitialConditionAPI" in prim.GetAppliedSchemas()]
    overrides = [prim for prim in prims if "MaterialOverrideAPI" in prim.GetAppliedSchemas()]
    dependencies = TopologicalSorter()
    coverage = {}
    pairs = {}
    velocity_roles = {}
    for prim in states:
        study, field, quantity, role, acted_on, source, identity = _validate_state(prim, supports_frozen)
        path = prim.GetPath()
        if role == "deformed_geometry":
            _validate_deformed_materials(prim, acted_on, overrides)
        dependencies.add(study, *source)
        key = (study, field, quantity, role)
        previous = coverage.setdefault(key, {})
        overlap = acted_on.intersection(previous)
        if overlap:
            target = min(overlap)
            raise ValueError(f"{path}: overlaps imported state {previous[target]} at {target}")
        previous.update(dict.fromkeys(acted_on, path))
        if quantity == "velocity":
            previous_role = velocity_roles.setdefault((study, field), role)
            if role != previous_role:
                raise ValueError(f"{path}: frozen_field conflicts with an imported velocity initial_value")
        for condition in initial if role != "frozen_field" else ():
            if (_value(condition, "initial:" + quantity) is not None
                    and set(field).intersection(_targets(condition, "initial:field"))
                    and acted_on.intersection(_targets(condition, "initial:regions"))):
                raise ValueError(f"{path}: conflicts with initial condition {condition.GetPath()}")
        if role == "initial_value" and quantity in ("velocity", "pressure"):
            pairs.setdefault((study, field, acted_on, identity), {})[quantity] = path

    try:
        dependencies.prepare()
    except CycleError as exc:
        cycle = exc.args[1]
        path = next(prim.GetPath() for prim in states if _targets(prim, "importedState:study")[0] in cycle)
        raise ValueError(f"{path}: imported-state study cycle: {' -> '.join(map(str, cycle))}") from exc
    for pair in pairs.values():
        if len(pair) != 2:
            raise ValueError(f"{next(iter(pair.values()))}: velocity and pressure initial values require a matching pair")


def imported_value_components(prim):
    """Return the HDF5 component count for a validated imported state."""
    if _value(prim, "importedState:quantity") not in ("displacement", "velocity"):
        return 1
    model = prim.GetStage().GetDefaultPrim()
    kind = _value(model, "space:kind") if model else None
    return 2 if kind in ("planar", "axisymmetric") else 3


def read_imported_values(path, expected_sha256, expected_indices, components):
    """Read validated HDF5 values in requested index order. Caller checks the mesh hash."""
    import h5py
    import numpy as np

    def fail(reason):
        raise ValueError(f"{path}: {reason}")

    try:
        with Path(path).open("rb") as stream:
            digest = sha256()
            for chunk in iter(lambda: stream.read(1024 * 1024), b""):
                digest.update(chunk)
            if digest.hexdigest() != expected_sha256:
                fail("SHA-256 mismatch")
            stream.seek(0)
            with h5py.File(stream, "r") as data:
                index, values = data.get("index"), data.get("values")
                if not isinstance(index, h5py.Dataset) or index.dtype.kind != "i" or index.dtype.itemsize != 8 or index.ndim != 1:
                    fail("index must be an int64 vector")
                if (not isinstance(values, h5py.Dataset) or values.dtype.kind != "f"
                        or values.dtype.itemsize != 8 or values.shape != (len(index), components)):
                    fail(f"values must be float64 with shape ({len(index)}, {components})")
                numbers, rows = index[:], values[:]
    except (OSError, RuntimeError) as exc:
        raise ValueError(f"{path}: could not read HDF5 values: {exc}") from exc

    order = {number: row for row, number in enumerate(numbers)}
    if np.any(numbers < 0) or len(order) != len(numbers):
        fail("negative or duplicate index")
    expected = list(expected_indices)
    if set(order) != set(expected) or len(expected) != len(order):
        fail("index coverage differs from expected indices")
    if not np.isfinite(rows).all():
        fail("non-finite values")
    return rows[[order[number] for number in expected]]
