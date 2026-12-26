"""Joint loads and isotropic thermoelastic coupling in ModelIR."""

from math import hypot, isfinite

import numpy as np

from .exterior import bound_element_kinds
from .laws import _STRUCTURAL, _attribute_number, _fail, _model_space, _prim, _require_fields, _targets, _token, _value, _vector
from .materials import FORMULATIONS_BY_PHYSICS
from .registration import require_schema_registration


def _mean_motion_samples(points, weights, point):
    points = np.asarray(points, dtype=float)
    point = np.asarray(point, dtype=float)
    weights = np.asarray(weights, dtype=float)
    if (point.shape != (3,) or points.shape != (weights.size, 3)
            or weights.ndim != 1 or not np.all(np.isfinite(points))
            or not np.all(np.isfinite(point))
            or not np.all(np.isfinite(weights)) or np.any(weights <= 0)):
        raise ValueError("requires finite three-dimensional points and positive finite weights")
    return points - point, weights


def mean_motion(points, weights, point, displacements):
    """Fit the translation at point and small rotation by weighted least squares."""
    offsets, weights = _mean_motion_samples(points, weights, point)
    displacements = np.asarray(displacements, dtype=float)
    if displacements.shape != offsets.shape or not np.all(np.isfinite(displacements)):
        raise ValueError("requires a finite three-component displacement at each point")
    if len(offsets) < 3:
        raise ValueError("requires at least three noncollinear quadrature points")
    center = np.average(offsets, axis=0, weights=weights)
    mean = np.average(displacements, axis=0, weights=weights)
    basis = np.cross(np.eye(3), (offsets - center)[:, None, :]).transpose(0, 2, 1)
    scale = np.sqrt(weights)[:, None]
    rotation, _, rank, _ = np.linalg.lstsq(
        (basis * scale[:, :, None]).reshape(-1, 3),
        ((displacements - mean) * scale).ravel(), rcond=None,
    )
    if rank != 3:
        raise ValueError("requires at least three noncollinear quadrature points")
    return mean - np.cross(rotation, center), rotation


def mean_motion_forces(points, weights, point, a, b):
    """Return weighted point forces for traction coefficients a and b."""
    offsets, weights = _mean_motion_samples(points, weights, point)
    if not _vector(a) or not _vector(b):
        raise ValueError("requires two finite three-component traction coefficients")
    return weights[:, None] * (a + np.cross(b, offsets))


def joint_load_forces(primary, secondary, force):
    """Return the opposing forces on the primary and secondary support sets."""
    if not _vector(primary) or not _vector(secondary) or not isfinite(force):
        raise ValueError("requires finite centroids and force")
    delta = tuple(b - a for a, b in zip(primary, secondary))
    distance = hypot(*delta)
    if distance == 0:
        raise ValueError("joint support centroids coincide")
    pull = tuple(force * (component / distance) for component in delta)
    return pull, tuple(-component for component in pull)


def _tri6_joint_geometry(faces):
    faces = np.asarray(faces, dtype=float)
    if faces.ndim != 3 or faces.shape[1:] != (6, 3) or not len(faces) or not np.isfinite(faces).all():
        raise ValueError("requires one or more finite tri6 faces")
    corners = faces[:, :3]
    edges = corners[:, [1, 2, 0]] - corners
    areas = np.linalg.norm(np.cross(edges[:, 0], -edges[:, 2]), axis=1) / 2
    if np.any(areas <= 0):
        raise ValueError("requires nondegenerate faces")
    midsides = corners + edges / 2
    deviation = np.linalg.norm(faces[:, 3:] - midsides, axis=2)
    tolerance = 1e-9 * np.linalg.norm(edges, axis=2).min(axis=1)
    if np.any(deviation > tolerance[:, None]):
        raise ValueError("requires straight faces with midside nodes at the edge midpoints")
    centroid = np.average(corners.mean(axis=1), axis=0, weights=areas)
    return areas, centroid


def uniform_joint_nodal_forces(primary_faces, secondary_faces, force):
    """Return per-face nodal forces for supports represented by straight tri6 faces."""
    primary_areas, primary_center = _tri6_joint_geometry(primary_faces)
    secondary_areas, secondary_center = _tri6_joint_geometry(secondary_faces)
    resultants = joint_load_forces(primary_center, secondary_center, force)
    forces = []
    for areas, resultant in zip((primary_areas, secondary_areas), resultants, strict=True):
        nodal = np.zeros((len(areas), 6, 3))
        nodal[:, 3:] = (areas / (3 * areas.sum()))[:, None, None] * np.asarray(resultant)
        forces.append(nodal)
    return tuple(forces)


def thermoelastic_heat_source(temperature, expansion, lame_lambda, shear_modulus, dilation_rate):
    """Return the isotropic thermoelastic heat source in W/m^3."""
    if (not all(map(isfinite, (temperature, expansion, lame_lambda, shear_modulus, dilation_rate)))
            or temperature <= 0):
        raise ValueError("requires finite inputs and positive reference temperature")
    return -temperature * expansion * (3 * lame_lambda + 2 * shear_modulus) * dilation_rate


def _paired_spring(stage, boundary):
    name = "boundary:pairedSpringLaw"
    _token(boundary, name, ("distributed_point_pairs",))
    if _value(boundary, "boundary:kind") != "paired_spring":
        _fail(boundary, name, "requires boundary:kind paired_spring")
    _require_fields(stage, boundary, "boundary:field", ("elastic",))
    primary = _targets(boundary, "boundary:supports")
    secondary = _targets(boundary, "boundary:pairedSupport")
    if (not primary or not secondary or set(primary).intersection(secondary)
            or any(not _prim(stage, path) for path in (*primary, *secondary))):
        _fail(boundary, "boundary:pairedSupport", "requires nonempty disjoint existing support sets")
    _token(boundary, "boundary:pairedSpringDirection", ("longitudinal",))
    stiffness = _value(boundary, "boundary:pairedSpringStiffness")
    if not _vector(stiffness) or stiffness[0] <= 0 or any(stiffness[1:]):
        _fail(boundary, "boundary:pairedSpringStiffness", "requires (K, 0, 0) with finite K > 0")


def _joint_load(stage, boundary, studies):
    fields = _require_fields(stage, boundary, "boundary:field", FORMULATIONS_BY_PHYSICS["elasticity"])
    primary = _targets(boundary, "boundary:supports")
    secondary = _targets(boundary, "boundary:pairedSupport")
    if (not primary or not secondary or set(primary).intersection(secondary)
            or any(not _prim(stage, path) for path in (*primary, *secondary))):
        _fail(boundary, "boundary:pairedSupport", "requires nonempty disjoint existing support sets")
    _attribute_number(boundary, "boundary:jointForce")
    if _value(boundary, "boundary:jointLateralConstraint") is None:
        _fail(boundary, "boundary:jointLateralConstraint", "requires an authored boolean")

    name = "boundary:jointForceDistribution"
    if _value(boundary, name) is not None:
        _token(boundary, name, ("uniform_over_area",))
        for host in (boundary, *fields):
            if _value(_model_space(host), "space:kind") in ("planar", "axisymmetric"):
                _fail(boundary, name, "uniform_over_area requires three-dimensional space")
        paths = {field.GetPath() for field in fields}
        for study in studies:
            if (paths.intersection(_targets(study, "study:fields"))
                    and _value(study, "study:geometricNonlinearity") is True):
                _fail(study, "study:geometricNonlinearity", "uniform_over_area uses the undeformed mesh")


def _thermoelastic(stage, coupling, studies, regions):
    fields = []
    for role in ("sourceField", "targetField"):
        name = "coupling:" + role
        selected = _require_fields(stage, coupling, name, (
            *FORMULATIONS_BY_PHYSICS["elasticity"], *FORMULATIONS_BY_PHYSICS["heat transfer"],
        ))
        if len(selected) != 1:
            _fail(coupling, name, "requires exactly one field")
        fields.extend(selected)
    elastic = [field for field in fields if _value(field, "field:formulation") == "elastic"]
    if len(elastic) != 1:
        _fail(coupling, "coupling:quantity", "requires one elastic and one thermal field")
    paths = {field.GetPath() for field in fields}
    if not any(_value(study, "study:kind") in ("frequency", "eigenfrequency")
               and (not (selected := _targets(study, "study:fields")) or paths.issubset(selected))
               for study in studies):
        _fail(coupling, "coupling:quantity", "requires a frequency or eigenfrequency study with both fields")
    _attribute_number(coupling, "coupling:referenceTemperature", positive=True)
    selected = _targets(elastic[0], "field:regions")
    for region in regions:
        if selected and region.GetPath() not in selected:
            continue
        for path in _targets(region, "region:material"):
            material = _prim(stage, path)
            if any(_value(material, name) is not None for name in (
                    "elastic:stiffnessTensor", "material:thermalExpansionCoefficientTensor")):
                _fail(coupling, "coupling:quantity", "requires isotropic thermoelastic material")


_MASS = "study:massMatrix"
_BALANCE = "study:freeMotionBalance"
_SPRINGS = "study:weakSpringStabilization"
_SPRING_LAW = "study:weakSpringLaw"
_SPRING_STIFFNESS = "study:weakSpringRelativeStiffness"
_ACCELERATION = "initial:accelerationLaw"
_SUPPRESS = "study:suppressRigidBodyMotion"
_RESTRAINTS = "study:rigidModeRestraints"
_RELIEF = "study:inertiaRelief"


def _study_fields(stage, study, fields):
    paths = _targets(study, "study:fields")
    if paths:
        return [_prim(stage, path) for path in paths]
    return fields


def _equal_displacement(boundary):
    name = "boundary:equalDisplacement"
    if _value(boundary, "boundary:kind") != "fixed_displacement":
        _fail(boundary, name, "requires boundary:kind fixed_displacement")
    mask = _value(boundary, "boundary:displacementComponentMask")
    if mask is None or len(mask) != 3 or all(mask):
        _fail(boundary, name, "requires an authored three-component mask with at least one false")


def _rigid_coupling(stage, boundary, studies):
    for path in _targets(boundary, "boundary:field"):
        field = _prim(stage, path)
        if _value(field, "field:formulation") != "elastic":
            continue
        if not _vector(_value(boundary, "boundary:remotePoint")):
            _fail(boundary, "boundary:remotePoint", "requires a finite point")
        _check_linear_support(boundary, field, path, studies, "rigid_coupling")


def _check_linear_support(boundary, field, path, studies, kind):
    if _value(_model_space(field), "space:kind") not in (None, "three_dimensional"):
        _fail(boundary, "boundary:kind", f"{kind} requires three_dimensional space")
    for study in studies:
        selected = _targets(study, "study:fields")
        if (not selected or path in selected) and _value(study, "study:geometricNonlinearity") is True:
            _fail(study, "study:geometricNonlinearity", f"incompatible with {kind}")


def _remote_mean_support(stage, boundary, studies, *, current_rules):
    kind = _value(boundary, "boundary:kind")
    quadrature = "boundary:remoteMeanQuadrature"
    rule = _value(boundary, quadrature)
    if rule is not None:
        _token(boundary, quadrature, ("edge_midpoints",))
        if kind != "remote_displacement":
            _fail(boundary, quadrature, "requires boundary:kind remote_displacement")
    if kind != "remote_displacement":
        return
    for name in ("boundary:remoteTranslationMask", "boundary:remoteRotationMask"):
        mask = _value(boundary, name)
        if mask is not None and len(mask) != 3:
            _fail(boundary, name, "requires three entries")
    for name in ("boundary:remotePoint", "boundary:remoteDisplacement"):
        value = _value(boundary, name)
        if (value is not None or (rule is not None and name == "boundary:remotePoint")) and not _vector(value):
            _fail(boundary, name, "requires a finite three-component vector")
    if not current_rules and rule is None:
        return
    if rule is not None:
        supports = set(_targets(boundary, "boundary:supports"))
        kinds = bound_element_kinds(stage.Traverse(), supports, surface=True)
        if kinds - {"tri6"}:
            _fail(boundary, quadrature, f"got support element kinds {sorted(kinds)}, expected tri6")
    if _value(_model_space(boundary), "space:kind") not in (None, "three_dimensional"):
        _fail(boundary, "boundary:kind", "remote_displacement requires three_dimensional space")
    for path in _targets(boundary, "boundary:field"):
        field = _prim(stage, path)
        if _value(field, "field:formulation") not in (None, "elastic"):
            _fail(boundary, "boundary:field", "remote_displacement requires an elastic field")
        _check_linear_support(boundary, field, path, studies, kind)


def _buckling_linearization(study):
    name = "study:bucklingLinearization"
    _token(study, name, ("initial_stress", "initial_stress_and_displacement"))
    if _value(study, "study:kind") != "linearized_buckling":
        _fail(study, name, "requires study:kind linearized_buckling")
    if _value(study, "study:geometricNonlinearity") is True:
        _fail(study, name, "incompatible with geometricNonlinearity")


def _elastic_study_fields(stage, study, fields, name):
    selected = _study_fields(stage, study, fields)
    formulations = {_value(field, "field:formulation") for field in selected}
    if formulations and not formulations.intersection((None, "elastic")):
        _fail(study, name, "requires an elastic field")
    return [field for field in selected if _value(field, "field:formulation") == "elastic"]


def _inertia_density_measure(stage, study, fields):
    name = "study:inertiaDensityMeasure"
    _token(study, name, ("reference", "reference_over_volume_ratio"))
    if _value(study, "study:kind") not in (None, "transient"):
        _fail(study, name, "requires a transient study")
    if _value(study, "study:geometricNonlinearity") is False:
        _fail(study, name, "requires geometricNonlinearity true")

    for field in _elastic_study_fields(stage, study, fields, name):
        if _value(field, "field:finiteStrainLaw") != "green_lagrange_linear":
            _fail(field, name, "requires field:finiteStrainLaw green_lagrange_linear")
        space = _model_space(field)
        if (_value(study, name) == "reference_over_volume_ratio"
                and _value(space, "space:kind") == "planar"
                and _value(space, "space:planeFormulation") == "plane_stress"):
            _fail(study, name, "requires reference for finite-strain plane stress")
        if _value(field, "field:inertia") == "neglected":
            _fail(field, name, "requires inertia")


def _prescribed_node_inertia(stage, study, fields, name):
    _token(study, name, ("consistent", "omitted"))
    if _value(study, "study:kind") not in (None, "transient"):
        _fail(study, name, "requires a transient study")
    elastic = _elastic_study_fields(stage, study, fields, name)
    if elastic and all(_value(field, "field:inertia") == "neglected" for field in elastic):
        _fail(study, name, "requires inertia on at least one elastic field")


def _structural_study_options(stage, study, fields, *, thermal_mass):
    words = {prop.GetName() for prop in study.GetAuthoredProperties()}
    if thermal_mass and _value(study, "study:inertiaDensityMeasure") is not None:
        _inertia_density_measure(stage, study, fields)
    prescribed_inertia = "study:prescribedNodeInertia"
    if _value(study, prescribed_inertia) is not None:
        _prescribed_node_inertia(stage, study, fields, prescribed_inertia)
    restraints = _value(study, _RESTRAINTS)
    if restraints is not None and "nodal_mean_zero" in restraints and _value(study, _SUPPRESS) is not True:
        _fail(study, _RESTRAINTS, "nodal_mean_zero requires suppressRigidBodyMotion")
    options = words.intersection((_MASS, _BALANCE, _SPRINGS, _SPRING_LAW, _SPRING_STIFFNESS))
    if not options:
        return
    kind = _value(study, "study:kind")
    formulations = {_value(field, "field:formulation") for field in _study_fields(stage, study, fields)}
    if _MASS in options:
        _token(study, _MASS, ("consistent",))
        structural = kind in ("transient", "frequency", "eigenfrequency") and formulations.intersection(_STRUCTURAL)
        thermal = (thermal_mass and kind in (None, "transient")
                   and (not formulations or formulations.intersection((None, *FORMULATIONS_BY_PHYSICS["heat transfer"]))))
        if not (structural or thermal):
            _fail(study, _MASS, "requires a transient heat study, or a transient, frequency or eigenfrequency structural study")
    stationary = options - {_MASS}
    if not stationary:
        return
    if kind != "stationary" or not formulations.intersection(FORMULATIONS_BY_PHYSICS["elasticity"]):
        _fail(study, sorted(stationary)[0], "requires a stationary elastic study")
    if _BALANCE in options:
        _token(study, _BALANCE, ("equal_nodal_force",))
        if _value(study, _RELIEF) is True:
            _fail(study, _BALANCE, "incompatible with inertiaRelief")
    enabled = _value(study, _SPRINGS) is True
    if _SPRINGS in options and type(_value(study, _SPRINGS)) is not bool:
        _fail(study, _SPRINGS, "requires a boolean")
    if _SPRING_LAW in options:
        _token(study, _SPRING_LAW, ("equal_nodal_stiffness",))
        if not enabled:
            _fail(study, _SPRING_LAW, "requires weakSpringStabilization")
        _attribute_number(study, _SPRING_STIFFNESS, positive=True)
    elif _SPRING_STIFFNESS in options:
        _fail(study, _SPRING_STIFFNESS, "requires weakSpringLaw")
    if enabled and (_value(study, _SUPPRESS) is True or _value(study, _RELIEF) is True or _BALANCE in options):
        _fail(study, _SPRINGS, "incompatible with rigid motion suppression, inertia relief or free motion balance")


def _initial_acceleration(stage, prim, studies):
    attribute = prim.GetAttribute(_ACCELERATION)
    if not attribute or not attribute.HasAuthoredValueOpinion():
        return
    if not prim.HasAPI("InitialConditionAPI"):
        _fail(prim, _ACCELERATION, "requires InitialConditionAPI")
    _token(prim, _ACCELERATION, ("zero", "equilibrium"))
    fields = _require_fields(stage, prim, "initial:field", _STRUCTURAL)
    for field in fields:
        if not any(_value(study, "study:kind") == "transient" and
                   (not _targets(study, "study:fields") or field.GetPath() in _targets(study, "study:fields"))
                   for study in studies):
            _fail(prim, _ACCELERATION, "requires a transient study of the structural field")


def validate_solid_laws(stage):
    """Check version 1.1 structural joint loads and thermoelastic damping."""
    require_schema_registration()
    from .usd_io import _stage_version

    version = _stage_version(stage, optional=True)
    if version is not None and version < (1, 1, 0):
        return
    current_rules = version is None or version >= (1, 2, 0)
    prims = list(stage.Traverse())
    studies = [p for p in prims if p.HasAPI("StudyAPI")]
    regions = [p for p in prims if p.HasAPI("RegionAPI")]
    fields = [p for p in prims if p.HasAPI("FieldAPI")]
    for study in studies:
        _structural_study_options(stage, study, fields, thermal_mass=current_rules)
        if _value(study, "study:bucklingLinearization") is not None:
            _buckling_linearization(study)
    for prim in prims:
        _initial_acceleration(stage, prim, studies)
        _remote_mean_support(stage, prim, studies, current_rules=current_rules)
        if _value(prim, "boundary:pairedSpringLaw") is not None:
            _paired_spring(stage, prim)
        if current_rules and _value(prim, "boundary:kind") == "rigid_coupling":
            _rigid_coupling(stage, prim, studies)
        if current_rules and _value(prim, "boundary:equalDisplacement") is True:
            _equal_displacement(prim)
        if _value(prim, "boundary:kind") == "joint_load":
            _joint_load(stage, prim, studies)
        else:
            for name in ("boundary:jointForceDistribution", "boundary:jointForce", "boundary:jointLateralConstraint"):
                if _value(prim, name) is not None:
                    _fail(prim, name, "requires boundary:kind joint_load")
        if prim.HasAPI("CouplingAPI") and _value(prim, "coupling:quantity") == "thermoelastic_damping":
            _thermoelastic(stage, prim, studies, regions)
        elif _value(prim, "coupling:referenceTemperature") is not None:
            _fail(prim, "coupling:referenceTemperature", "requires thermoelastic_damping coupling")
