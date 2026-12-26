"""Joint loads and isotropic thermoelastic coupling in ModelIR."""

from math import hypot, isfinite

from .laws import _STRUCTURAL, _attribute_number, _fail, _model_space, _prim, _require_fields, _targets, _token, _value, _vector
from .materials import FORMULATIONS_BY_PHYSICS
from .registration import require_schema_registration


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


def _joint_load(stage, boundary):
    _require_fields(stage, boundary, "boundary:field", FORMULATIONS_BY_PHYSICS["elasticity"])
    primary = _targets(boundary, "boundary:supports")
    secondary = _targets(boundary, "boundary:pairedSupport")
    if (not primary or not secondary or set(primary).intersection(secondary)
            or any(not _prim(stage, path) for path in (*primary, *secondary))):
        _fail(boundary, "boundary:pairedSupport", "requires nonempty disjoint existing support sets")
    _attribute_number(boundary, "boundary:jointForce")
    if _value(boundary, "boundary:jointLateralConstraint") is None:
        _fail(boundary, "boundary:jointLateralConstraint", "requires an authored boolean")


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
        space = _model_space(field)
        if _value(space, "space:kind") not in (None, "three_dimensional"):
            _fail(boundary, "boundary:kind", "rigid_coupling requires three_dimensional space")
        for study in studies:
            selected = _targets(study, "study:fields")
            if (not selected or path in selected) and _value(study, "study:geometricNonlinearity") is True:
                _fail(study, "study:geometricNonlinearity", "incompatible with rigid_coupling")


def _buckling_linearization(study):
    name = "study:bucklingLinearization"
    _token(study, name, ("initial_stress", "initial_stress_and_displacement"))
    if _value(study, "study:kind") != "linearized_buckling":
        _fail(study, name, "requires study:kind linearized_buckling")
    if _value(study, "study:geometricNonlinearity") is True:
        _fail(study, name, "incompatible with geometricNonlinearity")


def _inertia_density_measure(stage, study, fields):
    name = "study:inertiaDensityMeasure"
    _token(study, name, ("reference", "reference_over_volume_ratio"))
    if _value(study, "study:kind") not in (None, "transient"):
        _fail(study, name, "requires a transient study")
    if _value(study, "study:geometricNonlinearity") is False:
        _fail(study, name, "requires geometricNonlinearity true")

    selected = _study_fields(stage, study, fields)
    formulations = {_value(field, "field:formulation") for field in selected}
    if formulations and not formulations.intersection((None, "elastic")):
        _fail(study, name, "requires an elastic field")
    for field in selected:
        if _value(field, "field:formulation") != "elastic":
            continue
        if _value(field, "field:finiteStrainLaw") != "green_lagrange_linear":
            _fail(field, name, "requires field:finiteStrainLaw green_lagrange_linear")
        if _value(field, "field:inertia") == "neglected":
            _fail(field, name, "requires inertia")


def _structural_study_options(stage, study, fields, *, thermal_mass):
    words = {prop.GetName() for prop in study.GetAuthoredProperties()}
    if thermal_mass and _value(study, "study:inertiaDensityMeasure") is not None:
        _inertia_density_measure(stage, study, fields)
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
        if _value(prim, "boundary:pairedSpringLaw") is not None:
            _paired_spring(stage, prim)
        if current_rules and _value(prim, "boundary:kind") == "rigid_coupling":
            _rigid_coupling(stage, prim, studies)
        if current_rules and _value(prim, "boundary:equalDisplacement") is True:
            _equal_displacement(prim)
        if _value(prim, "boundary:kind") == "joint_load":
            _joint_load(stage, prim)
        else:
            for name in ("boundary:jointForce", "boundary:jointLateralConstraint"):
                if _value(prim, name) is not None:
                    _fail(prim, name, "requires boundary:kind joint_load")
        if prim.HasAPI("CouplingAPI") and _value(prim, "coupling:quantity") == "thermoelastic_damping":
            _thermoelastic(stage, prim, studies, regions)
        elif _value(prim, "coupling:referenceTemperature") is not None:
            _fail(prim, "coupling:referenceTemperature", "requires thermoelastic_damping coupling")
