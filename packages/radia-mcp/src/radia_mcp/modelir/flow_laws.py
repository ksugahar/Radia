"""Flow and scalar law validation and reference calculations."""

from .registration import require_schema_registration

from itertools import pairwise
from math import exp, expm1, hypot, isfinite, log, pi, sqrt

from .laws import _fail, _attribute_number, _model_space, _prim, _require_fields, _targets, _token, _value, _vector

from .materials import FORMULATIONS_BY_PHYSICS


_FLUID = FORMULATIONS_BY_PHYSICS["fluid flow"]
_PASSIVE_SCALAR = FORMULATIONS_BY_PHYSICS["scalar transport"]
_THERMAL = FORMULATIONS_BY_PHYSICS["heat transfer"]
_SCALARS = ("tracer", "molar_concentration", "mass_concentration", "mole_fraction", "mass_fraction", "age")


def velocity_from_potential_difference(left, right, length):
    """Return the signed velocity for a linear potential over a positive length."""
    if not all(map(isfinite, (left, right, length))) or length <= 0:
        raise ValueError("requires finite potentials and positive finite length")
    return (right - left) / length


def rotating_wall_velocity(point, origin, axis, omega):
    """Return the no-slip velocity in global axes."""
    if not (_vector(point) and _vector(origin) and _vector(axis, unit=True)
            and isfinite(omega) and omega != 0):
        raise ValueError("requires finite positions, a unit axis and finite nonzero angular velocity")
    x, y, z = (p - o for p, o in zip(point, origin))
    a, b, c = axis
    return (omega * (b * z - c * y), omega * (c * x - a * z), omega * (a * y - b * x))


def buoyancy_force_density(acceleration, reference_density, *, density=None, beta=0,
                           temperature_difference=0, density_scalar_slope=0, scalar_difference=0):
    """Return density-difference or Boussinesq force per volume."""
    if not (_vector(acceleration) and reference_density > 0
            and all(map(isfinite, (reference_density, beta, temperature_difference,
                                   density_scalar_slope, scalar_difference)))):
        raise ValueError("requires finite inputs and positive reference density")
    if density is None:
        delta_density = (-reference_density * beta * temperature_difference
                         + density_scalar_slope * scalar_difference)
    else:
        if not isfinite(density) or density <= 0:
            raise ValueError("requires positive finite density")
        delta_density = density - reference_density
    return tuple(delta_density * component for component in acceleration)


def ideal_gas_density(molar_mass, reference_pressure, temperature):
    """Return low-Mach ideal-gas density at absolute pressure and temperature."""
    values = (molar_mass, reference_pressure, temperature)
    if not all(map(isfinite, values)) or min(values) <= 0:
        raise ValueError("requires positive finite molar mass, pressure and temperature")
    return molar_mass * reference_pressure / (8.314462618 * temperature)


def _scalar_value(prim, name, quantity):
    value = _attribute_number(prim, name)
    if quantity in ("mole_fraction", "mass_fraction") and not 0 <= value <= 1:
        _fail(prim, name, "fraction must be between zero and one")
    if quantity == "age" and value < 0:
        _fail(prim, name, "age must be nonnegative")
    if quantity in ("molar_concentration", "mass_concentration") and value < 0:
        _fail(prim, name, "concentration must be nonnegative")


def _region_materials(stage, field, prims):
    selected = _targets(field, "field:regions")
    regions = ([_prim(stage, path) for path in selected] if selected else
               [prim for prim in prims if prim.HasAPI("RegionAPI")])
    for region in regions:
        if not region or not region.HasAPI("RegionAPI"):
            _fail(field, "field:regions", "requires existing region targets")
        binding = _targets(region, "region:material")
        material = _prim(stage, binding[0]) if len(binding) == 1 else None
        yield region, material


def _boundary_supports(stage, boundary, fields, defaults, *, flat_edges=True, relationship="boundary:supports"):
    owners = defaults.get(boundary.GetPath(), [])
    if owners:
        for field in owners:
            if (field not in fields or _value(field, "field:defaultBoundary") is not None
                    or len(_targets(field, "field:defaultBoundaryCondition")) != 1):
                _fail(field, "field:defaultBoundaryCondition", "requires one exclusive default for this field")
        if boundary.GetRelationship("boundary:supports").HasAuthoredTargets():
            _fail(boundary, "boundary:supports", "default boundary must omit supports")
        return []
    supports = [_prim(stage, path) for path in _targets(boundary, relationship)]
    flat = _value(_model_space(boundary), "space:kind") in ("planar", "axisymmetric")
    kind, dimension = ("edge", 1) if flat_edges and flat else ("face", 2)
    if not supports or any(not support or _value(support, "support:kind") not in (None, kind)
                           or _value(support, "support:dimension") not in (None, dimension)
                           for support in supports):
        _fail(boundary, relationship, f"requires existing support {kind}s")
    return supports


def _defaults(prims):
    defaults = {}
    for field in prims:
        for path in _targets(field, "field:defaultBoundaryCondition"):
            defaults.setdefault(path, []).append(field)
    return defaults


def _validate_flow_boundary(stage, prim, defaults, version):
    requirements = {"prescribed_velocity_potential": "boundary:velocityPotential",
                    "moving_wall": "boundary:wallVelocity", "rotating_wall": "boundary:wallAngularVelocity"}
    kind = _value(prim, "boundary:kind")
    for expected, name in requirements.items():
        if kind != expected and _value(prim, name) is not None:
            _fail(prim, name, f"requires boundary:kind {expected}")
    if _value(prim, "field:defaultBoundary") in requirements:
        _fail(prim, "field:defaultBoundary", "requires a default boundary condition with values")
    if kind not in requirements:
        return
    name = requirements[kind]
    formulations = FORMULATIONS_BY_PHYSICS["potential flow"] if kind == "prescribed_velocity_potential" else _FLUID
    fields = _require_fields(stage, prim, "boundary:field", formulations)
    supports = _boundary_supports(stage, prim, fields, defaults,
                                  flat_edges=version is None or version >= (1, 1, 0))
    if kind == "prescribed_velocity_potential":
        _attribute_number(prim, name)
        return
    if kind == "moving_wall":
        velocity = _value(prim, name)
        if not _vector(velocity):
            _fail(prim, name, "requires a finite vector")
    else:
        omega = _attribute_number(prim, name)
        if omega == 0:
            _fail(prim, name, "requires nonzero angular velocity")
        axis, origin = (_value(prim, "boundary:rotationAxis"), _value(prim, "boundary:rotationOrigin"))
        if not _vector(axis, unit=True):
            _fail(prim, "boundary:rotationAxis", "requires a finite unit vector")
        if not _vector(origin):
            _fail(prim, "boundary:rotationOrigin", "requires a finite point")
    for support in supports:
        normal = _value(support, "support:normal")
        if normal is None:
            continue
        if kind == "rotating_wall":
            centroid = _value(support, "support:centroid")
            if centroid is None:
                continue
            if not _vector(centroid):
                _fail(support, "support:centroid", "requires a finite point")
            velocity = rotating_wall_velocity(centroid, origin, axis, omega)
        if not _vector(normal) or hypot(*normal) == 0:
            _fail(support, "support:normal", "requires a finite nonzero normal")
        dot = sum(v * (n / hypot(*normal)) for v, n in zip(velocity, normal))
        if abs(dot) > 1e-6 * hypot(*velocity):
            _fail(prim, name, "requires tangential velocity on the support")


def _validate_buoyancy(stage, field, prims):
    model = _value(field, "field:buoyancyModel")
    temperature_name = "field:temperatureField"
    scalar_name, slope, reference = ("field:buoyancyScalarField", "field:densityScalarSlope",
                                     "field:referenceScalarValue")
    scalar_paths = _targets(field, scalar_name)
    has_scalar = bool(scalar_paths) or any(_value(field, name) is not None for name in (slope, reference))
    if has_scalar and model != "boussinesq":
        _fail(field, scalar_name, "requires boussinesq")
    if model is None:
        return
    _token(field, "field:buoyancyModel", ("density_difference", "boussinesq"))
    if _value(field, "field:formulation") not in _FLUID:
        _fail(field, "field:buoyancyModel", "requires a flow field")
    _attribute_number(field, "field:referenceDensity", positive=True)
    if not any(frame.HasAPI("FrameMotionAPI") and field.GetPath() in _targets(frame, "frame:field")
               and _vector(a := _value(frame, "frame:acceleration")) and hypot(*a) > 0
               for frame in prims):
        _fail(field, "field:buoyancyModel", "requires nonzero frame:acceleration acting on this field")
    temperature_paths = _targets(field, temperature_name)
    if temperature_paths:
        _require_fields(stage, field, temperature_name, _THERMAL)
        if len(temperature_paths) != 1:
            _fail(field, temperature_name, "requires one thermal field")
    if has_scalar:
        scalar = _require_fields(stage, field, scalar_name, _PASSIVE_SCALAR)[0]
        if len(scalar_paths) != 1:
            _fail(field, scalar_name, "requires one scalar field")
        _attribute_number(field, slope)
        _scalar_value(field, reference, _token(scalar, "field:scalarQuantity", _SCALARS))
    reference_temperature = "field:referenceTemperature"
    thermal = model == "boussinesq" and bool(temperature_paths)
    if model == "boussinesq" and not (thermal or has_scalar):
        _fail(field, temperature_name, "requires a thermal or scalar Boussinesq term")
    if thermal or _value(field, reference_temperature) is not None:
        _attribute_number(field, reference_temperature, positive=True)
    if model == "boussinesq" and not thermal and _value(field, reference_temperature) is not None:
        _fail(field, reference_temperature, "requires a thermal Boussinesq term")
    if thermal:
        for region, material in _region_materials(stage, field, prims):
            if not material:
                _fail(region, "region:material", "requires material with volumetric expansion")
            _attribute_number(material, "material:volumetricThermalExpansionCoefficient")


def _validate_ideal_gas(stage, prims):
    ideal_gases = set()
    for material in prims:
        if _value(material, "material:densityModel") is None:
            continue
        _token(material, "material:densityModel", ("ideal_gas",))
        _attribute_number(material, "material:molarMass", positive=True)
        if _value(material, "material:density") is not None:
            _fail(material, "material:density", "incompatible with ideal_gas")
        ideal_gases.add(material.GetPath())
    if not ideal_gases:
        return
    for field in prims:
        if _value(field, "field:formulation") not in _FLUID:
            continue
        if any(material and material.GetPath() in ideal_gases
               for _, material in _region_materials(stage, field, prims)):
            _token(field, "field:buoyancyModel", ("density_difference",))
            _attribute_number(field, "field:referencePressure", positive=True)
            _require_fields(stage, field, "field:temperatureField", _THERMAL)


_INFLOW_KINDS = ("prescribed_normal_inlet_speed", "fan_inlet", "inlet_outlet")


def inlet_outlet_static_pressure(pressure, density, velocity, *, entering,
                                 loss_coefficient=0, mean_speed=None):
    """Return static gauge pressure at a point on an inlet-outlet boundary."""
    if not isfinite(loss_coefficient) or loss_coefficient < 0:
        raise ValueError("requires a finite, nonnegative loss coefficient")
    if loss_coefficient:
        if not entering:
            raise ValueError("positive inflow loss requires inflow across the boundary")
        if mean_speed is None or not isfinite(mean_speed):
            raise ValueError("positive inflow loss requires a finite boundary mean speed")
    if not entering:
        return pressure
    head = sum(component**2 for component in velocity)
    if loss_coefficient:
        head += loss_coefficient * mean_speed**2
    return pressure - density * head / 2


_DISTRIBUTED_FLOW = ("prescribed_volume_flow_rate", "fan_outlet")
_OUTLET_KINDS = ("prescribed_normal_outlet_speed", *_DISTRIBUTED_FLOW)


def _admits_prescribed_inflow(prim, kind):
    rate = _value(prim, "boundary:volumeFlowRate")
    return kind == "prescribed_volume_flow_rate" and rate is not None and rate < 0


def _validate_fan_rows(rows):
    if rows is None or len(rows) < 2:
        raise ValueError("requires at least two fan pressure-flow rows")
    if any(not all(map(isfinite, row)) or min(row) < 0 for row in rows):
        raise ValueError("requires finite nonnegative flow and pressure rise")
    if any(q1 <= q0 or p1 > p0 for (q0, p0), (q1, p1) in pairwise(rows)):
        raise ValueError("requires strictly increasing flow and nonincreasing pressure rise")


def fan_outlet_static_pressure(rows, flow, pressure=0):
    """Return face-average static pressure with linear fan interpolation."""
    _validate_fan_rows(rows)
    if not rows[0][0] <= flow <= rows[-1][0]:
        raise ValueError("flow is outside the fan pressure-flow table")
    for (q0, p0), (q1, p1) in pairwise(rows):
        if flow <= q1:
            return pressure - (p0 + (p1 - p0) * (flow - q0) / (q1 - q0))


def _validate_outlet(stage, prim):
    kind = _value(prim, "boundary:kind")
    speed = "boundary:outletNormalSpeed"
    distribution = "boundary:flowDistribution"
    if kind == "prescribed_normal_outlet_speed":
        _attribute_number(prim, speed, positive=True)
    elif _value(prim, speed) is not None:
        _fail(prim, speed, "requires prescribed_normal_outlet_speed")
    if _value(prim, distribution) is not None:
        if kind not in (*_DISTRIBUTED_FLOW, "internal_fan"):
            _fail(prim, distribution, "requires prescribed_volume_flow_rate, fan_outlet or internal_fan")
        _token(prim, distribution, ("uniform_normal_speed",))
    if kind not in _OUTLET_KINDS:
        return
    _require_fields(stage, prim, "boundary:field", _FLUID)
    if kind == "prescribed_volume_flow_rate":
        rate = "boundary:volumeFlowRate"
        if _attribute_number(prim, rate) == 0:
            _fail(prim, rate, "requires nonzero flow")
    if kind == "fan_outlet":
        table = "boundary:fanPressureFlowTable"
        try:
            _validate_fan_rows(_value(prim, table))
        except ValueError as error:
            _fail(prim, table, str(error))
        _token(prim, "boundary:pressureFlowInterpolation", ("linear", "spline"))
        if _value(prim, "boundary:pressure") is not None:
            _attribute_number(prim, "boundary:pressure")
    if _targets(prim, "boundary:inflowPhase") and not _admits_prescribed_inflow(prim, kind):
        _fail(prim, "boundary:inflowPhase", "requires a boundary that can admit flow")


def internal_fan_return_pressure(rows, flow, suction_pressure):
    """Return the mean static pressure on the return faces for a linear fan table."""
    return suction_pressure - fan_outlet_static_pressure(rows, flow)


def internal_fan_return_value(areas, speeds, values):
    """Compute the suction flow-weighted mean applied uniformly on the return faces."""
    samples = tuple(zip(areas, speeds, values, strict=True))
    if any(not all(map(isfinite, row)) or row[0] <= 0 or row[1] < 0 for row in samples):
        raise ValueError("requires positive areas, nonnegative speeds and finite samples")
    flow = sum(area * speed for area, speed, _ in samples)
    if not isfinite(flow) or flow <= 0:
        raise ValueError("requires positive finite suction flow")
    return sum(area * speed / flow * value for area, speed, value in samples)


def internal_fan_uniform_transfer(flow, suction_areas, return_areas, suction_values):
    """Return the outward normal speeds on each side and the uniform return value."""
    suction_areas, return_areas = tuple(suction_areas), tuple(return_areas)
    if (not suction_areas or not return_areas or not isfinite(flow) or flow <= 0
            or any(not isfinite(a) or a <= 0 for a in (*suction_areas, *return_areas))):
        raise ValueError("requires positive flow and positive areas on both sides")
    suction_speed = flow / sum(suction_areas)
    return_speed = -flow / sum(return_areas)
    value = internal_fan_return_value(suction_areas, (suction_speed,) * len(suction_areas),
                                      suction_values)
    return suction_speed, return_speed, value


def _validate_internal_fan(stage, prim, prims, defaults):
    fields = _require_fields(stage, prim, "boundary:field", _FLUID)
    if any(material and _value(material, "material:densityModel") == "ideal_gas"
           for field in fields for _, material in _region_materials(stage, field, prims)):
        _fail(prim, "boundary:field", "internal_fan requires incompressible flow")
    if prim.GetPath() in defaults:
        _fail(prim, "boundary:supports", "internal_fan requires explicit supports")
    suction = _boundary_supports(stage, prim, fields, defaults)
    partner = "boundary:pairedSupport"
    returns = _boundary_supports(stage, prim, fields, defaults, relationship=partner)
    if set(suction).intersection(returns):
        _fail(prim, partner, "suction and return supports must be disjoint")
    rate, table = "boundary:volumeFlowRate", "boundary:fanPressureFlowTable"
    interpolation = "boundary:pressureFlowInterpolation"
    rows = _value(prim, table)
    if (rows is None) == (_value(prim, rate) is None):
        _fail(prim, table, f"requires exactly one of {rate} or {table}")
    if rows is None:
        _attribute_number(prim, rate, positive=True)
        if _value(prim, interpolation) is not None:
            _fail(prim, interpolation, f"requires {table}")
    else:
        try:
            _validate_fan_rows(rows)
        except ValueError as error:
            _fail(prim, table, str(error))
        _token(prim, interpolation, ("linear", "spline"))


def _validate_inflow_state(stage, prim):
    kind = _value(prim, "boundary:kind")
    pressure = "boundary:pressure"
    loss = "boundary:inflowLossCoefficient"
    if _value(prim, loss) is not None:
        if kind != "inlet_outlet":
            _fail(prim, loss, "requires inlet_outlet")
        _attribute_number(prim, loss, nonnegative=True)
    temperature = "boundary:inflowTemperature"
    intensity = "boundary:inletTurbulenceIntensity"
    scales = ("boundary:inletTurbulenceMixingLength", "boundary:inletTurbulentViscosityRatio")
    present = [name for name in (temperature, intensity, *scales) if _value(prim, name) is not None]
    if kind != "inlet_outlet" and not present:
        return
    fields = _require_fields(stage, prim, "boundary:field", _FLUID)
    if kind not in _INFLOW_KINDS and not _admits_prescribed_inflow(prim, kind):
        _fail(prim, present[0], "requires a boundary that can admit flow")
    if kind == "inlet_outlet" and _value(prim, pressure) is not None:
        _attribute_number(prim, pressure)
    for name in present:
        _attribute_number(prim, name, positive=True)
    if set(present).intersection((intensity, *scales)):
        if any(_value(field, "field:flowRegime") != "turbulent" for field in fields):
            _fail(prim, intensity, "requires turbulent fields")
        if intensity not in present or sum(name in present for name in scales) != 1:
            _fail(prim, intensity, "requires intensity and exactly one turbulence length or viscosity ratio")


def contact_angle_for_phase(angle, phase_index):
    """Convert a first-phase contact angle to the requested phase side."""
    if phase_index not in (0, 1) or not 0 <= angle <= pi:
        raise ValueError("requires a two-phase index and contact angle in [0, pi]")
    return angle if phase_index == 0 else pi - angle


def _validate_phases(stage, prim):
    model, phases, tension = "field:multiphaseModel", "field:phases", "field:surfaceTension"
    materials = _targets(prim, phases)
    if _value(prim, model) is not None or materials or _value(prim, tension) is not None:
        _token(prim, model, ("volume_of_fluid",))
        if _value(prim, "field:formulation") not in _FLUID:
            _fail(prim, model, "requires a fluid field")
        if len(materials) != 2 or any(not (material := _prim(stage, path)) or not material.HasAPI("MaterialAPI")
                                      for path in materials):
            _fail(prim, phases, "requires two ordered material targets")
        _attribute_number(prim, tension, nonnegative=True)
    angle = _value(prim, "boundary:contactAngle")
    for rel, field_rel in (("boundary:inflowPhase", "boundary:field"), ("initial:phase", "initial:field")):
        targets = _targets(prim, rel)
        if not targets and (angle is None or rel == "initial:phase"):
            continue
        fields = _require_fields(stage, prim, field_rel, _FLUID)
        if targets and (len(targets) != 1 or any(targets[0] not in _targets(field, phases) for field in fields)):
            _fail(prim, rel, "requires one phase of each linked field")
        if rel == "initial:phase" and (not prim.HasAPI("InitialConditionAPI") or not _targets(prim, "initial:regions")):
            _fail(prim, rel, "requires InitialConditionAPI with initial:regions")
        if rel == "boundary:inflowPhase" and angle is not None:
            if not 0 <= _attribute_number(prim, "boundary:contactAngle") <= pi:
                _fail(prim, "boundary:contactAngle", "must be in [0, pi]")
            if any(_value(field, tension) in (None, 0) for field in fields):
                _fail(prim, "boundary:contactAngle", "requires positive surface tension")


def wall_function_u_plus(y_plus, log_constant, karman_constant, *, blending_exponent=None):
    """Evaluate the viscous or logarithmic branch at a first-layer point."""
    if (not all(map(isfinite, (y_plus, log_constant, karman_constant)))
            or y_plus < 0 or min(log_constant, karman_constant) <= 0):
        raise ValueError("requires nonnegative y+ and positive finite wall constants")
    if blending_exponent is not None:
        if not isfinite(blending_exponent) or blending_exponent <= 0 or log_constant <= 1:
            raise ValueError("power mean requires a positive finite exponent and wall log constant > 1")
        if y_plus < 1:
            return y_plus
        log_velocity = (log(log_constant) + log(y_plus)) / karman_constant
        lower, upper = sorted((y_plus, log_velocity))
        return lower * (1 + (lower / upper)**blending_exponent)**(-1 / blending_exponent)
    if y_plus <= 5:
        return y_plus
    if y_plus >= 30:
        return (log(log_constant) + log(y_plus)) / karman_constant
    raise ValueError("wall function is undefined between y+ of 5 and 30")


def jayatilleke_shift(prandtl, turbulent_prandtl):
    """Return the additive thermal logarithmic-law shift."""
    if not all(isfinite(value) and value > 0 for value in (prandtl, turbulent_prandtl)):
        raise ValueError("requires positive finite Prandtl numbers")
    ratio = prandtl / turbulent_prandtl
    return 9.24 * (ratio**.75 - 1) * (1 + .28 * exp(-.007 * ratio))


def thermal_wall_t_plus(y_plus, prandtl, turbulent_prandtl, log_constant, karman_constant, *, blending=None):
    """Return T+ for the thermal wall treatment at the first interior point."""
    shift = jayatilleke_shift(prandtl, turbulent_prandtl)
    if (not isfinite(y_plus) or y_plus < 0
            or not all(isfinite(value) and value > 0 for value in (log_constant, karman_constant))):
        raise ValueError("requires nonnegative y+ and positive finite wall constants")
    if blending not in (None, "kader"):
        raise ValueError("unsupported thermal wall blend")
    if y_plus == 0:
        return 0
    viscous = prandtl * y_plus
    blend_parameter = .01 * viscous**4 / (1 + 5 * prandtl**3 * y_plus)
    viscous_weight = exp(-blend_parameter)
    log_weight = exp(-1 / blend_parameter) if blend_parameter else 0
    if blending is None and viscous_weight > .99:
        return viscous
    logarithmic = turbulent_prandtl * ((log(log_constant) + log(y_plus)) / karman_constant + shift)
    if blending == "kader":
        return viscous_weight * viscous + log_weight * logarithmic
    if log_weight > .99:
        return logarithmic
    raise ValueError("thermal wall transition requires a blending rule")


def thermal_wall_heat_flux(wall_temperature, first_temperature, distance, kinetic_energy, density,
                           heat_capacity, viscosity, prandtl, turbulent_prandtl, log_constant,
                           karman_constant, *, blending=None):
    """Return wall-to-fluid heat flux using the first-point turbulent kinetic energy."""
    if not all(isfinite(value) and value > 0 for value in
               (distance, density, heat_capacity, viscosity, prandtl)):
        raise ValueError("requires positive finite distance and fluid properties")
    if not isfinite(kinetic_energy) or kinetic_energy < 0:
        raise ValueError("requires nonnegative finite turbulent kinetic energy")
    temperature_difference = wall_temperature - first_temperature
    if kinetic_energy == 0:
        return density * heat_capacity * (viscosity / prandtl) * temperature_difference / distance
    friction_velocity = .09**.25 * sqrt(kinetic_energy)
    y_plus = distance * friction_velocity / viscosity
    t_plus = thermal_wall_t_plus(y_plus, prandtl, turbulent_prandtl, log_constant, karman_constant,
                                 blending=blending)
    if t_plus <= 0:
        raise ValueError("requires positive T+ at the first interior point")
    return density * heat_capacity * friction_velocity * temperature_difference / t_plus


def _validate_wall_blending(stage, prim):
    blend, exponent = "field:wallBlending", "field:wallBlendingExponent"
    if _value(prim, blend) is not None:
        if (_value(prim, "field:wallTreatment") != "two_layer_wolfshtein_wall_function"
                or _value(prim, "field:formulation") not in _FLUID):
            _fail(prim, blend, "requires a two_layer_wolfshtein_wall_function fluid field")
        _token(prim, blend, ("power_mean",))
        _attribute_number(prim, exponent, positive=True)
    elif _value(prim, exponent) is not None:
        _fail(prim, exponent, "requires field:wallBlending")

    treatment, blend = "field:thermalWallTreatment", "field:thermalWallBlending"
    if _value(prim, treatment) is not None:
        if _value(prim, "field:formulation") not in _THERMAL:
            _fail(prim, treatment, "requires a thermal field")
        _token(prim, treatment, ("jayatilleke_wall_function",))
        _require_fields(stage, prim, "field:advectingField", _FLUID)
        if len(_targets(prim, "field:advectingField")) != 1:
            _fail(prim, "field:advectingField", "requires exactly one fluid field")
    if _value(prim, blend) is not None:
        if _value(prim, treatment) is None:
            _fail(prim, blend, "requires field:thermalWallTreatment")
        _token(prim, blend, ("kader",))


def _validate_wall_constants(prim):
    for name in ("field:wallLogConstant", "field:wallKarmanConstant"):
        if _value(prim, name) is not None:
            if (_value(prim, "field:wallTreatment") != "two_layer_wolfshtein_wall_function"
                    or _value(prim, "field:formulation") not in _FLUID):
                _fail(prim, name, "requires a two_layer_wolfshtein_wall_function fluid field")
            _attribute_number(prim, name, positive=True)


def validate_flow_laws(stage):
    """Validate optional wall, potential-flow and buoyancy records."""
    require_schema_registration()
    prims = list(stage.Traverse())
    from .usd_io import _stage_version

    version = _stage_version(stage, optional=True)
    defaults = _defaults(prims)
    for prim in prims:
        if version is None or version >= (1, 1, 0):
            _validate_wall_constants(prim)
            _validate_wall_blending(stage, prim)
            _validate_outlet(stage, prim)
            if _value(prim, "boundary:kind") == "internal_fan":
                _validate_internal_fan(stage, prim, prims, defaults)
            if _value(prim, "field:defaultBoundary") == "internal_fan":
                _fail(prim, "field:defaultBoundary", "internal_fan requires explicit supports")
            _validate_inflow_state(stage, prim)
            _validate_phases(stage, prim)
        _validate_flow_boundary(stage, prim, defaults, version)
        _validate_buoyancy(stage, prim, prims)
        if _value(prim, "field:referencePressure") is not None:
            if _value(prim, "field:formulation") not in _FLUID:
                _fail(prim, "field:referencePressure", "requires a flow field")
            _attribute_number(prim, "field:referencePressure", positive=True)
    if version is None or version >= (1, 1, 0):
        from .rotating_frames import validate_rotating_frames

        validate_rotating_frames(stage, prims)
    _validate_ideal_gas(stage, prims)



def steady_scalar_transport(x, length, c0, cL, peclet):
    """Evaluate the steady 1-D profile specified by its signed Peclet number."""
    if (not all(map(isfinite, (x, length, c0, cL, peclet))) or length <= 0
            or not 0 <= x <= length):
        raise ValueError("requires finite inputs and a position within a positive length")
    fraction = x / length
    if peclet == 0:
        weight = fraction
    elif peclet > 0:
        # Scale numerator and denominator by exp(-Pe) to avoid overflow.
        weight = exp(-peclet * (1 - fraction)) * expm1(-peclet * fraction) / expm1(-peclet)
    else:
        weight = expm1(peclet * fraction) / expm1(peclet)
    return c0 + (cL - c0) * weight


def porous_pressure_gradient(linear, quadratic, velocity):
    """Return the momentum sink for superficial velocity in Pa/m."""
    if (not _vector(velocity) or not all(map(isfinite, (linear, quadratic)))
            or min(linear, quadratic) < 0 or linear == quadratic == 0):
        raise ValueError("requires a finite velocity and nonnegative, nonzero resistance data")
    resistance = linear + quadratic * hypot(*velocity)
    return tuple(-resistance * component for component in velocity)


def _validate_porous_region(stage, region):
    linear, quadratic = "porous:linearResistance", "porous:quadraticResistance"
    porosity, solid = "porous:porosity", "porous:solidMaterial"
    paths = _targets(region, solid)
    if not paths and all(_value(region, name) is None for name in (linear, quadratic, porosity)):
        return
    c1 = _attribute_number(region, linear, nonnegative=True)
    c2 = _attribute_number(region, quadratic, nonnegative=True)
    if c1 == c2 == 0:
        _fail(region, linear, "at least one resistance must be positive")
    if _value(region, porosity) is not None and _attribute_number(region, porosity, positive=True) > 1:
        _fail(region, porosity, "must be at most one")
    if paths and (len(paths) != 1 or not (material := _prim(stage, paths[0]))
                  or not material.HasAPI("MaterialAPI")):
        _fail(region, solid, "requires one material target")


def _validate_age(field, studies):
    path = field.GetPath()
    applicable = [study for study in studies if not _targets(study, "study:fields")
                  or path in _targets(study, "study:fields")]
    if any(_value(study, "study:kind") == "transient" for study in applicable):
        _fail(field, "field:scalarQuantity", "age requires steady transport")


def inflow_scalar_flux(normal_velocity, scalar, inflow_value):
    """Return outward total scalar flux using outward normal velocity."""
    return normal_velocity * (inflow_value if normal_velocity < 0 else scalar)


_FLOW_OPENINGS = (*_INFLOW_KINDS, *_OUTLET_KINDS, "outlet")


def _validate_thermal_boundary(stage, boundary, boundaries, defaults):
    kind = _value(boundary, "boundary:kind")
    if kind not in ("insulation", "no_diffusion"):
        return
    owners = defaults.get(boundary.GetPath(), [])
    fields = [_prim(stage, path) for path in _targets(boundary, "boundary:field")] or owners
    if kind == "no_diffusion":
        if not fields or any(_value(field, "field:formulation") not in (*_THERMAL, *_PASSIVE_SCALAR)
                             for field in fields):
            _fail(boundary, "boundary:kind", "no_diffusion requires thermal or passive_scalar fields")
        if owners:
            _boundary_supports(stage, boundary, fields, defaults)
        return
    for field in fields:
        if _value(field, "field:formulation") in _THERMAL:
            _reject_insulated_openings(field, boundary, boundaries, default=bool(owners))


def _fail_insulated_opening(boundary, field):
    name = "field:defaultBoundary" if boundary == field else "boundary:kind"
    _fail(boundary, name, "insulation on a flow opening requires no_diffusion instead; "
          "a heat condition for that opening must use the same support prim as the flow condition")


def _only_within(field, flow_field):
    """whether the record states that the field lies wholly in the flow domain"""
    domains = [(set(_targets(field, name)), set(_targets(flow_field, name)))
               for name in ("field:bodies", "field:regions")]
    return any(own for own, _ in domains) and all(own <= flow for own, flow in domains)


def _reject_insulated_openings(field, boundary, boundaries, *, default):
    flow = _targets(field, "field:advectingField")
    if not flow:
        return
    stage = field.GetStage()
    flow_field = _prim(stage, flow[0])
    if default:
        for name in ("field:bodies", "field:regions"):
            domain = set(_targets(field, name))
            flow_domain = set(_targets(flow_field, name))
            if domain and (not flow_domain or not flow_domain <= domain):
                # The flow opening is not necessarily on the thermal exterior.
                return
    supports = {path for path in _targets(boundary, "boundary:supports")
                if stage.GetPrimAtPath(path)}
    studies = set(_targets(boundary, "boundary:studies"))
    if not default and _only_within(field, flow_field) and any(
            _value(_prim(stage, path), "boundary:kind") in _FLOW_OPENINGS
            for path in _targets(flow_field, "field:defaultBoundaryCondition")):
        # An outer face of the fluid without a flow condition of its own.
        if supports - {support for condition in boundaries
                       if flow[0] in _targets(condition, "boundary:field")
                       for support in _targets(condition, "boundary:supports")}:
            _fail(boundary, "boundary:kind", "insulation on a face without a flow condition; "
                  "use no_diffusion or provide a flow condition on that face")
    heated = {}
    if default:
        solved = {study.GetPath() for study in stage.Traverse() if study.HasAPI("StudyAPI")
                  and (not _targets(study, "study:fields")
                       or field.GetPath() in _targets(study, "study:fields"))}
        for condition in boundaries:
            if field.GetPath() in _targets(condition, "boundary:field"):
                for support in _targets(condition, "boundary:supports"):
                    heated.setdefault(support, set()).update(
                        _targets(condition, "boundary:studies") or solved or {None})
        for path in _targets(flow_field, "field:defaultBoundaryCondition"):
            if _value(_prim(stage, path), "boundary:kind") not in _FLOW_OPENINGS:
                continue
            flow_claimed, heat_claimed = (
                {support for condition in boundaries if owner in _targets(condition, "boundary:field")
                 for support in _targets(condition, "boundary:supports")}
                for owner in (flow[0], field.GetPath()))
            # Every face with a heat condition also has a flow condition, so
            # the faces left to the default opening have no heat condition.
            if heat_claimed <= flow_claimed:
                _fail_insulated_opening(boundary, field)
    for opening in boundaries:
        if (flow[0] not in _targets(opening, "boundary:field")
                or _value(opening, "boundary:kind") not in _FLOW_OPENINGS):
            continue
        opening_studies = set(_targets(opening, "boundary:studies"))
        if studies and opening_studies and studies.isdisjoint(opening_studies):
            continue
        opening_supports = {path for path in _targets(opening, "boundary:supports")
                            if stage.GetPrimAtPath(path)}
        if default:
            needed = opening_studies & solved or solved or {None}
            overlap = {path for path in opening_supports
                       if None not in heated.get(path, ()) and not needed <= heated.get(path, set())}
        else:
            overlap = opening_supports & supports
        if overlap:
            _fail_insulated_opening(boundary, field)


def validate_scalar_laws(stage):
    """Validate transported scalar fields, inputs and material diffusivity."""
    require_schema_registration()
    from .usd_io import _stage_version

    version = _stage_version(stage, optional=True)
    if version is not None and version < (1, 1, 0):
        return  # These laws and their requirements start with ModelIR 1.1.0.
    prims = list(stage.Traverse())
    defaults = _defaults(prims)
    studies = [prim for prim in prims if prim.HasAPI("StudyAPI")]
    formulation = _PASSIVE_SCALAR
    boundaries = [prim for prim in prims if prim.HasAPI("BoundaryConditionAPI")]
    if version is not None:
        for boundary in boundaries:
            _validate_thermal_boundary(stage, boundary, boundaries, defaults)
        for field in prims:
            if (_value(field, "field:formulation") in _THERMAL
                    and _value(field, "field:defaultBoundary") == "insulation"):
                _reject_insulated_openings(field, field, boundaries, default=True)
    for prim in prims:
        if prim.HasAPI("RegionAPI"):
            _validate_porous_region(stage, prim)
        field_formulation = _value(prim, "field:formulation")
        scalar = field_formulation == formulation[0]
        thermal = field_formulation in _THERMAL
        quantity, ambient, advecting, schmidt = (
            "field:scalarQuantity", "field:ambientScalarValue", "field:advectingField",
            "field:turbulentSchmidtNumber",
        )
        paths = _targets(prim, advecting)
        flow = None
        if paths and (scalar or thermal):
            if len(paths) != 1:
                _fail(prim, advecting, "requires at most one flow field")
            flow = _require_fields(stage, prim, advecting, _FLUID)[0]
        prandtl = "field:turbulentPrandtlNumber"
        if _value(prim, prandtl) is not None:
            if not thermal or not paths:
                _fail(prim, prandtl, "requires a thermal field with field:advectingField")
            _attribute_number(prim, prandtl, positive=True)
        if scalar:
            units = _token(prim, quantity, _SCALARS)
            if _value(prim, ambient) is not None:
                _scalar_value(prim, ambient, units)
            if _value(prim, schmidt) is not None:
                if _value(flow, "field:flowRegime") != "turbulent":
                    _fail(prim, schmidt, "requires a turbulent advecting field")
                _attribute_number(prim, schmidt, positive=True)
            if units == "age":
                _validate_age(prim, studies)
            for region, material in _region_materials(stage, prim, prims):
                if not material:
                    _fail(region, "region:material", "requires material with scalar diffusivity")
                _attribute_number(material, "material:scalarDiffusivity", nonnegative=True)
        elif (paths and not thermal) or any(
            _value(prim, name) is not None for name in (quantity, ambient, schmidt)
        ):
            _fail(prim, "field:formulation", f"requires {formulation[0]}")
        if _value(prim, "material:scalarDiffusivity") is not None:
            _attribute_number(prim, "material:scalarDiffusivity", nonnegative=True)
        scalar_boundaries = ("prescribed_scalar", "inflow_scalar")
        if _value(prim, "field:defaultBoundary") in scalar_boundaries:
            _fail(prim, "field:defaultBoundary", "requires a default boundary condition with values")
        kind = _value(prim, "boundary:kind")
        if kind in scalar_boundaries:
            fields = _require_fields(stage, prim, "boundary:field", formulation)
            _boundary_supports(stage, prim, fields, defaults)
            for field in fields:
                if kind == "inflow_scalar" and not _targets(field, advecting):
                    _fail(prim, "boundary:kind", "inflow_scalar requires field:advectingField")
                _scalar_value(prim, "boundary:scalarValue", _token(field, quantity, _SCALARS))
        elif _value(prim, "boundary:scalarValue") is not None:
            _fail(prim, "boundary:scalarValue", "requires boundary:kind prescribed_scalar or inflow_scalar")
        if _value(prim, "initial:scalarValue") is not None:
            fields = _require_fields(stage, prim, "initial:field", formulation)
            for field in fields:
                _scalar_value(prim, "initial:scalarValue", _token(field, quantity, _SCALARS))
        if _value(prim, "distributedSource:scalarSource") is not None:
            fields = _require_fields(stage, prim, "source:field", formulation)
            if any(_value(field, quantity) == "age" for field in fields):
                _fail(prim, "distributedSource:scalarSource", "age has an implicit unit source")
            _attribute_number(prim, "distributedSource:scalarSource")
