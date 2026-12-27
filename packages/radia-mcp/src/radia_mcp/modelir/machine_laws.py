"""Validation and closed-form reference laws for ModelIR machine records."""

from .registration import require_schema_registration

from bisect import bisect_right
from itertools import pairwise
from math import atan2, expm1, floor, hypot, isfinite, pi, remainder

from pxr import Gf

from .laws import _fail, _attribute_number, _prim, _targets, _token, _value, _vector

from .time_tables import evaluate_time_function as evaluate_time_function
from .time_tables import full_period_table


def _forbid(prim, names):
    for name in names:
        if _value(prim, name) is not None:
            _fail(prim, name, "forbidden for this law")


def _validate_time_function(prim, *, allow_empty=False):
    name = "function:kind"
    kind = _value(prim, name)
    table_fields = ("function:times", "function:multipliers", "function:period",
                    "function:interpolation", "function:extrapolation")
    trig_fields = ("function:frequency", "function:phase")
    abscissa = _value(prim, "function:abscissa")
    if abscissa is not None:
        _token(prim, "function:abscissa", ("time", "load_stage"))
    if abscissa == "load_stage":
        if kind not in (None, "table"):
            _fail(prim, name, "load_stage requires a table")
        _forbid(prim, ("function:period",))
        interpolation = _value(prim, "function:interpolation")
        if interpolation not in (None, "linear"):
            _fail(prim, "function:interpolation", "load_stage requires linear interpolation")
        allow_empty = False
    if allow_empty and kind is None and all(_value(prim, name) is None for name in table_fields + trig_fields):
        return
    if kind is not None:
        _token(prim, name, ("table", "cosine", "sine"))
    if kind in ("cosine", "sine"):
        _forbid(prim, table_fields)
        _attribute_number(prim, trig_fields[0], positive=True)
        if _value(prim, trig_fields[1]) is not None:
            _attribute_number(prim, trig_fields[1])
        return
    _forbid(prim, trig_fields)
    interpolation = _value(prim, "function:interpolation")
    if interpolation is not None:
        _token(prim, "function:interpolation", ("linear", "previous"))
    times, values = (_value(prim, name) for name in table_fields[:2])
    if not times or not all(map(isfinite, times)) or any(a >= b for a, b in pairwise(times)):
        _fail(prim, table_fields[0], "requires finite strictly increasing times")
    if abscissa == "load_stage" and times[0] < 0:
        _fail(prim, table_fields[0], "load_stage positions must start at zero or later")
    if values is None or len(values) != len(times) or not all(map(isfinite, values)):
        _fail(prim, table_fields[1], "requires one finite multiplier per time")
    if _value(prim, "function:period") is None:
        if _value(prim, "function:extrapolation") is not None:
            _token(prim, "function:extrapolation", ("constant",))
        return
    period = _attribute_number(prim, "function:period", positive=True)
    _forbid(prim, ("function:extrapolation",))
    span = times[-1] - times[0]
    full_period = full_period_table(times, period)
    if span > period and not full_period:
        _fail(prim, "function:period", "must cover the table span")
    if (interpolation != "previous" and full_period
            and abs(values[-1] - values[0]) > 1e-12 * max(map(abs, values))):
        _fail(prim, "function:multipliers", "full-period endpoints must agree")


def assembled_winding_resistance(drawn_resistance, series_count, parallel_count):
    """Convert drawn group resistance to the winding terminal resistance."""
    return drawn_resistance * series_count / parallel_count


def _winding_counts(prim):
    names = ("winding:seriesCount", "winding:parallelCount")
    series, parallel = (_value(prim, name) for name in names)
    if series is None and parallel is None:
        return None
    return tuple(int(_attribute_number(prim, name, positive=True)) for name in names)


def _validate_winding(prim):
    signs = _value(prim, "winding:signs")
    if signs is not None and (len(signs) != len(_targets(prim, "winding:sources"))
                              or any(sign not in (-1, 1) for sign in signs)):
        _fail(prim, "winding:signs", "requires one +1 or -1 per source")
    _winding_counts(prim)
    resistance = _value(prim, "winding:resistance")
    if resistance is not None:
        _attribute_number(prim, "winding:resistance", nonnegative=True)
    if resistance is not None or _value(prim, "winding:resistanceBasis") is not None:
        _token(prim, "winding:resistanceBasis", ("drawn_section", "assembled_winding"))


_DIODE = ("circuit:saturationCurrent", "circuit:idealityFactor", "circuit:junctionTemperature")
_SWITCH = ("circuit:switchTable", "circuit:switchAnglePeriod", "circuit:offResistance")


def diode_current(voltage, saturation_current, ideality_factor, junction_temperature):
    """Return the current entering the diode anode using exact SI constants."""
    return saturation_current * expm1(
        1.602176634e-19 * voltage / (ideality_factor * 1.380649e-23 * junction_temperature)
    )


def switch_state(angle, angles, states, period):
    """Evaluate a validated switch table on a periodically repeated angle axis."""
    cycle = floor(angle / period)
    if cycle * period > angle:
        cycle -= 1
    elif (cycle + 1) * period <= angle:
        cycle += 1
    origin = cycle * period
    # Compare against the shifted rows to avoid cancellation at repeated transitions.
    return states[bisect_right(angles, angle, key=lambda row: origin + row) - 1]


def _validate_circuit_options(stage, prim):
    branch = prim.HasAPI("CircuitBranchAPI")
    kind = _value(prim, "circuit:kind") if branch else None
    source_time = "circuit:sourceTimeEvaluation"
    if _value(prim, source_time) is not None:
        if not branch:
            _fail(prim, source_time, "requires CircuitBranchAPI")
        _token(prim, source_time, ("step_midpoint", "step_end", "step_mean"))
        for relation in ("circuit:voltage", "circuit:source", "circuit:timeFunction"):
            if len(_targets(prim, relation)) > 1:
                _fail(prim, source_time, f"{relation} allows at most one target")
        if _targets(prim, "circuit:voltage") and _targets(prim, "circuit:source"):
            _fail(prim, source_time, "requires one source description; circuit:voltage and circuit:source are both linked")
        if kind not in (None, "voltage_source", "current_source", "custom_source"):
            _fail(prim, source_time, "requires an independent source branch kind")
    for names, expected in ((_DIODE, "diode"), (_SWITCH, "switch")):
        if kind != expected:
            for name in names:
                if prim.HasProperty(name) and prim.GetProperty(name).IsAuthored():
                    _fail(prim, name, f"requires circuit:kind {expected}")
    if kind == "diode":
        for name in _DIODE:
            _attribute_number(prim, name, positive=True)
    if kind == "switch":
        name, period_name, resistance = _SWITCH
        targets = _targets(prim, name)
        table = _prim(stage, targets[0]) if len(targets) == 1 else None
        if not table or not table.HasAPI("PropertyTableAPI"):
            _fail(prim, name, "requires one PropertyTableAPI target")
        for property_name, token in (("independentQuantity", "rotor_angle"),
                                     ("independentUnit", "rad"), ("interpolation", "previous")):
            _token(table, f"table:{property_name}", (token,))
        angles = _value(table, "table:inputs")
        states = _value(table, "table:values")
        if (not angles or angles[0] != 0 or not all(map(isfinite, angles))
                or any(a >= b for a, b in pairwise(angles))):
            _fail(table, "table:inputs", "requires strictly increasing finite angles starting at zero")
        if states is None or len(states) != len(angles) or any(s not in (0, 1) for s in states):
            _fail(table, "table:values", "requires one zero or one per angle")
        if _attribute_number(prim, period_name, positive=True) <= angles[-1]:
            _fail(prim, period_name, "must exceed the last row angle")
        if _value(prim, resistance) is not None:
            _attribute_number(prim, resistance, positive=True)


def _validate_circuit(stage, prim):
    voltage, current = "circuit:voltageAmplitude", "circuit:currentAmplitude"
    amplitudes = [name for name in (voltage, current) if _value(prim, name) is not None]
    if amplitudes:
        name = amplitudes[0]
        if len(amplitudes) > 1 or any(_targets(prim, rel) for rel in ("circuit:voltage", "circuit:source")):
            _fail(prim, name, "requires exactly one source description")
        _attribute_number(prim, name)
        kind = _value(prim, "circuit:kind")
        forbidden = ("resistor", "inductor", "capacitor", "winding", "diode", "switch")
        if kind in forbidden or (kind, name) in (("voltage_source", current), ("current_source", voltage)):
            _fail(prim, name, "incompatible with circuit:kind")
    elif _targets(prim, "circuit:timeFunction"):
        _fail(prim, "circuit:timeFunction", "requires one source amplitude")
    time_targets = _targets(prim, "circuit:timeFunction")
    for relation in ("circuit:source", "circuit:voltage"):
        for target in _targets(prim, relation):
            linked = _prim(stage, target)
            if linked:
                laws = _targets(linked, "source:timeFunction")
                if len(laws) > 1 and _value(prim, "circuit:sourceTimeEvaluation") is not None:
                    _fail(prim, "circuit:sourceTimeEvaluation", f"{relation} links several source:timeFunction targets")
                time_targets.extend(laws)
    for target in time_targets:
        function = _prim(stage, target)
        if function and _value(function, "function:abscissa") == "load_stage":
            _fail(prim, "circuit:timeFunction", "load_stage is reserved for boundary time laws")
    if _value(prim, "circuit:capacitance") is not None:
        _attribute_number(prim, "circuit:capacitance", positive=True)
    if _value(prim, "circuit:initialVoltage") is not None:
        _attribute_number(prim, "circuit:initialVoltage")
    for name, api in (("circuit:timeFunction", "TimeFunctionAPI"), ("circuit:winding", "WindingAPI")):
        targets = _targets(prim, name)
        if targets and (len(targets) != 1 or not targets[0].IsPrimPath()
                        or not stage.GetPrimAtPath(targets[0])
                        or api not in stage.GetPrimAtPath(targets[0]).GetAppliedSchemas()):
            _fail(prim, name, f"requires one {api} prim")


_MU0 = 4 * pi * 1e-7


def lamination_response(sheet_flux_tangent, field_tangent, flux_normal, sheet_permeability, factor):
    """Return bulk tangential B and normal H for an absolute sheet permeability."""
    bulk_flux_tangent = factor * sheet_flux_tangent + (1 - factor) * _MU0 * field_tangent
    bulk_field_normal = (factor / sheet_permeability + (1 - factor) / _MU0) * flux_normal
    return bulk_flux_tangent, bulk_field_normal


def linear_lamination_response(field_tangent, flux_normal, relative_permeability, factor):
    """Return bulk tangential B and normal H for a linear sheet law."""
    sheet_permeability = _MU0 * relative_permeability
    return lamination_response(sheet_permeability * field_tangent, field_tangent,
                               flux_normal, sheet_permeability, factor)


def _validate_lamination(prim):
    factor = _value(prim, "region:laminationFactor")
    normal = _value(prim, "region:laminationNormal")
    if factor is not None and _attribute_number(prim, "region:laminationFactor", positive=True) > 1:
        _fail(prim, "region:laminationFactor", "cannot exceed one")
    if (normal is not None or (factor is not None and factor < 1)) and not _vector(normal, unit=True):
        _fail(prim, "region:laminationNormal", "requires a unit vector")


def _validate_rotor_angle(prim, space, frames):
    names = ("motor:rotorReferenceAxis", "motor:rotorAngleReferenceAxis", "motor:initialRotorAngle")
    rotor, stator, angle = (_value(prim, name) for name in names)
    if rotor is None and stator is None and angle is None:
        return
    for name, axis in zip(names, (rotor, stator)):
        if not _vector(axis, unit=True):
            _fail(prim, name, "requires a unit vector")
    _attribute_number(prim, names[2])
    rotating = set(_targets(prim, "motor:rotatingRegions"))
    axes = [axis for frame in frames if rotating.intersection(_targets(frame, "frame:regions"))
            if (axis := _value(frame, "frame:angularVelocity")) is not None and hypot(*axis) > 0]
    axis = _value(prim, "motor:rotationAxis") if _value(prim, "motor:motion") == "equation_of_motion" else (
        axes[0] if axes else _value(space, "space:planeNormal")
    )
    if not _vector(axis) or hypot(*axis) == 0:
        _fail(prim, names[2], "requires a rotation direction")
    direction = Gf.Vec3d(*axis) / hypot(*axis)
    rotor, stator = Gf.Vec3d(*rotor), Gf.Vec3d(*stator)
    rotor -= direction * Gf.Dot(direction, rotor)
    stator -= direction * Gf.Dot(direction, stator)
    if min(rotor.GetLength(), stator.GetLength()) <= 1e-12:
        _fail(prim, names[2], "reference axes must define directions around the rotation axis")
    drawn = atan2(Gf.Dot(direction, Gf.Cross(stator, rotor)), Gf.Dot(stator, rotor))
    if abs(remainder(angle - drawn, 2 * pi)) > 1e-6:
        _fail(prim, names[2], "does not match the drawn rotor angle")


def motor_load_torque(omega, *, table=None, coulomb_friction=0,
                      viscous_friction=0, quadratic_load=0, driving_torque=0):
    """Evaluate whole-machine resisting torque with an optional speed table."""
    if omega < 0 and (coulomb_friction or quadratic_load):
        raise ValueError("Coulomb friction and quadratic load are undefined at negative speed")
    tabulated = 0 if table is None else table(omega)
    if omega == 0:
        remaining = driving_torque - tabulated
        return tabulated + min(coulomb_friction, max(-coulomb_friction, remaining))
    return tabulated + coulomb_friction + viscous_friction * omega + quadratic_load * omega**2


def motor_angular_acceleration(omega, electromagnetic_torque, *, inertia,
                               load_inertia=0, sector_angle=None, **load):
    """Use modeled electromagnetic torque and whole-machine inertia and load."""
    sectors = 1 if sector_angle is None else 2 * pi / sector_angle
    driving = sectors * electromagnetic_torque
    return (driving - motor_load_torque(omega, driving_torque=driving, **load)) / (inertia + load_inertia)


def winding_backward_euler_voltage(previous_drawn_flux, drawn_flux, previous_current, current,
                                   dt, resistance, inductance, *, drawn_group_count=1,
                                   series_count=1, parallel_count=1):
    """Return the complete winding voltage from drawn linkage and terminal current."""
    if not isfinite(dt) or dt <= 0:
        raise ValueError("Winding step length must be finite and positive")
    if any(type(count) is not int or count <= 0
           for count in (drawn_group_count, series_count, parallel_count)):
        raise ValueError("Winding counts must be positive integers")
    flux_rate = (drawn_flux - previous_drawn_flux) / dt
    linkage_rate = flux_rate * (series_count / drawn_group_count)
    return linkage_rate + resistance * current + inductance * (current - previous_current) / dt


def motor_motion_step(omega, angle, electromagnetic_torque, dt, **dynamics):
    """Advance rotation using start torque and mean angular speed."""
    acceleration = motor_angular_acceleration(omega, electromagnetic_torque, **dynamics)
    next_omega = omega + dt * acceleration
    if (omega < 0 < next_omega) or (next_omega < 0 < omega):
        raise ValueError("motor:motionIntegration does not define a sign change in angular speed")
    return next_omega, angle + dt * (omega + next_omega) / 2


def _validate_motor_motion(stage, prim, frames):
    motion = _value(prim, "motor:motion")
    if motion is not None:
        _token(prim, "motor:motion", ("prescribed", "equation_of_motion"))
    coefficients = ("motor:loadInertia", "motor:coulombFriction",
                    "motor:viscousFriction", "motor:quadraticLoad")
    integration = "motor:motionIntegration"
    if _value(prim, integration) is not None:
        _token(prim, integration, ("start_torque_mean_speed",))
    dynamics = ("motor:inertia", "motor:initialAngularVelocity", *coefficients, integration)
    torque = _targets(prim, "motor:loadTorque")
    moving = _targets(prim, "motor:movingRegions")
    velocity = _value(prim, "motor:translationVelocity")
    if moving or velocity is not None:
        if not moving or not _vector(velocity) or hypot(*velocity) == 0:
            _fail(prim, "motor:translationVelocity", "requires moving regions and a nonzero finite velocity")
        _forbid(prim, (*dynamics, "motor:motion", "motor:rotationAxis", "motor:slidingRadii"))
        if torque or _targets(prim, "motor:rotatingRegions"):
            _fail(prim, "motor:movingRegions", "translation forbids rotating regions and load torque")
        motion_regions = moving
    elif motion == "equation_of_motion":
        _attribute_number(prim, "motor:inertia", positive=True)
        _attribute_number(prim, "motor:initialAngularVelocity")
        if not _vector(_value(prim, "motor:rotationAxis"), unit=True):
            _fail(prim, "motor:rotationAxis", "requires a unit vector")
        for name in coefficients:
            if _value(prim, name) is not None:
                _attribute_number(prim, name, nonnegative=True)
        if torque:
            table = stage.GetPrimAtPath(torque[0]) if torque[0].IsPrimPath() else None
            if (len(torque) != 1 or not table or "PropertyTableAPI" not in table.GetAppliedSchemas()
                    or _value(table, "table:independentQuantity") != "angular_speed"
                    or _value(table, "table:independentUnit") != "rad/s"
                    or _value(table, "table:dependentUnit") != "N*m"):
                _fail(prim, "motor:loadTorque", "requires one angular_speed PropertyTableAPI from rad/s to N*m")
        motion_regions = _targets(prim, "motor:rotatingRegions")
    else:
        for name in dynamics:
            if _value(prim, name) is not None:
                _fail(prim, name, "requires motor:motion = equation_of_motion")
        if torque:
            _fail(prim, "motor:loadTorque", "requires motor:motion = equation_of_motion")
        return
    for frame in frames:
        if set(motion_regions).intersection(_targets(frame, "frame:regions")) and (
            _value(frame, "frame:angularVelocity") is not None
        ):
            _fail(frame, "frame:angularVelocity", "forbidden on regions with translation or equation of motion")


def _validate_motor(stage, prim, space, frames):
    if _value(prim, "motor:polePairCount") is not None:
        _attribute_number(prim, "motor:polePairCount", positive=True)
    sectors = 1
    if _value(prim, "motor:sectorAngle") is not None:
        ratio = 2 * pi / _attribute_number(prim, "motor:sectorAngle", positive=True)
        sectors = round(ratio) if isfinite(ratio) else 0
        if sectors < 1 or abs(ratio - sectors) > 1e-9 * sectors:
            _fail(prim, "motor:sectorAngle", "must tile a full revolution")
    elif any(_value(boundary, "boundary:kind") in ("periodic", "antiperiodic") for boundary in stage.Traverse()):
        sectors = None  # The number of copies is unknown.
    if _targets(prim, "motor:movingRegions"):
        sectors = None
    if _value(prim, "motor:sectorPeriodicity") is not None:
        _token(prim, "motor:sectorPeriodicity", ("periodic", "antiperiodic"))
    for path in _targets(prim, "motor:windings"):
        winding = stage.GetPrimAtPath(path)
        counts = _winding_counts(winding)
        drawn = _value(winding, "winding:drawnGroupCount")
        if None not in (counts, sectors) and (1 if drawn is None else drawn) * sectors != counts[0] * counts[1]:
            _fail(prim, "motor:windings", f"{path} drawn groups times sectors must match series times parallel")
    _validate_motor_motion(stage, prim, frames)
    _validate_rotor_angle(prim, space, frames)
    sides = _targets(prim, "motor:slidingBoundaries")
    if sides and len(sides) != 2:
        _fail(prim, "motor:slidingBoundaries", "requires moving and stationary sides in order")
    radii = _value(prim, "motor:slidingRadii")
    single = ("linear_interpolation", "matching_nodes")
    band = ("air_gap_element", "deformable_meshed_band")
    coupling = _value(prim, "motor:slidingCoupling")
    if coupling is not None:
        _token(prim, "motor:slidingCoupling", single + band)
    if radii is not None:
        inner, outer = radii
        if not all(isfinite(r) and r > 0 for r in radii) or outer < inner:
            _fail(prim, "motor:slidingRadii", "requires positive radii in inner-to-outer order")
        if (coupling in single and outer != inner) or (coupling in band and outer <= inner):
            _fail(prim, "motor:slidingRadii", "radii disagree with sliding coupling")


def _validate_conductor_group(stage, prim, space, used):
    regions = _targets(prim, "conductor:regions")
    if not regions:
        _fail(prim, "conductor:regions", "requires at least one drawn region")
    current = _token(prim, "conductor:netCurrent", ("zero", "unconstrained"))
    if current == "zero" and _value(space, "space:kind") != "planar":
        _fail(prim, "conductor:netCurrent", "zero is undefined outside planar two-dimensional models")
    joined = _targets(prim, "conductor:joinedAcross")
    if len(joined) > 1:
        _fail(prim, "conductor:joinedAcross", "allows at most one paired sector boundary")
    if joined:
        boundary = stage.GetPrimAtPath(joined[0])
        if (_value(boundary, "boundary:kind") not in ("periodic", "antiperiodic")
                or not _targets(boundary, "boundary:pairedSupport")):
            _fail(prim, "conductor:joinedAcross", "requires a paired sector boundary")
    for path in regions:
        region = stage.GetPrimAtPath(path) if path.IsPrimPath() else None
        if not region or "RegionAPI" not in region.GetAppliedSchemas() or (
            _value(region, "magnetic:solveInducedCurrent") is not True
        ):
            _fail(prim, "conductor:regions", f"{path} must enable induced current")
        if path in used:
            _fail(prim, "conductor:regions", f"{path} belongs to more than one group")
        used.add(path)


def _validate_amplitude_envelope(stage, source, studies):
    name = "source:amplitudeEnvelope"
    targets = _targets(source, name)
    if len(targets) != 1 or not source.HasAPI("SourceAPI"):
        _fail(source, name, "requires SourceAPI and one TimeFunctionAPI target")
    if _targets(source, "source:timeFunction"):
        _fail(source, name, "incompatible with source:timeFunction")
    table = stage.GetPrimAtPath(targets[0])
    if (not table or not table.HasAPI("TimeFunctionAPI")
            or _value(table, "function:kind") not in (None, "table")
            or _value(table, "function:abscissa") not in (None, "time")):
        _fail(source, name, "requires a time table")
    values = _value(table, "function:multipliers")
    if values is None or any(value < 0 for value in values):
        _fail(source, name, "requires nonnegative multipliers")
    fields = set(_targets(source, "source:field"))
    if (not fields or not all(stage.GetPrimAtPath(path).HasAPI("FieldAPI") for path in fields)
            or not any(not selected or fields.issubset(selected) for selected in studies)):
        _fail(source, name, "requires a frequency study for the source field")


def validate_machine_laws(stage):
    """Check ModelIR 1.1 machine descriptions."""
    require_schema_registration()
    from .exterior import validate_mesh_binding, validate_mesh_cell_region
    from .usd_io import _stage_version

    version = _stage_version(stage, optional=True)
    if version is not None and version < (1, 1, 0):
        return
    prims = list(stage.Traverse())
    space = next((prim for prim in prims if "ModelSpaceAPI" in prim.GetAppliedSchemas()), None)
    frames = [prim for prim in prims if "FrameMotionAPI" in prim.GetAppliedSchemas()]
    studies = [
        _targets(prim, "study:fields") for prim in prims
        if prim.HasAPI("StudyAPI") and _value(prim, "study:kind") == "frequency"
    ]
    used = set()
    for prim in prims:
        schemas = prim.GetAppliedSchemas()
        if "RegionAPI" in schemas and _value(prim, "region:generatedShape") == "mesh_cells":
            validate_mesh_cell_region(prim)
        elif "GeometryBindingAPI" in schemas:
            validate_mesh_binding(prim)
        if "RegionAPI" in schemas:
            _validate_lamination(prim)
        if "MotorAPI" in schemas:
            _validate_motor(stage, prim, space, frames)
        if "ConductorGroupAPI" in schemas:
            _validate_conductor_group(stage, prim, space, used)
        if "StudyAPI" in schemas and _value(prim, "magnetic:initialState") is not None:
            _token(prim, "magnetic:initialState", ("zero_field", "stationary_solution"))
        if "WindingAPI" in schemas:
            _validate_winding(prim)
            if _value(prim, "winding:drawnGroupCount") is not None:
                _attribute_number(prim, "winding:drawnGroupCount", positive=True)
        _validate_circuit_options(stage, prim)
        if "CircuitBranchAPI" in schemas:
            _validate_circuit(stage, prim)
        envelope = prim.GetRelationship("source:amplitudeEnvelope")
        if envelope and envelope.HasAuthoredTargets():
            _validate_amplitude_envelope(stage, prim, studies)
        if "TimeFunctionAPI" in schemas:
            _validate_time_function(prim, allow_empty=version is None)
        elif _value(prim, "function:interpolation") == "previous":
            _fail(prim, "function:interpolation", "previous requires TimeFunctionAPI")
        if _value(prim, "coil:phase") is not None and _targets(prim, "source:timeFunction"):
            _fail(prim, "coil:phase", "harmonic phase cannot be combined with a time function")
