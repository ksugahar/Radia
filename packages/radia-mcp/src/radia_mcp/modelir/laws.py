"""Validation and closed-form reference calculations for optional ModelIR laws."""

import re
from itertools import pairwise
from math import hypot, isfinite, pi

from .._shared.numbers import is_finite_real
from .materials import FORMULATIONS_BY_PHYSICS
from .registration import require_schema_registration


_PHASOR_AMPLITUDES = ("peak", "rms")


def _value(prim, name):
    attr = prim.GetAttribute(name) if prim else None
    return attr.Get() if attr and attr.HasAuthoredValueOpinion() else None


def _targets(prim, name):
    rel = prim.GetRelationship(name) if prim else None
    return rel.GetForwardedTargets() if rel else []


def _fail(prim, name, message):
    raise ValueError(f"{prim.GetPath()} {name}: {message}")


def _token(prim, name, choices):
    value = _value(prim, name)
    if value not in choices:
        _fail(prim, name, f"expected one of {', '.join(choices)}")
    return value


def _attribute_number(prim, name, *, positive=False, nonnegative=False):
    """Read one authored USD number; failures name the prim and attribute."""
    value = _value(prim, name)
    if not is_finite_real(value, positive=positive, nonnegative=nonnegative):
        requirement = " positive" if positive else " nonnegative" if nonnegative else ""
        _fail(prim, name, f"requires an authored finite{requirement} value")
    return value


def _check_rows(x_rows, y_rows, *, control_points=True):
    if x_rows is None or len(x_rows) < 2 or (control_points and len(x_rows) == 3):
        requirement = "two or at least four" if control_points else "at least two"
        raise ValueError(f"requires {requirement} abscissas")
    if not all(map(isfinite, x_rows)) or any(a >= b for a, b in pairwise(x_rows)):
        raise ValueError("abscissas must be finite and strictly increasing")
    if y_rows is None or len(y_rows) != len(x_rows) or not all(map(isfinite, y_rows)):
        raise ValueError("requires one finite ordinate per abscissa")


def evaluate_bspline_table(x_rows, y_rows, x):
    """Evaluate a clamped uniform cubic control-point curve at abscissa x."""
    _check_rows(x_rows, y_rows)
    return _evaluate_bspline(x_rows, y_rows, x)


def _evaluate_bspline(x_rows, y_rows, value, *, slope=False, lookup_by_y=False):
    from bisect import bisect_right

    lookup_rows = y_rows if lookup_by_y else x_rows
    if not isfinite(value) or not lookup_rows[0] <= value <= lookup_rows[-1]:
        raise ValueError(f"Got {value!r}; expected a finite value inside the table")
    n = len(x_rows)
    width = min(n, 4)
    if lookup_by_y and any(
        y_rows[i] == value == y_rows[i + width - 1] for i in range(n - width + 1)
    ):
        raise ValueError(f"Got B={value!r} on a constant spline part; expected a unique parameter")
    if n == 2:
        dx = x_rows[1] - x_rows[0]
        if slope:
            return (y_rows[1] - y_rows[0]) / dx
        t = (value - x_rows[0]) / dx
        return (1 - t) * y_rows[0] + t * y_rows[1]

    knots = [0.0] * 4 + [i / (n - 3) for i in range(1, n - 3)] + [1.0] * 4

    def coordinate(rows, u, degree, axis):
        span = min(len(rows) - 1, bisect_right(axis, u) - 1)
        values = list(rows[span - degree:span + 1])
        for level in range(1, degree + 1):
            for j in range(degree, level - 1, -1):
                i = span - degree + j
                t = (u - axis[i]) / (axis[i + degree + 1 - level] - axis[i])
                values[j] = (1 - t) * values[j - 1] + t * values[j]
        return values[degree]

    if value == lookup_rows[0]:
        u = 0.0
    elif value == lookup_rows[-1]:
        u = 1.0
    else:
        lower, upper = 0.0, 1.0
        for _ in range(60):
            u = (lower + upper) / 2
            if coordinate(lookup_rows, u, 3, knots) < value:
                lower = u
            else:
                upper = u
        u = (lower + upper) / 2
    if not slope:
        return coordinate(y_rows, u, 3, knots)

    def derivative(rows):
        controls = [3 * (b - a) / (knots[i + 4] - knots[i + 1])
                    for i, (a, b) in enumerate(pairwise(rows))]
        return coordinate(controls, u, 2, knots[1:-1])

    return derivative(y_rows) / derivative(x_rows)


def _vector(value, *, unit=False):
    return (value is not None and len(value) == 3 and all(map(isfinite, value))
            and (not unit or abs(hypot(*value) - 1) <= 1e-9))


def remanence_direction(point, origin, axis, coefficients):
    """Return the cylindrical remanence direction in model axes."""
    for name, item, unit in (("point", point, False), ("origin", origin, False),
                             ("axis", axis, True), ("coefficients", coefficients, True)):
        if not _vector(item, unit=unit):
            raise ValueError(f"{name}: invalid cylindrical vector")
    return _cylindrical_direction(_cylindrical_basis(point, origin, axis, axis_label="remanence"), coefficients)


def _cross(first, second):
    a, b, c = first
    x, y, z = second
    return b * z - c * y, c * x - a * z, a * y - b * x


def _cylindrical_basis(point, origin, axis, *, axis_label="cylindrical"):
    offset = tuple(x - o for x, o in zip(point, origin))
    axial = sum(a * r for a, r in zip(axis, offset))
    radial = tuple(r - axial * a for r, a in zip(offset, axis))
    radius = hypot(*radial)
    if radius == 0 or hypot(*_cross(offset, axis)) == 0:
        raise ValueError(f"point is on the {axis_label} axis")
    radial = tuple(r / radius for r in radial)
    return radial, _cross(axis, radial), axis


def _cylindrical_direction(basis, coefficients):
    return tuple(sum(c * v for c, v in zip(coefficients, column)) for column in zip(*basis))


def cylindrical_material_axes(point, origin, axis, x_components, z_components):
    """Return the local x, y and z axes expressed in model axes."""
    if not (_vector(point) and _vector(origin) and _vector(axis, unit=True)
            and _orthogonal_units(x_components, z_components)):
        raise ValueError("invalid cylindrical material axes")
    basis = _cylindrical_basis(point, origin, axis)
    x = _cylindrical_direction(basis, x_components)
    z = _cylindrical_direction(basis, z_components)
    return x, _cross(z, x), z


def read_nodal_axes(path, expected_sha256, expected_indices, columns):
    """Return axis rows in mesh-node order, checking coverage and unit lengths."""
    from .imported_state import read_imported_values

    components = {"z": 3, "z_x": 6}[columns]
    rows = read_imported_values(path, expected_sha256, expected_indices, components)
    for row in rows:
        for start in range(0, components, 3):
            if abs(hypot(*row[start:start + 3]) - 1) > 1e-6:
                raise ValueError(f"{path}: nodal axis must have unit length within 1e-6")
        if components == 6:
            x = tuple(component / hypot(*row[3:]) for component in row[3:])
            nodal_axes_frame(row[:3], x)
    return rows


def nodal_axes_frame(z, x=None):
    """Return the local x, y and z axes in global components."""
    length = hypot(*z)
    if length < 1e-6:
        raise ValueError("nodal z axis is degenerate")
    z = tuple(component / length for component in z)
    if x is None:
        index = min(range(3), key=lambda i: abs(z[i]))
        x = tuple(float(i == index) for i in range(3))
    y = _cross(z, x)
    length = hypot(*y)
    if length < 1e-6:
        raise ValueError("nodal z and x axes are parallel")
    y = tuple(component / length for component in y)
    return _cross(y, z), y, z


def element_mean_axes(rows):
    """Construct a frame from the arithmetic mean over all element nodes."""
    mean = tuple(sum(column) / len(rows) for column in zip(*rows))
    return nodal_axes_frame(mean[:3], mean[3:] or None)


def interpolate_nodal_tensor(rows, shape_values, tensor):
    """Interpolate the global components of a tensor rotated at each node."""
    result = [[0.0] * 3 for _ in range(3)]
    for row, weight in zip(rows, shape_values, strict=True):
        frame = nodal_axes_frame(row[:3], tuple(row[3:]) or None)
        for i in range(3):
            for j in range(3):
                result[i][j] += weight * sum(
                    frame[a][i] * tensor[a][b] * frame[b][j]
                    for a in range(3) for b in range(3)
                )
    return result


def _orthogonal_units(x, z):
    return (_vector(x, unit=True) and _vector(z, unit=True)
            and abs(sum(a * b for a, b in zip(x, z))) <= 1e-9)


def validate_spatial_material_axes(stage):
    require_schema_registration()
    from .usd_io import _stage_version

    version = _stage_version(stage, optional=True)
    if version is not None and version < (1, 1, 0):
        return set()

    prefix = "coordinateSystem:"
    law_name = prefix + "directionLaw"
    names = tuple(prefix + suffix for suffix in ("axis", "xAxisComponents", "zAxisComponents"))
    nodal_names = tuple(prefix + suffix for suffix in (
        "axisValues", "axisValuesSha256", "axisValuesMeshSha256", "axisColumns", "axisInterpolation",
    ))
    spatial = set()
    for prim in stage.Traverse():
        law = _value(prim, law_name)
        nodal_values = tuple(_value(prim, name) for name in nodal_names)
        axis, x, z = (_value(prim, name) for name in names)
        if law is None and all(value is None for value in (axis, x, z, *nodal_values)):
            continue
        if not prim.HasAPI("CoordinateSystemAPI"):
            _fail(prim, law_name, "requires CoordinateSystemAPI")
        if law is not None:
            _token(prim, law_name, ("uniform", "cylindrical_components", "nodal_axes"))
        if law == "nodal_axes":
            asset, digest, mesh_digest, _, _ = nodal_values
            if asset is None or not asset.path:
                _fail(prim, nodal_names[0], "requires an asset path")
            for name, value in zip(nodal_names[1:3], (digest, mesh_digest)):
                if not re.fullmatch("[0-9a-f]{64}", value or ""):
                    _fail(prim, name, "requires 64 lower-case hexadecimal digits")
            _token(prim, nodal_names[3], ("z", "z_x"))
            _token(prim, nodal_names[4], ("nodal_tensor", "element_mean"))
            for name in (*names, *(prefix + suffix for suffix in ("origin", "xAxis", "yAxis"))):
                if _value(prim, name) is not None:
                    _fail(prim, name, "incompatible with nodal_axes")
            spatial.add(prim.GetPath())
            continue
        for name, value in zip(nodal_names, nodal_values):
            if value is not None:
                _fail(prim, name, "requires nodal_axes")
        if law != "cylindrical_components":
            for name in names:
                if _value(prim, name) is not None:
                    _fail(prim, name, "requires cylindrical_components")
            continue
        if not _vector(_value(prim, prefix + "origin")) or not _vector(axis, unit=True):
            _fail(prim, law_name, "requires a finite origin and unit axis")
        if not _orthogonal_units(x, z):
            _fail(prim, law_name, "requires orthogonal unit x and z components")
        if any(_value(prim, prefix + name) is not None for name in ("xAxis", "yAxis")):
            _fail(prim, law_name, "forbids uniform axes")
        spatial.add(prim.GetPath())

    for prim in stage.Traverse() if spatial else ():
        for rel in prim.GetRelationships():
            if not spatial.intersection(rel.GetForwardedTargets()):
                continue
            if rel.GetName() != "region:coordinateSystem" or not prim.HasAPI("RegionAPI"):
                _fail(prim, rel.GetName(), "requires a constant coordinate frame")
            if len(rel.GetForwardedTargets()) != 1:
                _fail(prim, rel.GetName(), "requires one coordinate frame")
            if _value(prim, "region:generatedShape") not in (None, "mesh_cells"):
                _fail(prim, rel.GetName(), "generated geometry requires a constant frame")
            space = _model_space(prim)
            kind = _value(space, "space:kind")
            frame = stage.GetPrimAtPath(rel.GetForwardedTargets()[0])
            if _value(frame, law_name) == "nodal_axes":
                if kind in ("planar", "axisymmetric"):
                    _fail(prim, rel.GetName(), "nodal material axes require three-dimensional space")
                expected = _value(frame, nodal_names[2])
                supports = (stage.GetPrimAtPath(path) for path in _targets(prim, "region:supports"))
                for binding in (prim, *supports):
                    digest = _value(binding, "geometry:meshSha256")
                    if digest is not None and digest != expected:
                        _fail(binding, "geometry:meshSha256", "does not match axisValuesMeshSha256")
                continue
            if kind == "axisymmetric":
                _fail(prim, rel.GetName(), "cylindrical material axes are undefined in axisymmetric space")
            axis = _value(frame, names[0])
            if kind == "planar" and hypot(*_cross(axis, _plane_unit_normal(space))) > 1e-9:
                _fail(prim, rel.GetName(), "planar cylindrical material axes require an axis along the plane normal")
    return spatial


def validate_interpolation_and_magnets(stage):
    """Validate control-point rows, side extrapolation and cylindrical magnet metadata."""
    require_schema_registration()
    from .demagnetization import MODEL, validate_demagnetization
    from .pole_laws import validate_pole_words
    from .usd_io import _stage_version

    version = _stage_version(stage, optional=True)
    supports_poles = version is None or version >= (1, 1, 0)
    cylindrical = set()
    for prim in stage.Traverse():
        for prefix, x_name, y_name in (
            ("table", "table:inputs", "table:values"),
            ("bh", "bh:fieldStrengths", "bh:fluxDensities"),
        ):
            if _value(prim, prefix + ":interpolation") == "cubic_bspline_control_points":
                try:
                    _check_rows(_value(prim, x_name), _value(prim, y_name))
                except ValueError as error:
                    _fail(prim, f"{x_name}/{y_name}", str(error))
        for name in ("table:lowerExtrapolation", "table:upperExtrapolation"):
            if _value(prim, name) is not None:
                _token(prim, name, ("constant", "linear_last_two_rows", "reject"))
        law = _value(prim, "magnet:directionLaw")
        if supports_poles:
            validate_pole_words(prim, law)
        axis_laws = ("cylindrical_components", "polar_arc") if supports_poles else ("cylindrical_components",)
        if law is not None:
            _token(prim, "magnet:directionLaw", ("uniform", *axis_laws))
        for name, unit in (("magnet:directionAxisOrigin", False),
                           ("magnet:directionAxis", True), ("magnet:directionCoefficients", True)):
            value = _value(prim, name)
            required = law in axis_laws and (
                law != "polar_arc" or name != "magnet:directionCoefficients"
            )
            if required:
                if not _vector(value, unit=unit):
                    _fail(prim, name, "requires a finite unit vector" if unit else "requires a finite point")
            elif value is not None:
                _fail(prim, name, "incompatible with the authored magnet direction law")
        if supports_poles:
            validate_demagnetization(stage, prim)
        if law in axis_laws:
            if not supports_poles or _value(prim, MODEL) is None:
                _attribute_number(prim, "magnet:remanentFluxDensityNorm", nonnegative=True)
            if prim.HasAPI("CoordinateSystemAPI"):
                _fail(prim, "magnet:directionLaw", "cannot use a material coordinate system")
            cylindrical.add(prim.GetPath())
    for prim in stage.Traverse():
        if cylindrical.intersection(_targets(prim, "region:material")):
            if _targets(prim, "region:coordinateSystem") or prim.HasAPI("CoordinateSystemAPI"):
                _fail(prim, "region:coordinateSystem", "incompatible with cylindrical_components or polar_arc")


def hardening_modulus(E, Et):
    """Convert a uniaxial total-strain tangent to a plastic hardening modulus."""
    if not all(map(isfinite, (E, Et))) or not 0 <= Et < E:
        raise ValueError("requires finite E and Et with 0 <= Et < E")
    return Et / (1 - Et / E)


def uniaxial_stress(strain_path, E, sigma_y0, H):
    """Return the stress history for incremental uniaxial strain starting at zero."""
    if not all(map(isfinite, (E, sigma_y0, H))) or min(E, sigma_y0) <= 0 or H < 0:
        raise ValueError("requires positive finite E and sigma_y0 and nonnegative finite H")
    from math import copysign

    plastic_strain = accumulated = 0.0
    stresses = []
    for strain in strain_path:
        if not isfinite(strain):
            raise ValueError("strain_path must be finite")
        trial = E * (strain - plastic_strain)
        excess = abs(trial) - (sigma_y0 + H * accumulated)
        if excess > 0:
            increment = excess / (E + H)
            plastic_strain += copysign(increment, trial)
            accumulated += increment
        stresses.append(E * (strain - plastic_strain))
    return stresses


_RIGID_RESTRAINTS = {
    "fixed_displacement", "prescribed_normal_displacement", "prescribed_rotation",
    "symmetry", "periodic", "antiperiodic", "uniform_displacement", "spring_foundation", "remote_displacement",
}


_RELIEF_ACCELERATIONS = "study:inertiaReliefAccelerations"
_RIGID_ACCELERATIONS = tuple(f"{kind}_{axis}" for kind in ("translation", "rotation") for axis in "xyz")


def _validate_relief_accelerations(study, accelerations, fields):
    if (not accelerations or len(set(accelerations)) != len(accelerations)
            or not set(accelerations).issubset(_RIGID_ACCELERATIONS)):
        _fail(study, _RELIEF_ACCELERATIONS,
              f"got {accelerations!r}; expected a nonempty unique selection from {_RIGID_ACCELERATIONS}")
    for field in fields:
        space = _model_space(field)
        if not _value(space, "space:kind"):
            space = _model_space(study)
        kind = _value(space, "space:kind")
        if kind == "planar":
            normal = _plane_unit_normal(space)
            allowed = {f"translation_{axis}" for axis, value in zip("xyz", normal) if value == 0}
            allowed.update(f"rotation_{axis}" for axis, value in zip("xyz", normal) if abs(value) == 1)
        elif kind == "axisymmetric":
            direction = _value(space, "space:axisDirection")
            if direction is None:
                continue
            allowed = {f"translation_{axis}" for index, axis in enumerate("xyz")
                       if direction[index] != 0 and all(direction[j] == 0 for j in range(3) if j != index)}
        else:
            continue
        if not set(accelerations).issubset(allowed):
            _fail(study, _RELIEF_ACCELERATIONS,
                  f"got {accelerations!r} in {kind} space; expected a selection from {sorted(allowed)!r}")


def validate_structural(stage):
    """Validate plasticity and stationary inertia relief."""
    require_schema_registration()
    from .usd_io import _stage_version

    version = _stage_version(stage, optional=True)
    prims = list(stage.Traverse())
    for prim in prims:
        if _value(prim, "elastic:stiffnessTemperatureValues") is not None:
            for name in ("elastic:stiffnessTensor", "elastic:youngModulus", "elastic:poissonRatio"):
                if _value(prim, name) is not None:
                    _fail(prim, name, "incompatible with elastic:stiffnessTemperatureValues")
    temperature_stiffness = {
        path for table in prims if _value(table, "table:independentQuantity") == "temperature"
        for path in _targets(table, "table:dependentProperty")
        if path.name in ("elastic:youngModulus", "elastic:poissonRatio", "elastic:stiffnessTensor")
    }
    for prim in prims:
        if prim.HasAPI("PlasticMaterialAPI"):
            if version is None or version >= (1, 1, 0):
                from .plastic_laws import validate_hardening_tables

                if validate_hardening_tables(stage, prim):
                    continue
            _token(prim, "plastic:law", ("bilinear_isotropic",))
            _token(prim, "plastic:yieldFunction", ("von_mises",))
            _token(prim, "plastic:stressStrainMeasure", ("true", "engineering"))
            _attribute_number(prim, "plastic:initialYieldStress", positive=True)
            _attribute_number(prim, "plastic:isotropicHardeningModulus", nonnegative=True)
            _attribute_number(prim, "elastic:youngModulus", positive=True)
            _attribute_number(prim, "elastic:poissonRatio")
            for name in ("elastic:stiffnessTensor", "elastic:stiffnessTemperatures",
                         "elastic:stiffnessTemperatureValues", "elastic:stiffnessTemperatureInterpolation"):
                if _value(prim, name) is not None:
                    _fail(prim, name, "incompatible with bilinear_isotropic")
            for path in temperature_stiffness:
                if path.GetPrimPath() == prim.GetPath():
                    _fail(prim, path.name, "temperature dependence is incompatible with bilinear_isotropic")
        bodies = _targets(prim, "study:inertiaReliefBodies")
        acceleration_attr = prim.GetAttribute(_RELIEF_ACCELERATIONS)
        partial = bool(acceleration_attr and acceleration_attr.HasAuthoredValueOpinion())
        if not _value(prim, "study:inertiaRelief"):
            if partial:
                _fail(prim, _RELIEF_ACCELERATIONS, "got inertiaRelief disabled or absent; expected true")
            if bodies:
                _fail(prim, "study:inertiaReliefBodies", "requires enabled inertia relief")
            continue
        if _value(prim, "study:kind") != "stationary":
            _fail(prim, "study:inertiaRelief", "requires a stationary study")
        all_fields = _targets(prim, "study:fields")
        fields = [field for field in prims if _value(field, "field:formulation") in FORMULATIONS_BY_PHYSICS["elasticity"]
                  and (not all_fields or field.GetPath() in all_fields)]
        if not fields:
            _fail(prim, "study:inertiaRelief", "requires an elastic field")
        if partial:
            _validate_relief_accelerations(prim, _value(prim, _RELIEF_ACCELERATIONS), fields)
        supports_nodal_restraint = partial or version is None or version >= (1, 2, 0)
        nodal_restraint = (supports_nodal_restraint and _value(prim, "study:suppressRigidBodyMotion") is True
                           and "nodal_mean_zero" in (_value(prim, "study:rigidModeRestraints") or ()))
        for name in ("study:suppressRigidBodyMotion", "study:rigidModeRestraints"):
            if _value(prim, name) and not nodal_restraint:
                if partial:
                    _fail(prim, name, f"got {_value(prim, name)!r}; expected suppression with nodal_mean_zero")
                _fail(prim, name, "incompatible with inertia relief")
        field_paths = {field.GetPath() for field in fields}
        defaults = {path for field in fields for path in _targets(field, "field:defaultBoundaryCondition")}
        for field in fields:
            if _value(field, "field:defaultBoundary") in _RIGID_RESTRAINTS:
                _fail(field, "field:defaultBoundary", "restrains a rigid mode in an inertia relief field")
        for boundary in prims:
            if (boundary.GetPath() in defaults
                    or field_paths.intersection(_boundary_study_fields([prim], boundary).get(prim, ()))):
                if _value(boundary, "boundary:kind") in _RIGID_RESTRAINTS:
                    _fail(boundary, "boundary:kind", "restrains a rigid mode in an inertia relief field")
        field_bodies = {path for field in fields for path in _targets(field, "field:bodies")}
        if bodies and not set(bodies).issubset(field_bodies):
            _fail(prim, "study:inertiaReliefBodies", "targets must belong to the elastic field")
        for field in fields:
            selected = _targets(field, "field:regions")
            regions = [region for region in prims if region.HasAPI("RegionAPI")
                       and (not selected or region.GetPath() in selected)]
            if not regions:
                _fail(field, "field:regions", "inertia relief requires structural regions")
            for region in regions:
                binding = _targets(region, "region:material")
                material = stage.GetPrimAtPath(binding[0]) if len(binding) == 1 else None
                if not material:
                    _fail(region, "region:material", "inertia relief requires a material with density")
                _attribute_number(material, "material:density", positive=True)


def contact_areal_resistance(total_resistance, primary_area):
    """Convert a uniform total resistance to pointwise areal resistance."""
    if (not all(map(isfinite, (total_resistance, primary_area)))
            or min(total_resistance, primary_area) <= 0):
        raise ValueError("total resistance and primary area must be finite and positive")
    return total_resistance * primary_area


def contact_transfer(primary, secondary, resistance):
    """Return the signed pointwise flux for an areal resistance."""
    if not all(map(isfinite, (primary, secondary, resistance))) or resistance <= 0:
        raise ValueError("contact transfer requires finite side values and positive finite resistance")
    return (primary - secondary) / resistance


def validate_contact_resistance(stage):
    """Validate resistance bases, values and support pairs."""
    require_schema_registration()
    for prim in stage.Traverse():
        for channel in ("electric", "thermal"):
            prefix = f"contact:{channel}"
            basis_name = prefix + "ResistanceBasis"
            names = {"areal": prefix + "ArealResistance", "total_uniform": prefix + "TotalResistance"}
            if all(_value(prim, name) is None for name in (basis_name, *names.values())):
                continue
            basis = _token(prim, basis_name, tuple(names))
            _attribute_number(prim, names[basis], positive=True)
            other = names["total_uniform" if basis == "areal" else "areal"]
            if _value(prim, other) is not None:
                _fail(prim, other, "incompatible with the selected resistance basis")
            primary = _targets(prim, "contact:primarySupport")
            secondary = _targets(prim, "contact:secondarySupport")
            for name, paths in (("contact:primarySupport", primary),
                                ("contact:secondarySupport", secondary)):
                if not paths or any(not stage.GetPrimAtPath(path) for path in paths):
                    _fail(prim, name, "requires existing support targets")
            if set(primary).intersection(secondary):
                _fail(prim, "contact:secondarySupport", "must be disjoint from primary support")


def acoustic_pressure(peak, phase, omega_t):
    """Evaluate compression-positive instantaneous pressure."""
    from math import cos

    if not all(map(isfinite, (peak, phase, omega_t))) or peak < 0:
        raise ValueError("acoustic pressure requires finite inputs and nonnegative peak")
    return peak * cos(omega_t + phase)


def acoustic_impedance_response(resistance, reactance, velocity_peak):
    """Return exp(+i omega t) peak pressure and time-averaged outward power."""
    if not all(map(isfinite, (resistance, reactance, abs(velocity_peak)))):
        raise ValueError("acoustic impedance inputs must be finite")
    pressure = complex(resistance, reactance) * velocity_peak
    return pressure, 0.5 * (pressure * complex(velocity_peak).conjugate()).real


def electrode_current_density(law, exchange_density=None, slope=None, overpotential=None, *,
                              offset=None, resistance=None):
    """Evaluate one electrode branch, positive into the electrolyte."""
    if overpotential is None or not isfinite(overpotential):
        raise ValueError("overpotential must be finite")
    if law in ("linear_anodic", "linear_cathodic"):
        if exchange_density is not None or slope is not None:
            raise ValueError("linear kinetics forbids Tafel parameters")
        if (offset is None or resistance is None or not isfinite(offset)
                or not isfinite(resistance) or offset < 0 or resistance <= 0):
            raise ValueError("linear kinetics requires a nonnegative offset and positive resistance")
        sign = 1 if law == "linear_anodic" else -1
        magnitude = sign * overpotential
        if magnitude < offset:
            raise ValueError("overpotential is outside the linear branch")
        return sign * (magnitude - offset) / resistance
    if offset is not None or resistance is not None:
        raise ValueError("Tafel kinetics forbids linear parameters")
    from math import exp

    if (exchange_density is None or slope is None or not all(map(isfinite, (exchange_density, slope)))
            or min(exchange_density, slope) <= 0):
        raise ValueError("Tafel inputs must be finite with positive exchange density and slope")
    if law == "tafel_anodic":
        return exchange_density * exp(overpotential / slope)
    if law == "tafel_cathodic":
        return -exchange_density * exp(-overpotential / slope)
    raise ValueError("unknown electrode kinetics law")


def _boundary_study_fields(studies, boundary, *, default_fields=()):
    """Return the fields to which the condition applies in each study."""
    from .usd_io import _stage_version

    fields = set(_targets(boundary, "boundary:field") or default_fields)
    version = _stage_version(boundary.GetStage(), optional=True)
    selected = (set(_targets(boundary, "boundary:studies"))
                if version is None or version >= (1, 1, 0) else set())
    result = {}
    for study in studies:
        if selected and study.GetPath() not in selected:
            continue
        solved = _targets(study, "study:fields")
        active = fields.intersection(solved) if solved else fields
        if active:
            result[study] = active
    return result


def _validate_boundary_studies(stage):
    from .usd_io import _stage_version

    version = _stage_version(stage, optional=True)
    if version is not None and version < (1, 1, 0):
        return
    prims = list(stage.Traverse())
    defaults = {path for field in prims for path in _targets(field, "field:defaultBoundaryCondition")}
    name = "boundary:studies"
    for boundary in prims:
        rel = boundary.GetRelationship(name)
        if not rel or not rel.HasAuthoredTargets():
            continue
        if boundary.GetPath() in defaults:
            _fail(boundary, name, "a default boundary must omit this relationship")
        paths = _targets(boundary, name)
        studies = [_prim(stage, path) for path in paths]
        if not studies or len(set(paths)) != len(paths) or any(
            not study or not study.HasAPI("StudyAPI") for study in studies
        ):
            _fail(boundary, name, "requires distinct StudyAPI targets")
        if len(_boundary_study_fields(studies, boundary)) != len(studies):
            _fail(boundary, name, "each target must solve a field of the boundary")


def _validate_floating_conductors(stage):
    from .flow_laws import _boundary_supports, _defaults
    from .usd_io import _stage_version

    version = _stage_version(stage, optional=True)
    if version is not None and version < (1, 2, 0):
        return
    prims = list(stage.Traverse())
    defaults = _defaults(prims)
    kind = "floating_conductor"
    boundaries = [(prim, _value(prim, "boundary:kind")) for prim in prims
                  if prim.HasAPI("BoundaryConditionAPI")]
    studies = [prim for prim in prims if prim.HasAPI("StudyAPI")]
    formulations = FORMULATIONS_BY_PHYSICS["electrostatics"] + FORMULATIONS_BY_PHYSICS["piezoelectricity"]
    for prim, boundary_kind in boundaries:
        if boundary_kind != kind:
            continue
        fields = _require_fields(stage, prim, "boundary:field", formulations)
        if prim.GetPath() in defaults:
            _fail(prim, "boundary:kind", "floating conductor cannot be a default boundary")
        faces = _boundary_supports(stage, prim, fields, defaults)
        if any(face.HasAPI("RegionAPI") for face in faces):
            _fail(prim, "boundary:supports", "floating conductor requires a boundary support, not a region")
        supports = {face.GetPath() for face in faces}
        for name in ("boundary:electricPotential", "boundary:potentialTimeTable",
                     "boundary:current", "boundary:timeFunction",
                     "boundary:surfaceChargeDensity", "boundary:pointCharge"):
            prop = prim.GetProperty(name)
            if prop and prop.IsAuthored():
                _fail(prim, name, "floating conductor forbids prescribed potential, current or charge")
        active = _boundary_study_fields(studies, prim)

        def acts_together(other):
            if not studies:
                return bool(set(_targets(prim, "boundary:field")).intersection(_targets(other, "boundary:field")))
            applied = _boundary_study_fields(studies, other)
            return any(shared.intersection(applied.get(study, ())) for study, shared in active.items())

        if any(other != prim and other_kind in (kind, "prescribed_electric_potential")
               and acts_together(other) and supports.intersection(_targets(other, "boundary:supports"))
               for other, other_kind in boundaries):
            _fail(prim, "boundary:supports", "floating conductor has shared support")


def validate_boundary_laws(stage):
    """Validate prescribed acoustic pressure, complex impedance and electrode kinetics."""
    require_schema_registration()
    from .flow_laws import _boundary_supports, _defaults

    prims = list(stage.Traverse())
    studies = [prim for prim in prims if prim.HasAPI("StudyAPI")]
    pressure = ("boundary:acousticPressureAmplitude", "boundary:acousticPressurePhase")
    impedance = "boundary:specificAcousticImpedanceImaginary"
    law_name = "boundary:electrodeKineticsLaw"
    equilibrium = "boundary:electrodeEquilibriumPotential"
    tafel = ("boundary:electrodeExchangeCurrentDensity", "boundary:electrodeTafelSlope")
    linear = ("boundary:electrodeOverpotentialOffset", "boundary:electrodeArealResistance")
    surface_potential = "boundary:electrodeSurfacePotential"
    film = ("boundary:electrodeFilmModel", "boundary:electrodeFilmThickness")
    reversed_faces = "boundary:electrodeFilmReversedFaces"
    electrode = (surface_potential, *film, law_name, equilibrium, *tafel, *linear)
    defaults = _defaults(prims)
    for prim in prims:
        kind = _value(prim, "boundary:kind")
        for expected, names in (("prescribed_acoustic_pressure", pressure),
                                ("acoustic_impedance", (impedance,)),
                                ("electrode_kinetics", electrode)):
            if kind != expected:
                for name in names:
                    if _value(prim, name) is not None:
                        _fail(prim, name, f"requires boundary:kind {expected}")
        reversal = prim.GetRelationship(reversed_faces)
        has_reversal = reversal and reversal.HasAuthoredTargets()
        if has_reversal and kind != "electrode_kinetics":
            _fail(prim, reversed_faces, "requires boundary:kind electrode_kinetics")
        if _value(prim, impedance) is not None:
            _attribute_number(prim, impedance)
            _attribute_number(prim, "boundary:specificAcousticImpedance")
        if kind not in ("prescribed_acoustic_pressure", "electrode_kinetics"):
            continue
        fields = _targets(prim, "boundary:field")
        physics = "acoustics" if kind == "prescribed_acoustic_pressure" else "electric currents"
        formulations = FORMULATIONS_BY_PHYSICS[physics]
        if not fields or any(_value(stage.GetPrimAtPath(path), "field:formulation") not in formulations
                             for path in fields):
            _fail(prim, "boundary:field", f"requires {formulations[0]} field targets")
        if kind == "electrode_kinetics" and prim.GetPath() in defaults:
            _fail(prim, "boundary:kind", "electrode kinetics cannot be a default boundary")
        _boundary_supports(stage, prim, [_prim(stage, path) for path in fields], defaults,
                           flat_edges=kind == "prescribed_acoustic_pressure")
        if kind == "prescribed_acoustic_pressure":
            _attribute_number(prim, pressure[0], nonnegative=True)
            _attribute_number(prim, pressure[1])
            applicable = _boundary_study_fields(studies, prim)
            if not applicable:
                _fail(prim, "boundary:field", "requires a frequency study")
            for study in applicable:
                _token(study, "study:kind", ("frequency",))
                _token(study, "study:phasorAmplitude", _PHASOR_AMPLITUDES)
        else:
            law = _token(prim, law_name, ("tafel_anodic", "tafel_cathodic", "linear_anodic", "linear_cathodic"))
            is_tafel = law.startswith("tafel_")
            for name in linear if is_tafel else tafel:
                if _value(prim, name) is not None:
                    _fail(prim, name, "incompatible with the selected electrode law")
            if is_tafel:
                for name in tafel:
                    _attribute_number(prim, name, positive=True)
            else:
                _attribute_number(prim, linear[0], nonnegative=True)
                _attribute_number(prim, linear[1], positive=True)
            _attribute_number(prim, equilibrium)
            potential, current = "boundary:electricPotential", "boundary:current"
            has_potential = _value(prim, potential) is not None
            has_current = _value(prim, current) is not None
            if _value(prim, surface_potential) is not None:
                _token(prim, surface_potential, ("uniform_electrolyte",))
                if is_tafel:
                    _fail(prim, surface_potential, "requires a linear electrode law")
                if not has_current or has_potential:
                    _fail(prim, surface_potential, "requires boundary:current without boundary:electricPotential")
            if any(_value(prim, name) is not None for name in film) or has_reversal:
                from .electrode_film import validate_electrode_film

                validate_electrode_film(prim, fields, film, reversal if has_reversal else None)
            if has_potential == has_current:
                _fail(prim, f"{potential}/{current}", "requires exactly one excitation")
            if has_potential:
                _attribute_number(prim, potential)
            else:
                value = _attribute_number(prim, current)
                if value == 0 or (value > 0) != law.endswith("_anodic"):
                    _fail(prim, current, "current sign must match the Tafel branch")


def _validate_constant_options(stage):
    from pxr import Plug, Sdf, Usd
    from .names import _INTRODUCED_IN
    from .usd_io import _stage_version

    if (_stage_version(stage, optional=True) or (0, 0, 0)) < (1, 2, 0):
        return

    registry = Usd.SchemaRegistry()
    plugin = Plug.Registry().GetPluginWithName("modelirPhysics")
    modelir_apis = {info["schemaIdentifier"] for info in plugin.metadata["Types"].values()}
    for prim in stage.Traverse():
        sampled = [attr for attr in prim.GetAuthoredAttributes() if attr.GetNumTimeSamples()]
        if not sampled:
            continue
        definitions = [
            registry.FindAppliedAPIPrimDefinition(schema)
            for schema in prim.GetAppliedSchemas() if schema in modelir_apis
        ]
        for attribute in sampled:
            name = attribute.GetName()
            schema_token = any(
                (spec := definition.GetSchemaAttributeSpec(name)) is not None
                and spec.typeName == Sdf.ValueTypeNames.Token
                for definition in definitions
            )
            if name in _INTRODUCED_IN or schema_token:
                _fail(prim, name, "requires a constant USD value without time samples")


def validate_laws(stage):
    """Validate optional material laws and boundary descriptions in the stage."""
    require_schema_registration()
    _validate_constant_options(stage)
    validate_spatial_material_axes(stage)
    validate_interpolation_and_magnets(stage)
    from .load_configuration import validate_load_configuration

    validate_load_configuration(stage)
    from .finite_strain import validate_finite_strain

    validate_finite_strain(stage)
    validate_structural(stage)
    from .region_mechanics import validate_initial_strain, validate_sheets

    validate_initial_strain(stage)
    validate_sheets(stage)
    validate_contact_resistance(stage)
    from .mechanical_contact import validate_mechanical_contact

    validate_mechanical_contact(stage)
    _validate_boundary_studies(stage)
    validate_boundary_laws(stage)
    _validate_floating_conductors(stage)
    from .periodic_laws import validate_periodic_factors

    validate_periodic_factors(stage)
    from .field_geometry import validate_field_geometry

    validate_field_geometry(stage)
    _validate_total_heat(stage)
    _validate_electromagnetic_laws(stage)
    from .electric_laws import validate_electric_laws

    validate_electric_laws(stage)
    _validate_turbulence_bh_and_point_load(stage)
    from .flow_laws import validate_flow_laws, validate_scalar_laws

    validate_flow_laws(stage)
    validate_scalar_laws(stage)

    from .machine_laws import validate_machine_laws

    validate_machine_laws(stage)
    from .stage_laws import validate_stage_laws

    validate_stage_laws(stage)
    from .exterior import validate_generated_cylinders

    validate_generated_cylinders(stage)
    from .acoustic_laws import validate_acoustic_laws
    from .electromagnetic_wave_laws import validate_good_conductor_walls

    validate_acoustic_laws(stage)
    validate_good_conductor_walls(stage)
    from .solid_laws import validate_solid_laws

    validate_solid_laws(stage)
    from .coupling_laws import validate_coupling_laws

    validate_coupling_laws(stage)
    from .core_loss import validate_core_loss_tables

    validate_core_loss_tables(stage)
    from .initial_velocity import validate_initial_velocity_tables

    validate_initial_velocity_tables(stage)
    _validate_film_laws(stage)
    from .thermal_laws import validate_thermal_laws

    validate_thermal_laws(stage)
    _validate_floating_temperature(stage)
    from .expansion_laws import validate_expansion_tables

    validate_expansion_tables(stage)
    from .hyperelastic_laws import validate_hyperelastic_laws
    from .linearization import validate_linearization

    validate_linearization(stage)

    validate_hyperelastic_laws(stage)
    from .prony_laws import validate_prony_laws

    validate_prony_laws(stage)
    from .creep_laws import validate_creep_laws

    validate_creep_laws(stage)
    from .incremental_magnetics import validate_incremental_magnetics

    validate_incremental_magnetics(stage)
    from .names import scan_names
    from .usd_io import _stage_version

    if (_stage_version(stage, optional=True) or (1, 1, 0)) >= (1, 1, 0):
        unapplied = scan_names(stage)["unapplied"]
        if unapplied:
            path, word = unapplied[0]
            raise ValueError(f"{path} {word}: requires an applied API")


_EPSILON_0 = 8.8541878128e-12


def point_charge_potential(charge, distance):
    """Return the vacuum potential relative to infinity at positive distance."""
    if not all(map(isfinite, (charge, distance))) or distance <= 0:
        raise ValueError("requires finite charge and positive finite distance")
    return charge / (4 * pi * _EPSILON_0 * distance)


def charged_sphere_potential(density, radius, distance):
    """Return the vacuum potential of a uniformly charged solid sphere."""
    if not all(map(isfinite, (density, radius, distance))) or radius <= 0 or distance < 0:
        raise ValueError("requires finite density, positive radius and nonnegative distance")
    if distance <= radius:
        return density * (3 * radius**2 - distance**2) / (6 * _EPSILON_0)
    return point_charge_potential(4 * pi * radius**3 * density / 3, distance)


def _prim(stage, path):
    return stage.GetPrimAtPath(path) if path.IsPrimPath() else None


def _require_fields(stage, prim, relationship, formulations):
    paths = _targets(prim, relationship)
    fields = [_prim(stage, path) for path in paths]
    if not fields or any(not field or not field.HasAPI("FieldAPI")
                         or _value(field, "field:formulation") not in formulations
                         for field in fields):
        _fail(prim, relationship, f"requires field targets with formulation {', '.join(formulations)}")
    return fields


def _model_space(prim):
    """Return the nearest prim that states space:kind, or an invalid prim."""
    while prim and not prim.IsPseudoRoot() and _value(prim, "space:kind") is None:
        prim = prim.GetParent()
    return prim


def _plane_unit_normal(space):
    """Return the unit normal of a planar model, model z when none is authored."""
    normal = _value(space, "space:planeNormal")
    if normal is None:
        return 0.0, 0.0, 1.0
    if not _vector(normal) or hypot(*normal) == 0:
        _fail(space, "space:planeNormal", "requires a finite nonzero vector")
    length = hypot(*normal)
    return tuple(component / length for component in normal)


def heat_power_density(total_power, volumes):
    """Return the uniform W/m^3 of one total power shared by all supported volumes."""
    if not isfinite(total_power) or not volumes or any(not isfinite(v) or v <= 0 for v in volumes):
        raise ValueError("requires finite power and positive finite volumes")
    return total_power / sum(volumes)


def _validate_total_heat(stage):
    from .field_geometry import field_thickness

    power, density = "distributedSource:totalHeatPower", "distributedSource:volumetricHeating"
    for prim in stage.Traverse():
        if _value(prim, power) is None:
            continue
        _attribute_number(prim, power)
        if _value(prim, density) is not None:
            _fail(prim, density, "incompatible with distributedSource:totalHeatPower")
        fields = _require_fields(stage, prim, "source:field", FORMULATIONS_BY_PHYSICS["heat transfer"])
        supports = _targets(prim, "source:supports")
        if not supports or any(not _prim(stage, path) for path in supports):
            _fail(prim, "source:supports", "total heat power requires existing supports")
        for field in fields:
            space = _model_space(field)
            if _value(space, "space:kind") == "planar":
                field_thickness(field, space)


def _validate_electromagnetic_laws(stage):
    prims = list(stage.Traverse())
    defaults = {path for field in prims for path in _targets(field, "field:defaultBoundaryCondition")}
    studies = [prim for prim in prims if prim.HasAPI("StudyAPI")]
    magnetic_formulations = (FORMULATIONS_BY_PHYSICS["magnetostatics"]
                             + FORMULATIONS_BY_PHYSICS["magnetodynamics"])
    for prim in prims:
        density = "distributedSource:volumeChargeDensity"
        if _value(prim, density) is not None:
            _attribute_number(prim, density)
            _require_fields(stage, prim, "source:field", FORMULATIONS_BY_PHYSICS["electrostatics"])
        charge = "boundary:pointCharge"
        if _value(prim, "boundary:kind") == "point_charge":
            _attribute_number(prim, charge)
            fields = _require_fields(stage, prim, "boundary:field", FORMULATIONS_BY_PHYSICS["electrostatics"])
            if prim.GetPath() in defaults:
                _fail(prim, "boundary:kind", "point charge cannot be a default boundary")
            for field in fields:
                if _value(_model_space(field), "space:kind") != "three_dimensional":
                    _fail(prim, "space:kind", "point charge requires three_dimensional space")
            _require_vertex_supports(stage, prim)
        elif _value(prim, charge) is not None:
            _fail(prim, charge, "requires boundary:kind point_charge")
        if _value(prim, "field:defaultBoundary") == "point_charge":
            _fail(prim, "field:defaultBoundary", "point charge cannot be a default boundary")
        quantity, value, time = ("field:appliedFieldQuantity", "field:appliedFieldValue",
                                 "field:appliedFieldTimeFunction")
        targets = _targets(prim, time)
        if _value(prim, quantity) is None and _value(prim, value) is None and not targets:
            continue
        if _value(prim, "field:formulation") not in magnetic_formulations:
            _fail(prim, quantity, "requires a magnetic field")
        _token(prim, quantity, ("magnetic_flux_density", "magnetic_field_strength"))
        if not _vector(_value(prim, value)):
            _fail(prim, value, "requires a finite vector")
        if targets:
            function = _prim(stage, targets[0]) if len(targets) == 1 else None
            if not function or not function.HasAPI("TimeFunctionAPI"):
                _fail(prim, time, "requires one TimeFunctionAPI target")
        for study in studies:
            fields = _targets(study, "study:fields")
            if _value(study, "study:kind") == "frequency" and (not fields or prim.GetPath() in fields):
                _token(study, "study:phasorAmplitude", _PHASOR_AMPLITUDES)


_BH_END_RULES = ("vacuum_permeability", "linear_last_two_rows", "reject")
_STRUCTURAL = (FORMULATIONS_BY_PHYSICS["elasticity"]
               + FORMULATIONS_BY_PHYSICS["piezoelectricity"])


def evaluate_bh_extrapolation(strengths, densities, H, extrapolation=None, *, interpolation="linear"):
    """Return B outside the table, reflecting negative H for a curve starting at zero."""
    if (not len(strengths) or len(strengths) != len(densities)
            or not all(map(isfinite, (*strengths, *densities, H)))
            or any(a >= b for a, b in pairwise(strengths))):
        raise ValueError("requires finite B-H rows with increasing field strengths")
    if H < strengths[0]:
        if strengths[0] != 0:
            raise ValueError("B-H behavior below the first row is unstated")
        reflected = -H
        if reflected > strengths[-1]:
            return -evaluate_bh_extrapolation(strengths, densities, reflected, extrapolation)
        if interpolation == "cubic_bspline_control_points":
            return -evaluate_bspline_table(strengths, densities, reflected)
        if interpolation != "linear":
            raise ValueError("unsupported B-H interpolation")
        return -_linear_table_value(strengths, densities, reflected)
    if H <= strengths[-1]:
        raise ValueError("expected H outside the table")
    if extrapolation == "vacuum_permeability":
        slope = 4 * pi * 1e-7
    elif extrapolation == "linear_last_two_rows" and len(strengths) >= 2:
        slope = (densities[-1] - densities[-2]) / (strengths[-1] - strengths[-2])
    else:
        raise ValueError("B-H extrapolation above the last row is unavailable")
    return densities[-1] + slope * (H - strengths[-1])


def _linear_table_value(xs, ys, x):
    from bisect import bisect_right

    right = min(bisect_right(xs, x), len(xs) - 1)
    if x == xs[right]:
        return ys[right]
    left = right - 1
    return ys[left] + (ys[right] - ys[left]) * (x - xs[left]) / (xs[right] - xs[left])


def point_load_per_vertex(force, basis, vertex_count):
    """Return the model-axis force in N applied to each supported vertex."""
    if not _vector(force) or type(vertex_count) is not int or vertex_count < 1:
        raise ValueError("requires a finite force vector and a positive vertex count")
    if basis not in ("per_point", "total"):
        raise ValueError("expected per_point or total")
    divisor = vertex_count if basis == "total" else 1
    return tuple(component / divisor for component in force)


def _require_vertex_supports(stage, prim):
    supports = [_prim(stage, path) for path in _targets(prim, "boundary:supports")]
    if not supports or any(_value(support, "support:kind") != "vertex"
                           or _value(support, "support:dimension") not in (None, 0)
                           or not _vector(_value(support, "support:centroid"))
                           for support in supports):
        _fail(prim, "boundary:supports", "requires vertices with finite support:centroid")


def _validate_turbulence_bh_and_point_load(stage):
    from .field_geometry import field_thickness

    from .usd_io import _stage_version

    version = _stage_version(stage, optional=True)
    if version is not None and version < (1, 1, 0):
        return
    from .asymptotic_boundary import validate_asymptotic_boundary
    from .bh_laws import validate_akima

    prims = list(stage.Traverse())
    defaults = {path for field in prims for path in _targets(field, "field:defaultBoundaryCondition")}
    for prim in prims:
        if prim.HasAPI("BoundaryConditionAPI"):
            validate_asymptotic_boundary(prim)
        validate_akima(prim)
        turbulence = "field:turbulenceModel"
        if _value(prim, turbulence) is not None:
            _token(prim, turbulence, ("realizable_k_epsilon", "standard_k_epsilon", "sst_k_omega"))
            if (not prim.HasAPI("FieldAPI")
                    or _value(prim, "field:formulation") not in FORMULATIONS_BY_PHYSICS["fluid flow"]
                    or _value(prim, "field:flowRegime") != "turbulent"):
                _fail(prim, turbulence, "requires a turbulent fluid field")
        if _value(prim, "bh:extrapolation") is not None:
            _token(prim, "bh:extrapolation", _BH_END_RULES)
        force, basis = "boundary:pointLoad", "boundary:pointLoadBasis"
        if _value(prim, "field:defaultBoundary") == "point_load":
            _fail(prim, "field:defaultBoundary", "point load cannot be a default boundary")
        if _value(prim, "boundary:kind") != "point_load":
            if _value(prim, force) is not None or _value(prim, basis) is not None:
                _fail(prim, force, "requires boundary:kind point_load")
            continue
        if not _vector(_value(prim, force)):
            _fail(prim, force, "requires a finite force vector")
        _token(prim, basis, ("per_point", "total"))
        if prim.GetPath() in defaults:
            _fail(prim, "boundary:kind", "point load cannot be a default boundary")
        fields = _require_fields(stage, prim, "boundary:field", _STRUCTURAL)
        _require_vertex_supports(stage, prim)
        for field in fields:
            space = _model_space(field)
            kind = _value(space, "space:kind")
            if kind == "axisymmetric":
                _fail(prim, "space:kind", "point load is undefined in axisymmetric space")
            if kind == "planar":
                field_thickness(field, space)


_FILM_REL = "boundary:heatTransferCoefficientTable"


def _check_film_rows(temperatures, coefficients):
    if (not len(temperatures) or not all(map(isfinite, temperatures))
            or any(a >= b for a, b in pairwise(temperatures))):
        raise ValueError("requires finite strictly increasing temperatures")
    if len(coefficients) != len(temperatures) or any(not isfinite(h) or h < 0 for h in coefficients):
        raise ValueError("requires one finite nonnegative film coefficient per temperature")


def evaluate_film_heat_flux(temperature, ambient_temperature, temperatures, coefficients, *,
                            interpolation="linear", lower_extrapolation=None,
                            upper_extrapolation=None):
    """Return outward film heat flux in W/m^2 from a surface-temperature table."""
    _check_film_rows(temperatures, coefficients)
    if not all(map(isfinite, (temperature, ambient_temperature))):
        raise ValueError("requires finite surface and ambient temperatures")
    return _temperature_table_value(
        temperature, temperatures, coefficients, interpolation,
        lower_extrapolation, upper_extrapolation,
    ) * (temperature - ambient_temperature)


def _temperature_table_value(temperature, temperatures, coefficients, interpolation,
                             lower_extrapolation, upper_extrapolation):
    if temperatures[0] <= temperature <= temperatures[-1]:
        if interpolation == "linear":
            h = _linear_table_value(temperatures, coefficients, temperature)
        elif interpolation == "cubic_bspline_control_points":
            h = evaluate_bspline_table(temperatures, coefficients, temperature)
        else:
            raise ValueError("unsupported film table interpolation")
    else:
        lower = temperature < temperatures[0]
        rule = lower_extrapolation if lower else upper_extrapolation
        end, neighbor = (0, 1) if lower else (-1, -2)
        h = coefficients[end]
        if rule == "linear_last_two_rows" and len(temperatures) >= 2:
            slope = (h - coefficients[neighbor]) / (temperatures[end] - temperatures[neighbor])
            h += slope * (temperature - temperatures[end])
        elif rule != "constant":
            raise ValueError("film table evaluation outside its rows is unavailable")
    return h


def _validate_film_laws(stage):
    from .usd_io import _stage_version

    version = _stage_version(stage, optional=True)
    if version is not None and version < (1, 1, 0):
        return
    scalar_name = "boundary:heatTransferCoefficient"
    model_name = "boundary:convectionModel"
    for prim in stage.Traverse():
        targets = _targets(prim, _FILM_REL)
        model = _value(prim, model_name)
        if not targets and model != "linear_film":
            continue
        _require_fields(stage, prim, "boundary:field", FORMULATIONS_BY_PHYSICS["heat transfer"])
        if not targets:
            _attribute_number(prim, scalar_name, nonnegative=True)
            continue
        if _value(prim, scalar_name) is not None:
            _fail(prim, _FILM_REL, f"incompatible with {scalar_name}")
        if model not in (None, "linear_film"):
            _fail(prim, model_name, "film table requires linear_film or an omitted model")
        table = _prim(stage, targets[0]) if len(targets) == 1 else None
        if not table or not table.HasAPI("PropertyTableAPI"):
            _fail(prim, _FILM_REL, "requires one PropertyTableAPI target")
        _token(table, "table:independentQuantity", ("temperature",))
        _token(table, "table:independentUnit", ("K",))
        _token(table, "table:dependentUnit", ("W/(m^2*K)",))
        _token(table, "table:temperatureMeaning", ("surface",))
        try:
            _check_film_rows(_value(table, "table:inputs") or (), _value(table, "table:values") or ())
        except ValueError as error:
            _fail(table, "table:inputs/table:values", str(error))


def floating_temperature_residual(outward_heat_flows, total_heat_flow=0):
    """Return the signed heat balance in watts for one floating boundary."""
    return sum(outward_heat_flows) - total_heat_flow


def _validate_floating_temperature(stage):
    from .field_geometry import field_thickness

    from .flow_laws import _THERMAL, _boundary_supports, _defaults
    from .usd_io import _stage_version

    version = _stage_version(stage, optional=True)
    if version is not None and version < (1, 1, 0):
        return
    prims = list(stage.Traverse())
    defaults = _defaults(prims)
    thermal = {prim.GetPath() for prim in prims if _value(prim, "field:formulation") in _THERMAL}
    studies = [prim for prim in prims if prim.HasAPI("StudyAPI")]
    boundaries = [prim for prim in prims if thermal.intersection(_targets(prim, "boundary:field"))]
    applicability = {boundary: _boundary_study_fields(studies, boundary) for boundary in boundaries}
    space = next((prim for prim in prims if prim.HasAPI("ModelSpaceAPI")), None)
    kind = "floating_temperature"
    heat = "boundary:totalHeatFlow"
    for prim in prims:
        if _value(prim, "field:defaultBoundary") == kind:
            _fail(prim, "field:defaultBoundary", "floating temperature cannot be a default boundary")
        if _value(prim, "boundary:kind") != kind:
            if _value(prim, heat) is not None:
                _fail(prim, heat, "requires floating_temperature")
            continue
        fields = _require_fields(stage, prim, "boundary:field", _THERMAL)
        if prim.GetPath() in defaults:
            _fail(prim, "boundary:kind", "floating temperature cannot be a default boundary")
        supports = {support.GetPath() for support in _boundary_supports(stage, prim, fields, defaults)}
        active = applicability[prim]
        if any(other != prim and supports.intersection(_targets(other, "boundary:supports"))
               and (not studies or any(fields.intersection(applicability[other].get(study, ()))
                                       for study, fields in active.items()))
               for other in boundaries):
            _fail(prim, "boundary:supports", "shared support has another thermal boundary")
        if _value(prim, heat) is not None:
            _attribute_number(prim, heat)
        if _value(space, "space:kind") == "planar":
            for field in fields:
                field_thickness(field, space)
