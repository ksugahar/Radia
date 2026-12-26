"""Versioned validation and reference calculations for field couplings."""

from math import sqrt

from .laws import _PHASOR_AMPLITUDES, _fail, _model_space, _prim, _require_fields, _targets, _token, _value
from .materials import FORMULATIONS_BY_PHYSICS as FORMULATIONS
from .registration import require_schema_registration

_THERMAL = FORMULATIONS["heat transfer"]
_ELASTIC = FORMULATIONS["elasticity"]
_STRUCTURAL = _ELASTIC + FORMULATIONS["piezoelectricity"]
_MAGNETIC = FORMULATIONS["magnetostatics"] + FORMULATIONS["magnetodynamics"]
_ELECTROSTATIC = FORMULATIONS["electrostatics"]
_CONDUCTION = FORMULATIONS["electric currents"]
_ELECTROMAGNETIC = (
    _MAGNETIC + _ELECTROSTATIC + _CONDUCTION
    + FORMULATIONS["piezoelectricity"] + FORMULATIONS["electromagnetic waves"]
)
_FLUID = FORMULATIONS["fluid flow"]
_ACOUSTIC = FORMULATIONS["acoustics"]
_ALL_FIELDS = tuple(form for forms in FORMULATIONS.values() for form in forms)
_ENDPOINTS = {
    "temperature": (_THERMAL, _ELASTIC + _ELECTROMAGNETIC + _FLUID),
    "joule_heating": (_CONDUCTION + _MAGNETIC, _THERMAL),
    "electromagnetic_loss": (_ELECTROMAGNETIC, _THERMAL),
    "magnetic_force": (_MAGNETIC, _STRUCTURAL),
    "lorentz_force": (_MAGNETIC, _STRUCTURAL),
    "electrostatic_force": (_ELECTROSTATIC, _STRUCTURAL),
    "fluid_traction": (_FLUID, _STRUCTURAL),
    "structural_velocity": (_STRUCTURAL, _ACOUSTIC),
    "acoustic_pressure": (_ACOUSTIC, _STRUCTURAL),
    "displacement": (_STRUCTURAL, _ALL_FIELDS),
    # The existing solid law checks that exactly one field is thermal.
    "thermoelastic_damping": (_ELASTIC + _THERMAL, _ELASTIC + _THERMAL),
}
_LOSS_COMPONENTS = ("conduction", "hysteresis", "lamination_eddy", "excess", "dielectric", "total_core_loss")
_FORCE_QUANTITIES = ("magnetic_force", "lorentz_force", "electrostatic_force")
_FORCE_REPRESENTATIONS = ("body_force_density", "surface_traction", "nodal_force")
_LOSS_QUANTITIES = ("joule_heating", "electromagnetic_loss")
_PHASOR_MODES = ("period_average", "harmonic", "second_harmonic")
_INTERFACE_QUADRATURE = "coupling:interfaceQuadrature"
_INTERFACE_SPACES = {"edge_midpoints": "three_dimensional", "edge_gauss_3": "planar"}
_DIRECTIONS = ("one_way", "two_way")
_TEMPORAL_MODES = ("stationary", "instantaneous", *_PHASOR_MODES)


def _endpoint(stage, prim, name, formulations, *, allow_unknown=False):
    if allow_unknown:
        paths = _targets(prim, name)
        if len(paths) == 1:
            field = _prim(stage, paths[0])
            if field and field.HasAPI("FieldAPI") and _value(field, "field:formulation") is None:
                return paths[0]
    fields = _require_fields(stage, prim, name, formulations)
    if len(fields) != 1:
        _fail(prim, name, "requires exactly one field")
    return fields[0].GetPath()


def _validate_options(prim, quantity, source, frequency_studies):
    name = "coupling:lossComponents"
    components = _value(prim, name)
    if components is not None:
        if quantity != "electromagnetic_loss":
            _fail(prim, name, "requires electromagnetic_loss")
        if not components or len(set(components)) != len(components):
            _fail(prim, name, "requires nonempty, distinct components")
        if any(component not in _LOSS_COMPONENTS for component in components):
            _fail(prim, name, f"expected components from {', '.join(_LOSS_COMPONENTS)}")
        if "total_core_loss" in components and set(components).intersection(
                ("hysteresis", "lamination_eddy", "excess")):
            _fail(prim, name, "total_core_loss cannot be combined with separate core-loss components")
        if list(components) == ["conduction"]:
            _fail(prim, name, "use joule_heating for conduction loss alone")

    name = "coupling:forceRepresentation"
    if _value(prim, name) is not None:
        if quantity not in _FORCE_QUANTITIES:
            _fail(prim, name, "requires magnetic_force, lorentz_force or electrostatic_force")
        representation = _token(prim, name, _FORCE_REPRESENTATIONS)
        if quantity == "lorentz_force" and representation == "surface_traction":
            _fail(prim, name, "lorentz_force does not support surface_traction")

    name = "coupling:temporalMode"
    if _value(prim, name) is not None:
        if quantity == "thermoelastic_damping":
            _fail(prim, name, "not used with thermoelastic_damping")
        mode = _token(prim, name, _TEMPORAL_MODES)
        if mode == "harmonic" and quantity in _LOSS_QUANTITIES:
            _fail(prim, name, "harmonic is invalid for quadratic losses")
        if mode == "second_harmonic" and quantity not in _FORCE_QUANTITIES + _LOSS_QUANTITIES:
            _fail(prim, name, "second_harmonic requires an electromagnetic force or loss")
        if mode in _PHASOR_MODES:
            for study, fields in frequency_studies:
                if not fields or source in fields:
                    _token(study, "study:phasorAmplitude", _PHASOR_AMPLITUDES)


def _validate_force_stress(stage, prims, coupling, quantity, source, target, studies):
    stress = "coupling:forceStress"
    regions = "coupling:forceStressRegions"
    quadrature = "coupling:forceQuadrature"
    options = {prop.GetName() for prop in coupling.GetAuthoredProperties()}
    if not options.intersection((stress, regions, quadrature)):
        return
    law = _token(coupling, stress, ("maxwell_hb", "maxwell_de"))
    expected = "electrostatic_force" if law == "maxwell_de" else "magnetic_force"
    if quantity != expected or _value(coupling, "coupling:forceRepresentation") != "nodal_force":
        _fail(coupling, stress, f"{law} requires {expected} with nodal_force")
    if regions in options:
        _token(coupling, regions, ("all",) if law == "maxwell_de" else ("all", "nonmagnetic"))
    if quadrature in options:
        _token(coupling, quadrature, ("four_point",))
    if law == "maxwell_de":
        _validate_dielectric_stress(stage, prims, coupling, source, target, studies)
        return
    field = _prim(stage, source)
    region_paths = _targets(field, "field:regions")
    for region in prims:
        if not region.HasAPI("RegionAPI") or region_paths and region.GetPath() not in region_paths:
            continue
        for path in _targets(region, "region:material"):
            material = _prim(stage, path)
            if material and _targets(material, "magnetic:bhCurve"):
                _fail(coupling, stress, "source field uses a nonlinear magnetic B-H law")


def _validate_dielectric_stress(stage, prims, coupling, source, target, studies):
    source_field, target_field = (_prim(stage, path) for path in (source, target))
    for field in (source_field, target_field):
        if _value(field, "field:formulation") in FORMULATIONS["piezoelectricity"]:
            _fail(coupling, "coupling:forceStress", "maxwell_de excludes piezoelectric fields")
    for name in ("field:bodies", "field:regions"):
        source_members = set(_targets(source_field, name))
        target_members = set(_targets(target_field, name))
        if source_members and target_members and source_members - target_members:
            _fail(coupling, name, "maxwell_de requires the target to cover the source")
    if _value(coupling, "coupling:direction") == "two_way":
        _fail(coupling, "coupling:direction", "maxwell_de requires one-way transfer")
    for study, fields in studies:
        if (source in fields or target in fields) and _value(study, "study:kind") not in (None, "stationary"):
            _fail(study, "study:kind", "maxwell_de requires a stationary study")
        if target in fields and _value(study, "study:geometricNonlinearity") is True:
            _fail(study, "study:geometricNonlinearity", "maxwell_de uses the undeformed shape")

    scalar = "material:relativePermittivity"
    tensor = "material:relativePermittivityTensor"
    region_paths = _targets(source_field, "field:regions")
    bodies = set(_targets(source_field, "field:bodies"))
    tables = {path: prim for prim in prims if prim.HasAPI("PropertyTableAPI")
              for path in _targets(prim, "table:dependentProperty")}
    values = set()
    for region in prims:
        if not region.HasAPI("RegionAPI"):
            continue
        if region_paths and region.GetPath() not in region_paths:
            continue
        if not region_paths and bodies and not bodies.intersection(_targets(region, "region:supports")):
            continue
        for path in _targets(region, "region:material"):
            material = _prim(stage, path)
            if not material:
                continue
            for name in (scalar, tensor):
                table = tables.get(path.AppendProperty(name))
                if table:
                    _fail(table, "table:dependentProperty", "maxwell_de requires constant permittivity")
            value = _value(material, scalar)
            if value is not None:
                values.add(value)
            matrix = _value(material, tensor)
            if matrix is not None:
                diagonal = matrix[0][0]
                if any(matrix[i][j] != (diagonal if i == j else 0)
                       for i in range(3) for j in range(3)):
                    _fail(material, tensor, "maxwell_de requires isotropic permittivity")
                values.add(diagonal)
    if len(values) > 1:
        _fail(coupling, "coupling:forceStress", "maxwell_de requires equal source permittivities")


def _validate_heat_quadrature(stage, coupling, quantity, source, *, volume_joule):
    name = "coupling:heatQuadrature"
    if _value(coupling, name) is None:
        return
    rule = _token(coupling, name, ("four_point", "edge_midpoints"))
    if rule == "edge_midpoints" and quantity != "joule_heating":
        _fail(coupling, name, f"{rule} with {quantity} requires joule_heating")
    if rule == "four_point" and quantity != "electromagnetic_loss" and not volume_joule:
        _fail(coupling, name, f"{rule} with {quantity} requires electromagnetic_loss or eligible volume joule_heating")
    if quantity == "electromagnetic_loss":
        components = _value(coupling, "coupling:lossComponents") or ()
        if set(components).intersection(("conduction", "dielectric")):
            _fail(coupling, name, f"got {list(components)}, expected core-loss components")
        return
    formulation = _value(_prim(stage, source), "field:formulation")
    sources = (None, *_CONDUCTION) if rule == "four_point" else _CONDUCTION
    if formulation not in sources:
        _fail(coupling, name, f"got {formulation}, expected electric currents")
    if rule == "four_point":
        for path in _targets(coupling, "coupling:supports"):
            support = _prim(stage, path)
            members = _targets(support, "region:supports")
            for member in [path, *members]:
                prim = _prim(stage, member)
                dimension = _value(prim, "support:dimension")
                kind = _value(prim, "geometry:elementKind")
                if (_value(prim, "region:sheetModel") is not None
                        or _value(prim, "support:kind") in ("face", "edge", "vertex")
                        or dimension in (0, 1, 2) or kind in (
                            "face", "shell", "tri3", "tri6", "triangle", "quad4", "quad8",
                        )):
                    _fail(coupling, name, f"got surface or lower-dimensional support {member}, expected volume")
        return
    for path in _targets(coupling, "coupling:supports"):
        support = _prim(stage, path)
        if _value(support, "support:dimension") == 3 or _value(
            support, "geometry:elementKind"
        ) in ("tet4", "tet10", "prism6", "prism15", "pyr5", "hex8", "hex20"):
            _fail(coupling, name, f"got volume support {path}, expected a face")


def _validate_interface_quadrature(stage, coupling, quantity, target):
    if _value(coupling, _INTERFACE_QUADRATURE) is None:
        return
    rule = _token(coupling, _INTERFACE_QUADRATURE, _INTERFACE_SPACES)
    target_form = _value(_prim(stage, target), "field:formulation")
    if (quantity != "acoustic_pressure"
            and (quantity not in ("structural_velocity", "displacement") or target_form not in _ACOUSTIC)):
        _fail(coupling, _INTERFACE_QUADRATURE, "requires an acoustic–structural transfer")
    space = _value(_model_space(coupling), "space:kind")
    if space not in (None, _INTERFACE_SPACES[rule]):
        _fail(coupling, _INTERFACE_QUADRATURE, f"{rule} with {space} requires {_INTERFACE_SPACES[rule]}")


def _validate_temperature_evaluation(stage, coupling, quantity, source, target):
    name = "coupling:temperatureEvaluation"
    if _value(coupling, name) is None:
        return
    _token(coupling, name, ("first_vertex_point",))
    if quantity != "temperature":
        _fail(coupling, name, f"got {quantity}, expected temperature")
    formulation = _value(_prim(stage, target), "field:formulation")
    if formulation not in _MAGNETIC:
        _fail(coupling, name, f"got {formulation}, expected a magnetic field")
    supports = _targets(coupling, "coupling:supports")
    if not supports:
        return

    from .exterior import _mesh_cell_selection

    bindings = [
        prim for prim in stage.Traverse()
        if prim.HasAPI("GeometryBindingAPI") and any(
            _value(prim, "geometry:" + word) is not None for word in (
                "meshAsset", "meshSha256", "meshFormat", "meshElementDataset",
                "meshNodeDataset", "elementKind", "elementIndices",
            )
        )
    ]
    nonvolume = {"face", "edge", "vertex", "tri3", "tri6", "triangle", "quad4", "quad8"}
    for path in supports:
        region = _prim(stage, path)
        members = (_targets(region, "region:supports")
                   if region and region.HasAPI("RegionAPI") else [])
        for support in members or [path]:
            candidates = [
                binding for binding in bindings
                if (binding.GetPath() == support or support in _targets(binding, "geometry:body"))
                and _value(binding, "geometry:elementKind") not in nonvolume
            ]
            candidate_paths = [str(binding.GetPath()) for binding in candidates]
            context = f"support {support}, candidates {candidate_paths}"
            for candidate in candidates:
                if _value(candidate, "geometry:elementKind") is None:
                    _fail(coupling, name, f"{context}: {candidate.GetPath()} missing geometry:elementKind")
            if len(candidates) != 1:
                _fail(coupling, name, f"{context}: expected exactly one volume mesh binding")
            binding = candidates[0]
            kind = _value(binding, "geometry:elementKind")
            if kind not in ("tet4", "tet10"):
                _fail(coupling, name, f"{context}: got {kind}, expected tet4 or tet10")
            try:
                _mesh_cell_selection(binding)
            except ValueError as error:
                _fail(coupling, name, f"{context}: {error}")


_SOURCE_TIME = "coupling:sourceTimeEvaluation"


def _validate_source_time(stage, coupling, quantity, source, target, studies):
    _token(coupling, _SOURCE_TIME, ("step_end", "step_mean"))
    if quantity != "joule_heating":
        _fail(coupling, _SOURCE_TIME, "requires joule_heating")
    formulation = _value(_prim(stage, source), "field:formulation")
    if formulation not in (None, *_CONDUCTION):
        _fail(coupling, _SOURCE_TIME, "requires an electric-current source field")
    if _value(coupling, "coupling:temporalMode") not in (None, "instantaneous"):
        _fail(coupling, _SOURCE_TIME, "requires instantaneous temporal mode")
    # Other studies may use either field. One study that can solve both in time is enough.
    related = [(study, fields) for study, fields in studies if not fields or source in fields or target in fields]
    common = [(study, fields) for study, fields in related if not fields or source in fields and target in fields]
    if not common and all(any(end in fields for _, fields in related) for end in (source, target)):
        _fail(coupling, _SOURCE_TIME, "requires a common study for source and target")
    candidates = common or related
    if candidates and all(_value(study, "study:kind") not in (None, "transient") for study, _ in candidates):
        paths = ", ".join(str(study.GetPath()) for study, _ in candidates)
        _fail(coupling, _SOURCE_TIME, f"requires a transient study; got {paths}")


def validate_coupling_laws(stage):
    """Check the field coupling vocabulary for ModelIR 1.1 and later."""
    require_schema_registration()
    from .usd_io import _stage_version

    version = _stage_version(stage, optional=True)
    if version is not None and version < (1, 1, 0):
        return

    prims = list(stage.Traverse())
    studies = [(prim, _targets(prim, "study:fields")) for prim in prims if prim.HasAPI("StudyAPI")]
    frequency_studies = [(study, fields) for study, fields in studies
                         if _value(study, "study:kind") == "frequency"]
    directed = {}
    name = "coupling:direction"
    for prim in prims:
        if not prim.HasAPI("CouplingAPI"):
            continue
        quantity = _token(prim, "coupling:quantity", _ENDPOINTS)
        source_forms, target_forms = _ENDPOINTS[quantity]
        volume_joule = ((version is None or version >= (1, 2, 0))
                        and quantity == "joule_heating"
                        and _value(prim, "coupling:heatQuadrature") == "four_point")
        source_time = ((version is None or version >= (1, 2, 0))
                       and prim.GetAttribute(_SOURCE_TIME).HasAuthoredValueOpinion())
        dielectric = _value(prim, "coupling:forceStress") == "maxwell_de"
        source = _endpoint(stage, prim, "coupling:sourceField", source_forms,
                           allow_unknown=volume_joule or source_time or dielectric)
        target = _endpoint(stage, prim, "coupling:targetField", target_forms,
                           allow_unknown=volume_joule or source_time or dielectric)
        if source_time:
            _validate_source_time(stage, prim, quantity, source, target, studies)
        if source == target:
            _fail(prim, "coupling:targetField", "requires a field different from the source")
        _validate_options(prim, quantity, source, frequency_studies)
        _validate_force_stress(stage, prims, prim, quantity, source, target, studies)
        _validate_temperature_evaluation(stage, prim, quantity, source, target)
        _validate_heat_quadrature(stage, prim, quantity, source, volume_joule=volume_joule)
        if version is None or version >= (1, 2, 0):
            _validate_interface_quadrature(stage, prim, quantity, target)
        if _value(prim, name) is not None:
            if quantity == "thermoelastic_damping":
                _fail(prim, name, "not used with thermoelastic_damping")
            direction = _token(prim, name, _DIRECTIONS)
            directed.setdefault((source, target), []).append((prim, direction))

    for (source, target), couplings in directed.items():
        opposite = directed.get((target, source), ())
        reverse = {direction for _, direction in opposite}
        for prim, direction in couplings:
            if "one_way" in reverse or (direction == "one_way" and reverse):
                _fail(prim, name, "opposite couplings cannot include one_way")
            if direction == "two_way" and "two_way" not in reverse:
                _fail(prim, name, "two_way requires an opposite two_way coupling")
            if direction == "two_way" and (version is None or version >= (1, 2, 0)):
                rule = _value(prim, _INTERFACE_QUADRATURE)
                for other, other_direction in opposite:
                    other_rule = _value(other, _INTERFACE_QUADRATURE)
                    if other_direction == "two_way" and rule and other_rule and rule != other_rule:
                        _fail(prim, _INTERFACE_QUADRATURE, f"must match the rule on {other.GetPath()}")


def period_average_product(a, b, amplitude):
    """Return the mean product of two sinusoids with peak or RMS phasors."""
    product = (a * b.conjugate()).real
    if amplitude == "peak":
        return product / 2
    if amplitude == "rms":
        return product
    raise ValueError("amplitude must be peak or rms")


def second_harmonic_product(a, b, amplitude):
    """Return the twice-frequency phasor under the input amplitude convention."""
    product = a * b
    if amplitude == "peak":
        return product / 2
    if amplitude == "rms":
        return product / sqrt(2)
    raise ValueError("amplitude must be peak or rms")


def fluid_traction(pressure, viscous_stress, normal):
    """Return -p n + tau n for a unit normal pointing from solid to fluid."""
    return tuple(
        -pressure * component + sum(stress * axis for stress, axis in zip(row, normal, strict=True))
        for component, row in zip(normal, viscous_stress, strict=True)
    )


def maxwell_hb_stress(magnetic_field, flux_density):
    """Return H_i B_j minus half the scalar product on the diagonal."""
    trace = sum(h * b for h, b in zip(magnetic_field, flux_density, strict=True))
    return tuple(tuple(h * b - (trace / 2 if i == j else 0)
                       for j, b in enumerate(flux_density))
                 for i, h in enumerate(magnetic_field))


def maxwell_de_stress(electric_field, permittivity):
    """Return D_i E_j minus half D dot E on the diagonal for full permittivity."""
    electric_field = tuple(electric_field)
    displacement = tuple(permittivity * component for component in electric_field)
    return maxwell_hb_stress(displacement, electric_field)


def magnetic_nodal_force_density(stress, shape_gradient):
    """Return one node's force integrand at a quadrature point."""
    return tuple(-sum(t * d for t, d in zip(row, shape_gradient, strict=True))
                 for row in stress)


def tetrahedron_four_point_rule():
    """Return barycentric points and weights normalized to unit total weight."""
    a = (5 + 3 * sqrt(5)) / 20
    b = (5 - sqrt(5)) / 20
    return tuple((tuple(a if i == j else b for j in range(4)), 1 / 4) for i in range(4))
