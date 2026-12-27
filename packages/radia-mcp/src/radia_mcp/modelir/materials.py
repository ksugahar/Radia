"""Material completeness for authored ModelIR USD values."""
from math import isclose, isfinite

# The first token is the typed USD spelling. Remaining tokens are legacy aliases.
FORMULATIONS_BY_PHYSICS = {
    "magnetostatics": ("magnetostatic", "magnetostatic_A", "magnetic_scalar"),
    "magnetodynamics": ("magnetodynamic", "magnetodynamic_A"),
    "electrostatics": ("electrostatic",),
    "electric currents": ("electric_currents",),
    "electromagnetic waves": ("electromagnetic_waves",),
    "heat transfer": ("thermal", "heat_transfer"),
    "elasticity": ("elastic",),
    "piezoelectricity": ("piezoelectric",),
    "acoustics": ("acoustic",),
    "fluid flow": ("fluid",),
    "potential flow": ("potential_flow",),
    "scalar transport": ("passive_scalar",),
}

# Each inner tuple lists alternatives for one required quantity.
MAGNETIC = ("relativePermeability", "bhCurve", "permanentMagnet")
CONDUCTION = ("electricConductivity", "resistivity")
ELASTIC = (("youngModulus",), ("poissonRatio",))
REQUIRED_QUANTITIES = {
    ("magnetostatic", "stationary"): (MAGNETIC,),
    ("magnetodynamic", "frequency"): (MAGNETIC, CONDUCTION),
    ("magnetodynamic", "transient"): (MAGNETIC, CONDUCTION),
    ("electrostatic", "stationary"): (("relativePermittivity",),),
    ("electric_currents", "frequency"): (CONDUCTION, ("relativePermittivity",)),
    ("electric_currents", "stationary"): (CONDUCTION,),
    ("electromagnetic_waves", "frequency"): (
        ("relativePermittivity",), ("relativePermeability",), ("electricConductivity",),
    ),
    ("thermal", "stationary"): (("thermalConductivity",),),
    ("thermal", "transient"): (("thermalConductivity",), ("density",), ("heatCapacity",)),
    **{("elastic", kind): ELASTIC + additional for kind, additional in (
        ("stationary", ()), ("linearized_buckling", ()), ("frequency", (("density",),)),
        ("transient", (("density",),)), ("eigenfrequency", (("density",),)),
    )},
    ("piezoelectric", None): (("piezoelectricStressCharge",), ("density",)),
    ("acoustic", "frequency"): (("density",), ("soundSpeed",)),
    ("fluid", None): (("density",), ("dynamicViscosity",)),
}


def valid_material_axes(x, y):
    """Check two orthogonal unit axes. The third axis is their cross product."""
    if len(x) != 3 or len(y) != 3:
        return False
    def dot(a, b):
        return sum(i * j for i, j in zip(a, b, strict=True))
    return (isclose(dot(x, x), 1, rel_tol=0, abs_tol=1e-12)
            and isclose(dot(y, y), 1, rel_tol=0, abs_tol=1e-12)
            and isclose(dot(x, y), 0, rel_tol=0, abs_tol=1e-12))


def material_completeness(stage):
    """Report separately for each region and applicable field."""
    from .names import require_known_names

    require_known_names(stage, applies_transforms=True, applies_imported_states=True)

    def children(path):
        parent = stage.GetPrimAtPath(path)
        return list(parent.GetChildren()) if parent else []

    def value(prim, name):
        attr = prim.GetAttribute(name) if prim else None
        return attr.Get() if attr and attr.HasAuthoredValueOpinion() else None

    def targets(prim, name):
        rel = prim.GetRelationship(name) if prim else None
        return rel.GetTargets() if rel else []

    def has(prim, *names):
        return all(value(prim, name) is not None for name in names)

    def present(material, quantity, formulation=None):
        if quantity == "bhCurve":
            return any(has(stage.GetPrimAtPath(path), "bh:fieldStrengths", "bh:fluxDensities")
                       for path in targets(material, "magnetic:bhCurve"))
        if quantity == "permanentMagnet":
            from .demagnetization import MODEL, validate_demagnetization
            from .usd_io import _stage_version

            if value(material, MODEL) is not None and (_stage_version(stage, optional=True) or (1, 1, 0)) >= (1, 1, 0):
                return validate_demagnetization(stage, material)
            return has(material, "magnet:remanentFluxDensityNorm", "magnet:recoilRelativePermeability")
        if quantity == "piezoelectricStressCharge":
            return bool(material and material.HasAPI("PiezoelectricAPI")
                        and has(material, "piezoelectric:stressChargeCoupling",
                                "piezoelectric:stiffnessAtConstantElectricField",
                                "piezoelectric:permittivityAtConstantStrain"))
        prefix = "elastic:" if quantity in {"youngModulus", "poissonRatio"} else "material:"
        name = prefix + quantity
        if not material:
            return False
        if (quantity == "density"
                and formulation in (FORMULATIONS_BY_PHYSICS["fluid flow"][0],
                                    FORMULATIONS_BY_PHYSICS["heat transfer"][0])
                and value(material, "material:densityModel") == "ideal_gas"):
            molar_mass = value(material, "material:molarMass")
            if molar_mass is not None and isfinite(molar_mass) and molar_mass > 0:
                return True
        if quantity == "resistivity" and has(material, "linzRes:referenceResistivity",
                                              "linzRes:temperatureCoefficient",
                                              "linzRes:referenceTemperature"):
            return True
        if formulation == "acoustic" and quantity in {"density", "soundSpeed"}:
            from .usd_io import _stage_version

            if ((_stage_version(stage, optional=True) or (1, 1, 0)) >= (1, 1, 0)
                    and all(targets(material, name + part + "Table")
                            for part in ("Real", "Imaginary"))):
                return True
        return has(material, name) or has(material, name + "Tensor") or any(
            path.name == name and path.GetPrimPath() == material.GetPath()
            for table in material.GetChildren() for path in targets(table, "table:dependentProperty")
        )

    study = stage.GetPrimAtPath("/Model/Study")
    kind = value(study, "study:kind")
    fields = children("/Model/Fields")
    regions = children("/Model/Regions")
    couplings = [p for p in stage.GetDefaultPrim().GetChildren()
                 if p.HasAPI("CouplingAPI") and value(p, "coupling:quantity") == "temperature"]
    findings = []
    for region in regions:
        thermal_reaches_region = any(
            value(field, "field:formulation") == "thermal"
            and (not targets(field, "field:regions")
                 or region.GetPath() in targets(field, "field:regions"))
            for field in fields
        )
        bindings = targets(region, "region:material")
        material = stage.GetPrimAtPath(bindings[0]) if len(bindings) == 1 else None
        for field in fields:
            supports = targets(field, "field:regions")
            if supports and region.GetPath() not in supports:
                continue
            formulation = value(field, "field:formulation")
            requirements = REQUIRED_QUANTITIES.get((formulation, kind), REQUIRED_QUANTITIES.get((formulation, None)))
            if requirements is None and kind is not None:
                continue
            if requirements is None:
                requirements = ()
            if formulation == "elastic" and any(
                field.GetPath() in targets(p, "coupling:targetField") for p in couplings
            ):
                requirements += (("thermalExpansionCoefficient",),)
            overrides = {path.name for override in field.GetChildren()
                         if targets(override, "override:field") == [field.GetPath()]
                         and (not targets(override, "override:regions")
                              or region.GetPath() in targets(override, "override:regions"))
                         and (has(override, "override:value", "override:unit")
                              or has(override, "override:valueTensor", "override:unit"))
                         for path in targets(override, "override:property")
                         if material and path.GetPrimPath() == material.GetPath()}
            missing = [list(options) for options in requirements
                       if not any(overrides.intersection(
                           ("material:" + q, "material:" + q + "Tensor", "elastic:" + q))
                                  or present(material, q, formulation) for q in options)]
            if material and not thermal_reaches_region and not has(study, "study:defaultTemperature"):
                table_properties = {path.name for table in material.GetChildren()
                                    if value(table, "table:independentQuantity") == "temperature"
                                    for path in targets(table, "table:dependentProperty")
                                    if path.GetPrimPath() == material.GetPath()}
                if any("material:" + q in table_properties or "elastic:" + q in table_properties
                       for options in requirements for q in options):
                    missing.append(["defaultTemperature"])
            if kind is None:
                missing.append(["study:kind"])
            mismatches = []
            if not material:
                mismatches.append("missing_material_binding")
            if ["piezoelectricStressCharge"] in missing and material:
                mismatches.append("material_lacks_piezoelectric_stress_charge")
            if material and present(material, "electricConductivity") and present(material, "resistivity"):
                mismatches.append("conductivity_and_resistivity_both_authored")
            findings.append({"region": str(region.GetPath()), "field": str(field.GetPath()),
                             "missing": missing, "mismatches": mismatches})
    return findings


def validate_material_inputs(stage):
    """Reject ambiguous electrical laws and malformed coordinate systems."""
    from .registration import require_schema_registration

    require_schema_registration()
    from .names import require_known_names

    require_known_names(stage, applies_transforms=True, applies_imported_states=True)

    from pxr import Usd

    from .laws import validate_spatial_material_axes

    spatial = validate_spatial_material_axes(stage)
    for prim in Usd.PrimRange(stage.GetDefaultPrim()):
        if prim.HasAPI("CoordinateSystemAPI") and prim.GetPath() not in spatial:
            origin, x, y = (prim.GetAttribute("coordinateSystem:" + name).Get()
                            for name in ("origin", "xAxis", "yAxis"))
            if origin is None or x is None or y is None or not valid_material_axes(x, y):
                raise ValueError(f"Invalid material coordinate system at {prim.GetPath()}")
        if not prim.HasAPI("MaterialAPI"):
            continue
        authored = {attr.GetName() for attr in prim.GetAuthoredAttributes() if attr.HasAuthoredValueOpinion()}
        targets = {path.name for child in prim.GetChildren()
                   if child.HasAPI("PropertyTableAPI")
                   for path in child.GetRelationship("table:dependentProperty").GetTargets()
                   if path.GetPrimPath() == prim.GetPath()}
        quantities = authored | targets
        conductivity = {"material:electricConductivity", "material:electricConductivityTensor"}
        if quantities & conductivity and ("material:resistivity" in quantities
                                          or prim.HasAPI("LinearizedResistivityAPI")):
            raise ValueError(f"Conductivity and resistivity both specified at {prim.GetPath()}")
        for quantity in authored:
            if quantity.startswith("material:") and quantity + "Tensor" in authored:
                raise ValueError(f"Scalar and tensor both authored for {quantity} at {prim.GetPath()}")
