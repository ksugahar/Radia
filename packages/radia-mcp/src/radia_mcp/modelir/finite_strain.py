"""Validate the Green–Lagrange linear elastic field law."""

from .laws import _fail, _model_space, _prim, _targets, _token, _value


def validate_finite_strain(stage):
    from .usd_io import _stage_version

    version = _stage_version(stage, optional=True)
    if version is not None and version < (1, 2, 0):
        return

    name = "field:finiteStrainLaw"
    prims = list(stage.Traverse())
    for field in prims:
        if _value(field, name) is None:
            continue
        _token(field, name, ("green_lagrange_linear",))
        formulation = _value(field, "field:formulation")
        if not field.HasAPI("FieldAPI") or formulation not in (None, "elastic"):
            _fail(field, name, f"got formulation {formulation!r}, expected elastic on FieldAPI")

        quadrature = "field:stiffnessQuadrature"
        if _value(field, quadrature) == "fourteen_point":
            _fail(field, quadrature, f"small-strain rule is incompatible with {name}")

        space = _model_space(field)
        kind = _value(space, "space:kind")
        if kind not in (None, "three_dimensional", "planar", "axisymmetric"):
            _fail(space, "space:kind", f"got {kind!r}, expected three_dimensional, planar or axisymmetric for {name}")
        plane = _value(space, "space:planeFormulation")
        if kind == "planar" and plane not in (None, "plane_strain", "plane_stress"):
            _fail(space, "space:planeFormulation", f"got {plane!r}, expected plane_strain or plane_stress for {name}")
        plane_stress = kind == "planar" and plane == "plane_stress"

        regions = _targets(field, "field:regions")
        materials = []
        for region in prims:
            if region.HasAPI("RegionAPI") and (not regions or region.GetPath() in regions):
                _validate_strain_region(stage, region, name)
                materials.extend(_prim(stage, link) for link in _targets(region, "region:material"))
        if plane_stress:
            for material in materials:
                if _value(material, "prony:deviatoricRatios") is not None:
                    _fail(material, "prony:deviatoricRatios", f"Prony material is incompatible with plane stress for {name}")
        reason = _thermal_strain_refusal(prims, materials, plane_stress)
        _validate_strain_studies(stage, prims, field, name, reason)


def _thermal_strain_refusal(prims, materials, plane_stress):
    if plane_stress:
        return "thermal strain requires three dimensions, plane strain or axisymmetry"
    tabulated = {
        path for prim in prims
        if prim.HasAPI("PropertyTableAPI") and _value(prim, "table:independentQuantity") == "temperature"
        for path in _targets(prim, "table:dependentProperty")
    }

    def depends_on_temperature(*names):
        return any(material.GetPath().AppendProperty(name) in tabulated
                   for material in materials if material for name in names)

    expansion = ("material:thermalExpansionCoefficient", "material:thermalExpansionCoefficientTensor")
    expands = depends_on_temperature(*expansion) or any(_has_expansion(material) for material in materials)
    if not expands and any(_value(material, "prony:shiftLaw") not in (None, "none") for material in materials):
        return None  # Temperature acts through the shift factor alone.
    if depends_on_temperature(*expansion, "elastic:youngModulus", "elastic:poissonRatio", "elastic:stiffnessTensor"):
        return "thermal strain requires constant expansion and elastic coefficients"
    for material in materials:
        tensor = _value(material, "material:thermalExpansionCoefficientTensor")
        if tensor is not None and any(value for row in tensor for value in row):
            return "thermal strain requires scalar thermal expansion"
        if _value(material, "elastic:stiffnessTemperatureValues") is not None:
            return "thermal strain requires temperature-independent elastic stiffness"
        if _value(material, "elastic:stiffnessTensor") is not None:
            return "thermal strain requires isotropic elastic stiffness"
    if any(_value(material, "prony:deviatoricRatios") is not None
           or _value(material, "prony:shiftLaw") not in (None, "none") for material in materials):
        return ("thermal strain with nonzero expansion is incompatible with Prony materials" if expands
                else "temperature with Prony materials requires a temperature-dependent shift law")
    return None


def _has_expansion(material):
    coefficient = _value(material, "material:thermalExpansionCoefficient")
    tensor = _value(material, "material:thermalExpansionCoefficientTensor")
    return bool(coefficient) or (tensor is not None and any(value for row in tensor for value in row))


def _validate_strain_region(stage, region, name):
    sheet = _value(region, "region:sheetModel")
    if sheet is not None:
        _fail(region, "region:sheetModel", f"got {sheet!r}, expected a solid region for {name}")
    for prop in ("initialStrain:value", "initialStrain:tensor"):
        value = _value(region, prop)
        if value is not None:
            _fail(region, prop, f"got {value!r}, expected no initial strain for {name}")
    for path in _targets(region, "region:material"):
        material = _prim(stage, path)
        law = _value(material, "hyperelastic:law")
        if law is not None:
            _fail(material, "hyperelastic:law", f"got {law!r}, expected no hyperelastic law for {name}")
        if not material:
            continue
        for attr in material.GetAuthoredAttributes():
            prop = attr.GetName()
            if prop.startswith(("plastic:", "creep:")):
                value = _value(material, prop)
                if value is not None:
                    _fail(material, prop, f"got {value!r}, expected no inelastic law for {name}")


def _validate_strain_studies(stage, prims, field, name, reason):
    path = field.GetPath()
    for prim in prims:
        if prim.HasAPI("StudyAPI"):
            _validate_strain_study(stage, prim, path, name, reason)
        if prim.HasAPI("CouplingAPI") and _value(prim, "coupling:quantity") in ("temperature", "thermoelastic_damping"):
            if path in (_targets(prim, "coupling:targetField") or (path,)) or (
                _value(prim, "coupling:quantity") == "thermoelastic_damping"
                and path in _targets(prim, "coupling:sourceField")
            ):
                if reason is None and _value(prim, "coupling:quantity") == "temperature":
                    continue
                detail = ("thermoelastic damping is incompatible"
                          if _value(prim, "coupling:quantity") == "thermoelastic_damping" else reason)
                _fail(prim, "coupling:quantity", f"{detail} for {name}")
        if (reason is not None and prim.HasAPI("ImportedStateAPI") and _value(prim, "importedState:quantity") == "temperature"
                and _value(prim, "importedState:role") == "load"
                and path in (_targets(prim, "importedState:field") or (path,))):
            _fail(prim, "importedState:quantity", f"{reason} for {name}")


def _validate_strain_study(stage, study, path, name, reason):
    fields = _targets(study, "study:fields")
    base = study
    links = _targets(study, "study:linearizationStudy")
    if _value(study, "study:kind") == "eigenfrequency" and links:
        base = _prim(stage, links[0])
        if not base or not base.HasAPI("StudyAPI"):
            return  # The linearization validator diagnoses invalid links.
        base_fields = _targets(base, "study:fields")
        if ((not base_fields or path in base_fields) and (not fields or path in fields)):
            measure = "study:linearizationStrainMeasure"
            value = _value(study, measure)
            if value != "green_lagrange":
                _fail(study, measure, f"got {value!r}, expected green_lagrange for {name}")
    if fields and path not in fields:
        return
    geometry = "study:geometricNonlinearity"
    value = _value(base, geometry)
    if value is not True:
        _fail(base, geometry, f"got {value!r}, expected true for {path} {name}")
    if reason is None:
        return
    uniform = "study:mechanicalConstantTemperature"
    if _value(base, uniform) is True:
        _fail(base, uniform, f"{reason} for {name}")
    temperature = "study:loadStepTemperatures"
    value = _value(base, temperature)
    if value is not None and len(value):
        _fail(base, temperature, f"{reason} for {name}")
