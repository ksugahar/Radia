"""Classify authored names before reading a ModelIR stage."""

from .registration import require_schema_registration


_INTRODUCED_IN = {
    "boundary:wallMaterial": (1, 2, 0),
    "boundary:absorbingRadiusRule": (1, 2, 0),
    "bh:startSlopeRule": (1, 2, 0),
    "motor:motionIntegration": (1, 2, 0),
    "circuit:sourceTimeEvaluation": (1, 2, 0),
    "boundary:jointForceDistribution": (1, 2, 0),
    "boundary:remoteMeanQuadrature": (1, 2, 0),
    "study:inertiaDensityMeasure": (1, 2, 0),
    "study:prescribedNodeInertia": (1, 2, 0),
    "study:hereditaryIntegration": (1, 2, 0),
    "study:bucklingLinearization": (1, 2, 0),
    "boundary:pairedSpringLaw": (1, 2, 0),
    "boundary:electrodeFilmModel": (1, 2, 0),
    "boundary:electrodeFilmThickness": (1, 2, 0),
    "boundary:electrodeFilmReversedFaces": (1, 2, 0),
    "boundary:electrodeSurfacePotential": (1, 2, 0),
    "geometry:sheetMagneticFields": (1, 2, 0),
    "coil:windingAxisPoint": (1, 2, 0),
    "coil:windingAxisDirection": (1, 2, 0),
    "coil:sheetCurrentQuadrature": (1, 2, 0),
    "incidentWave:evaluation": (1, 2, 0),
    "boundary:loadConfiguration": (1, 2, 0),
    "field:finiteStrainLaw": (1, 2, 0),
    "coupling:temperatureEvaluation": (1, 2, 0),
    "coupling:interfaceQuadrature": (1, 2, 0),
    "coupling:sourceTimeEvaluation": (1, 2, 0),
    "coupling:heatQuadrature": (1, 2, 0),
    "field:incrementalPermeabilityEvaluation": (1, 2, 0),
    "study:initialPrescribedValues": (1, 2, 0),
    "field:inertia": (1, 2, 0),
    "study:boundaryCoefficientTime": (1, 2, 0),
    "study:sourceTimeEvaluation": (1, 2, 0),
    "field:plateCoefficientEvaluation": (1, 2, 0),
    "study:stefanBoltzmannConstant": (1, 2, 0),
    "study:inertiaReliefAccelerations": (1, 2, 0),
    "contact:normalStiffnessPerArea": (1, 2, 0),
    "contact:discretization": (1, 2, 0),
    "field:stiffnessQuadrature": (1, 2, 0),
    "field:massQuadrature": (1, 2, 0),
    "field:edgeSpace": (1, 2, 0),
    "field:edgeVolumeQuadrature": (1, 2, 0),
    "field:bodyForceQuadrature": (1, 2, 0),
    "field:boundaryMatrixQuadrature": (1, 2, 0),
    "field:magneticQuadrature": (1, 2, 0),
    "coil:divergenceTreatment": (1, 2, 0),
    "coil:divergencePotentialCondition": (1, 2, 0),
}


def _property_names(definition, instance, registry):
    if definition is None:
        return set()
    return {
        registry.MakeMultipleApplyNameInstance(name, instance)
        if instance and registry.IsMultipleApplyNameTemplate(name) else name
        for name in definition.GetPropertyNames()
    }


def _property_kind(definition, name):
    if definition is None:
        return None
    spec = definition.GetSchemaPropertySpec(name)
    if spec is not None:
        from pxr import Sdf

        return "relationship" if isinstance(spec, Sdf.RelationshipSpec) else "attribute"
    return None


def scan_names(stage, *, applies_transforms=False, require_version=False):
    """Return sorted (prim path, name) pairs grouped by finding.

    Scan composed authored properties and applied schema metadata, including
    inactive prims and instance proxies wherever USD traverses them. Unloaded
    contents, descendants hidden by inactive ancestors, unselected variants,
    and layer opinions removed from composition are outside this scan.
    Pass applies_transforms=True only when the reader applies the transforms.
    require_version=True also rejects stages without a version attribute.
    """
    require_schema_registration()
    from dataclasses import fields

    from pxr import Gf, Plug, Sdf, Usd, UsdGeom

    from . import ModelIR
    from .usd_io import _stage_version

    version = _stage_version(stage, optional=not require_version)
    strict = version is not None and version >= (1, 1, 0)
    report = {key: [] for key in (
        "rejected", "annotations", "transforms", "unapplied", "unknown_types", "legacy_findings"
    )}
    registry = Usd.SchemaRegistry()
    plugin = Plug.Registry().GetPluginWithName("modelirPhysics")
    schemas = {
        info["schemaIdentifier"]: registry.FindAppliedAPIPrimDefinition(info["schemaIdentifier"])
        for info in plugin.metadata["Types"].values()
    }
    known = {"model:irVersion", *(f"model:record:{field.name}" for field in fields(ModelIR))}
    kinds = dict.fromkeys(known, "attribute")
    templates = set()
    defining_apis = {}
    for identifier, definition in schemas.items():
        for name in definition.GetPropertyNames():
            kinds[name] = _property_kind(definition, name)
            defining_apis.setdefault(name, []).append(identifier)
            (templates if registry.IsMultipleApplyNameTemplate(name) else known).add(name)
    prefixes = {name.partition(":")[0] for name in known | templates}
    default = stage.GetDefaultPrim()
    annotations = set()
    problems = []

    if default:
        attribute = default.GetAttribute("model:annotationPrefixes")
        if attribute and attribute.HasAuthoredValueOpinion():
            values = attribute.Get()
            if attribute.GetTypeName() != Sdf.ValueTypeNames.StringArray or values is None:
                problems.append((str(default.GetPath()), "model:annotationPrefixes (expected string[])"))
            else:
                for value in values:
                    if not value or ":" in value or value in prefixes | {"xformOp"} or value in annotations:
                        problems.append((str(default.GetPath()), f"model:annotationPrefixes ({value!r})"))
                    else:
                        annotations.add(value)

    for prim in Usd.PrimRange.Stage(stage, Usd.TraverseInstanceProxies(Usd.PrimAllPrimsPredicate)):
        path = str(prim.GetPath())
        applied = set(prim.GetAppliedSchemas())
        metadata = prim.GetMetadata("apiSchemas")
        authored = set(metadata.GetAppliedItems()) if metadata is not None else set()
        type_name = prim.GetTypeName()
        concrete = registry.FindConcretePrimDefinition(type_name)
        if type_name and not registry.GetTypeFromSchemaTypeName(type_name):
            report["unknown_types"].append((path, type_name))
        builtin = _property_names(concrete, "", registry)
        builtin_kinds = {name: _property_kind(concrete, name) for name in builtin}
        model_properties = set()
        token_options = {}
        for schema in applied | authored:
            identifier, instance = registry.GetTypeNameAndInstance(schema)
            if identifier in schemas:
                if schema in applied:
                    definition = schemas[identifier]
                    model_properties.update(_property_names(definition, instance, registry))
                    if strict:
                        for original in definition.GetPropertyNames():
                            spec = definition.GetSchemaPropertySpec(original)
                            if isinstance(spec, Sdf.AttributeSpec) and spec.typeName in (
                                Sdf.ValueTypeNames.Token, Sdf.ValueTypeNames.TokenArray
                            ):
                                options = spec.GetInfo("allowedTokens") if spec.HasInfo("allowedTokens") else ()
                                if options:
                                    name = (registry.MakeMultipleApplyNameInstance(original, instance)
                                            if instance and registry.IsMultipleApplyNameTemplate(original)
                                            else original)
                                    token_options[name] = options
                continue
            definition = registry.FindAppliedAPIPrimDefinition(identifier)
            if definition is None and not registry.GetAPITypeFromSchemaTypeName(identifier):
                problems.append((path, schema))
            elif schema in applied:
                builtin.update(_property_names(definition, instance, registry))
                if strict and definition is not None:
                    for original in definition.GetPropertyNames():
                        name = (registry.MakeMultipleApplyNameInstance(original, instance)
                                if instance and registry.IsMultipleApplyNameTemplate(original) else original)
                        builtin_kinds[name] = _property_kind(definition, original)
        invalid_order = False
        for prop in prim.GetAuthoredProperties():
            name = prop.GetName()
            introduced = _INTRODUCED_IN.get(name)
            if version is not None and introduced is not None and version < introduced:
                required = ".".join(map(str, introduced))
                finding = f"{name} (declared ModelIR {'.'.join(map(str, version))}; requires ModelIR {required})"
                problems.append((path, finding if strict else name))
                continue
            if strict:
                kind = builtin_kinds.get(name) or kinds.get(name)
                if name == "xformOpOrder" or name.startswith("xformOp:"):
                    kind = "attribute"
                if kind is None:
                    kind = next((kinds[t] for t in templates if _matches_template(name, (t,), registry)), None)
                expected = Sdf.RelationshipSpec if kind == "relationship" else Sdf.AttributeSpec
                if kind and any(not isinstance(spec, expected) for spec in prop.GetPropertyStack()):
                    problems.append((path, f"{name} (expected {kind})"))
                    invalid_order |= name == "xformOpOrder"
                    continue
                options = token_options.get(name)
                if options and isinstance(prop, Usd.Attribute) and prop.HasAuthoredValueOpinion():
                    times = [Usd.TimeCode.Default(), *prop.GetTimeSamples()]
                    for time in times:
                        value = prop.Get(time)
                        if value is None:
                            continue
                        words = (value,) if isinstance(value, str) else (
                            value if prop.GetTypeName() == Sdf.ValueTypeNames.TokenArray else (value,)
                        )
                        for word in words:
                            if ((name, word) in {
                                ("boundary:kind", "good_conductor_wall"),
                                ("coupling:forceStress", "maxwell_de"),
                                ("study:timeIntegrationScheme", "backward_euler"),
                                ("field:stiffnessQuadrature", "gauss_3x3"),
                                ("field:massQuadrature", "gauss_3x3"),
                                ("coil:currentDistribution", "stationary_conduction_by_material"),
                                ("coil:currentDistribution", "projected_angle_gradient"),
                            }
                                    and version < (1, 2, 0)):
                                problems.append((path, f"{name}={word} (requires ModelIR 1.2.0)"))
                            elif word not in options:
                                message = f"unknown token {word!r}"
                                if introduced is not None:
                                    message += f"; expected one of {', '.join(options)}"
                                problems.append((path, f"{name} ({message})"))
            prefix = name.partition(":")[0]
            if name in builtin or name == "xformOpOrder" or name.startswith("xformOp:"):
                continue
            if name in known or name in model_properties or _matches_template(name, templates, registry):
                if name not in model_properties and name != "model:irVersion" and not name.startswith("model:record:"):
                    report["unapplied"].append((path, name))
                    if strict:
                        owners = set(defining_apis.get(name, ()))
                        for template in templates:
                            if _matches_template(name, (template,), registry):
                                owners.update(defining_apis[template])
                        problems.append((path, f"{name} (requires applied API: {', '.join(sorted(owners))})"))
            elif prefix in prefixes:
                problems.append((path, name))
            elif prefix in annotations:
                report["annotations"].append((path, name))
            else:
                problems.append((path, name))

        if invalid_order:
            continue
        xform = UsdGeom.Xformable(prim)
        reasons = []
        if xform.GetResetXformStack() or xform.GetLocalTransformation() != Gf.Matrix4d(1):
            reasons.append("xformOpOrder")
        order = prim.GetAttribute("xformOpOrder")
        ordered_names = {token.removeprefix("!invert!") for token in (order.Get() or ())} if order else set()
        unordered = []
        for attr in prim.GetAuthoredAttributes():
            name = attr.GetName()
            if name.startswith("xformOp:"):
                if name not in ordered_names:
                    unordered.append(name)
                elif attr.GetNumTimeSamples():
                    reasons.append(name)
        report["transforms"].extend((path, name) for name in reasons + unordered)
        problems.extend((path, name) for name in unordered)
        if not applies_transforms:
            problems.extend((path, name) for name in reasons)

    report["rejected" if strict else "legacy_findings"] = problems
    return {key: sorted(set(entries)) for key, entries in report.items()}


def _matches_template(name, templates, registry):
    for template in templates:
        prefix, suffix = template.split("__INSTANCE_NAME__", 1)
        if name.startswith(prefix) and name.endswith(suffix):
            end = len(name) - len(suffix)
            instance = name[len(prefix):end]
            if instance and registry.MakeMultipleApplyNameInstance(template, instance) == name:
                return True
    return False


def require_known_names(
    stage, *, applies_transforms=False, applies_imported_states=False, require_version=False,
):
    """Raise for all rejected names, or return the scan report."""
    from .imported_state import require_applicable_stage, validate_imported_states

    if applies_imported_states:
        validate_imported_states(stage)
    else:
        require_applicable_stage(stage)
    report = scan_names(stage, applies_transforms=applies_transforms, require_version=require_version)
    if report["rejected"]:
        details = "; ".join(f"{path}: {name}" for path, name in report["rejected"])
        raise ValueError(
            f"Unsupported ModelIR names or transforms: {details}. "
            "Correct the schema names, declare annotation prefixes on the default prim, "
            "or remove transforms the reader cannot apply."
        )
    return report
