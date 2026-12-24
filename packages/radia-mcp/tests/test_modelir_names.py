"""Guards: ModelIR reader name and transform rules across wire versions.
Assumes: OpenUSD supplies registered prim definitions and composed metadata.
"""

import pytest

pytest.importorskip("pxr")
from pxr import Plug, Sdf, Usd, UsdGeom

from radia_mcp.modelir import IR_VERSION, ModelIR
from radia_mcp.modelir.names import require_known_names, scan_names
from radia_mcp.modelir.registration import require_schema_registration
from radia_mcp.modelir.usd_io import read_model, read_observations, write_model


def stage_with_version(version="1.1.0"):
    stage = Usd.Stage.CreateInMemory()
    root = stage.DefinePrim("/Model", "Scope")
    stage.SetDefaultPrim(root)
    root.AddAppliedSchema("ModelNameAPI")
    root.GetAttribute("model:name").Set("names")
    root.CreateAttribute("model:irVersion", Sdf.ValueTypeNames.String).Set(version)
    return stage, root


def author(prim, name):
    prim.CreateAttribute(name, Sdf.ValueTypeNames.String).Set("value")


def test_registered_schemas_and_all_bad_names():
    stage, root = stage_with_version()
    prim = stage.DefinePrim("/Model/Domain", "Cube")
    prim.AddAppliedSchema("PhysicsRigidBodyAPI")
    prim.AddAppliedSchema("TypoAPI")
    author(prim, "region:extendMode")
    author(root, "model:record:typo")
    assert scan_names(stage)["rejected"] == [
        ("/Model", "model:record:typo"),
        ("/Model/Domain", "TypoAPI"),
        ("/Model/Domain", "region:extendMode"),
    ]
    with pytest.raises(ValueError) as error:
        require_known_names(stage)
    for name in ("TypoAPI", "region:extendMode", "model:record:typo"):
        assert name in str(error.value)


def test_builtin_properties_and_declared_annotations():
    stage, root = stage_with_version()
    cube = UsdGeom.Cube.Define(stage, "/Model/Cube")
    cube.CreateSizeAttr(1)
    cube.GetPrim().AddAppliedSchema("PhysicsRigidBodyAPI")
    cube.GetPrim().GetAttribute("physics:rigidBodyEnabled").Set(True)
    author(cube.GetPrim(), "primvars:extra")
    author(cube.GetPrim(), "note")
    assert scan_names(stage)["rejected"] == [
        ("/Model/Cube", "note"), ("/Model/Cube", "primvars:extra")
    ]
    root.GetAttribute("model:annotationPrefixes").Set(["primvars", "note"])
    assert require_known_names(stage)["annotations"] == [
        ("/Model/Cube", "note"), ("/Model/Cube", "primvars:extra")
    ]


@pytest.mark.parametrize("prefixes", [["region"], ["xformOp"], [""], ["note", "note"], ["a:b"]])
def test_invalid_annotation_prefixes(prefixes):
    stage, root = stage_with_version()
    root.GetAttribute("model:annotationPrefixes").Set(prefixes)
    with pytest.raises(ValueError, match=r"/Model: model:annotationPrefixes"):
        require_known_names(stage)


@pytest.mark.parametrize("kind, finding", [
    ("translate", "xformOpOrder"), ("reset", "xformOpOrder"), ("sample", "xformOp:translate"),
])
def test_transform_requires_reader_support(kind, finding):
    stage, _ = stage_with_version()
    xform = UsdGeom.Xform.Define(stage, "/Model/Domain")
    op = xform.AddTranslateOp()
    op.Set((0, 0, 0))
    assert require_known_names(stage)["transforms"] == []
    if kind == "translate":
        op.Set((1, 0, 0))
    elif kind == "reset":
        xform.SetResetXformStack(True)
    else:
        op.Set((0, 0, 0), 1)
    with pytest.raises(ValueError, match=f"/Model/Domain: {finding}"):
        require_known_names(stage)
    assert ("/Model/Domain", finding) in require_known_names(
        stage, applies_transforms=True
    )["transforms"]


def test_known_unapplied_fields_are_rejected_and_unknown_type_is_reported():
    stage, _ = stage_with_version()
    prim = stage.DefinePrim("/Model/Domain", "UnknownType")
    author(prim, "model:name")
    prim.CreateRelationship("region:material").AddTarget("/Model")
    report = scan_names(stage)
    assert report["unapplied"] == [
        ("/Model/Domain", "model:name"), ("/Model/Domain", "region:material"),
    ]
    with pytest.raises(ValueError, match=r"/Model/Domain: model:name .*ModelNameAPI.*region:material .*RegionAPI"):
        require_known_names(stage)
    stage.GetDefaultPrim().GetAttribute("model:irVersion").Set("1.0.0")
    assert require_known_names(stage)["unapplied"] == report["unapplied"]
    stage.GetDefaultPrim().GetAttribute("model:irVersion").Set("1.1.0")
    prim.AddAppliedSchema("RegionAPI")
    assert scan_names(stage)["unknown_types"] == [("/Model/Domain", "UnknownType")]
    assert report["unknown_types"] == [("/Model/Domain", "UnknownType")]
    prim.AddAppliedSchema("ModelNameAPI")
    prim.SetTypeName("Scope")
    report = require_known_names(stage)
    assert report["unapplied"] == report["unknown_types"] == []


@pytest.mark.parametrize("version", ["1.0.0", "0.8"])
def test_legacy_reports_without_rejecting(version, tmp_path):
    stage, root = stage_with_version(version)
    author(root, "region:extendMode")
    root.AddAppliedSchema("TypoAPI")
    report = require_known_names(stage)
    assert report["legacy_findings"] == [
        ("/Model", "TypoAPI"), ("/Model", "region:extendMode")
    ]
    path = tmp_path / "legacy.usda"
    stage.Export(str(path))
    assert read_model(path).name == "names"


def test_inactive_instance_proxy_is_scanned():
    stage, _ = stage_with_version()
    source = stage.DefinePrim("/Source")
    child = stage.DefinePrim("/Source/Inactive")
    author(child, "region:extendMode")
    child.SetActive(False)
    instance = stage.DefinePrim("/Model/Instance")
    instance.GetReferences().AddInternalReference(source.GetPath())
    instance.SetInstanceable(True)
    assert ("/Model/Instance/Inactive", "region:extendMode") in scan_names(stage)["rejected"]


def test_file_reader_checks(tmp_path):
    path = tmp_path / "model.usda"
    model = ModelIR(name="names")
    write_model(path, model)
    assert read_model(path) == model
    stage = Usd.Stage.Open(str(path))
    author(stage.GetDefaultPrim(), "region:extendMode")
    stage.GetRootLayer().Save()
    for reader in (read_model, read_observations):
        with pytest.raises(ValueError, match="region:extendMode"):
            reader(path)


def test_model_reader_requires_version(tmp_path):
    stage, root = stage_with_version()
    root.RemoveProperty("model:irVersion")
    path = tmp_path / "unversioned.usda"
    stage.Export(str(path))
    with pytest.raises(ValueError, match="Unsupported ModelIR version"):
        read_model(path)


@pytest.mark.parametrize("translation", [(0, 0, 0), (1, 0, 0)])
@pytest.mark.parametrize("applies_transforms", [False, True])
def test_unordered_transform_is_rejected(translation, applies_transforms):
    stage, _ = stage_with_version()
    cube = UsdGeom.Cube.Define(stage, "/Model/Cube").GetPrim()
    cube.CreateAttribute("xformOp:translate", Sdf.ValueTypeNames.Double3).Set(translation)
    with pytest.raises(ValueError, match="/Model/Cube: xformOp:translate"):
        require_known_names(stage, applies_transforms=applies_transforms)


def test_inverse_entry_counts_as_ordered():
    stage, _ = stage_with_version()
    xform = UsdGeom.Xform.Define(stage, "/Model/Xform")
    op = xform.AddTranslateOp()
    op.Set((1, 0, 0))
    xform.GetXformOpOrderAttr().Set(["!invert!xformOp:translate"])
    report = require_known_names(stage, applies_transforms=True)
    assert report["transforms"] == [("/Model/Xform", "xformOpOrder")]


@pytest.mark.parametrize("version", ["1.0.0", "0.8"])
def test_legacy_unordered_transform_is_reported(version):
    stage, _ = stage_with_version(version)
    cube = UsdGeom.Cube.Define(stage, "/Model/Cube").GetPrim()
    cube.CreateAttribute("xformOp:translate", Sdf.ValueTypeNames.Double3).Set((1, 0, 0))
    report = require_known_names(stage, applies_transforms=True)
    assert report["legacy_findings"] == report["transforms"] == [
        ("/Model/Cube", "xformOp:translate")
    ]


@pytest.mark.parametrize("version", [None, "1.0.0", "1.1.0"])
def test_validate_laws_requires_applied_api(version):
    """Guards: a modern law record requires the defining applied API.

    Assumes: the field property alone cannot identify an applied field schema.
    """
    from radia_mcp.modelir.laws import validate_laws

    stage, root = stage_with_version(version or "1.1.0")
    if version is None:
        root.RemoveProperty("model:irVersion")
    field = stage.DefinePrim("/Model/Field")
    field.CreateAttribute("field:surfaceQuadrature", Sdf.ValueTypeNames.Token).Set("edge_midpoints")
    if version == "1.0.0":
        validate_laws(stage)
    else:
        with pytest.raises(ValueError, match="field:surfaceQuadrature.*applied API"):
            validate_laws(stage)
    field.AddAppliedSchema("FieldAPI")
    validate_laws(stage)


@pytest.mark.parametrize("property_name", ["model:name", "model:record:study"])
def test_modern_record_rejects_relationship(property_name):
    stage, prim = stage_with_version()
    prim.RemoveProperty(property_name)
    prim.CreateRelationship(property_name)
    with pytest.raises(ValueError, match=f"/Model.*{property_name}.*expected attribute"):
        require_known_names(stage)
    prim.GetAttribute("model:irVersion").Set("1.0.0")
    assert not require_known_names(stage)["rejected"]


def test_modern_record_requires_name(tmp_path):
    path = tmp_path / "missing-name.usda"
    stage, prim = stage_with_version()
    prim.RemoveProperty("model:name")
    stage.GetRootLayer().Export(str(path))
    with pytest.raises(ValueError, match="/Model.*model:name"):
        read_model(path)


@pytest.mark.parametrize("reader", [read_model, read_observations])
def test_invalid_usd_refusal_is_path_free(tmp_path, reader):
    path = tmp_path / "invalid.usda"
    path.write_text("invalid USDA", encoding="utf-8")
    with pytest.raises(ValueError, match="^Could not open USD file$") as exc:
        reader(path)
    assert exc.value.__cause__ is not None



def test_modern_schema_rejects_attribute_in_place_of_relationship():
    stage, prim = stage_with_version()
    author(prim, "magnetic:bhCurve")
    with pytest.raises(ValueError, match="/Model.*magnetic:bhCurve.*expected relationship"):
        require_known_names(stage)


def _token_properties():
    require_schema_registration()
    registry = Usd.SchemaRegistry()
    plugin = Plug.Registry().GetPluginWithName("modelirPhysics")
    for info in plugin.metadata["Types"].values():
        identifier = info["schemaIdentifier"]
        definition = registry.FindAppliedAPIPrimDefinition(identifier)
        for template in definition.GetPropertyNames():
            spec = definition.GetSchemaPropertySpec(template)
            if not isinstance(spec, Sdf.AttributeSpec) or not spec.HasInfo("allowedTokens"):
                continue
            if registry.IsMultipleApplyNameTemplate(template):
                schema = f"{identifier}:example"
                name = registry.MakeMultipleApplyNameInstance(template, "example")
            else:
                schema, name = identifier, template
            yield schema, name, spec.typeName


@pytest.mark.parametrize("schema,name,type_name", list(_token_properties()))
def test_each_schema_token_is_checked(schema, name, type_name):
    """Guards: All declared token lists are enforced in the current ModelIR version."""
    stage = Usd.Stage.CreateInMemory()
    prim = stage.DefinePrim("/Model", "Scope")
    stage.SetDefaultPrim(prim)
    prim.AddAppliedSchema(schema)
    version = prim.CreateAttribute("model:irVersion", Sdf.ValueTypeNames.String)
    unknown = "unlisted_token"
    prim.CreateAttribute(name, type_name).Set(
        [unknown] if type_name == Sdf.ValueTypeNames.TokenArray else unknown
    )
    for legacy in ("0.8", "1.0.7"):
        version.Set(legacy)
        assert not scan_names(stage)["rejected"]
    version.Set(IR_VERSION)
    assert any(path == "/Model" and finding.startswith(f"{name} (unknown token {unknown!r}")
               for path, finding in scan_names(stage)["rejected"])


def test_closed_token_metadata_matches_readers():
    """Guards: The documented and registered vocabularies track Python readers."""
    from pathlib import Path

    from radia_mcp.modelir import SOURCE_KINDS, materials
    from radia_mcp.modelir.acoustic_laws import _TIME_CONVENTIONS
    from radia_mcp.modelir.laws import _PHASOR_AMPLITUDES

    directory = Path(materials.__file__).parent
    authored, generated = (
        Sdf.Layer.FindOrOpen(str(directory / name))
        for name in ("schema.usda", "generatedSchema.usda")
    )
    vocabularies = {
        "FieldAPI.field:formulation": {
            token for group in materials.FORMULATIONS_BY_PHYSICS.values() for token in group
        },
        "SourceAPI.source:kind": set(SOURCE_KINDS),
        "StudyAPI.study:phasorAmplitude": set(_PHASOR_AMPLITUDES),
        "StudyAPI.study:phasorTimeConvention": set(_TIME_CONVENTIONS),
    }
    for name, expected in vocabularies.items():
        for layer in (authored, generated):
            tokens = list(layer.GetAttributeAtPath("/" + name).GetInfo("allowedTokens"))
            assert len(tokens) == len(expected) and set(tokens) == expected, (name, tokens, expected)
