"""Guards: imported-state applicability, metadata, dependency and HDF5 contracts.
Assumes: the caller derives expected index coverage and components from its mesh.
"""

from hashlib import sha256

import pytest

pytest.importorskip("pxr")
from pxr import Gf, Sdf, Usd, UsdGeom

from radia_mcp.modelir.imported_state import (
    imported_value_components, read_imported_values, validate_imported_states,
)
from radia_mcp.modelir.materials import material_completeness
from radia_mcp.modelir.names import require_known_names, scan_names
from radia_mcp.modelir.usd_io import read_model


def prim(stage, name, api):
    node = stage.DefinePrim("/Model/" + name, "Scope")
    node.AddAppliedSchema(api)
    return node


def set_attr(node, name, value):
    node.GetAttribute(name).Set(value)


def link(node, name, *targets):
    node.GetRelationship(name).SetTargets([target.GetPath() for target in targets])


@pytest.fixture
def scene():
    stage = Usd.Stage.CreateInMemory()
    root = stage.DefinePrim("/Model", "Scope")
    stage.SetDefaultPrim(root)
    root.CreateAttribute("model:irVersion", Sdf.ValueTypeNames.String).Set("1.1.0")
    study, source, earlier = [prim(stage, name, "StudyAPI") for name in ("Study", "Source", "Earlier")]
    for item in (study, source, earlier):
        set_attr(item, "study:kind", "stationary")
    field = prim(stage, "Field", "FieldAPI")
    region = prim(stage, "Region", "RegionAPI")
    support = prim(stage, "Support", "SupportDescriptorAPI")
    material = prim(stage, "Material", "MaterialAPI")
    link(region, "region:material", material)
    return stage, study, source, earlier, field, region, support


def state(scene, name="Import", quantity="temperature", role="load"):
    stage, study, source, _, field, region, support = scene
    node = prim(stage, name, "ImportedStateAPI")
    for key, value in (("quantity", quantity), ("role", role)):
        set_attr(node, "importedState:" + key, value)
    link(node, "importedState:study", study)
    link(node, "importedState:sourceStudy", source)
    if role != "deformed_geometry":
        link(node, "importedState:field", field)
    if (quantity, role) == ("pressure", "load"):
        link(node, "importedState:supports", support)
    else:
        link(node, "importedState:regions", region)
    return node


def asset(node, location="node"):
    link(node, "importedState:sourceStudy")
    for name, value in (
        ("location", location), ("values", Sdf.AssetPath("values.h5")),
        ("valuesSha256", "1" * 64), ("valuesMeshSha256", "2" * 64),
    ):
        set_attr(node, "importedState:" + name, value)


@pytest.mark.parametrize("quantity,role,location", [
    ("displacement", "deformed_geometry", "node"),
    ("volumetric_heating", "load", "node"),
    ("volumetric_heating", "load", "element"),
    ("temperature", "load", "node"),
    ("temperature", "initial_value", "node"),
    ("pressure", "load", "node"),
    ("velocity", "initial_value", "node"),
    ("pressure", "initial_value", "node"),
])
def test_allowed_values(scene, quantity, role, location):
    node = state(scene, quantity=quantity, role=role)
    asset(node, location)
    if role == "initial_value" and quantity in ("velocity", "pressure"):
        partner = "pressure" if quantity == "velocity" else "velocity"
        asset(state(scene, "Partner", partner, role))
    validate_imported_states(scene[0])


@pytest.mark.parametrize("change,reason", [
    ("quantity", "quantity and role"), ("role", "quantity and role"),
    ("regions", "requires nonempty regions"), ("supports", "exclusively"),
    ("location", "location"), ("valuesSha256", "valuesSha256"),
    ("valuesMeshSha256", "valuesMeshSha256"), ("field", "field"),
    ("study", "study"), ("sourceStudy", "exactly one"),
    ("sourceTime", "sourceTime"), ("unresolved", "does not resolve"),
])
def test_invalid_metadata(scene, change, reason):
    node = state(scene)
    asset(node)
    if change in {"regions", "field", "study"}:
        link(node, "importedState:" + change)
    elif change == "supports":
        link(node, "importedState:supports", scene[6])
    elif change == "sourceStudy":
        link(node, "importedState:sourceStudy", scene[2])
    elif change == "unresolved":
        node.GetRelationship("importedState:regions").SetTargets(["/Missing"])
    else:
        invalid = {"sourceTime": 1.0, "location": "element"}
        set_attr(node, "importedState:" + change, invalid.get(change, "invalid"))
    with pytest.raises(ValueError, match=f"/Model/Import: .*{reason}"):
        validate_imported_states(scene[0])


def test_deformation_forbids_field(scene):
    node = state(scene, quantity="displacement", role="deformed_geometry")
    link(node, "importedState:field", scene[4])
    with pytest.raises(ValueError, match="field requires exactly 0"):
        validate_imported_states(scene[0])


def test_source_time(scene):
    node = state(scene)
    set_attr(scene[2], "study:kind", "transient")
    with pytest.raises(ValueError, match="requires finite sourceTime"):
        validate_imported_states(scene[0])
    set_attr(node, "importedState:sourceTime", 2.0)
    validate_imported_states(scene[0])
    set_attr(scene[2], "study:kind", "stationary")
    with pytest.raises(ValueError, match="requires a transient"):
        validate_imported_states(scene[0])


@pytest.mark.parametrize("kind", ["eigenfrequency", "linearized_buckling"])
def test_undefined_source_amplitude(scene, kind):
    state(scene)
    set_attr(scene[2], "study:kind", kind)
    with pytest.raises(ValueError, match="undefined amplitude"):
        validate_imported_states(scene[0])


def test_study_chain_and_cycle(scene):
    _, study, source, earlier, *_ = scene
    node = state(scene)
    middle = state(scene, "Middle")
    link(middle, "importedState:study", source)
    link(middle, "importedState:sourceStudy", earlier)
    validate_imported_states(scene[0])
    link(node, "importedState:sourceStudy", study)
    with pytest.raises(ValueError, match="sourceStudy equals study"):
        validate_imported_states(scene[0])
    link(node, "importedState:sourceStudy", source)
    last = state(scene, "Last")
    link(last, "importedState:study", earlier)
    link(last, "importedState:sourceStudy", study)
    with pytest.raises(ValueError, match="study cycle"):
        validate_imported_states(scene[0])


def test_overlap_and_initial_condition(scene):
    state(scene, role="initial_value")
    state(scene, "Duplicate", role="initial_value")
    with pytest.raises(ValueError, match="overlaps imported state"):
        validate_imported_states(scene[0])
    scene[0].RemovePrim("/Model/Duplicate")
    condition = prim(scene[0], "Initial", "InitialConditionAPI")
    link(condition, "initial:field", scene[4])
    link(condition, "initial:regions", scene[5])
    set_attr(condition, "initial:temperature", 293.0)
    with pytest.raises(ValueError, match="conflicts with initial condition"):
        validate_imported_states(scene[0])


def test_pair_must_share_source(scene):
    state(scene, quantity="velocity", role="initial_value")
    with pytest.raises(ValueError, match="matching pair"):
        validate_imported_states(scene[0])
    pressure = state(scene, "Pressure", "pressure", "initial_value")
    validate_imported_states(scene[0])
    link(pressure, "importedState:sourceStudy", scene[3])
    with pytest.raises(ValueError, match="matching pair"):
        validate_imported_states(scene[0])


@pytest.mark.parametrize("api,name,value", [
    ("StudyAPI", "study:predecessorResult", Sdf.AssetPath("result")),
    ("StudyAPI", "study:restartInputs", [Sdf.AssetPath("restart")]),
    ("BoundaryConditionAPI", "boundary:resultAsset", Sdf.AssetPath("result")),
    ("BoundaryConditionAPI", "boundary:kind", "referenced_field_load"),
])
def test_legacy_dependency(scene, api, name, value):
    stage = scene[0]
    set_attr(prim(stage, "Legacy", api), name, value)
    with pytest.raises(ValueError, match=f"{name} requires"):
        require_known_names(stage)
    version = stage.GetDefaultPrim().GetAttribute("model:irVersion")
    version.Set("1.0.0")
    validate_imported_states(stage)
    require_known_names(stage)
    version.Set("1.1.0")
    state(scene)
    validate_imported_states(stage)


def test_round_trip_and_reader_refusal(scene, tmp_path):
    stage = scene[0]
    state(scene)
    file = tmp_path / "import.usda"
    assert stage.Export(str(file))
    reopened = Usd.Stage.Open(str(file))
    assert not scan_names(reopened)["rejected"]
    validate_imported_states(reopened)
    assert not require_known_names(reopened, applies_imported_states=True)["rejected"]
    material_completeness(reopened)
    with pytest.raises(ValueError, match="/Model/Import: .*ImportedStateAPI"):
        require_known_names(reopened)
    with pytest.raises(ValueError, match="/Model/Import: .*ImportedStateAPI"):
        read_model(file)


@pytest.mark.parametrize("defect,reason", [
    (None, None), ("duplicate", "duplicate"), ("missing", "coverage"),
    ("extra", "coverage"), ("negative", "negative"), ("nan", "non-finite"),
    ("dtype", "float64"), ("shape", "shape"), ("hash", "SHA-256"),
])
def test_values_order_and_validation(tmp_path, defect, reason):
    h5py = pytest.importorskip("h5py")
    indices, values = [7, 3], [[17.5, 18.0], [3.25, 4.0]]
    if defect == "duplicate":
        indices[1] = 7
    elif defect == "negative":
        indices[1] = -3
    elif defect == "missing":
        indices.pop()
        values.pop()
    elif defect == "extra":
        indices.append(9)
        values.append([5.0, 6.0])
    elif defect == "nan":
        values[0][0] = float("nan")
    elif defect == "shape":
        values = [17.5, 3.25]
    file = tmp_path / "values.h5"
    with h5py.File(file, "w") as data:
        data.create_dataset("index", data=indices, dtype="i8")
        data.create_dataset("values", data=values, dtype="f4" if defect == "dtype" else "f8")
    digest = "0" * 64 if defect == "hash" else sha256(file.read_bytes()).hexdigest()
    if reason:
        with pytest.raises(ValueError, match=f"values.h5: .*{reason}"):
            read_imported_values(file, digest, [3, 7], 2)
    else:
        assert read_imported_values(file, digest, [3, 7], 2).tolist() == [[3.25, 4.0], [17.5, 18.0]]


@pytest.mark.parametrize("kind,components", [("planar", 2), ("axisymmetric", 2), ("three_dimensional", 3)])
def test_space_components(scene, kind, components):
    root = scene[0].GetDefaultPrim()
    root.AddAppliedSchema("ModelSpaceAPI")
    set_attr(root, "space:kind", kind)
    node = state(scene, quantity="displacement", role="deformed_geometry")
    validate_imported_states(scene[0])
    assert imported_value_components(node) == components


def test_transformed_stage_allows_inspection(scene, tmp_path):
    stage = scene[0]
    cube = UsdGeom.Cube.Define(stage, "/Model/Cube")
    cube.AddTranslateOp().Set((1, 0, 0))
    material_completeness(stage)
    file = tmp_path / "translated.usda"
    assert stage.Export(str(file))
    with pytest.raises(ValueError, match="/Model/Cube: xformOpOrder"):
        read_model(file)


@pytest.mark.parametrize("defect,reason", [
    ("missing", "region:material"), ("unresolved", "region:material"),
    ("tensor", "thermalConductivityTensor"), ("override", "override:valueTensor"),
    ("material_override", "override:valueTensor"),
    ("stiffness", "stiffnessTensor"), ("table", "stiffnessTemperatureValues"),
    ("piezo", "PiezoelectricAPI"), ("region_magnet", "PermanentMagnetAPI"),
    ("material_magnet", "PermanentMagnetAPI"),
])
def test_deformed_geometry_material_rejections(scene, defect, reason):
    stage, _, _, _, _, region, _ = scene
    material = stage.GetPrimAtPath("/Model/Material")
    state(scene, quantity="displacement", role="deformed_geometry")
    tensor = Gf.Matrix3d(1)
    tensor[0, 0] = 2
    match = rf"/Model/Import: region /Model/Region.*{reason}"
    if defect == "missing":
        link(region, "region:material")
    elif defect == "unresolved":
        region.GetRelationship("region:material").SetTargets(["/Model/Missing"])
    elif defect == "tensor":
        set_attr(material, "material:thermalConductivityTensor", tensor)
    elif defect in ("override", "material_override"):
        override = prim(stage, "Override", "MaterialOverrideAPI")
        if defect == "override":
            link(override, "override:regions", region)
        else:
            override.GetRelationship("override:property").SetTargets(
                ["/Model/Material.material:thermalConductivity"]
            )
        set_attr(override, "override:valueTensor", tensor)
    elif defect in ("stiffness", "table"):
        material.AddAppliedSchema("ElasticMaterialAPI")
        set_attr(material, "elastic:" + reason, [1.0] * 36)
    elif defect == "piezo":
        material.AddAppliedSchema("PiezoelectricAPI")
    else:
        (region if defect == "region_magnet" else material).AddAppliedSchema("PermanentMagnetAPI")
    with pytest.raises(ValueError, match=match):
        validate_imported_states(stage)


def test_deformed_geometry_accepts_scalar_tensor(scene):
    stage = scene[0]
    material = stage.GetPrimAtPath("/Model/Material")
    set_attr(material, "material:thermalConductivityTensor", Gf.Matrix3d(2))
    state(scene, quantity="displacement", role="deformed_geometry")
    validate_imported_states(stage)


def frozen_scene(scene, formulation="passive_scalar"):
    stage, study, source, _, flow, region, _ = scene
    set_attr(flow, "field:formulation", "fluid")
    set_attr(flow, "field:flowRegime", "turbulent")
    link(flow, "field:regions", region)
    receiver = prim(stage, "Receiver", "FieldAPI")
    set_attr(receiver, "field:formulation", formulation)
    link(receiver, "field:advectingField", flow)
    if formulation == "passive_scalar":
        set_attr(receiver, "field:scalarQuantity", "tracer")
        set_attr(receiver, "field:turbulentSchmidtNumber", 0.7)
        set_attr(stage.GetPrimAtPath("/Model/Material"), "material:scalarDiffusivity", 0.1)
        link(receiver, "field:regions", region)
    else:
        solid = prim(stage, "Solid", "RegionAPI")
        link(receiver, "field:regions", region, solid)
        set_attr(receiver, "field:turbulentPrandtlNumber", 0.85)
    set_attr(study, "study:kind", "transient")
    link(study, "study:fields", receiver)
    link(source, "study:fields", flow)
    return state(scene, quantity="velocity", role="frozen_field"), receiver


@pytest.mark.parametrize("formulation", ["passive_scalar", "thermal"])
def test_frozen_flow(scene, formulation):
    from radia_mcp.modelir.laws import validate_laws

    node, receiver = frozen_scene(scene, formulation)
    initial = prim(scene[0], "FlowInitial", "InitialConditionAPI")
    set_attr(initial, "initial:velocity", Gf.Vec3d(1, 0, 0))
    link(initial, "initial:field", scene[4])
    link(initial, "initial:regions", scene[5])
    stage = Usd.Stage.Open(Sdf.Layer.CreateAnonymous())
    stage.GetRootLayer().ImportFromString(scene[0].GetRootLayer().ExportToString())
    validate_imported_states(stage)
    validate_laws(stage)
    if formulation == "thermal":
        assert stage.GetPrimAtPath(receiver.GetPath()).GetAttribute(
            "field:turbulentPrandtlNumber"
        ).Get() == 0.85
    set_attr(node, "importedState:role", "initial_value")
    with pytest.raises(ValueError, match="conflicts with initial condition"):
        validate_imported_states(scene[0])


@pytest.mark.parametrize("case,error", [
    ("transient", "stationary sourceStudy"), ("asset", "stationary sourceStudy"),
    ("source_fields", "does not solve"), ("no_fields", "receiving study"),
    ("solved_flow", "receiving study"), ("nonfluid", "fluid field"),
    ("overlap", "overlaps"), ("initial_import", "conflicts with an imported velocity"),
])
def test_frozen_flow_invalid(scene, case, error):
    node, receiver = frozen_scene(scene)
    stage, study, source, _, flow, _, _ = scene
    if case == "transient":
        set_attr(source, "study:kind", "transient")
        set_attr(node, "importedState:sourceTime", 1.0)
    elif case == "asset":
        asset(node)
    elif case == "source_fields":
        link(source, "study:fields", receiver)
    elif case == "no_fields":
        link(study, "study:fields")
    elif case == "solved_flow":
        link(study, "study:fields", receiver, flow)
    elif case == "nonfluid":
        set_attr(flow, "field:formulation", "thermal")
    else:
        role = "frozen_field" if case == "overlap" else "initial_value"
        state(scene, "Second", "velocity", role)
    with pytest.raises(ValueError, match=error):
        validate_imported_states(stage)


@pytest.mark.parametrize("case", ["zero", "nonfinite", "scalar", "no_advection"])
def test_turbulent_prandtl_invalid(scene, case):
    from radia_mcp.modelir.laws import validate_laws

    _, receiver = frozen_scene(scene, "passive_scalar" if case == "scalar" else "thermal")
    if case == "no_advection":
        link(receiver, "field:advectingField")
    value = {"zero": 0.0, "nonfinite": float("inf")}.get(case, 0.85)
    set_attr(receiver, "field:turbulentPrandtlNumber", value)
    with pytest.raises(ValueError, match="turbulentPrandtlNumber"):
        validate_laws(scene[0])


def test_frozen_flow_legacy_import(scene):
    scene[0].GetDefaultPrim().GetAttribute("model:irVersion").Set("1.0.0")
    state(scene)
    validate_imported_states(scene[0])


def test_frozen_flow_cycle(scene):
    frozen_scene(scene)
    reverse = state(scene, "Reverse")
    link(reverse, "importedState:study", scene[2])
    link(reverse, "importedState:sourceStudy", scene[1])
    set_attr(reverse, "importedState:sourceTime", 0.0)
    with pytest.raises(ValueError, match="study cycle"):
        validate_imported_states(scene[0])


def test_frozen_thermal_flow_may_omit_prandtl(scene):
    from radia_mcp.modelir.laws import validate_laws

    _, receiver = frozen_scene(scene, "thermal")
    receiver.GetAttribute("field:turbulentPrandtlNumber").Clear()
    validate_laws(scene[0])
    validate_imported_states(scene[0])
