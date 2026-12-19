import pytest

pytest.importorskip("pxr")

from radia_mcp.modelir import (
    CoordinateSystem, LinearizedResistivity, Material, MaterialOverride, ModelIR, Study,
)
from radia_mcp.modelir import usd_io
from radia_mcp.modelir.materials import material_completeness, validate_material_inputs
from pxr import Gf, Usd


def stage():
    result = Usd.Stage.CreateInMemory()
    result.SetDefaultPrim(result.DefinePrim("/Model"))
    return result


def apply(model, path, api):
    prim = model.DefinePrim("/Model/" + path)
    assert prim.ApplyAPI(api)
    return prim


@pytest.mark.parametrize("api, path, values", [
    ("MaterialAPI", "Materials/Body", {
        "material:density": (1000.0, "kg/m^3"),
        "material:heatCapacity": (1200.0, "J/(kg*K)"),
        "material:thermalConductivity": (3.0, "W/(m*K)"),
        "material:electricConductivity": (2.0, "S/m"),
        "material:relativePermittivity": (4.0, "1"),
        "material:relativePermeability": (5.0, "1"),
        "material:thermalExpansionCoefficient": (6e-6, "1/K"),
        "material:dynamicViscosity": (7e-5, "Pa*s"),
        "material:soundSpeed": (340.0, "m/s"),
        "material:lossFactor": (0.02, "1"),
        "material:resistivity": (0.5, "ohm*m"),
    }),
    ("MaterialAPI", "Materials/Body", {
        f"material:{name}Tensor": (Gf.Matrix3d(2), unit)
        for name, unit in {
            "thermalConductivity": "W/(m*K)", "electricConductivity": "S/m",
            "relativePermittivity": "1", "relativePermeability": "1",
            "thermalExpansionCoefficient": "1/K",
        }.items()
    }),
    ("LinearizedResistivityAPI", "Materials/Body", {
        "linzRes:referenceResistivity": (1.0, "ohm*m"),
        "linzRes:temperatureCoefficient": (0.01, "1/K"),
        "linzRes:referenceTemperature": (310.0, "K"),
    }),
    ("PermanentMagnetAPI", "Materials/Body", {
        "magnet:remanentFluxDensityNorm": (1.0, "T"),
        "magnet:recoilRelativePermeability": (1.05, "1"),
    }),
    ("CoordinateSystemAPI", "Frame", {
        "coordinateSystem:origin": (Gf.Vec3d(1, 2, 3), "m"),
        "coordinateSystem:xAxis": (Gf.Vec3d(1, 0, 0), "1"),
        "coordinateSystem:yAxis": (Gf.Vec3d(0, 1, 0), "1"),
    }),
    ("StudyAPI", "Study", {"study:defaultTemperature": (315.0, "K")}),
])
def test_registered_attributes_round_trip(tmp_path, api, path, values):
    model = stage()
    prim = apply(model, path, api)
    for key, (value, _) in values.items():
        assert prim.GetAttribute(key).Set(value)
    output = tmp_path / "model.usda"
    assert model.GetRootLayer().Export(str(output))
    reopened = Usd.Stage.Open(str(output))
    result = reopened.GetPrimAtPath(prim.GetPath())
    assert result.HasAPI(api)
    for key, (value, unit) in values.items():
        attr = result.GetAttribute(key)
        assert attr.Get() == value
        assert attr.GetCustomDataByKey("unit") == unit


def test_validation_and_completeness():
    model = stage()
    material = apply(model, "Materials/Body", "MaterialAPI")
    field = apply(model, "Fields/Current", "FieldAPI")
    region = apply(model, "Regions/Body", "RegionAPI")
    matpath, regpath, fieldpath = material.GetPath(), region.GetPath(), field.GetPath()
    field.GetAttribute("field:formulation").Set("electric_currents")
    region.GetRelationship("region:material").SetTargets([matpath])
    frame = apply(model, "Frame", "CoordinateSystemAPI")
    region.GetRelationship("region:coordinateSystem").SetTargets([frame.GetPath()])
    for key, value in (("origin", (0, 0, 0)), ("xAxis", (1, 0, 0)), ("yAxis", (1, 0, 0))):
        frame.GetAttribute("coordinateSystem:" + key).Set(Gf.Vec3d(*value))
    with pytest.raises(ValueError, match="coordinate system"):
        validate_material_inputs(model)
    frame.GetAttribute("coordinateSystem:yAxis").Set(Gf.Vec3d(0, 1, 0))
    assert material_completeness(model)[0]["missing"] == [["study:kind"]]
    study = apply(model, "Study", "StudyAPI")
    study.GetAttribute("study:kind").Set("stationary")
    assert material_completeness(model)[0]["missing"] == [["electricConductivity", "resistivity"]]
    override = apply(model, "Fields/Current/Override", "MaterialOverrideAPI")
    override.GetRelationship("override:field").SetTargets([fieldpath])
    override.GetRelationship("override:regions").SetTargets([regpath])
    override.GetRelationship("override:property").SetTargets([matpath.AppendProperty("material:resistivity")])
    override.GetAttribute("override:unit").Set("ohm*m")
    override.GetAttribute("override:value").Set(0.5)
    assert not material_completeness(model)[0]["missing"]
    validate_material_inputs(model)
    material.GetAttribute("material:resistivity").Set(1.0)
    material.GetAttribute("material:electricConductivity").Set(0.0)
    with pytest.raises(ValueError, match="Conductivity and resistivity"):
        validate_material_inputs(model)


def test_python_additive_round_trip():
    model = ModelIR(
        "material",
        materials=[Material("steel", "body", recoil_relative_permeability=1.05,
                            mass_proportional_damping=2.0, stiffness_proportional_damping=1e-5,
                            linearized_resistivity=LinearizedResistivity(1e-7, 0.004, 300.0))],
        coordinate_systems={"frame": CoordinateSystem([0, 0, 0], [1, 0, 0], [0, 1, 0])},
        region_coordinate_systems={"body": "frame"},
        material_overrides=[MaterialOverride("current", "material:resistivity", 1.0, "ohm*m", ["body"])],
        study=Study(default_temperature=305.0),
    )
    assert ModelIR.from_dict(model.to_dict()) == model
    assert ModelIR.from_dict({"name": "archived"}).study.default_temperature is None


def test_buckling_assesses_elastic_pairs():
    model = stage()
    study = apply(model, "Study", "StudyAPI")
    study.GetAttribute("study:kind").Set("linearized_buckling")
    field = apply(model, "Fields/Solid", "FieldAPI")
    field.GetAttribute("field:formulation").Set("elastic")
    material = apply(model, "Materials/Solid", "ElasticMaterialAPI")
    material.GetAttribute("elastic:youngModulus").Set(2e11)
    region = apply(model, "Regions/Body", "RegionAPI")
    region.GetRelationship("region:material").SetTargets([material.GetPath()])

    finding, = material_completeness(model)
    assert finding["missing"] == [["poissonRatio"]]
