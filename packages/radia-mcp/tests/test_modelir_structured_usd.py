"""Exercise the registered physics schema in persisted OpenUSD scenes."""
import struct
import unittest

import pytest

pytest.importorskip("pxr")

from pxr import Gf, Sdf, Usd, UsdGeom

from radia_mcp.modelir.usd_io import define_quadratic_mesh, quadratic_connectivity


class StructuredSchema(unittest.TestCase):
    def test_non_material_schema_roundtrip(self):
        stage = Usd.Stage.CreateInMemory()
        model = stage.DefinePrim("/Model", "Scope")
        region = stage.DefinePrim("/Model/Regions/Plate", "Scope")
        support = stage.DefinePrim("/Model/Geometry/Supports/Side", "Scope")
        load = stage.DefinePrim("/Model/Loads/Motion", "Scope")
        for prim, api in ((model, "ModelSpaceAPI"), (region, "RegionAPI"),
                          (support, "SupportDescriptorAPI"), (load, "FrameMotionAPI")):
            self.assertTrue(prim.ApplyAPI(api))
        entries = (
            (model, "space:planeFormulation", "plane_stress", None),
            (region, "region:thickness", 0.001, "m"),
            (support, "support:centroid", Gf.Vec3d(0.1, 0.2, 0.3), "m"),
            (support, "support:normal", Gf.Vec3d(0, 0, 1), "1"),
            (support, "support:area", 0.012, "m^2"),
            (support, "support:kind", "face", None),
            (load, "frame:acceleration", Gf.Vec3d(0, 0, -9.8), "m/s^2"),
            (load, "frame:angularVelocity", Gf.Vec3d(0, 0, 1), "rad/s"),
            (load, "frame:rotationOrigin", Gf.Vec3d(0), "m"),
        )
        for prim, key, value, _ in entries:
            self.assertTrue(prim.GetAttribute(key).Set(value))
        self.assertTrue(load.GetRelationship("frame:regions").SetTargets([region.GetPath()]))
        layer = Sdf.Layer.CreateAnonymous(".usda")
        self.assertTrue(layer.ImportFromString(stage.GetRootLayer().ExportToString()))
        reopened = Usd.Stage.Open(layer)
        for prim, key, value, unit in entries:
            with self.subTest(property=key):
                attribute = reopened.GetPrimAtPath(prim.GetPath()).GetAttribute(key)
                self.assertFalse(attribute.IsCustom())
                self.assertEqual(attribute.Get(), value)
                self.assertEqual(attribute.GetCustomDataByKey("unit"), unit)
        motion = reopened.GetPrimAtPath(load.GetPath())
        self.assertEqual(motion.GetRelationship("frame:regions").GetTargets(), [region.GetPath()])
        self.assertTrue(motion.GetRelationship("frame:field"))

    def test_stage2_registered_roundtrip(self):
        stage = Usd.Stage.CreateInMemory()
        prim = stage.DefinePrim("/Model", "Scope")
        entries = (
            ("StudyAPI", "study:kind", "linearized_buckling", None),
            ("StudyAPI", "study:mechanicalTemperature", 298.15000000000003, "K"),
            ("StudyAPI", "study:stressFreeTemperature", 273.15, "K"),
            ("MaterialAPI", "material:thermalExpansionCoefficient", 1.4700000000000002e-5, "1/K"),
            ("MagneticMaterialAPI", "magnetic:permeabilityState", "unset", None),
            ("BoundaryConditionAPI", "boundary:kind", "mechanical_surface_load", None),
            ("BoundaryConditionAPI", "boundary:displacementComponentMask", [True, True, False], "1"),
            ("BoundaryConditionAPI", "boundary:equalDisplacement", True, "1"),
            ("BoundaryConditionAPI", "boundary:surfaceForceResultant", Gf.Vec3d(0.1, 0, -1000), "N"),
            ("BoundaryConditionAPI", "boundary:surfaceMomentDensity", Gf.Vec3d(0, 2e-120, 0), "N/m"),
            ("ModelNameAPI", "model:name", "拘束 face", None),
        )
        for schema, key, value, _ in entries:
            if not prim.HasAPI(schema):
                self.assertTrue(prim.ApplyAPI(schema))
            self.assertTrue(prim.GetAttribute(key).Set(value))
        table = stage.DefinePrim("/Model/ExpansionTable", "Scope")
        table.ApplyAPI("PropertyTableAPI")
        target = Sdf.Path("/Model.material:thermalExpansionCoefficient")
        table.GetRelationship("table:dependentProperty").SetTargets([target])
        table.GetAttribute("table:inputs").Set([100.15000000000003, 293.15])
        table.GetAttribute("table:values").Set([1.1400000000000002e-5, 1.4700000000000002e-5])
        layer = Sdf.Layer.CreateAnonymous(".usda")
        self.assertTrue(layer.ImportFromString(stage.GetRootLayer().ExportToString()))
        reopened = Usd.Stage.Open(layer)
        for _, key, expected, unit in entries:
            with self.subTest(property=key):
                attr = reopened.GetPrimAtPath("/Model").GetAttribute(key)
                self.assertFalse(attr.IsCustom())
                actual = attr.Get()
                if isinstance(expected, float):
                    self.assertEqual(struct.pack(">d", actual), struct.pack(">d", expected))
                elif isinstance(expected, Gf.Vec3d):
                    self.assertEqual(struct.pack(">3d", *actual), struct.pack(">3d", *expected))
                elif isinstance(expected, list):
                    self.assertEqual(list(actual), expected)
                else:
                    self.assertEqual(actual, expected)
                self.assertEqual(attr.GetCustomDataByKey("unit"), unit)
        kind = reopened.GetPrimAtPath("/Model").GetAttribute("study:kind")
        self.assertIn(kind.Get(), kind.GetMetadata("allowedTokens"))
        copy = reopened.GetPrimAtPath("/Model/ExpansionTable")
        self.assertEqual(copy.GetRelationship("table:dependentProperty").GetTargets(), [target])
        for key in ("table:inputs", "table:values"):
            original = table.GetAttribute(key).Get()
            recovered = copy.GetAttribute(key).Get()
            self.assertEqual(struct.pack(">2d", *original), struct.pack(">2d", *recovered))

    def test_owner_extensions_survive_reload(self):
        stage = Usd.Stage.CreateInMemory()
        prim = UsdGeom.Scope.Define(stage, "/Model").GetPrim()
        attributes = [
            ("ModelSpaceAPI", "space:axisDirection", Gf.Vec3d(0, 0, 1), "1"),
            ("ModelSpaceAPI", "space:thickness", 0.005, "m"),
            ("PropertyTableAPI", "table:independentUnit", "K", None),
            ("DielectricAPI", "dielectric:lossTangent", 0.01, "1"),
            ("MagneticMaterialAPI", "magnetic:lossTangent", 0.03, "1"),
            ("ElasticMaterialAPI", "elastic:massProportionalDamping", 2.0, "1/s"),
            ("AcousticFluidAPI", "acoustic:flowResistivity", 42.0, "Pa*s/m^2"),
            ("MaterialAPI", "material:dynamicViscosity", 0.001, "Pa*s"),
            ("InitialConditionAPI", "initial:temperature", 293.15, "K"),
            ("BoundaryConditionAPI", "boundary:heatFlux", 6.0, "W/m^2"),
            ("BoundaryConditionAPI", "boundary:surfaceChargeDensity", 0.5, "C/m^2"),
            ("BoundaryConditionAPI", "boundary:inletVelocity", Gf.Vec3d(1, 0, 0), "m/s"),
            ("BoundaryConditionAPI", "boundary:inletNormalSpeed", 0.1, "m/s"),
            ("BoundaryConditionAPI", "boundary:pmlThickness", 0.25, "m"),
            ("PortAPI", "port:modeCount", 2, "1"),
            ("ContactAPI", "contact:frictionCoefficient", 0.5, "1"),
            ("StudyAPI", "study:mechanicalConstantTemperature", False, None),
            ("RegionAPI", "region:pressureFlowInterpolation", "linear", None),
            ("BoundaryConditionAPI", "boundary:pressureFlowInterpolation", "spline", None),
            ("BoundaryConditionAPI", "boundary:radiationExchange", "surface_to_surface", None),
            ("BoundaryConditionAPI", "boundary:radiationTarget", "ambient", None),
            ("BoundaryConditionAPI", "boundary:radiationTemperatureSource", "study_ambient", None),
        ]
        for schema, name, value, _ in attributes:
            prim.AddAppliedSchema(schema)
            self.assertTrue(prim.GetAttribute(name).Set(value))
        prim.AddAppliedSchema("TimeFunctionAPI")
        tiny_weight = 2.56805e-17
        prim.GetAttribute("function:multipliers").Set([tiny_weight])
        prim.GetRelationship("table:dependentProperty").SetTargets(
            [Sdf.Path("/Model.material:dynamicViscosity")])
        prim.GetRelationship("boundary:timeFunction").SetTargets([Sdf.Path("/Model")])
        layer = Sdf.Layer.CreateAnonymous(".usda")
        self.assertTrue(layer.ImportFromString(stage.GetRootLayer().ExportToString()))
        reopened = Usd.Stage.Open(layer)
        prim = reopened.GetPrimAtPath("/Model")
        for _, name, value, unit in attributes:
            with self.subTest(property=name):
                self.assertEqual(prim.GetAttribute(name).Get(), value)
                self.assertEqual(prim.GetAttribute(name).GetCustomDataByKey("unit"), unit)
        self.assertEqual(prim.GetAttribute("function:multipliers").Get()[0], tiny_weight)
        self.assertEqual(prim.GetRelationship("table:dependentProperty").GetTargets(),
                         [Sdf.Path("/Model.material:dynamicViscosity")])
        self.assertEqual(prim.GetRelationship("boundary:timeFunction").GetTargets(),
                         [Sdf.Path("/Model")])

    def test_explicit_floating_and_absorbing_conditions(self):
        stage = Usd.Stage.CreateInMemory()
        for token in ("floating_conductor", "absorbing"):
            prim = UsdGeom.Scope.Define(stage, "/" + token).GetPrim()
            prim.AddAppliedSchema("BoundaryConditionAPI")
            kind = prim.GetAttribute("boundary:kind")
            self.assertIn(token, kind.GetMetadata("allowedTokens"))
            self.assertTrue(kind.Set(token))
            self.assertEqual(kind.Get(), token)
            self.assertFalse(prim.GetAttribute("boundary:electricPotential").HasAuthoredValueOpinion())

    def test_quadratic_connectivity_roundtrip(self):
        for kind, count in (("tet10", 10), ("tri6", 6)):
            with self.subTest(kind=kind):
                stage = Usd.Stage.CreateInMemory()
                points = [(i, 0, 0) for i in range(count)]
                cells = [tuple(reversed(range(count)))]
                define_quadratic_mesh(stage, "/Mesh", points, cells, kind)
                layer = Sdf.Layer.CreateAnonymous(".usda")
                layer.ImportFromString(stage.GetRootLayer().ExportToString())
                reopened = Usd.Stage.Open(layer)
                self.assertEqual(quadratic_connectivity(reopened.GetPrimAtPath("/Mesh")), cells)


def test_motor_and_circuit_schemas():
    stage = Usd.Stage.CreateInMemory()
    prim = stage.DefinePrim("/Machine")
    prim.AddAppliedSchema("MotorAPI")
    assert prim.GetAttribute("motor:inertia").GetTypeName() == Sdf.ValueTypeNames.Double
    branch = stage.DefinePrim("/Circuit/Bar")
    branch.AddAppliedSchema("CircuitBranchAPI")
    assert branch.GetRelationship("circuit:positiveNode")
