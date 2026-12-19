"""Stage N schema fields remain typed in the USD plugin registry."""
import pytest

pytest.importorskip("pxr")

from radia_mcp.modelir import usd_io  # Registers the schemas.
from pxr import Gf, Sdf, Usd


def test_neutral_support_and_boundary_fields():
    stage = Usd.Stage.CreateInMemory()
    support = stage.DefinePrim("/Support")
    assert support.ApplyAPI("SupportDescriptorAPI")
    kind = support.GetAttribute("support:dimension")
    assert kind.GetTypeName() == Sdf.ValueTypeNames.Int and kind.Set(1)
    condition = stage.DefinePrim("/Boundary")
    assert condition.ApplyAPI("BoundaryConditionAPI")
    assert condition.GetAttribute("boundary:normalDisplacement").Set(-0.0005)
    assert condition.GetAttribute("boundary:tangentialConstraint").Set("fixed")
    assert condition.GetAttribute("boundary:pairedSpringStiffness").Set(Gf.Vec3d(100000,0,0))
    assert condition.GetRelationship("boundary:spatialValueTable")
    assert condition.GetAttribute("boundary:spatialValueAxis").GetTypeName() == Sdf.ValueTypeNames.Double3


def test_neutral_constitutive_fields():
    stage = Usd.Stage.CreateInMemory()
    material = stage.DefinePrim("/Material")
    assert material.ApplyAPI("ElasticMaterialAPI")
    assert material.ApplyAPI("MaterialAPI")
    assert material.GetAttribute("material:viscosityModel").Set("power_law")
    assert material.GetAttribute("material:powerLawConsistencyIndex").Set(7543.)
    assert material.GetAttribute("elastic:stiffnessTemperatures").Set([323.15, 348.15])
    assert material.GetAttribute("elastic:stiffnessTemperatureValues").GetTypeName() == Sdf.ValueTypeNames.DoubleArray
