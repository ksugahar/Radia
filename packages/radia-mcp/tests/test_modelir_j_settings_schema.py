"""Round-trip the Stage J typed geometry and constitutive attributes."""
import pytest

pytest.importorskip("pxr")

from pxr import Sdf, Usd

from radia_mcp.modelir import usd_io  # Register the ModelIR schemas.


def test_native_stiffness_tensor_and_edge_length_round_trip():
    stage = Usd.Stage.CreateInMemory()
    elastic = stage.DefinePrim("/Material", "Scope")
    support = stage.DefinePrim("/Edge", "Scope")
    assert elastic.ApplyAPI("ElasticMaterialAPI")
    assert support.ApplyAPI("SupportDescriptorAPI")

    values = [float(row == col) * (row + 1) for row in range(6) for col in range(6)]
    stiffness = elastic.GetAttribute("elastic:stiffnessTensor")
    assert stiffness.GetTypeName() == Sdf.ValueTypeNames.DoubleArray
    assert stiffness.GetCustomDataByKey("unit") == "Pa"
    assert stiffness.Set(values)

    length = support.GetAttribute("support:length")
    assert length.GetTypeName() == Sdf.ValueTypeNames.Double
    assert length.GetCustomDataByKey("unit") == "m"
    assert support.GetAttribute("support:kind").Set("edge")
    assert length.Set(0.0125)
    assert not support.GetAttribute("support:area").HasAuthoredValueOpinion()

    layer = Sdf.Layer.CreateAnonymous(".usda")
    assert layer.ImportFromString(stage.GetRootLayer().ExportToString())
    reopened = Usd.Stage.Open(layer)
    assert list(reopened.GetPrimAtPath("/Material").GetAttribute("elastic:stiffnessTensor").Get()) == values
    assert reopened.GetPrimAtPath("/Edge").GetAttribute("support:length").Get() == 0.0125
