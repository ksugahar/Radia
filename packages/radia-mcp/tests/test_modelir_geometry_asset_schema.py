import pytest

pytest.importorskip("pxr")

from radia_mcp.modelir import usd_io
from pxr import Sdf, Usd


def test_geometry_asset_schema():
    stage = Usd.Stage.CreateInMemory()
    asset = stage.DefinePrim("/Model/Geometry/Assets/Native")
    assert asset.ApplyAPI("GeometryAssetAPI")
    assert asset.GetAttribute("geometry:sourceAsset").Set(Sdf.AssetPath("native.x_t"))
    assert asset.GetAttribute("geometry:sourceSha256").Set("a" * 64)
    assert asset.GetAttribute("geometry:sourceMetersPerUnit").Get() is None
    assert asset.GetAttribute("geometry:sourceFormat").GetMetadata("allowedTokens") == ["parasolid_text", "step"]
    body = stage.DefinePrim("/Model/Geometry/Bodies/A")
    assert body.ApplyAPI("GeometryBindingAPI")
    assert body.GetAttribute("geometry:sourceBodyKey").Get() is None
    assert asset.GetRelationship("geometry:importedBodies").SetTargets([body.GetPath()])


def test_edge_mesh_size_round_trip():
    stage = Usd.Stage.CreateInMemory()
    edge = stage.DefinePrim("/Model/Geometry/Supports/Edge")
    assert edge.ApplyAPI("SupportDescriptorAPI")
    assert edge.GetAttribute("support:kind").Set("edge")
    sizing = stage.DefinePrim("/Model/Geometry/MeshSizing/Local")
    assert sizing.ApplyAPI("EdgeMeshSizeAPI")
    assert sizing.GetAttribute("mesh:edgeSize").Set(0.001)
    assert sizing.GetRelationship("mesh:edges").SetTargets([edge.GetPath()])
    layer = Sdf.Layer.CreateAnonymous()
    assert layer.ImportFromString(stage.GetRootLayer().ExportToString())
    opened = Usd.Stage.Open(layer)
    sizing = opened.GetPrimAtPath(sizing.GetPath())
    assert sizing.GetAttribute("mesh:edgeSize").Get() == 0.001
    assert sizing.GetRelationship("mesh:edges").GetTargets() == [edge.GetPath()]
