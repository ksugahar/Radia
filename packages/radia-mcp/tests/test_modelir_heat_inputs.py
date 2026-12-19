"""Check the typed thermal source and coupling contract across USDA export."""
import pytest

pytest.importorskip("pxr")

from radia_mcp.modelir import usd_io
from pxr import Usd


def test_heat_inputs():
    stage = Usd.Stage.CreateInMemory()
    source = stage.DefinePrim("/Model/Sources/Heater")
    assert source.ApplyAPI("SourceAPI") and source.ApplyAPI("DistributedSourceAPI")
    assert source.GetAttribute("source:kind").Set("heat_source")
    assert source.GetAttribute("distributedSource:volumetricHeating").Set(10000.)
    assert source.GetRelationship("source:supports").SetTargets(["/Model/Geometry/Bodies/Solid"])
    coupling = stage.DefinePrim("/Model/Couplings/Loss")
    assert coupling.ApplyAPI("CouplingAPI")
    assert coupling.GetAttribute("coupling:quantity").Set("joule_heating")
    assert coupling.GetRelationship("coupling:targetField").SetTargets(["/Model/Fields/thermal"])
    copy = Usd.Stage.CreateInMemory()
    assert copy.GetRootLayer().ImportFromString(stage.GetRootLayer().ExportToString())
    heat = copy.GetPrimAtPath(source.GetPath()).GetAttribute("distributedSource:volumetricHeating")
    assert heat.Get() == 10000 and heat.GetCustomDataByKey("unit") == "W/m^3"
    assert copy.GetPrimAtPath(coupling.GetPath()).GetAttribute("coupling:quantity").Get() == "joule_heating"
