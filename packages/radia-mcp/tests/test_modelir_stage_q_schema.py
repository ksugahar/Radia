"""No fluid closure or inlet policy is implicit."""
import pytest

pytest.importorskip("pxr")

from radia_mcp.modelir import usd_io
from pxr import Usd


def test_flow_tokens():
    stage = Usd.Stage.CreateInMemory()
    for api, properties in [
        ("FieldAPI", {"field:flowRegime": ["laminar", "turbulent"],
                      "field:turbulenceModel": ["realizable_k_epsilon", "standard_k_epsilon", "sst_k_omega"],
                      "field:wallTreatment": ["two_layer_wolfshtein_wall_function"]}),
        ("BoundaryConditionAPI", {"boundary:inletTurbulentKineticEnergyMode": ["automatic"],
                                  "boundary:inletDissipationRateMode": ["automatic"]}),
    ]:
        prim = stage.DefinePrim("/" + api)
        assert prim.ApplyAPI(api)
        for key, choices in properties.items():
            prop = prim.GetAttribute(key)
            assert prop and not prop.IsCustom() and prop.Get() is None
            assert list(prop.GetMetadata("allowedTokens")) == choices
            assert prop.Set(choices[-1])
        restored = Usd.Stage.CreateInMemory()
        assert restored.GetRootLayer().ImportFromString(stage.GetRootLayer().ExportToString())
        for key, choices in properties.items():
            assert restored.GetPrimAtPath(prim.GetPath()).GetAttribute(key).Get() == choices[-1]
