"""Guards: the solve entry refuses every name that no route implements.

Assumes: no route implements a name introduced after ModelIR 1.1.0.
"""

from pathlib import Path

import pytest

pytest.importorskip("pxr")

import radia_mcp.modelir.usd_io
from pxr import Usd
from radia_mcp.modelir.names import _INTRODUCED_IN

RECORD = Path(__file__).parents[1] / "docs/modelir/conformance/circular_loop.usda"


def owner_and_value(name):
    registry = Usd.SchemaRegistry()
    for api in ("FieldAPI", "StudyAPI", "CoilAPI", "CouplingAPI", "BoundaryConditionAPI",
                "IncidentWaveAPI", "GeometryBindingAPI"):
        definition = registry.FindAppliedAPIPrimDefinition(api)
        attribute = definition and definition.GetSchemaAttributeSpec(name)
        if attribute:
            tokens = attribute.GetInfo("allowedTokens")
            if attribute.typeName.isArray:
                return api, list(tokens or ())[:1]
            return api, tokens[0] if tokens else 5.67e-8
    return None, None


RELATIONSHIPS = {"geometry:sheetMagneticFields", "boundary:electrodeFilmReversedFaces"}


@pytest.mark.parametrize("name", sorted(set(_INTRODUCED_IN) - RELATIONSHIPS))
def test_solve_never_ignores_an_unimplemented_name(tmp_path, name):
    from radia_mcp.modelir.solve import SolveModelIR

    path = tmp_path / "record.usda"
    path.write_bytes(RECORD.read_bytes())
    stage = Usd.Stage.Open(str(path))
    stage.GetDefaultPrim().GetAttribute("model:irVersion").Set("1.2.0")
    api, value = owner_and_value(name)
    assert api, f"no schema API declares {name}"
    prim = stage.DefinePrim("/Model/Extra")
    prim.ApplyAPI(api)
    assert prim.GetAttribute(name).Set(value)
    stage.GetRootLayer().Save()
    with pytest.raises(ValueError) as refusal:
        SolveModelIR(path)
    assert name in str(refusal.value)


@pytest.mark.parametrize("feature", [
    "geometry:sheetMagneticFields",
    "coil:currentDistribution=stationary_conduction_by_material",
])
def test_solve_refuses_authored_feature(tmp_path, feature):
    from radia_mcp.modelir.solve import SolveModelIR

    path = tmp_path / "record.usda"
    path.write_bytes(RECORD.read_bytes())
    stage = Usd.Stage.Open(str(path))
    stage.GetDefaultPrim().GetAttribute("model:irVersion").Set("1.2.0")
    if feature.startswith("geometry:"):
        field = stage.DefinePrim("/Model/Magnetic")
        field.ApplyAPI("FieldAPI")
        binding = stage.DefinePrim("/Model/Sheet")
        binding.ApplyAPI("GeometryBindingAPI")
        binding.GetRelationship(feature).SetTargets([field.GetPath()])
    else:
        coil = stage.DefinePrim("/Model/CoilFeature")
        coil.ApplyAPI("CoilAPI")
        name, value = feature.split("=")
        coil.GetAttribute(name).Set(value)
    stage.GetRootLayer().Save()
    with pytest.raises(ValueError, match=f"solver does not support ModelIR features:.*{feature}"):
        SolveModelIR(path)
