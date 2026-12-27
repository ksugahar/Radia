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
                "IncidentWaveAPI", "GeometryBindingAPI", "ContactAPI", "CircuitBranchAPI", "MotorAPI", "BHCurveAPI"):
        definition = registry.FindAppliedAPIPrimDefinition(api)
        attribute = definition and definition.GetSchemaAttributeSpec(name)
        if attribute:
            tokens = attribute.GetInfo("allowedTokens")
            if attribute.typeName.isArray:
                return api, list(tokens or ())[:1]
            return api, tokens[0] if tokens else 5.67e-8
    return None, None


RELATIONSHIPS = {"geometry:sheetMagneticFields", "boundary:electrodeFilmReversedFaces", "boundary:wallMaterial"}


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
    if api == "BHCurveAPI":
        prim.GetAttribute("bh:interpolation").Set("akima")
        prim.GetAttribute("bh:interpolationVariable").Set("field_strength")
        prim.GetAttribute("bh:fieldStrengths").Set([0., 10., 25.])
        prim.GetAttribute("bh:fluxDensities").Set([0., 1., 2.])
    if api == "MotorAPI":
        prim.GetAttribute("motor:motion").Set("equation_of_motion")
        prim.GetAttribute("motor:inertia").Set(1.)
        prim.GetAttribute("motor:initialAngularVelocity").Set(0.)
        prim.GetAttribute("motor:rotationAxis").Set((0., 0., 1.))
    if name in ("coil:windingAxisPoint", "coil:windingAxisDirection"):
        prim.GetAttribute("coil:currentDistribution").Set("projected_angle_gradient")
        value = (0., 0., 1.)
    assert prim.GetAttribute(name).Set(value)
    stage.GetRootLayer().Save()
    with pytest.raises(ValueError) as refusal:
        SolveModelIR(path)
    assert name in str(refusal.value)


@pytest.mark.parametrize("feature", [
    "geometry:sheetMagneticFields",
    "coil:currentDistribution=stationary_conduction_by_material",
    "coil:currentDistribution=projected_angle_gradient",
    "coupling:forceStress=maxwell_de",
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
        name, value = feature.split("=")
        prim = stage.DefinePrim("/Model/Extra")
        prim.ApplyAPI("CoilAPI" if name.startswith("coil:") else "CouplingAPI")
        prim.GetAttribute(name).Set(value)
    stage.GetRootLayer().Save()
    with pytest.raises(ValueError, match=f"solver does not support ModelIR features:.*{feature}"):
        SolveModelIR(path)


def test_solve_refuses_sampled_backward_euler(tmp_path):
    from radia_mcp.modelir.solve import SolveModelIR

    path = tmp_path / "record.usda"
    path.write_bytes(RECORD.read_bytes())
    stage = Usd.Stage.Open(str(path))
    stage.GetDefaultPrim().GetAttribute("model:irVersion").Set("1.2.0")
    study = stage.DefinePrim("/Model/Extra")
    study.ApplyAPI("StudyAPI")
    assert study.GetAttribute("study:timeIntegrationScheme").Set("backward_euler", 1.0)
    stage.GetRootLayer().Save()
    with pytest.raises(ValueError, match="study:timeIntegrationScheme=backward_euler"):
        SolveModelIR(path)


def vocabulary(layer):
    """List every schema property with its allowed words."""
    entries = set()
    for spec in layer.rootPrims:
        for prop in spec.properties:
            words = prop.GetInfo("allowedTokens") if prop.HasInfo("allowedTokens") else ()
            entries.add((prop.name, ""))
            entries.update((prop.name, str(word)) for word in words)
    return entries


def test_every_word_added_after_1_1_is_gated():
    """The words without a version gate are exactly those of ModelIR 1.1.0.

    A new property needs an entry in _INTRODUCED_IN; a new word of an older
    property needs its own version check in scan_names, and is listed here.
    """
    from hashlib import sha256

    from pxr import Sdf

    reused = {
        ("boundary:kind", "good_conductor_wall"),
        ("study:timeIntegrationScheme", "backward_euler"),
        ("coil:currentDistribution", "stationary_conduction_by_material"),
        ("coil:currentDistribution", "projected_angle_gradient"),
        ("coupling:forceStress", "maxwell_de"),
    }
    path = Path(radia_mcp.modelir.usd_io.__file__).with_name("generatedSchema.usda")
    entries = vocabulary(Sdf.Layer.FindOrOpen(str(path)))
    assert reused <= entries
    ungated = {entry for entry in entries - reused if entry[0] not in _INTRODUCED_IN}
    digest = sha256("\n".join(map("=".join, sorted(ungated))).encode()).hexdigest()
    assert (len(ungated), digest) == (1044, "25c6fe903f04cdd49dc05968d3538b619a8eafe8391790b0a07ec93b2829ef8a")
