"""Guards: electrical boundary laws survive USDA text round trips.
Assumes: synthetic named face supports and SI electrical values.
"""

import pytest
from pxr import Sdf

from radia_mcp.modelir import usd_io  # Register the USD schemas before authoring records.
from radia_mcp.modelir import BC_KINDS, BoundaryCondition
from radia_mcp.modelir.laws import validate_laws
from test_modelir_acoustic_laws import api, record, round_trip


@pytest.mark.parametrize("version", ["1.2.0", "1.1.0", "1.0.0"])
@pytest.mark.parametrize("case, error", [
    ("electrostatic", None),
    ("piezoelectric", None),
    ("electric_currents", "field targets"),
    ("potential", "electricPotential"),
    ("current", "boundary:current"),
    ("prescribed", "shared support"),
    ("ground", "shared support"),
    ("second_floating", "shared support"),
    ("region", "not a region"),
    ("vertex", "requires existing support faces"),
])
def test_floating_conductor_usda(version, case, error):
    stage = record()
    stage.GetDefaultPrim().GetAttribute("model:irVersion").Set(version)
    formulation = case if case in {"piezoelectric", "electric_currents"} else "electrostatic"
    field = api(stage, "Electric", "FieldAPI", [("field:formulation", formulation)])
    supports = [
        api(stage, name, "SupportDescriptorAPI", [("support:kind", kind)]).GetPath()
        for name, kind in [("First", "vertex" if case == "vertex" else "face"),
                           ("Second", "face"), ("Reference", "face")]
    ]
    if case == "region":
        stage.GetPrimAtPath(supports[0]).AddAppliedSchema("RegionAPI")
    boundary = api(stage, "Floating", "BoundaryConditionAPI",
                   [("boundary:kind", "floating_conductor")],
                   [("boundary:field", [field.GetPath()]), ("boundary:supports", supports[:2])])
    if case in {"potential", "current"}:
        name = "electricPotential" if case == "potential" else "current"
        boundary.GetAttribute(f"boundary:{name}").Set(0.0)
    reference_support = supports[:1] if case in {"prescribed", "ground"} else supports[2:]
    api(stage, "Fixed", "BoundaryConditionAPI",
        [("boundary:kind", "prescribed_electric_potential"),
         ("boundary:electricPotential", 0.0 if case == "ground" else 2.0)],
        [("boundary:field", [field.GetPath()]), ("boundary:supports", reference_support)])
    if case == "second_floating":
        api(stage, "OtherFloating", "BoundaryConditionAPI", [("boundary:kind", "floating_conductor")],
            [("boundary:field", [field.GetPath()]), ("boundary:supports", supports[1:2])])
    reopened = round_trip(stage)
    if version == "1.2.0" and error:
        with pytest.raises(ValueError, match=error):
            validate_laws(reopened)
    else:
        validate_laws(reopened)


@pytest.mark.parametrize("space, kind, error", [
    ("planar", "edge", None), ("axisymmetric", "edge", None), ("three_dimensional", "face", None),
    ("planar", "face", "support edges"), ("three_dimensional", "edge", "support faces"),
])
def test_floating_conductor_support_dimension(space, kind, error):
    stage = record()
    model = stage.GetDefaultPrim()
    model.GetAttribute("model:irVersion").Set("1.2.0")
    model.AddAppliedSchema("ModelSpaceAPI")
    model.GetAttribute("space:kind").Set(space)
    field = api(stage, "Electric", "FieldAPI", [("field:formulation", "electrostatic")])
    support = api(stage, "Surface", "SupportDescriptorAPI", [("support:kind", kind)])
    api(stage, "Floating", "BoundaryConditionAPI", [("boundary:kind", "floating_conductor")],
        [("boundary:field", [field.GetPath()]), ("boundary:supports", [support.GetPath()])])
    if error:
        with pytest.raises(ValueError, match=error):
            validate_laws(round_trip(stage))
    else:
        validate_laws(round_trip(stage))


@pytest.mark.parametrize("other_kind", ["prescribed_electric_potential", "floating_conductor"])
@pytest.mark.parametrize("study, field, error", [
    ("same", 0, "shared support"), ("other", 0, None), ("every", 0, "shared support"),
    ("same", 1, None), ("none", 0, "shared support"), ("none", 1, None),
])
def test_shared_support_is_judged_per_study_and_field(other_kind, study, field, error):
    stage = record()
    stage.GetDefaultPrim().GetAttribute("model:irVersion").Set("1.2.0")
    fields = [api(stage, f"Electric{i}", "FieldAPI", [("field:formulation", "electrostatic")]).GetPath()
              for i in range(2)]
    support = [api(stage, "Surface", "SupportDescriptorAPI", [("support:kind", "face")]).GetPath()]
    studies = [] if study == "none" else [
        api(stage, f"Study{i}", "StudyAPI", [("study:kind", "stationary")], [("study:fields", fields)]).GetPath()
        for i in range(2)]
    scope = {"same": studies[:1], "other": studies[1:]}.get(study, [])
    api(stage, "Floating", "BoundaryConditionAPI", [("boundary:kind", "floating_conductor")],
        [("boundary:field", fields[:1]), ("boundary:supports", support)]
        + ([("boundary:studies", studies[:1])] if studies else []))
    values = [("boundary:electricPotential", 1.0)] if other_kind == "prescribed_electric_potential" else []
    api(stage, "Other", "BoundaryConditionAPI", [("boundary:kind", other_kind), *values],
        [("boundary:field", [fields[field]]), ("boundary:supports", support)]
        + ([("boundary:studies", scope)] if scope else []))
    if error:
        with pytest.raises(ValueError, match=error):
            validate_laws(round_trip(stage))
    else:
        validate_laws(round_trip(stage))


def test_electrical_boundary_python_records():
    assert "floating_conductor" in BC_KINDS
    assert BoundaryCondition("faces", "floating_conductor").value is None
    with pytest.raises(ValueError, match="floating_conductor forbids value"):
        BoundaryCondition("faces", "floating_conductor", 0)
    assert BoundaryCondition("faces", "terminal_current", -2).value == -2


@pytest.mark.parametrize("value", [None, float("inf"), float("nan")])
def test_terminal_current_requires_finite_value(value):
    with pytest.raises(ValueError, match="terminal_current value"):
        BoundaryCondition("faces", "terminal_current", value)


@pytest.mark.parametrize("kind", ["floating_conductor", "prescribed_current"])
def test_solve_refuses_typed_electrical_boundary(tmp_path, kind):
    from radia_mcp.modelir.solve import SolveModelIR

    stage = record()
    model = stage.GetDefaultPrim()
    model.AddAppliedSchema("ModelNameAPI")
    model.GetAttribute("model:irVersion").Set("1.2.0")

    model.CreateAttribute("model:name", Sdf.ValueTypeNames.String).Set("Synthetic")
    api(stage, "Boundary", "BoundaryConditionAPI", [("boundary:kind", kind)])
    path = tmp_path / "boundary.usda"
    assert stage.GetRootLayer().Export(str(path))
    with pytest.raises(ValueError, match=f"does not support ModelIR features: {kind}"):
        SolveModelIR(path)
