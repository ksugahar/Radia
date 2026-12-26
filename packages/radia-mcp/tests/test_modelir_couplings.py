"""Guards: versioned coupling vocabulary, endpoints, direction and reference laws.
Assumes: synthetic fields, peak/RMS phasors and an outward unit normal.
"""
from math import sqrt

import pytest

from radia_mcp.modelir import usd_io  # Registers the typed USD schemas.

from radia_mcp.modelir.coupling_laws import (
    fluid_traction, period_average_product, second_harmonic_product,
)
from radia_mcp.modelir.laws import validate_laws
from test_modelir_acoustic_laws import api, record, round_trip


def coupling(stage, quantity, source, target, name="Transfer", **options):
    return api(stage, name, "CouplingAPI", [
        ("coupling:quantity", quantity),
        *((f"coupling:{key}", value) for key, value in options.items()),
    ], [("coupling:sourceField", [source]), ("coupling:targetField", [target])])


def fields(stage, source, target):
    return [
        api(stage, name, "FieldAPI", [("field:formulation", formulation)]).GetPath()
        for name, formulation in (("Source", source), ("Target", target))
    ]


@pytest.mark.parametrize("quantity,source,target", [
    ("temperature", "thermal", "piezoelectric"),
    ("temperature", "thermal", "electromagnetic_waves"),
    ("temperature", "thermal", "fluid"),
    ("joule_heating", "electric_currents", "thermal"),
    ("electromagnetic_loss", "piezoelectric", "thermal"),
    ("magnetic_force", "magnetostatic", "elastic"),
    ("lorentz_force", "magnetodynamic", "elastic"),
    ("electrostatic_force", "electrostatic", "piezoelectric"),
    ("fluid_traction", "fluid", "elastic"),
    ("structural_velocity", "piezoelectric", "acoustic"),
    ("acoustic_pressure", "acoustic", "elastic"),
    ("displacement", "elastic", "elastic"),
    ("thermoelastic_damping", "thermal", "elastic"),
])
def test_quantity_round_trip(quantity, source, target):
    stage = record()
    endpoints = fields(stage, source, target)
    transfer = coupling(stage, quantity, *endpoints)
    if quantity == "thermoelastic_damping":
        api(stage, "Study", "StudyAPI", [("study:kind", "frequency")],
            [("study:fields", endpoints)])
        transfer.GetAttribute("coupling:referenceTemperature").Set(300)
    validate_laws(round_trip(stage))


@pytest.mark.parametrize("quantity,options,error", [
    ("unknown", {}, "quantity"),
    ("electromagnetic_loss", {"lossComponents": []}, "nonempty"),
    ("electromagnetic_loss", {"lossComponents": ["excess", "excess"]}, "distinct"),
    ("electromagnetic_loss", {"lossComponents": ["unknown"]}, "lossComponents"),
    ("electromagnetic_loss", {"lossComponents": ["conduction"]}, "use joule_heating"),
    ("joule_heating", {"lossComponents": ["dielectric"]}, "lossComponents"),
    ("joule_heating", {"forceRepresentation": "nodal_force"}, "forceRepresentation"),
    ("magnetic_force", {"forceRepresentation": "unknown"}, "forceRepresentation"),
    ("lorentz_force", {"forceRepresentation": "surface_traction"}, "surface_traction"),
    ("joule_heating", {"temporalMode": "harmonic"}, "quadratic"),
    ("electromagnetic_loss", {"temporalMode": "harmonic"}, "quadratic"),
    ("temperature", {"temporalMode": "second_harmonic"}, "requires an electromagnetic"),
    ("joule_heating", {"temporalMode": "unknown"}, "temporalMode"),
    ("joule_heating", {"direction": "unknown"}, "direction"),
    ("thermoelastic_damping", {"direction": "one_way"}, "direction"),
    ("thermoelastic_damping", {"temporalMode": "harmonic"}, "temporalMode"),
])
def test_reject_options(quantity, options, error):
    stage = record()
    if quantity == "thermoelastic_damping":
        endpoints = fields(stage, "elastic", "thermal")
        api(stage, "Study", "StudyAPI", [("study:kind", "frequency")],
            [("study:fields", endpoints)])
        options = {**options, "referenceTemperature": 300}
    elif quantity == "temperature":
        endpoints = fields(stage, "thermal", "elastic")
    else:
        structural = quantity in ("magnetic_force", "lorentz_force")
        endpoints = fields(stage, "magnetodynamic", "elastic" if structural else "thermal")
    coupling(stage, quantity, *endpoints, **options)
    with pytest.raises(ValueError, match=error):
        validate_laws(round_trip(stage))


@pytest.mark.parametrize("problem,error", [
    ("missing", "sourceField"), ("nonfield", "sourceField"),
    ("many", "targetField.*exactly one"), ("wrong source", "sourceField"),
    ("wrong target", "targetField"), ("same", "targetField.*different"),
])
def test_reject_endpoints(problem, error):
    stage = record()
    source, target = fields(stage, "elastic", "thermal")
    transfer = coupling(stage, "displacement", source, target)
    if problem in ("missing", "nonfield", "wrong source"):
        paths = {"missing": [], "nonfield": ["/Model"], "wrong source": [target]}
        transfer.GetRelationship("coupling:sourceField").SetTargets(paths[problem])
    elif problem == "wrong target":
        transfer.GetRelationship("coupling:targetField").SetTargets(["/Model"])
    else:
        transfer.GetRelationship("coupling:targetField").SetTargets(
            [source, target] if problem == "many" else [source]
        )
    with pytest.raises(ValueError, match=error):
        validate_laws(stage)


@pytest.mark.parametrize("forward,reverse,error", [
    ("two_way", "two_way", None),
    ("two_way", None, "requires an opposite two_way"),
    ("one_way", "one_way", "cannot include one_way"),
    ("one_way", "two_way", "cannot include one_way"),
    ("one_way", None, None),
])
def test_direction_pair(forward, reverse, error):
    stage = record()
    source, target = fields(stage, "magnetodynamic", "thermal")
    coupling(stage, "electromagnetic_loss", source, target, direction=forward,
             lossComponents=["conduction", "hysteresis"], temporalMode="period_average")
    if reverse is not None:
        coupling(stage, "temperature", target, source, name="Reverse", direction=reverse)
    if error:
        with pytest.raises(ValueError, match=error):
            validate_laws(stage)
    else:
        validate_laws(round_trip(stage))


@pytest.mark.parametrize("version", ["1.0.0", "1.0.9", "0.8"])
def test_legacy_free_spellings(version):
    stage = record()
    stage.GetDefaultPrim().GetAttribute("model:irVersion").Set(version)
    source, target = fields(stage, "elastic", "thermal")
    words = {"quantity": "legacy_quantity", "direction": "legacy_direction",
             "temporalMode": "legacy_mode"}
    coupling(stage, words["quantity"], source, target,
             direction=words["direction"], temporalMode=words["temporalMode"])
    reopened = round_trip(stage)
    validate_laws(reopened)
    prim = reopened.GetPrimAtPath("/Model/Transfer")
    assert all(prim.GetAttribute(f"coupling:{name}").Get() == value for name, value in words.items())


def test_period_average_product():
    assert period_average_product(3 + 4j, 2 - 1j, "peak") == 1
    assert period_average_product(3 + 4j, 2 - 1j, "rms") == 2
    with pytest.raises(ValueError, match="peak or rms"):
        period_average_product(3 + 4j, 2 - 1j, "unknown")


def test_fluid_traction():
    stress = ((0, 2, 0), (2, 0, 0), (0, 0, 0))
    assert fluid_traction(5, stress, (1, 0, 0)) == (-5, 2, 0)


@pytest.mark.parametrize("quantity,source,target", [
    ("magnetic_force", "magnetodynamic", "elastic"),
    ("lorentz_force", "magnetodynamic", "elastic"),
    ("electrostatic_force", "electrostatic", "elastic"),
    ("joule_heating", "electric_currents", "thermal"),
    ("electromagnetic_loss", "magnetodynamic", "thermal"),
])
def test_second_harmonic_quantities(quantity, source, target):
    stage = record()
    endpoints = fields(stage, source, target)
    coupling(stage, quantity, *endpoints, temporalMode="second_harmonic")
    api(stage, "Study", "StudyAPI", [("study:kind", "frequency"), ("study:phasorAmplitude", "rms")],
        [("study:fields", [endpoints[0]])])
    validate_laws(round_trip(stage))


@pytest.mark.parametrize("mode,selection,version,amplitude,error", [
    ("period_average", "source", "1.1.0", None, "phasorAmplitude"),
    ("harmonic", "both", "1.1.0", None, "phasorAmplitude"),
    ("second_harmonic", "all", "1.1.0", None, "phasorAmplitude"),
    ("period_average", "source", "1.1.0", "unknown", "phasorAmplitude"),
    ("harmonic", "source", "1.1.0", "peak", None),
    ("period_average", "target", "1.1.0", None, None),
    ("instantaneous", "all", "1.1.0", None, None),
    ("second_harmonic", "source", "1.0.0", None, None),
])
def test_source_study_amplitude(mode, selection, version, amplitude, error):
    stage = record()
    stage.GetDefaultPrim().GetAttribute("model:irVersion").Set(version)
    source, target = fields(stage, "magnetodynamic", "elastic")
    coupling(stage, "magnetic_force", source, target, temporalMode=mode)
    study_fields = {"source": [source], "target": [target], "both": [source, target], "all": []}
    study = api(stage, "Study", "StudyAPI", [("study:kind", "frequency")],
                [("study:fields", study_fields[selection])])
    if amplitude is not None:
        study.GetAttribute("study:phasorAmplitude").Set(amplitude)
    reopened = round_trip(stage, check_names=not error)
    if error:
        with pytest.raises(ValueError, match=error):
            validate_laws(reopened)
    else:
        validate_laws(reopened)


def test_two_way_acoustic_structure():
    stage = record()
    solid, acoustic = fields(stage, "elastic", "acoustic")
    coupling(stage, "structural_velocity", solid, acoustic, direction="two_way")
    coupling(stage, "acoustic_pressure", acoustic, solid, name="Reverse", direction="two_way")
    validate_laws(round_trip(stage))


def test_second_harmonic_product():
    assert second_harmonic_product(3 + 4j, 2 - 1j, "peak") == 5 + 2.5j
    assert second_harmonic_product(3 + 4j, 2 - 1j, "rms") == pytest.approx((10 + 5j) / sqrt(2))
    with pytest.raises(ValueError, match="peak or rms"):
        second_harmonic_product(3 + 4j, 2 - 1j, "unknown")


@pytest.mark.parametrize("selection,version,error", [
    ("fluid", "1.1.0", None),
    ("missing", "1.1.0", None),
    ("two", "1.1.0", "advectingField.*at most one"),
    ("non-fluid", "1.1.0", "advectingField.*formulation"),
    ("two", "1.0.0", None),
])
def test_thermal_advection(selection, version, error):
    stage = record()
    stage.GetDefaultPrim().GetAttribute("model:irVersion").Set(version)
    thermal, fluid = fields(stage, "thermal", "fluid")
    other = api(stage, "OtherFluid", "FieldAPI", [("field:formulation", "fluid")]).GetPath()
    targets = {"fluid": [fluid], "missing": [], "two": [fluid, other], "non-fluid": [thermal]}
    stage.GetPrimAtPath(thermal).GetRelationship("field:advectingField").SetTargets(targets[selection])
    reopened = round_trip(stage, check_names=not error)
    if error:
        with pytest.raises(ValueError, match=error):
            validate_laws(reopened)
    else:
        validate_laws(reopened)


@pytest.mark.parametrize("name,value", [
    ("field:scalarQuantity", "tracer"),
    ("field:ambientScalarValue", 1.0),
    ("field:turbulentSchmidtNumber", 1.0),
])
def test_thermal_rejects_scalar_options(name, value):
    stage = record()
    thermal, fluid = fields(stage, "thermal", "fluid")
    prim = stage.GetPrimAtPath(thermal)
    prim.GetRelationship("field:advectingField").SetTargets([fluid])
    prim.GetAttribute(name).Set(value)
    with pytest.raises(ValueError, match="requires passive_scalar"):
        validate_laws(stage)


def test_undeclared_version_uses_current_rules():
    stage = record()
    coupling(stage, "unknown", *fields(stage, "thermal", "elastic"))
    assert stage.GetDefaultPrim().RemoveProperty("model:irVersion")
    with pytest.raises(ValueError, match="coupling:quantity"):
        validate_laws(stage)


@pytest.mark.parametrize("quantity, options, error", [
    ("magnetic_force", {}, None),
    ("magnetic_force", {"forceStressRegions": "nonmagnetic", "forceQuadrature": "four_point"}, None),
    ("magnetic_force", {"forceStress": None, "forceStressRegions": "all"}, "forceStress"),
    ("magnetic_force", {"forceStress": None, "forceQuadrature": "four_point"}, "forceStress"),
    ("magnetic_force", {"forceStress": "unknown"}, "forceStress"),
    ("magnetic_force", {"forceStressRegions": "unknown"}, "forceStressRegions"),
    ("magnetic_force", {"forceQuadrature": "unknown"}, "forceQuadrature"),
    ("magnetic_force", {"forceRepresentation": "surface_traction"}, "nodal_force"),
    ("lorentz_force", {}, "magnetic_force"),
])
def test_force_stress_usd(quantity, options, error):
    """Guards: nodal magnetic stress metadata and legacy acceptance.

    Assumes: a magnetic source and elastic receiver.
    """
    stage = record()
    endpoints = fields(stage, "magnetostatic", "elastic")
    words = {"forceRepresentation": "nodal_force", "forceStress": "maxwell_hb"} | options
    coupling(stage, quantity, *endpoints, **{k: v for k, v in words.items() if v is not None})
    stage = round_trip(stage, check_names=not error)
    if error:
        with pytest.raises(ValueError, match=error):
            validate_laws(stage)
    else:
        validate_laws(stage)
    stage.GetDefaultPrim().GetAttribute("model:irVersion").Set("1.0.0")
    validate_laws(stage)


def test_force_stress_nonlinear_magnetics():
    """Guards: a referenced B-H law cannot define the linear nodal stress.

    Assumes: the source field explicitly supports the nonlinear material region.
    """
    from radia_mcp.modelir.coupling_laws import validate_coupling_laws

    stage = record()
    source, target = fields(stage, "magnetostatic", "elastic")
    material = api(stage, "Material", "MagneticMaterialAPI", targets=[("magnetic:bhCurve", ["/Model/Curve"])])
    region = api(stage, "Region", "RegionAPI", targets=[("region:material", [material.GetPath()])])
    stage.GetPrimAtPath(source).GetRelationship("field:regions").SetTargets([region.GetPath()])
    coupling(stage, "magnetic_force", source, target,
             forceRepresentation="nodal_force", forceStress="maxwell_hb")
    with pytest.raises(ValueError, match="nonlinear magnetic"):
        validate_coupling_laws(round_trip(stage))


def test_four_point_moments_and_nodal_force():
    """Guards: quadratic tetrahedral exactness and signs of constant nodal forces.

    Assumes: Cartesian unit tetrahedron and uniform H and B along x.
    """
    from itertools import product
    from math import factorial, prod

    from radia_mcp.modelir.coupling_laws import (
        magnetic_nodal_force_density, maxwell_hb_stress, tetrahedron_four_point_rule,
    )

    rule = tetrahedron_four_point_rule()

    def integrate(powers):
        return sum(weight * prod(x**degree for x, degree in zip(point[1:], powers))
                   for point, weight in rule) / 6

    for powers in product(range(3), repeat=3):
        if sum(powers) <= 2:
            exact = prod(map(factorial, powers)) / factorial(3 + sum(powers))
            assert integrate(powers) == pytest.approx(exact)
    assert integrate((3, 0, 0)) != pytest.approx(1 / 120)
    stress = maxwell_hb_stress((2, 0, 0), (3, 0, 0))
    gradients = ((-1, -1, -1), (1, 0, 0), (0, 1, 0), (0, 0, 1))
    forces = [tuple(x / 6 for x in magnetic_nodal_force_density(stress, grad))
              for grad in gradients]
    assert forces[1] == pytest.approx((-.5, 0, 0))
    assert list(map(sum, zip(*forces))) == pytest.approx((0, 0, 0))


@pytest.mark.parametrize("quantity,source,rule,components,error", [
    ("electromagnetic_loss", "magnetostatic", "four_point", None, None),
    ("electromagnetic_loss", "magnetostatic", "four_point", ["hysteresis"], None),
    ("electromagnetic_loss", "magnetostatic", "four_point", ["dielectric"], "dielectric.*expected core-loss"),
    ("joule_heating", "electric_currents", "edge_midpoints", None, None),
    ("joule_heating", "magnetostatic", "edge_midpoints", None, "magnetostatic.*expected electric currents"),
    ("joule_heating", "electric_currents", "four_point", None, None),
    ("joule_heating", "magnetostatic", "four_point", None, "magnetostatic.*expected electric currents"),
    ("electromagnetic_loss", "magnetostatic", "edge_midpoints", None, "electromagnetic_loss requires joule_heating"),
])
def test_heat_quadrature_conformance(quantity, source, rule, components, error):
    stage = record()
    stage.GetDefaultPrim().GetAttribute("model:irVersion").Set("1.2.0")
    options = {"heatQuadrature": rule}
    if components is not None:
        options["lossComponents"] = components
    coupling(stage, quantity, *fields(stage, source, "thermal"), **options)
    stage = round_trip(stage)
    if error:
        with pytest.raises(ValueError, match=error):
            validate_laws(stage)
    else:
        validate_laws(stage)


@pytest.mark.parametrize("support_api,key,value", [
    ("GeometryBindingAPI", "geometry:elementKind", "tri6"),
    ("SupportDescriptorAPI", "support:kind", "face"),
    ("RegionAPI", "region:sheetModel", "shell"),
])
def test_volume_joule_refuses_surface_support(support_api, key, value):
    stage = record()
    stage.GetDefaultPrim().GetAttribute("model:irVersion").Set("1.2.0")
    api(stage, "Space", "ModelSpaceAPI", [("space:kind", "three_dimensional")])
    support = api(stage, "Space/Surface", support_api, [(key, value)])
    if support_api == "RegionAPI":
        support.GetAttribute("region:thickness").Set(.01)
    transfer = coupling(stage, "joule_heating", *fields(stage, "electric_currents", "thermal"),
                        heatQuadrature="four_point")
    transfer.GetRelationship("coupling:supports").SetTargets([support.GetPath()])
    with pytest.raises(ValueError, match="expected volume"):
        validate_laws(round_trip(stage))


def test_volume_joule_accepts_unknown_formulation_and_requires_current_version():
    from radia_mcp.modelir.names import scan_names

    stage = record()
    version = stage.GetDefaultPrim().GetAttribute("model:irVersion")
    version.Set("1.2.0")
    endpoints = fields(stage, "electric_currents", "thermal")
    stage.GetPrimAtPath(endpoints[0]).GetAttribute("field:formulation").Clear()
    coupling(stage, "joule_heating", *endpoints, heatQuadrature="four_point")
    validate_laws(round_trip(stage))
    version.Set("1.1.0")
    assert any("coupling:heatQuadrature" in name and "requires ModelIR 1.2.0" in name
               for _, name in scan_names(stage)["rejected"])


def test_edge_midpoint_quadratic_rule():
    from fractions import Fraction
    from math import factorial

    half = Fraction(1, 2)
    points = ((half, 0), (half, half), (0, half))
    assert sum([Fraction(1, 3)] * len(points)) == 1
    assert sum([Fraction(1, 4)] * 4) == 1
    for i, j in ((0, 0), (1, 0), (0, 1), (2, 0), (1, 1), (0, 2)):
        actual = sum(Fraction(x) ** i * Fraction(y) ** j for x, y in points) / 3
        expected = Fraction(2 * factorial(i) * factorial(j), factorial(i + j + 2))
        assert actual == expected, (i, j, actual, expected)
    for x, y in points:
        assert tuple(v * (2 * v - 1) for v in (x, y, 1 - x - y)) == (0, 0, 0)


@pytest.mark.parametrize("case,error", [
    ("direct", None),
    ("external", None),
    ("none", r"support /Model/Support, candidates \[\].*exactly one"),
    ("two", "Support.*Binding.*exactly one"),
    ("missing_digest", "geometry:meshAsset and geometry:meshSha256 must be supplied together"),
    ("missing_kind", "Support.*Binding.*missing geometry:elementKind"),
    ("face_beside_volume", None),
    ("region_two_members", None),
    ("hex", "Support.*got hex8, expected tet4 or tet10"),
    ("no_supports", None),
    ("electric_target", "electric_currents.*expected a magnetic field"),
])
def test_temperature_evaluation_conformance(case, error):
    from pxr import Sdf

    stage = record()
    stage.GetDefaultPrim().GetAttribute("model:irVersion").Set("1.2.0")
    target = "electric_currents" if case == "electric_target" else "magnetodynamic"
    transfer = coupling(stage, "temperature", *fields(stage, "thermal", target),
                        temperatureEvaluation="first_vertex_point")
    support = stage.DefinePrim("/Model/Support").GetPath()
    mesh = {
        "geometry:meshAsset": Sdf.AssetPath("mesh.vol"),
        "geometry:meshSha256": "a" * 64,
        "geometry:meshFormat": "netgen_vol",
        "geometry:elementKind": "tet10",
        "geometry:elementIndices": [0],
    }
    if case in ("direct", "two", "region_two_members"):
        api(stage, "Support", "GeometryBindingAPI", mesh.items())
    if case not in ("direct", "none", "no_supports", "electric_target", "region_two_members"):
        entries = mesh.copy()
        if case == "missing_digest":
            del entries["geometry:meshSha256"]
        if case == "missing_kind":
            del entries["geometry:elementKind"]
        if case == "hex":
            entries["geometry:elementKind"] = "hex8"
        api(stage, "Binding", "GeometryBindingAPI", entries.items(), [("geometry:body", [support])])
    if case == "face_beside_volume":
        api(stage, "Face", "GeometryBindingAPI", (mesh | {"geometry:elementKind": "tri6"}).items(),
            [("geometry:body", [support])])
    if case == "region_two_members":
        other = api(stage, "Other", "GeometryBindingAPI", (mesh | {"geometry:elementIndices": [1]}).items())
        support = api(stage, "Region", "RegionAPI", [],
                      [("region:supports", [support, other.GetPath()])]).GetPath()
    if case != "no_supports":
        transfer.GetRelationship("coupling:supports").SetTargets([support])
    stage = round_trip(stage)
    if error:
        with pytest.raises(ValueError, match=error):
            validate_laws(stage)
    else:
        validate_laws(stage)


def test_first_vertex_point_depends_on_file_order():
    from fractions import Fraction

    # Express a and b as (rational part, coefficient of sqrt(5)).
    a = (Fraction(1, 4), Fraction(3, 20))
    b = (Fraction(1, 4), Fraction(-1, 20))
    assert tuple(x + 3 * y for x, y in zip(a, b)) == (1, 0)
    # In a unit tetrahedron the x coordinate is the weight on (1, 0, 0).
    vertices = ((0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1))
    weights = (a, b, b, b)
    original_x = tuple(sum(vertex[0] * weight[i] for vertex, weight in zip(vertices, weights))
                       for i in range(2))
    swapped = (vertices[1], vertices[0], *vertices[2:])
    swapped_x = tuple(sum(vertex[0] * weight[i] for vertex, weight in zip(swapped, weights))
                      for i in range(2))
    assert (original_x, swapped_x) == (b, a)


@pytest.mark.parametrize("word,token", [
    ("heatQuadrature", "four_point"),
    ("temperatureEvaluation", "first_vertex_point"),
])
def test_coupling_discretization_words_require_1_2(word, token):
    stage = record()
    coupling(stage, "electromagnetic_loss", *fields(stage, "magnetostatic", "thermal"),
             **{word: token})
    with pytest.raises(ValueError, match=rf"{word}.*1\.2\.0"):
        round_trip(stage)


@pytest.mark.parametrize("word,token,quantity,source,target", [
    ("heatQuadrature", "four_point", "electromagnetic_loss", "magnetostatic", "thermal"),
    ("sourceTimeEvaluation", "step_mean", "joule_heating", "electric_currents", "thermal"),
    ("temperatureEvaluation", "first_vertex_point", "temperature", "thermal", "magnetostatic"),
])
def test_coupling_discretization_solve_refusal(tmp_path, capsys, word, token, quantity, source, target):
    from radia_mcp.modelir import ModelIR
    from radia_mcp.modelir.entry import modelir_solve, solve_cli
    from radia_mcp.modelir.solve import SolveModelIR, SolveModelIRNative
    from pxr import Sdf, Usd

    path = tmp_path / "coupling.usda"
    usd_io.write_model(path, ModelIR("coupling"))
    stage = Usd.Stage.Open(str(path))
    transfer = coupling(stage, quantity, *fields(stage, source, target), **{word: token})
    if word == "temperatureEvaluation":
        binding = api(stage, "Binding", "GeometryBindingAPI", [
            ("geometry:meshAsset", Sdf.AssetPath("mesh.vol")), ("geometry:meshSha256", "a" * 64),
        ])
        transfer.GetRelationship("coupling:supports").SetTargets([binding.GetPath()])
    stage.GetRootLayer().Save()
    expected = f"coupling:{word}={token}"
    for solve in (SolveModelIR, SolveModelIRNative):
        with pytest.raises(ValueError, match=expected):
            solve(path)
    assert solve_cli(path, None) == 2
    assert "radia:input:invalid_argument" in capsys.readouterr().err
    result = modelir_solve(str(path))
    assert result.is_error and "radia:input:invalid_argument" in result.content[0].text


def test_edge_midpoints_refuses_explicit_volume_support():
    stage = record()
    stage.GetDefaultPrim().GetAttribute("model:irVersion").Set("1.2.0")
    support = api(stage, "Volume", "GeometryBindingAPI", [("geometry:elementKind", "tet4")])
    transfer = coupling(stage, "joule_heating", *fields(stage, "electric_currents", "thermal"),
                        heatQuadrature="edge_midpoints")
    transfer.GetRelationship("coupling:supports").SetTargets([support.GetPath()])
    with pytest.raises(ValueError, match="volume support /Model/Volume, expected a face"):
        validate_laws(round_trip(stage))


@pytest.mark.parametrize("motion", ["structural_velocity", "displacement"])
@pytest.mark.parametrize("space,rule", [
    ("three_dimensional", "edge_midpoints"), ("planar", "edge_gauss_3"),
])
def test_interface_quadrature(motion, space, rule):
    stage = record()
    model = stage.GetDefaultPrim()
    version = model.GetAttribute("model:irVersion")
    version.Set("1.2.0")
    acoustic, solid = fields(stage, "acoustic", "elastic")
    forward = coupling(stage, "acoustic_pressure", acoustic, solid, direction="two_way",
                       interfaceQuadrature=rule)
    reverse = coupling(stage, motion, solid, acoustic, "Reverse", direction="two_way")
    validate_laws(round_trip(stage))
    word = "coupling:interfaceQuadrature"
    other_rule = "edge_gauss_3" if rule == "edge_midpoints" else "edge_midpoints"
    reverse.GetAttribute(word).Set(other_rule)
    with pytest.raises(ValueError, match="interfaceQuadrature.*must match"):
        validate_laws(round_trip(stage))
    reverse.GetAttribute(word).Set(rule)
    model.AddAppliedSchema("ModelSpaceAPI")
    model.GetAttribute("space:kind").Set(space)
    validate_laws(round_trip(stage))
    model.GetAttribute("space:kind").Set("axisymmetric")
    with pytest.raises(ValueError, match="interfaceQuadrature.*axisymmetric"):
        validate_laws(round_trip(stage))
    version.Set("1.1.0")
    with pytest.raises(ValueError, match="interfaceQuadrature.*requires ModelIR 1.2.0"):
        round_trip(stage)
    forward.RemoveProperty(word)
    reverse.RemoveProperty(word)
    validate_laws(round_trip(stage))


def test_interface_quadrature_rejects_other_transfer():
    stage = record()
    stage.GetDefaultPrim().GetAttribute("model:irVersion").Set("1.2.0")
    endpoints = fields(stage, "elastic", "thermal")
    coupling(stage, "displacement", *endpoints, interfaceQuadrature="edge_midpoints")
    with pytest.raises(ValueError, match="interfaceQuadrature.*requires an acoustic"):
        validate_laws(round_trip(stage))


@pytest.mark.parametrize("mode,quantity,form,temporal,selections,error", [
    ("step_end", "joule_heating", "electric_currents", "instantaneous", [("transient", "both")], None),
    ("step_mean", "joule_heating", None, None, [(None, "")], None),
    ("step_mean", "joule_heating", "electric_currents", None, [("transient", "source")], None),
    ("unknown", "joule_heating", "electric_currents", None, [], "expected"),
    ("step_end", "electromagnetic_loss", "electric_currents", None, [], "joule_heating"),
    ("step_end", "joule_heating", "magnetostatic", None, [], "electric-current"),
    ("step_end", "joule_heating", "electric_currents", "stationary", [], "instantaneous"),
    ("step_end", "joule_heating", "electric_currents", None, [("stationary", "source")], "transient"),
    ("step_mean", "joule_heating", "electric_currents", None, [("stationary", "target")], "transient"),
    ("step_mean", "joule_heating", "electric_currents", None,
     [("transient", "source"), ("transient", "target")], "common study"),
    ("step_mean", "joule_heating", "electric_currents", None,
     [("transient", "source"), ("transient", "target"), ("transient", "both")], None),
    ("step_end", "joule_heating", "electric_currents", None, [("stationary", "source"), ("transient", "both")], None),
    ("step_end", "joule_heating", "electric_currents", None, [("stationary", "both"), ("transient", "source")], "transient"),
    ("step_end", "joule_heating", "electric_currents", None, [("stationary", "")], "transient"),
])
def test_joule_source_time(mode, quantity, form, temporal, selections, error):
    stage = record()
    version = stage.GetDefaultPrim().GetAttribute("model:irVersion")
    version.Set("1.2.0")
    source, target = fields(stage, form or "electric_currents", "thermal")
    if form is None:
        stage.GetPrimAtPath(source).GetAttribute("field:formulation").Clear()
    options = {"sourceTimeEvaluation": mode}
    if temporal is not None:
        options["temporalMode"] = temporal
    coupling(stage, quantity, source, target, **options)
    paths = {"source": [source], "target": [target], "both": [source, target], "": []}
    for index, (kind, selection) in enumerate(selections):
        api(stage, f"Study{index}", "StudyAPI", [("study:kind", kind)] if kind else [],
            [("study:fields", paths[selection])] if selection else [])
    if error:
        with pytest.raises(ValueError, match=f"sourceTimeEvaluation.*{error}"):
            validate_laws(round_trip(stage, check_names=False))
    else:
        validate_laws(round_trip(stage))
        version.Set("1.1.0")
        with pytest.raises(ValueError, match=r"sourceTimeEvaluation.*1\.2\.0"):
            round_trip(stage)


def test_sinusoidal_joule_step_mean():
    from math import cos, sin

    frequency = 2.0
    start, end = 0.15, 0.68
    width = end - start
    mean_heat = 0.5 - (sin(2 * frequency * end) - sin(2 * frequency * start)) / (4 * frequency * width)
    end_heat = sin(frequency * end) ** 2
    square_mean = ((cos(frequency * start) - cos(frequency * end)) / (frequency * width)) ** 2
    intervals = 10_000
    midpoint_mean = sum(
        sin(frequency * (start + (index + 0.5) * width / intervals)) ** 2
        for index in range(intervals)
    ) / intervals
    assert mean_heat == pytest.approx(midpoint_mean, abs=1e-8)
    assert mean_heat != pytest.approx(end_heat)
    assert mean_heat != pytest.approx(square_mean)
    assert end_heat != pytest.approx(square_mean)

@pytest.mark.parametrize("issue,error", [
    (None, None), ("magnetic", "electrostatic_force"), ("hb", "magnetic_force"),
    ("representation", "nodal_force"), ("regions", "forceStressRegions"),
    ("quadrature", "forceQuadrature"), ("two_way", "direction"),
    ("bodies", "field:bodies"), ("coverage_regions", "field:regions"),
    ("piezo", "piezoelectric"), ("transient", "study:kind"),
    ("geometry", "geometricNonlinearity"), ("tensor", "relativePermittivityTensor"),
    ("table", "dependentProperty"), ("mixed", "equal source permittivities"),
    ("version", "requires ModelIR 1.2.0"),
])
def test_dielectric_force_stress(issue, error):
    """Guards: dielectric stress restrictions and the version gate.

    Assumes: stationary fields with a shared dielectric and matching domains.
    """
    from pxr import Gf

    stage = record()
    stage.GetDefaultPrim().GetAttribute("model:irVersion").Set(
        "1.1.0" if issue == "version" else "1.2.0")
    source, target = fields(stage, "magnetostatic" if issue == "magnetic" else "electrostatic",
                            "piezoelectric" if issue == "piezo" else "elastic")
    coupling(stage, "magnetic_force" if issue == "magnetic" else "electrostatic_force",
             source, target, forceStress="maxwell_hb" if issue == "hb" else "maxwell_de",
             forceRepresentation="surface_traction" if issue == "representation" else "nodal_force",
             forceStressRegions="nonmagnetic" if issue == "regions" else "all",
             forceQuadrature="unknown" if issue == "quadrature" else "four_point",
             direction="two_way" if issue == "two_way" else "one_way")
    api(stage, "Study", "StudyAPI", [
        ("study:kind", "transient" if issue == "transient" else "stationary"),
        ("study:geometricNonlinearity", issue == "geometry"),
    ], [("study:fields", [source, target])])
    material = api(stage, "Dielectric", "MaterialAPI", [("material:relativePermittivity", 2)])
    first = api(stage, "First", "RegionAPI", targets=[("region:material", [material.GetPath()])])
    other = api(stage, "Other", "MaterialAPI", [
        ("material:relativePermittivityTensor", Gf.Matrix3d(1, 0, 0, 0, 2, 0, 0, 0, 2)
         if issue == "tensor" else Gf.Matrix3d(3 if issue == "mixed" else 2)),
    ])
    second = api(stage, "Second", "RegionAPI", targets=[("region:material", [other.GetPath()])])
    if issue == "table":
        api(stage, "Dielectric/Table", "PropertyTableAPI", targets=[
            ("table:dependentProperty", [material.GetPath().AppendProperty("material:relativePermittivity")]),
        ])
    for path in (source, target):
        field = stage.GetPrimAtPath(path)
        selected = [first.GetPath(), second.GetPath()]
        if issue == "coverage_regions" and path == target:
            selected.pop()
        field.GetRelationship("field:regions").SetTargets(selected)
        field.GetRelationship("field:bodies").SetTargets(
            ["/Model/B"] if issue == "bodies" and path == target else ["/Model/A"])
    if error:
        with pytest.raises(ValueError, match=error):
            validate_laws(round_trip(stage, check_names=issue in ("version", "quadrature")))
    else:
        validate_laws(round_trip(stage))


def test_dielectric_force_integrals():
    """Guards: dielectric force signs, conservation and four-point underintegration.

    Assumes: unit tetrahedron and a quadratic corner shape function for the cubic integrand.
    """
    from radia_mcp.modelir.coupling_laws import (
        magnetic_nodal_force_density, maxwell_de_stress, tetrahedron_four_point_rule,
    )

    stress = maxwell_de_stress((2, 0, 0), 3)
    assert [stress[i][i] for i in range(3)] == [-x for x in (-6, 6, 6)]
    gradients = ((-1, -1, -1), (1, 0, 0), (0, 1, 0), (0, 0, 1))
    forces = [tuple(value / 6 for value in magnetic_nodal_force_density(stress, grad))
              for grad in gradients]
    assert forces[1:] == [(-1, 0, 0), (0, 1, 0), (0, 0, 1)]
    assert tuple(map(sum, zip(*forces))) == (0, 0, 0)
    approx = sum(weight * magnetic_nodal_force_density(
        maxwell_de_stress((x, 0, 0), 2), (4 * x - 1, 0, 0))[0] / 6
        for (_, x, _, _), weight in tetrahedron_four_point_rule())
    assert approx != pytest.approx(-4 / 120 + 1 / 60)
