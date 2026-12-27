"""Guards: wave coefficients, slab propagation, reflection and stage validation.
Assumes: synthetic slab and wall properties in SI units.
"""

from cmath import sqrt
from math import pi, tau

import numpy as np
import pytest

from radia_mcp.modelir import usd_io
from pxr import Gf, Sdf, Usd

from radia_mcp.modelir.electromagnetic_wave_laws import (
    complex_relative_permittivity, plane_absorbing_coefficient,
    validate_good_conductor_walls, wall_coefficient, wall_surface_impedance,
)
from radia_mcp.modelir.electric_laws import complex_conductivity
from radia_mcp.modelir.acoustic_laws import validate_acoustic_laws
from radia_mcp.modelir.names import require_known_names

EPSILON = 8.8541878128e-12
MU = 4e-7 * pi
FREQUENCY = 1e8
OMEGA = tau * FREQUENCY
CONVENTIONS = [(1, "exp(+jwt)"), (-1, "exp(-jwt)")]


def slab(elements, length, permeability, mass, right, *, incoming=None):
    step = length / elements
    stiffness = np.array([[1, -1], [-1, 1]]) / (step * permeability)
    inertia = mass * step / 6 * np.array([[2, 1], [1, 2]])
    matrix = np.zeros((elements + 1, elements + 1), dtype=complex)
    for index in range(elements):
        matrix[index:index+2, index:index+2] += stiffness - inertia
    matrix[-1, -1] += right
    load = np.zeros(elements + 1, dtype=complex)
    if incoming is None:
        load[1] = -matrix[1, 0]
        matrix[0, :] = matrix[:, 0] = 0
        matrix[0, 0] = load[0] = 1
    else:
        matrix[0, 0] += incoming
        load[0] = 2 * incoming
    return np.linalg.solve(matrix, load)


@pytest.mark.parametrize("sign,convention", CONVENTIONS)
@pytest.mark.parametrize("conductivity,permittivity", [(0, 3), (1e-5, 3), (3, 0)])
def test_absorbing_branch(sign, convention, conductivity, permittivity):
    relative_permeability = 2.5
    expected = complex(permittivity, -sign * conductivity / (OMEGA * EPSILON))
    assert complex_relative_permittivity(FREQUENCY, conductivity, permittivity, convention) == pytest.approx(expected)
    coefficient = plane_absorbing_coefficient(
        FREQUENCY, conductivity, permittivity, relative_permeability, convention,
    )
    k = coefficient * relative_permeability / (sign * 1j)
    assert k.real > 0
    assert sign * k.imag <= 0
    assert k**2 == pytest.approx(OMEGA**2 * EPSILON * MU * relative_permeability * expected)


@pytest.mark.parametrize("sign,convention", CONVENTIONS)
def test_dielectric_loss_tangent(sign, convention):
    conductivity, permittivity, permeability, loss = 0.02, 3.0, 1.6, 0.13
    # A loss tangent acts as an added conductivity omega*eps0*eps_r*tan_delta.
    equivalent = conductivity + OMEGA * EPSILON * permittivity * loss
    for law, extra in ((complex_relative_permittivity, ()), (complex_conductivity, ()),
                       (plane_absorbing_coefficient, (permeability,))):
        lossy = law(FREQUENCY, conductivity, permittivity, *extra, convention, loss_tangent=loss)
        assert lossy == pytest.approx(law(FREQUENCY, equivalent, permittivity, *extra, convention))
        for invalid in (-0.1, float("nan")):
            with pytest.raises(ValueError, match="loss tangent"):
                law(FREQUENCY, conductivity, permittivity, *extra, convention, loss_tangent=invalid)
    assert complex_relative_permittivity(FREQUENCY, 0, permittivity, convention, loss_tangent=loss) == pytest.approx(
        complex(permittivity, -sign * permittivity * loss))


def test_wave_and_current_records_name_the_loss_tangent():
    from radia_mcp.modelir.forms import standard_forms

    forms = standard_forms()["forms"]
    coefficients = [forms["electric_currents_frequency"]["coefficients"]["y"]] + [
        forms["electromagnetic_waves_frequency"]["coefficients"][name] for name in ("wave_mass", "absorbing")]
    for coefficient in coefficients:
        assert {"dielectric:lossTangent", "study:frequencies", "study:phasorTimeConvention"} <= set(
            coefficient["attributes"])


@pytest.mark.parametrize("sign,convention", CONVENTIONS)
def test_matched_lossy_slab(sign, convention):
    conductivity, permittivity, permeability, length = 0.011, 2.1, 2.5, 0.35
    effective = complex_relative_permittivity(FREQUENCY, conductivity, permittivity, convention)
    face = plane_absorbing_coefficient(FREQUENCY, conductivity, permittivity, permeability, convention)
    mass = OMEGA**2 * EPSILON * MU * effective
    exact_k = OMEGA * sqrt(MU * permeability * complex(EPSILON * permittivity, -sign * conductivity / OMEGA))
    errors = []
    for elements in (12, 24, 48):
        exact = np.exp(-sign * 1j * exact_k * np.linspace(0, length, elements + 1))
        solution = slab(elements, length, permeability, mass, face)
        errors.append(np.max(abs(solution - exact)))
    assert abs(solution[-1]) < abs(solution[0])
    assert errors[2] < errors[1] / 3 < errors[0] / 9
    assert errors[-1] < 0.001
    reversed_face = slab(48, length, permeability, mass, -face)
    assert np.max(abs(reversed_face - exact)) > 0.2


@pytest.mark.parametrize("sign,convention", CONVENTIONS)
def test_wall_reflection(sign, convention):
    wall_permeability, conductivity = 5.0, 3000.0
    permeability, permittivity, length = 1.8, 2.4, 0.4
    impedance = wall_surface_impedance(FREQUENCY, conductivity, wall_permeability, convention)
    expected_impedance = sqrt(sign * 1j * OMEGA * MU * wall_permeability / conductivity)
    assert impedance == pytest.approx(expected_impedance)
    characteristic = sqrt(MU * permeability / (EPSILON * permittivity))
    expected_reflection = (expected_impedance - characteristic) / (expected_impedance + characteristic)
    mass = OMEGA**2 * EPSILON * MU * permittivity
    k = sqrt(mass * permeability)
    face = wall_coefficient(FREQUENCY, conductivity, wall_permeability, convention)
    solution = slab(192, length, permeability, mass, face, incoming=sign * 1j * k / permeability)
    reflected = (solution[0] - 1) * np.exp(sign * 2j * k * length)
    assert reflected == pytest.approx(expected_reflection, abs=0.0003)
    assert ((1 + reflected) * ((1 - reflected) / characteristic).conjugate()).real > 0


def wave_record(kind):
    stage = Usd.Stage.CreateInMemory()
    model = stage.DefinePrim("/Model")
    stage.SetDefaultPrim(model)
    model.CreateAttribute("model:irVersion", Sdf.ValueTypeNames.String).Set("1.2.0")
    model.ApplyAPI("ModelSpaceAPI")
    model.GetAttribute("space:kind").Set("three_dimensional")
    field = stage.DefinePrim("/Model/Field")
    field.ApplyAPI("FieldAPI")
    field.GetAttribute("field:formulation").Set("electromagnetic_waves")
    study = stage.DefinePrim("/Model/Study")
    study.ApplyAPI("StudyAPI")
    study.GetAttribute("study:kind").Set("frequency")
    boundary = stage.DefinePrim("/Model/Face")
    boundary.ApplyAPI("BoundaryConditionAPI")
    boundary.GetAttribute("boundary:kind").Set(kind)
    boundary.GetRelationship("boundary:field").SetTargets([field.GetPath()])
    material = stage.DefinePrim("/Model/Wall")
    material.ApplyAPI("MaterialAPI")
    return stage, model, field, study, boundary, material


@pytest.mark.parametrize(("owner", "name", "value", "error"), [
    (None, None, None, None),
    ("model", "model:irVersion", "1.1.0", "acoustic"),
    ("model", "space:kind", "planar", "three-dimensional"),
    ("model", "space:kind", None, None),
    ("study", "study:kind", "stationary", "frequency studies"),
    ("study", "study:kind", None, None),
    ("boundary", "boundary:absorbingLaw", "outgoing_spherical", "requires plane"),
    ("boundary", "boundary:absorbingOrder", 2, "order 1"),
    ("boundary", "boundary:absorbingOrder", None, "order 1"),
    ("boundary", "boundary:absorbingOrigin", (0., 0., 0.), "absorbingOrigin"),
    ("boundary", "boundary:absorbingRadiusRule", "sphere", "absorbingRadiusRule"),
    ("boundary", "boundary:absorbingLaw", None, None),
    ("mixed", None, None, "requires field targets"),
    ("unrelated", None, None, None),
    ("incident", None, None, "acoustic"),
    ("eigenfrequency", None, None, None),
])
def test_wave_absorbing_validation(owner, name, value, error):
    stage, model, field, study, boundary, _ = wave_record("absorbing")
    boundary.GetAttribute("boundary:absorbingLaw").Set("plane")
    boundary.GetAttribute("boundary:absorbingOrder").Set(1)
    if owner == "mixed":
        acoustic = stage.DefinePrim("/Model/Acoustic")
        acoustic.ApplyAPI("FieldAPI")
        acoustic.GetAttribute("field:formulation").Set("acoustic")
        boundary.GetRelationship("boundary:field").AddTarget(acoustic.GetPath())
    elif owner == "unrelated":
        study.GetAttribute("study:kind").Set("stationary")
        study.GetRelationship("study:fields").SetTargets(["/Model/Other"])
    elif owner == "incident":
        incident = stage.DefinePrim("/Model/Incident")
        incident.ApplyAPI("IncidentWaveAPI")
        incident.GetRelationship("incidentWave:field").SetTargets([field.GetPath()])
    elif owner == "eigenfrequency":
        model.GetAttribute("model:irVersion").Set("1.1.0")
        model.GetAttribute("space:kind").Set("planar")
        study.GetAttribute("study:kind").Set("eigenfrequency")
        stage.RemovePrim(boundary.GetPath())
    elif owner:
        prim = {"model": model, "study": study, "boundary": boundary}[owner]
        attribute = prim.GetAttribute(name)
        if value is None:
            prim.RemoveProperty(name)
            if name == "boundary:absorbingLaw":
                boundary.RemoveProperty("boundary:absorbingOrder")
        else:
            assert attribute.Set(value)
    if error:
        with pytest.raises(ValueError, match=error):
            validate_acoustic_laws(stage)
    else:
        require_known_names(stage)
        validate_acoustic_laws(stage)


@pytest.mark.parametrize(("change", "error"), [
    ("valid", None), ("missing properties", None), ("missing relationship", None),
    ("old token", "requires ModelIR 1.2.0"), ("old relationship", "requires ModelIR 1.2.0"),
    ("wrong kind", "requires a good_conductor_wall"), ("wrong field", "electromagnetic_waves"),
    ("planar", "three-dimensional"), ("stationary", "frequency studies"),
    ("unknown space and study", None), ("default", None),
    ("multiple", "exactly one MaterialAPI"), ("missing prim", "exactly one MaterialAPI"),
    ("empty relationship", "exactly one MaterialAPI"), ("missing field", "electromagnetic_waves"),
    ("wrong API", "exactly one MaterialAPI"), ("tensor conductivity", "scalar wall"),
    ("tensor permeability", "scalar wall"), ("curve", "without remanence"),
    ("magnet", "without remanence"),
    ("electricConductivity", "electricConductivity"),
    ("resistivity", "resistivity"), ("relativePermeability", "relativePermeability"),
])
def test_wall_validation(change, error):
    stage, model, field, study, boundary, material = wave_record("good_conductor_wall")
    relationship = boundary.GetRelationship("boundary:wallMaterial")
    if change not in ("missing relationship", "old token"):
        relationship.SetTargets([material.GetPath()])
    if change != "missing properties":
        material.GetAttribute("material:electricConductivity").Set(4000.)
        material.GetAttribute("material:relativePermeability").Set(3.)
    if change.startswith("old"):
        model.GetAttribute("model:irVersion").Set("1.1.0")
        if change == "old relationship":
            boundary.GetAttribute("boundary:kind").Set("absorbing")
    elif change == "wrong kind":
        boundary.GetAttribute("boundary:kind").Set("absorbing")
    elif change == "wrong field":
        field.GetAttribute("field:formulation").Set("acoustic")
    elif change == "planar":
        model.GetAttribute("space:kind").Set("planar")
    elif change == "stationary":
        study.GetAttribute("study:kind").Set("stationary")
    elif change == "unknown space and study":
        model.GetAttribute("space:kind").Clear()
        study.GetAttribute("study:kind").Clear()
    elif change == "default":
        field.GetRelationship("field:defaultBoundaryCondition").SetTargets([boundary.GetPath()])
    elif change == "multiple":
        relationship.AddTarget("/Model/Other")
    elif change == "empty relationship":
        relationship.SetTargets([])
    elif change == "missing field":
        boundary.GetRelationship("boundary:field").SetTargets([])
    elif change == "missing prim":
        relationship.SetTargets(["/Model/Missing"])
    elif change == "wrong API":
        relationship.SetTargets([field.GetPath()])
    elif change.startswith("tensor"):
        name = "electricConductivityTensor" if change.endswith("conductivity") else "relativePermeabilityTensor"
        material.GetAttribute("material:" + name).Set(Gf.Matrix3d(1))
    elif change == "curve":
        material.ApplyAPI("MagneticMaterialAPI")
        material.CreateRelationship("magnetic:bhCurve").SetTargets(["/Model/Curve"])
    elif change == "magnet":
        material.ApplyAPI("PermanentMagnetAPI")
    elif error:
        material.GetAttribute("material:" + change).Set(float("inf") if change == "resistivity" else 0.)
    if change.startswith("old"):
        with pytest.raises(ValueError, match="requires ModelIR 1.2.0"):
            require_known_names(stage)
    if error:
        with pytest.raises(ValueError, match=error):
            validate_good_conductor_walls(stage)
    else:
        require_known_names(stage)
        validate_good_conductor_walls(stage)


@pytest.mark.parametrize("feature", ["electric_currents", "electromagnetic_waves", "good_conductor_wall",
                                     "boundary:wallMaterial"])
def test_solver_refuses_frequency_wave_features(tmp_path, feature):
    from radia_mcp.modelir import ModelIR, Study
    from radia_mcp.modelir.solve import SolveModelIR

    path = tmp_path / "frequency.usda"
    if feature in ("electric_currents", "electromagnetic_waves"):
        model = ModelIR(name="Slab", formulation=feature,
                        study=Study(kind="frequency", frequency=FREQUENCY, phasor_amplitude="peak"))
        usd_io.write_model(path, model)
    else:
        stage, model, _, _, boundary, material = wave_record("good_conductor_wall")
        model.ApplyAPI("ModelNameAPI")
        model.CreateAttribute("model:name", Sdf.ValueTypeNames.String).Set("Slab")
        if feature == "boundary:wallMaterial":
            boundary.GetRelationship(feature).SetTargets([material.GetPath()])
        stage.Export(str(path))
    with pytest.raises(ValueError, match=f"solver does not support ModelIR features:.*{feature}"):
        SolveModelIR(path)


def test_solver_refuses_an_additional_wave_field(tmp_path):
    from radia_mcp.modelir import ModelIR, Study
    from radia_mcp.modelir.solve import SolveModelIR

    path = tmp_path / "two_fields.usda"
    usd_io.write_model(path, ModelIR(name="Slab", formulation="magnetostatic", study=Study(kind="stationary")))
    stage = Usd.Stage.Open(str(path))
    field = stage.DefinePrim("/Model/Fields/Wave")
    field.ApplyAPI("FieldAPI")
    field.GetAttribute("field:formulation").Set("electromagnetic_waves")
    study = stage.DefinePrim("/Model/WaveStudy")
    study.ApplyAPI("StudyAPI")
    study.GetAttribute("study:kind").Set("frequency")
    study.CreateRelationship("study:fields").SetTargets([field.GetPath()])
    stage.Save()
    with pytest.raises(ValueError, match="does not support ModelIR features: electromagnetic_waves"):
        SolveModelIR(path)


@pytest.mark.parametrize(("frequency", "conductivity", "permeability", "convention"), [
    (0, 1, 1, "exp(+jwt)"), (float("inf"), 1, 1, "exp(+jwt)"),
    (1, -1, 1, "exp(+jwt)"), (1, 1, 0, "exp(+jwt)"),
    (1, 1, 1, "unspecified"),
])
def test_invalid_wave_coefficients(frequency, conductivity, permeability, convention):
    with pytest.raises(ValueError):
        plane_absorbing_coefficient(frequency, conductivity, 1, permeability, convention)
    with pytest.raises(ValueError):
        wall_coefficient(frequency, conductivity, permeability, convention)


def test_wall_requires_conductive_material():
    with pytest.raises(ValueError, match="conductivity"):
        wall_surface_impedance(FREQUENCY, 0, 1)
