"""Guards: optional thermal and inertia-relief choices preserve their contexts."""

import pytest

pytest.importorskip("pxr")
import radia_mcp.modelir.usd_io
from pxr import Gf, Sdf, Usd
from radia_mcp.modelir.field_geometry import validate_field_geometry
from radia_mcp.modelir.laws import validate_structural
from radia_mcp.modelir.names import scan_names
from radia_mcp.modelir.plate_convection import natural_plate_flux, nodal_plate_coefficients
from radia_mcp.modelir.thermal_laws import surface_radiation_flux, validate_thermal_laws


@pytest.fixture
def record():
    stage = Usd.Stage.CreateInMemory()
    root = stage.DefinePrim("/Model")
    stage.SetDefaultPrim(root)
    version = root.CreateAttribute("model:irVersion", Sdf.ValueTypeNames.String)
    version.Set("1.2.0")
    field = stage.DefinePrim("/Model/Field")
    field.ApplyAPI("FieldAPI")
    study = stage.DefinePrim("/Model/Study")
    study.ApplyAPI("StudyAPI")
    study.GetRelationship("study:fields").SetTargets([field.GetPath()])
    return stage, version, field, study


def check_version(stage, version, word):
    assert not scan_names(stage)["rejected"]
    version.Set("1.1.0")
    assert any(word in finding and "requires ModelIR 1.2.0" in finding
               for _, finding in scan_names(stage)["rejected"])
    version.Set("1.2.0")


def test_thermal_boundary_quadratures(record):
    stage, _, field, _ = record
    field.GetAttribute("field:formulation").Set("thermal")
    field.GetAttribute("field:boundaryMatrixQuadrature").Set("edge_midpoints")
    field.GetAttribute("field:surfaceQuadrature").Set("edge_midpoints")
    validate_field_geometry(stage)


def test_plate_evaluation(record):
    stage, version, field, _ = record
    word = "field:plateCoefficientEvaluation"
    field.GetAttribute(word).Set("nodal_maximum")
    with pytest.raises(ValueError, match="nodal_maximum.*expected authored field:boundaryMatrixQuadrature"):
        validate_field_geometry(stage)
    field.GetAttribute("field:boundaryMatrixQuadrature").Set("edge_midpoints")
    validate_field_geometry(stage)
    field.GetAttribute("field:formulation").Set("thermal")
    validate_field_geometry(stage)
    check_version(stage, version, word)
    field.GetAttribute("field:formulation").Set("elastic")
    with pytest.raises(ValueError, match="elastic.*expected a thermal formulation"):
        validate_field_geometry(stage)


def test_plate_shared_edge():
    coefficients = nodal_plate_coefficients(
        {"left": (3, 1), "right": (1, 16)},
        {"shared_midpoint": ("left", "right"), "left_midpoint": ("left",), "right_midpoint": ("right",)},
    )
    assert coefficients == {"shared_midpoint": (3, 16), "left_midpoint": (3, 1), "right_midpoint": (1, 16)}
    shared, left, right = (natural_plate_flux(310, 300, *pair) for pair in coefficients.values())
    assert left == pytest.approx(2 * shared)
    assert right == pytest.approx(shared / 3)


def test_study_radiation_constant(record):
    stage, version, field, study = record
    word = "study:stefanBoltzmannConstant"
    constant = study.GetAttribute(word)
    constant.Set(6e-8)
    validate_thermal_laws(stage)
    field.GetAttribute("field:formulation").Set("thermal")
    validate_thermal_laws(stage)
    check_version(stage, version, word)
    field.GetAttribute("field:formulation").Set("elastic")
    with pytest.raises(ValueError, match="elastic.*expected a thermal field"):
        validate_thermal_laws(stage)
    for value in (0, -1, float("inf"), float("nan")):
        constant.Set(value)
        with pytest.raises(ValueError, match="got .*expected a finite positive constant"):
            validate_thermal_laws(stage)
    assert surface_radiation_flux(400, 300, .5, 6e-8) == pytest.approx(525)


def test_partial_relief_record(record):
    stage, version, field, study = record
    word = "study:inertiaReliefAccelerations"
    selected = study.GetAttribute(word)
    selected.Set(["rotation_z"])
    with pytest.raises(ValueError, match="got inertiaRelief.*expected true"):
        validate_structural(stage)
    study.GetAttribute("study:inertiaRelief").Set(True)
    study.GetAttribute("study:kind").Set("stationary")
    field.GetAttribute("field:formulation").Set("elastic")
    region = stage.DefinePrim("/Model/Region")
    region.ApplyAPI("RegionAPI")
    material = stage.DefinePrim("/Model/Material")
    material.ApplyAPI("MaterialAPI")
    material.GetAttribute("material:density").Set(1)
    region.GetRelationship("region:material").SetTargets([material.GetPath()])
    validate_structural(stage)
    check_version(stage, version, word)
    study.GetAttribute("study:suppressRigidBodyMotion").Set(True)
    study.GetAttribute("study:rigidModeRestraints").Set(["nodal_mean_zero"])
    validate_structural(stage)
    for bad in ([], ["rotation_z", "rotation_z"], ["rotation_w"]):
        selected.Set(bad)
        with pytest.raises(ValueError, match="got .*expected a nonempty unique selection"):
            validate_structural(stage)
    root = stage.GetDefaultPrim()
    root.ApplyAPI("ModelSpaceAPI")
    root.GetAttribute("space:kind").Set("planar")
    for outside in ("translation_z", "rotation_x"):
        selected.Set([outside])
        with pytest.raises(ValueError, match=f"{outside}.*planar space.*expected"):
            validate_structural(stage)
    selected.Set(["rotation_z", "translation_x"])
    validate_structural(stage)
    root.GetAttribute("space:planeNormal").Set(Gf.Vec3d(1, 1, 0))
    with pytest.raises(ValueError, match="planar space.*expected.*translation_z"):
        validate_structural(stage)
    root.GetAttribute("space:kind").Set("axisymmetric")
    root.GetAttribute("space:axisDirection").Set(Gf.Vec3d(1, 0, 0))
    with pytest.raises(ValueError, match="axisymmetric space.*expected.*translation_x"):
        validate_structural(stage)
    selected.Set(["translation_x"])
    validate_structural(stage)
    selected.Clear()
    validate_structural(stage)
    version.Set("1.1.0")
    with pytest.raises(ValueError, match="incompatible with inertia relief"):
        validate_structural(stage)


def test_partial_relief_resultants_and_restraint():
    sym = pytest.importorskip("sympy")
    eye = sym.eye(3)
    points = [sym.Matrix(point) for point in [(0, 0, 0), (2, 1, 0), (0, 1, 3), (1, 0, 2)]]
    masses = [1, 2, 3, 4]
    zero = sym.zeros(3, 1)
    centre = sum((mass * point for mass, point in zip(masses, points)), zero) / sum(masses)
    offsets = [point - centre for point in points]
    inertia = sum((mass * (r.dot(r) * eye - r * r.T) for mass, r in zip(masses, offsets)), sym.zeros(3))
    force, moment = sym.Matrix([3, 5, 7]), sym.Matrix([7, 11, 13])
    acceleration = force / sum(masses)
    angular = inertia.inv() * moment

    def remaining(linear, rotation):
        forces = [-mass * (linear + rotation.cross(r)) for mass, r in zip(masses, offsets)]
        return force + sum(forces, zero), moment + sum((r.cross(f) for r, f in zip(offsets, forces)), zero)

    assert remaining(acceleration, angular) == (zero, zero)
    listed = [0, 2]
    alpha = inertia.extract(listed, listed).inv() * moment.extract(listed, [0])
    residual_force, residual_moment = remaining(zero, sym.Matrix([alpha[0], 0, alpha[1]]))
    assert residual_force == force
    assert residual_moment == sym.Matrix([0, moment[1] - (inertia.extract([1], listed) * alpha)[0], 0])
    diagonal = sym.Matrix([moment[0] / inertia[0, 0], 0, moment[2] / inertia[2, 2]])
    assert remaining(zero, diagonal)[1].extract(listed, [0]) != sym.zeros(2, 1)

    centroid = sum(points, zero) / len(points)
    node_offsets = [point - centroid for point in points]
    gram = sum((r.dot(r) * eye - r * r.T for r in node_offsets), sym.zeros(3))
    multiplier = -gram.inv() * (residual_moment + (centre - centroid).cross(residual_force))
    reactions = [-residual_force / len(points) + multiplier.cross(r) for r in node_offsets]
    assert sum(reactions, zero) == -residual_force
    assert sum((r.cross(f) for r, f in zip(offsets, reactions)), zero) == -residual_moment
