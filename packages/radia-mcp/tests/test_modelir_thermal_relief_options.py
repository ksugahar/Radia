"""Guards: optional thermal and inertia-relief choices preserve their contexts."""

import pytest

pytest.importorskip("pxr")
import radia_mcp.modelir.usd_io
from pxr import Sdf, Usd
from radia_mcp.modelir.field_geometry import validate_field_geometry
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
