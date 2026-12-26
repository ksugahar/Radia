"""ModelIR material-dependent coil current and thin-sheet magnetic terms."""

import numpy as np
import pytest

pytest.importorskip("pxr")

from pxr import Sdf, Usd

from radia_mcp.modelir.laws import validate_laws
from radia_mcp.modelir.names import require_known_names
from radia_mcp.modelir.solve import SolveModelIR


DISTRIBUTION = "coil:currentDistribution"
BY_MATERIAL = "stationary_conduction_by_material"


def _stage(version="1.2.0"):
    stage = Usd.Stage.CreateInMemory()
    model = stage.DefinePrim("/Model")
    stage.SetDefaultPrim(model)
    model.ApplyAPI("ModelNameAPI")
    model.GetAttribute("model:name").Set("Coil and sheet")
    model.CreateAttribute("model:irVersion", Sdf.ValueTypeNames.String).Set(version)
    return stage


def _coil(stage, mode=BY_MATERIAL):
    coil = stage.DefinePrim("/Model/Coil")
    coil.ApplyAPI("CoilAPI")
    if mode is not None:
        assert coil.GetAttribute(DISTRIBUTION).Set(mode)
    return coil


@pytest.mark.parametrize("conflict,value", [
    ("coil:returnConvention", "closed_loop"),
    ("coil:cutSurfaces", None),
    ("coil:cutCondition", "constant_jump"),
])
def test_material_current_conflicts(conflict, value):
    stage = _stage()
    coil = _coil(stage)
    if value is None:
        assert coil.GetRelationship(conflict).SetTargets([])
    else:
        assert coil.GetAttribute(conflict).Set(value)
    with pytest.raises(ValueError, match=f"{DISTRIBUTION}.*{conflict}"):
        validate_laws(stage)


def test_material_current_accepts_missing_facts_and_projection():
    stage = _stage()
    coil = _coil(stage)
    assert coil.GetAttribute("coil:divergenceTreatment").Set("edge_incidence_projection")
    require_known_names(stage)
    validate_laws(stage)


def test_material_current_requires_1_2():
    stage = _stage("1.1.0")
    _coil(stage, "stationary_conduction")
    require_known_names(stage)
    validate_laws(stage)
    assert stage.GetPrimAtPath("/Model/Coil").GetAttribute(DISTRIBUTION).Set(BY_MATERIAL)
    with pytest.raises(ValueError, match=f"{DISTRIBUTION}={BY_MATERIAL}.*requires ModelIR 1.2.0"):
        require_known_names(stage)


def test_solve_refuses_material_current(tmp_path):
    stage = _stage()
    _coil(stage)
    path = tmp_path / "coil.usda"
    assert stage.GetRootLayer().Export(str(path))
    with pytest.raises(ValueError, match=f"solver does not support.*{DISTRIBUTION}={BY_MATERIAL}"):
        SolveModelIR(path)


def test_material_current_resistance():
    lengths = (2.0, 3.0)
    area = 2.0
    width, thickness, sheet_conductivity = 4.0, 0.25, 5.0

    def resistance(conductivities):
        stiffness = np.zeros((3, 3))
        gradient = np.array([-1.0, 1.0])
        for element, (length, conductivity) in enumerate(zip(lengths, conductivities)):
            nodes = slice(element, element + 2)
            stiffness[nodes, nodes] += conductivity * area / length * np.outer(gradient, gradient)
        stiffness[1:, 1:] += sheet_conductivity * width * thickness / lengths[1] * np.outer(gradient, gradient)
        # Unit current enters node 0 and leaves the grounded node 2.
        potential = np.linalg.solve(stiffness[:2, :2], [1.0, 0.0])
        return potential[0]

    expected = lengths[0] / (2 * area) + lengths[1] / (3 * area + sheet_conductivity * width * thickness)
    assert resistance((2.0, 3.0)) == pytest.approx(expected)
    assert resistance((2.0, 2.0)) != pytest.approx(expected)


SHEET_FIELDS = "geometry:sheetMagneticFields"
QUADRATURE = "coil:sheetCurrentQuadrature"


def _sheet(stage, target="/Model/Field"):
    sheet = stage.DefinePrim("/Model/Sheet")
    sheet.ApplyAPI("GeometryBindingAPI")
    assert sheet.GetRelationship(SHEET_FIELDS).SetTargets([target])
    return sheet


@pytest.mark.parametrize("target,field_api,form,space,thickness,error", [
    ("/Model/Field", True, None, None, None, None),
    ("/Model/Field", True, "magnetostatic_A", "three_dimensional", 0.1, None),
    ("/Model/Missing", True, None, None, None, "sheetMagneticFields.*must exist"),
    ("/Model/Field", False, None, None, None, "sheetMagneticFields.*FieldAPI"),
    ("/Model/Field", True, "magnetic_scalar", None, None, "sheetMagneticFields.*vector-potential"),
    ("/Model/Field", True, "magnetostatic", "planar", None, "sheetMagneticFields.*three_dimensional"),
    ("/Model/Field", True, None, None, 0.0, "sheetThickness.*positive finite"),
    ("/Model/Field", True, None, None, -0.1, "sheetThickness.*positive finite"),
    ("/Model/Field", True, None, None, float("inf"), "sheetThickness.*positive finite"),
])
def test_magnetic_sheet_targets(target, field_api, form, space, thickness, error):
    stage = _stage()
    field = stage.DefinePrim("/Model/Field")
    if field_api:
        field.ApplyAPI("FieldAPI")
    if form is not None:
        assert field.GetAttribute("field:formulation").Set(form)
    if space is not None:
        model = stage.GetDefaultPrim()
        model.ApplyAPI("ModelSpaceAPI")
        assert model.GetAttribute("space:kind").Set(space)
    sheet = _sheet(stage, target)
    if thickness is not None:
        assert sheet.GetAttribute("geometry:sheetThickness").Set(thickness)
    require_known_names(stage)
    if error:
        with pytest.raises(ValueError, match=error):
            validate_laws(stage)
    else:
        validate_laws(stage)


@pytest.mark.parametrize("coil_api,mode,rule,error", [
    (True, BY_MATERIAL, "edge_midpoints", None),
    (True, BY_MATERIAL, "unknown", "expected.*edge_midpoints"),
    (True, "stationary_conduction", "edge_midpoints", "requires coil:currentDistribution"),
    (True, None, "edge_midpoints", "requires coil:currentDistribution"),
    (False, None, "edge_midpoints", "requires CoilAPI"),
])
def test_sheet_current_quadrature(coil_api, mode, rule, error):
    stage = _stage()
    if coil_api:
        coil = _coil(stage, mode)
        attribute = coil.GetAttribute(QUADRATURE)
    else:
        coil = stage.DefinePrim("/Model/Coil")
        attribute = coil.CreateAttribute(QUADRATURE, Sdf.ValueTypeNames.Token)
    assert attribute.Set(rule)
    if error:
        with pytest.raises(ValueError, match=f"{QUADRATURE}.*{error}"):
            validate_laws(stage)
    else:
        require_known_names(stage)
        validate_laws(stage)


@pytest.mark.parametrize("word", [SHEET_FIELDS, QUADRATURE])
def test_sheet_words_require_1_2(word):
    stage = _stage("1.1.0")
    if word == SHEET_FIELDS:
        _sheet(stage)
    else:
        assert _coil(stage, "stationary_conduction").GetAttribute(word).Set("edge_midpoints")
    with pytest.raises(ValueError, match=f"{word}.*requires ModelIR 1.2.0"):
        require_known_names(stage)


def test_solve_refuses_magnetic_sheet(tmp_path):
    stage = _stage()
    stage.DefinePrim("/Model/Field").ApplyAPI("FieldAPI")
    _sheet(stage)
    path = tmp_path / "sheet.usda"
    assert stage.GetRootLayer().Export(str(path))
    with pytest.raises(ValueError, match=f"solver does not support.*{SHEET_FIELDS}"):
        SolveModelIR(path)


def test_edge_midpoints_integrate_quadratic_sheet_load():
    vertices = np.array([[0.0, 0.0], [2.0, 0.0], [0.0, 3.0]])
    area = 3.0
    midpoints = (vertices + np.roll(vertices, -1, axis=0)) / 2
    # The product of the x and y coordinates integrates to area * 2 * 3 / 12.
    exact = area * 2 * 3 / 12
    assert (area / 3) * np.prod(midpoints, axis=1).sum() == pytest.approx(exact)
    assert area * np.prod(vertices.mean(axis=0)) != pytest.approx(exact)
