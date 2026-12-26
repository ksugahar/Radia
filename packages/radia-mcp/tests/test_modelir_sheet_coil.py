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
