"""Guards: structural initial strain, compatibility and stress sign.
Assumes: synthetic small strains and isotropic elastic constants.
"""

import pytest
from pxr import Gf

from radia_mcp.modelir.laws import validate_laws
from radia_mcp.modelir.region_mechanics import isotropic_initial_strain_stress
from test_modelir_acoustic_laws import api, record, round_trip


def test_initial_strain_stress():
    assert isotropic_initial_strain_stress(0, .001, 2e11, .3) == (
        (-5e8, 0, 0), (0, -5e8, 0), (0, 0, -5e8)
    )
    shear = ((0, .001, 0), (.001, 0, 0), (0, 0, 0))
    assert isotropic_initial_strain_stress(shear, 0, 2e11, .25)[0][1] == 1.6e8


@pytest.mark.parametrize("case", [
    "scalar", "tensor", "both", "asymmetric", "nonfinite", "wrong field", "nonlinear",
])
def test_initial_strain_record(case):
    stage = record()
    region = api(stage, "Region", "RegionAPI")
    api(stage, "Field", "FieldAPI", [
        ("field:formulation", "acoustic_pressure" if case == "wrong field" else "elastic"),
    ], [("field:regions", [region.GetPath()])])
    if case in {"tensor", "asymmetric", "both"}:
        upper = .1 if case == "asymmetric" else 0
        region.GetAttribute("initialStrain:tensor").Set(Gf.Matrix3d(.1, upper, 0, 0, .1, 0, 0, 0, .1))
    if case not in {"tensor", "asymmetric"}:
        region.GetAttribute("initialStrain:value").Set(float("inf") if case == "nonfinite" else .1)
    if case == "nonlinear":
        api(stage, "Study", "StudyAPI", [("study:geometricNonlinearity", True)])
    stage = round_trip(stage)
    if case not in {"scalar", "tensor"}:
        with pytest.raises(ValueError, match="initialStrain"):
            validate_laws(stage)
        stage.GetDefaultPrim().GetAttribute("model:irVersion").Set("1.0.0")
    validate_laws(stage)
