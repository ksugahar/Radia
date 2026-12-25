"""Guards: structural initial strain, compatibility and stress sign.
Assumes: synthetic small strains and isotropic elastic constants.
"""

import pytest
from pxr import Gf

from radia_mcp.modelir import usd_io  # Register the USD schemas before authoring records.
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
        ("field:formulation", "acoustic" if case == "wrong field" else "elastic"),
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


def test_shell_director():
    from math import tau

    from radia_mcp.modelir.region_mechanics import shell_director

    rotation, director = (tau, 0, 0), (0, 0, 1)
    assert shell_director(rotation, director, .25) == pytest.approx((0, -1, 0))
    assert shell_director(rotation, director, 1) == pytest.approx(director)


@pytest.mark.parametrize("case,error", [
    ("shell", None), ("missing model", None), ("missing surface", None),
    ("no thickness", "thickness"), ("membrane shear", "transverseShear"),
    ("rotation", None), ("missing flags", "shellRotationActive"),
    ("missing rotation", "shellRotation"), ("wrong rotation kind", "shellRotation"),
    ("moment", None), ("wrong moment kind", "edgeMomentResultant"),
    ("nonfinite moment", "edgeMomentResultant"),
])
def test_sheet_record(case, error):
    stage = record()
    api(stage, "Space", "ModelSpaceAPI", [("space:kind", "three_dimensional")])
    region = api(stage, "Space/Region", "RegionAPI")
    if case != "no thickness":
        region.GetAttribute("region:thickness").Set(.01)
    if case != "missing model":
        region.GetAttribute("region:sheetModel").Set("membrane" if case == "membrane shear" else "shell")
        if case != "missing surface":
            region.GetAttribute("region:sheetReferenceSurface").Set("mid_surface")
    if case == "membrane shear":
        region.GetAttribute("region:transverseShear").Set("included")
    if "rotation" in case or case == "missing flags":
        boundary = api(stage, "Rotation", "BoundaryConditionAPI", [
            ("boundary:kind", "prescribed_rotation" if case == "wrong rotation kind"
             else "prescribed_shell_rotation"),
        ])
        if case != "missing rotation":
            boundary.GetAttribute("boundary:shellRotation").Set((1, 0, 0))
        if case != "missing flags":
            boundary.GetAttribute("boundary:shellRotationActive").Set([True, False, False])
    if "moment" in case:
        api(stage, "Moment", "BoundaryConditionAPI", [
            ("boundary:kind", "free" if case == "wrong moment kind" else "edge_load"),
            ("boundary:edgeMomentResultant", (float("inf") if case == "nonfinite moment" else 1, 0, 0)),
        ])
    stage = round_trip(stage)
    if error:
        with pytest.raises(ValueError, match=error):
            validate_laws(stage)
        stage.GetDefaultPrim().GetAttribute("model:irVersion").Set("1.0.0")
    validate_laws(stage)


@pytest.mark.parametrize("measure, scaling, nonlinear, rejected", [
    ("nominal", "proportional", True, False),
    ("nominal", None, True, True),
    (None, "proportional", True, True),
    ("other", "proportional", True, True),
    ("nominal", "other", True, True),
    ("nominal", None, False, True),
    (None, "proportional", False, True),
])
def test_nominal_initial_strain_usd(measure, scaling, nonlinear, rejected):
    """Guards: nominal measure and proportional scaling are a paired choice.

    Assumes: the study uses the elastic field and its initial strain.
    """
    stage = record()
    region = api(stage, "Region", "RegionAPI", [("initialStrain:value", -.1)])
    api(stage, "Field", "FieldAPI", [("field:formulation", "elastic")],
        [("field:regions", [region.GetPath()])])
    api(stage, "Study", "StudyAPI", [("study:geometricNonlinearity", nonlinear)])
    for name, value in (("measure", measure), ("loadStepScaling", scaling)):
        if value is not None:
            assert region.GetAttribute(f"initialStrain:{name}").Set(value)
    stage = round_trip(stage, check_names=not rejected)
    if rejected:
        with pytest.raises(ValueError, match="initialStrain"):
            validate_laws(stage)
    else:
        validate_laws(stage)
    stage.GetDefaultPrim().GetAttribute("model:irVersion").Set("1.0.0")
    validate_laws(stage)


def test_free_ring_stretch():
    """Guards: radial and hoop stress-free stretches at two load fractions.

    Assumes: axisymmetric orthonormal radial, hoop, and axial axes.
    """
    from radia_mcp.modelir.region_mechanics import stress_free_stretch

    strain = ((-1/11, 0, 0), (0, -1/11, 0), (0, 0, 0))
    for fraction, factor in ((1, 10/11), (.5, 1 - 1/22)):
        stretch = stress_free_stretch(strain, fraction)
        assert [stretch[i][i] for i in range(3)] == pytest.approx([factor, factor, 1])
