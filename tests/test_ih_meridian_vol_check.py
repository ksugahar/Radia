"""A meridian must pass the same mapped-element quality checks as a 3D mesh."""

import os

import pytest

if os.environ.get("RADIA_SOURCE_ONLY_CONTRACTS") == "1":
    pytest.skip("requires the native NGSolve runtime", allow_module_level=True)


from radia.vol_check import CheckMeshQuality

pytestmark = pytest.mark.usefixtures("ngsolve_taskmanager")


def test_meridian_quality_accepts_valid_and_rejects_folded_mapping():
    from netgen.geom2d import unit_square
    from ngsolve import CF, GridFunction, Mesh, VectorH1, x

    mesh = Mesh(unit_square.GenerateMesh(maxh=0.3))
    good = CheckMeshQuality(mesh, integration_order=8)
    assert good["passed"]
    assert good["positive_orientation_element_count"] == mesh.ne

    # The map x -> x - x² changes orientation across x=1/2.
    displacement = GridFunction(VectorH1(mesh, order=2))
    displacement.Set(CF((-x*x, 0)))
    mesh.SetDeformation(displacement)
    folded = CheckMeshQuality(mesh, integration_order=8)
    assert not folded["passed"]
    assert folded["orientation_flip_sample_count"] > 0

    mesh.UnsetDeformation()
    displacement.Set(CF((-2*x, 0)))
    mesh.SetDeformation(displacement)
    inverted = CheckMeshQuality(mesh, integration_order=8)
    assert not inverted["passed"]
    assert inverted["negative_orientation_element_count"] == mesh.ne
