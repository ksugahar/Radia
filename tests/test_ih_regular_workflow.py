"""Regular workflow routing and refusal of non-axisymmetric geometry."""

import json
import os

import pytest

if os.environ.get("RADIA_SOURCE_ONLY_CONTRACTS") == "1":
    pytest.skip("requires the native NGSolve runtime", allow_module_level=True)

from radia import ih_workflow
from radia.panels import calc_ih


def test_regular_panel_and_api_default_to_meridian(monkeypatch, tmp_path, capsys):
    monkeypatch.setattr(ih_workflow, "_run_meridian", lambda case, cell, *, method: {"route_seen": "meridian", "method": method})
    monkeypatch.setattr(ih_workflow, "_run_3d", lambda case: {"route_seen": "3d"})
    default = ih_workflow.SolveIHESIMHeat({})
    assert (default["route_seen"], default["method"]) == ("meridian", "esim-t")
    case = tmp_path / "case.json"
    case.write_text("{}", encoding="utf-8")
    assert calc_ih.Main([str(case)]) == 0
    assert json.loads(capsys.readouterr().out)["route_seen"] == "meridian"
    assert calc_ih.Main([str(case), "--route", "meridian"]) == 0
    assert json.loads(capsys.readouterr().out)["route_seen"] == "meridian"
    assert calc_ih.Main([str(case), "--route", "3d"]) == 0
    assert json.loads(capsys.readouterr().out)["route_seen"] == "3d"


@pytest.mark.usefixtures("ngsolve_taskmanager")
def test_regular_route_refuses_non_axisymmetric_workpiece(tmp_path, monkeypatch):
    from netgen.geom2d import SplineGeometry
    from netgen.occ import Box, OCCGeometry, Pnt

    body = Box(Pnt(-0.01, -0.02, 0), Pnt(0.01, 0.02, 0.04))
    body.mat("workpiece")
    body.faces.name = "surface"
    source = tmp_path / "source.vol"
    OCCGeometry(body).GenerateMesh(maxh=0.007).Save(str(source))
    geo = SplineGeometry()
    geo.AddRectangle((0, 0), (0.01, 0.04),
                     bcs=["surface", "surface", "surface", "axis"])
    geo.SetMaterial(1, "workpiece")
    target = tmp_path / "target.vol"
    geo.GenerateMesh(maxh=0.007).Save(str(target))
    contract = {"schema": "radia.vol-label-contract.v1",
                "required": {"materials": ["workpiece"], "boundaries": ["surface"]}}
    case = dict(source_vol=str(source), workpiece_vol=str(target),
                source_contract=contract, workpiece_contract=contract,
                source_boundaries=["surface"], esim={},
                thermal={"heat_flux_boundaries": "surface"})

    def unexpected(*args, **kwargs):
        pytest.fail("non-axisymmetric geometry reached an EM solve")

    monkeypatch.setattr(ih_workflow, "_write_incident", unexpected)
    monkeypatch.setattr(ih_workflow, "_run_3d", unexpected)
    with pytest.raises(ValueError, match="--route 3d"):
        ih_workflow.SolveIHESIMHeat(case)
