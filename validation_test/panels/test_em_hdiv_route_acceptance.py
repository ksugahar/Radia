"""Electromagnet block HDiv-VIM route: real solve against the production solve.

``calc_accel_hdiv.solve_hdiv`` is what the Simulink Electromagnet block runs
for the HDiv-VIM method.  It must report the solver's own convergence data
(not placeholders) and must not accept FEM iteration options it cannot apply.
The independent reference is ``radia.Solve`` called directly on the same
mesh, B-H table and coil field; the soft iron must also strengthen the coil
field at a nearby point.
"""

from __future__ import annotations

import os
import sys
from pathlib import Path

import numpy as np
import pytest

REPO = Path(__file__).resolve().parents[2]
PANELS = REPO / "src" / "radia" / "panels"
SAMPLE_BH = PANELS / "samples" / "em_sample_bh.txt"

radia = pytest.importorskip("radia")
ngsolve = pytest.importorskip("ngsolve")
if str(PANELS) not in sys.path:
    sys.path.insert(0, str(PANELS))

COIL = """
import os, sys
sys.path.insert(0, {radia_src!r})
from coil_builder import CoilBuilder


def build_coil():
    return (CoilBuilder(current={current})
            .set_start([0.04, 0.0, 0.0])
            .set_cross_section(0.004, 0.004)
            .add_arc(0.04, 360))
"""


def _iron_block_vol(path):
    from netgen.occ import Box, OCCGeometry, Pnt

    block = Box(Pnt(-0.01, -0.01, 0.015), Pnt(0.01, 0.01, 0.035))
    block.mat("yoke")
    with ngsolve.TaskManager():
        mesh = OCCGeometry(block).GenerateMesh(maxh=0.006)
    mesh.Save(str(path))


def _coil_script(path, current):
    path.write_text(
        COIL.format(radia_src=str(REPO / "src" / "radia"), current=current), encoding="utf-8"
    )


@pytest.mark.parametrize("current", [2000.0, 200000.0])
def test_hdiv_panel_reports_the_production_solve(tmp_path, current):
    from calc_accel_hdiv import solve_hdiv
    from calc_common import EMMaterial

    vol = tmp_path / "yoke.vol"
    coil = tmp_path / "coil.py"
    _iron_block_vol(vol)
    _coil_script(coil, current)
    material = EMMaterial.FromName("steel", bh_file=str(SAMPLE_BH))
    bh_table, _ = material.GetFluxDensityFieldStrengthCurve()

    result = solve_hdiv(
        coil_script=str(coil),
        vol_file=str(vol),
        mat=material,
    )
    assert "error" not in result, result.get("error")
    assert result["converged"] is True
    assert result["residual_kind"] == "nonlinear_final_relative_residual"
    assert result["residual"] is not None and result["residual"] > 0.0
    assert result["residual"] <= result["residual_tolerance"]
    assert result["convergence_contract"] == "radia.Solve defaults (HDiv-VIM)"
    with pytest.raises(TypeError):
        solve_hdiv(coil_script=str(coil), vol_file=str(vol), mat=material, tol=1e-3)

    # Independent reference: the production solve on the same inputs.
    import radia
    import radia.vim as vim
    import importlib.util

    radia._test_reset_registry()
    spec = importlib.util.spec_from_file_location("acceptance_coil", coil)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    source = radia.Compound(module.build_coil().to_radia())
    mesh = ngsolve.Mesh(str(vol))
    with ngsolve.TaskManager():
        direct = radia.Solve(mesh, H_ext=radia.FieldCoefficient(source, "h"), bh_table=bh_table)
    assert np.allclose(result["M_avg"], direct["M_avg"], rtol=1e-9, atol=1e-6)
    assert result["iterations"] == int(direct["iters"])
    # Both final residuals are the solver's own and meet its tolerance; at
    # round-off level they differ between threaded runs, so compare the gate.
    assert float(direct["nonlinear_final_relative_residual"]) <= result["residual_tolerance"]
    assert result["residual_tolerance"] == direct["nonlinear_residual_tolerance"]

    # Physical check: the magnetized block raises the coil's field at the
    # loop centre, which lies on the block axis just below it.
    coil_only = np.linalg.norm(radia.Field(source, "b", [0.0, 0.0, 0.0]))
    assert result["B_center_mag"] > coil_only
    radia._test_reset_registry()
