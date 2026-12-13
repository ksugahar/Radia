"""Fast contracts for the planar HDiv reduced-motor operating path."""
from __future__ import annotations

import json
import math
import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

ng = pytest.importorskip("ngsolve")
pytest.importorskip("netgen.occ")
from netgen.occ import OCCGeometry, WorkPlane
from radia_mcp.force.gates import force_torque_method_agreement_gate

from radia.motor_design import (
    ANALYSIS_HDIV_REDUCED,
    ANALYSIS_LAMINATION,
    ANALYSIS_TRANSIENT,
    MotorDesignSpec,
)
from radia.motor_hdiv import HDivReducedMotor


def test_motor_design_builds_hdiv_reduced_cli_command():
    spec = MotorDesignSpec(
        analysis=ANALYSIS_HDIV_REDUCED,
        rotor_vol="rotor.vol",
        hdiv_mu_r="1200",
        rotor_angle_steps=5,
        hdiv_order=2,
    )

    command = spec.BuildCommand(python="python", panels_dir="panels")

    assert any("calc_motor_hdiv_reduced.py" in part for part in command)
    assert command[command.index("--mu-r") + 1] == "1200"
    assert command[command.index("--rotor-angle-steps") + 1] == "5"
    assert command[command.index("--order") + 1] == "2"
    assert command[command.index("--msh-output") + 1].endswith(
        "rotor_motor_hdiv_reduced.msh"
    )
    assert spec.VisibleFields() >= {
        "rotor_vol", "hdiv_h_amplitude", "r_airgap_mid", "energy_delta_deg"
    }
    assert "hdiv_order" in spec.VisibleFields()
    assert "vol" not in spec.VisibleFields()
    defaults = MotorDesignSpec(
        analysis=ANALYSIS_HDIV_REDUCED, rotor_vol="rotor.vol").BuildCommand(
            python="python", panels_dir="panels")
    assert defaults[defaults.index("--mu-r") + 1] == "1000.0"
    assert defaults[defaults.index("--H-amplitude") + 1] == "80000.0"
    with pytest.raises(ValueError, match="Unknown motor analysis"):
        MotorDesignSpec(analysis="unknown").VisibleFields()


def test_motor_spatial_modes_declare_gmsh_output():
    transient = MotorDesignSpec(
        analysis=ANALYSIS_TRANSIENT, vol="motor.vol"
    ).BuildCommand(python="python", panels_dir="panels")
    assert transient[transient.index("--msh-output") + 1].endswith(
        "motor_motor_transient.msh"
    )

    global_lamination = MotorDesignSpec(
        analysis=ANALYSIS_LAMINATION,
        lamination_mode="global",
        vol="motor.vol",
        em_table="em.json",
    ).BuildCommand(python="python", panels_dir="panels")
    assert global_lamination[
        global_lamination.index("--msh-output") + 1
    ].endswith("motor_motor_lamination.msh")

    cell = MotorDesignSpec(
        analysis=ANALYSIS_LAMINATION,
        lamination_mode="cell",
    ).BuildCommand(python="python", panels_dir="panels")
    assert "--msh-output" not in cell
    for command in (transient, global_lamination, cell):
        assert command[command.index("--linear-solver") + 1] == "sparsecholesky"
    for analysis in (ANALYSIS_TRANSIENT, ANALYSIS_LAMINATION):
        with pytest.raises(ValueError, match="require sparsecholesky"):
            MotorDesignSpec(analysis=analysis, linear_solver="pardiso").BuildCommand()


def test_native_planar_field_cf_matches_explicit_frame_transform():
    mesh = ng.Mesh(
        OCCGeometry(WorkPlane().Ellipse(0.2, 0.1).Face(), dim=2)
        .GenerateMesh(maxh=0.05))
    source_angle = 0.3
    target_angle = -0.2
    point_target = np.array([0.02, 0.01])

    with ng.TaskManager():
        motor = HDivReducedMotor(mesh, 1001.0)
        state = motor.SolveAngle(0.0, (8.0e4, 0.0))
        field_cf = motor.body.field_cf(
            state.coefficients,
            source_angle=source_angle,
            target_angle=target_angle,
        )

        delta = source_angle-target_angle
        c, s = math.cos(delta), math.sin(delta)
        rotation = np.array(((c, -s), (s, c)))
        point_source = point_target @ rotation
        field_source = motor.body.H_at([point_source], state.coefficients)[0]
        expected_target = field_source @ rotation.T
        actual_target = np.asarray(
            field_cf(mesh(float(point_target[0]), float(point_target[1]))))

    np.testing.assert_allclose(actual_target, expected_target, rtol=2e-13, atol=2e-10)


def test_hdiv_reduced_cli_round_trip(tmp_path):
    root = Path(__file__).resolve().parents[1]
    vol = tmp_path / "rotor.vol"
    output = tmp_path / "result.json"
    msh = tmp_path / "result.msh"
    ngmesh = OCCGeometry(
        WorkPlane().Ellipse(0.2, 0.1).Face(), dim=2
    ).GenerateMesh(maxh=0.08)
    ngmesh.Save(str(vol))

    env = os.environ.copy()
    # Same binding as tests/conftest.py: an installed-wheel run must not load the
    # checkout's in-tree native modules.
    if env.get("RADIA_TEST_INSTALLED_WHEEL") != "1":
        env["PYTHONPATH"] = str(root / "src") + os.pathsep + env.get("PYTHONPATH", "")
    completed = subprocess.run(
        [
            sys.executable,
            str(root / "src/radia/panels/calc_motor_hdiv_reduced.py"),
            "--vol", str(vol),
            "--mu-r", "1001",
            "--H-amplitude", "80000",
            "--rotor-angle-start-deg", "-20",
            "--rotor-angle-stop-deg", "20",
            "--rotor-angle-steps", "3",
            "--maxwell-radius", "0.28",
            "--energy-delta-deg", "0.1",
            "--circle-points", "360",
            "--msh-output", str(msh),
            "--output", str(output),
        ],
        cwd=root,
        env=env,
        capture_output=True,
        text=True,
        timeout=120,
        check=True,
    )

    result = json.loads(output.read_text(encoding="utf-8"))
    assert result["analysis"] == "hdiv_reduced_motor"
    assert result["gram_build_count"] == 1
    assert len(result["angles"]) == 3
    assert max(row["torque_spread_relative"] for row in result["angles"]) < 1e-4
    assert result["force_result_schema"] == "radia.force-result/v1"
    assert result["independent_torque_methods"] == [
        "maxwell_surface_stress_air",
        "magnetization_volume_moment",
        "coenergy_virtual_work",
    ]
    for row in result["angles"]:
        common = row["force_torque_results"]
        assert set(common) == {
            "maxwell_surface",
            "magnetization_volume",
            "virtual_work",
        }
        assert all(item["schema"] == "radia.force-result/v1" for item in common.values())
        assert all(item["pivot_m"] == [0.0, 0.0, 0.0] for item in common.values())
        assert all(item["dimensionality"] == "2d_planar" for item in common.values())
        assert all(item["per_unit_depth"] is False for item in common.values())
        agreement = force_torque_method_agreement_gate(
            common["maxwell_surface"], common["virtual_work"]
        )
        assert agreement["status"] == "ok"
    assert os.path.normcase(result["gmsh_file"]) == os.path.normcase(
        str(msh.resolve())
    )
    assert msh.read_text(encoding="utf-8").startswith(
        "$MeshFormat\n4.2 0 8\n$EndMeshFormat\n"
    )
    assert "Gram built once" in completed.stderr
