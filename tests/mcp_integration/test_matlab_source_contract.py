"""Guards: MATLAB MCP consumer and Radia MEX source contracts."""
import asyncio
import json
import re
from pathlib import Path

from radia_mcp.matlab import (
    matlab_optuna_health,
    matlab_optuna_simulink_contract,
    matlab_radia_mex_contract,
)
from radia_mcp.matlab.optuna_evidence import PIN

def test_radia_mex_contract_routes_only_to_supported_gpu_owner():
    contract = matlab_radia_mex_contract("all")
    assert contract["schema"] == "radia-mcp.matlab-radia-mex/v2"
    assert contract["cpu_mex_supported"] is False
    assert contract["runtime_checked"] is False
    assert contract["command_names"] == []
    assert contract["mex_entrypoint"] == "radia_cuda_csr_pcg"
    assert contract["optuna_mex_command_count"] == PIN["source"]["native_command_count"], (
        contract["optuna_mex_command_count"], PIN["source"]["native_command_count"])
    sections = contract["topic_data"]["sections"]
    assert sections["mex"]["owner"] == "radia-simulink"
    assert sections["ngsolve"]["cpu_execution"] == "Python/pybind11/NGSolve"
    assert sections["simulink"]["owner"] == "radia-simulink"
    assert "No CPU Radia MEX" in sections["limitations"]["items"][0]


def test_acoustic_validation_references_stay_out_of_native_gateways(monkeypatch):
    root = Path(__file__).resolve().parents[2]
    monkeypatch.setenv("RADIA_REPO_ROOT", str(root))
    contract = matlab_radia_mex_contract("mex")

    assert not any(
        command.startswith("acoustic.") for command in contract["command_names"]
    )
    assert contract["cpu_mex_supported"] is False
    assert contract["runtime_checked"] is False
    assert "_Acoustic" not in (
        root / "src" / "lib" / "radia_pybind.cpp"
    ).read_text(encoding="utf-8")
    for path in sorted((root / "packages/radia-simulink/matlab" / "+radia" / "+acoustic").glob("*.m")):
        source = path.read_text(encoding="utf-8")
        assert "callMex" not in source
        assert "radia_mex" not in source


def test_optuna_simulink_contract_is_table_backed(optuna_addon):
    contract = matlab_optuna_simulink_contract()
    pinned = PIN["upstream"]["optuna"]

    assert contract["status"] == "ready"
    assert contract["package"] == "radia.optuna"
    assert contract["distribution"] == "radia-optuna"
    assert contract["upstream_oracle_version"] == f"optuna=={pinned}"
    assert contract["mcp_ownership"]["routes"]["shared"]["owner"] == (
        "optuna/optuna-mcp"
    )
    assert "TrialTable" in contract["tables"]
    assert "ObjectiveTable" in contract["tables"]
    assert "ConstraintTable" in contract["tables"]
    assert "SamplerStateTable" in contract["tables"]
    assert contract["schema"] == "radia-mcp.matlab-optuna-simulink/v6"
    assert contract["distribution_health"]["addon"]["mex"]["path"] == str(
        optuna_addon.resolve() / PIN["addon"]["mex"])
    assert contract["native_acceleration"]["upstream_python_gp_python_per_trial"] is True
    assert contract["native_acceleration"]["full_optimizer_in_cpp"] is False
    assert contract["native_acceleration"]["gateway"] == "optuna_mex"
    assert contract["native_acceleration"]["command_count"] == (
        PIN["source"]["native_command_count"]
    )
    assert contract["distribution_health"]["ok"]
    assert contract["native_acceleration"]["required"] is True
    assert contract["native_acceleration"]["missing_mex_fallback"] is False
    assert contract["cae_trial_contract"]["success_schema"] == (
        "radia.optuna.cae-trial.v1"
    )
    assert contract["cae_trial_contract"]["failure_schema"] == (
        "radia.optuna.cae-failure.v1"
    )
    assert "SimulinkRunner" in contract["classes"]
    assert "OptimizationSession" in contract["classes"]
    assert "OptimizationParameter" in contract["classes"]
    assert "SheetMetalRunner" in contract["classes"]
    assert contract["multi_objective"]["selection"].startswith("bestTrial")
    assert contract["multi_objective"]["samplers"] == [
        "RandomSampler", "TPESampler", "NSGAIISampler"
    ]
    assert "parsim" in contract["parallel_trials"]["simulink"]
    assert len(contract["simulink_blocks"]) == 3
    assert contract["cpu_radia_mex_supported"] is False
    assert contract["runtime_checked"] is False
    historical_blocks = contract["legacy_domain_models"]["descriptions"]
    assert "radia_optuna_teaching.slx" in contract["simulink_blocks"][-1]
    assert "distributed-field kernels" in historical_blocks[0]
    assert "IHMonitorBusV1" in historical_blocks[0]
    optuna_block = next(
        item for item in contract["simulink_blocks"]
        if "OptunaMonitorBusV1" in item
    )
    assert "six-input/eighteen-output" in optuna_block
    assert "LUT and lumped IH builders are removed" in historical_blocks[2]
    assert contract["team28"]["frequency_hz"] == 50
    team28 = contract["team28"]
    assert team28["validated_dynamic_scope"] == (
        "cycle_averaged_mechanical_motion"
    )
    assert team28["electromagnetic_model_class"] == (
        "fixed_frequency_cycle_averaged_force_height_lut"
    )
    assert team28["height_coupling"] == "quasi_steady_interpolation"
    assert team28["electromagnetic_state_transient_included"] is False
    assert team28["motional_emf_included"] is False
    assert team28["damping_identified_from_measurement"] is False
    assert "full_electromagnetic_transient" in team28["unsupported_claims"]
    assert team28["artifact_gate"].endswith(
        "team28_cycle_averaged_motion_gate"
    )
    foster = contract["hcurl_eddy_foster"]
    assert foster["moving_family"].startswith("ExportHCurlEddyFosterFamilyJSON")
    assert "no MEX kernel" in foster["harmonic_solve"]
    assert "instantaneous K*z(t)*i(t)" in foster["force"]
    native_family = foster["native_motor_angle_family"]
    assert native_family["matlab_factory"] == "radia.simulink.makeMotorAngleFamily"
    assert native_family["simulink_builder"] == (
        "radia.simulink.buildMotorAngleFamilyModel"
    )
    assert "verified_tests" not in native_family
    artifact = json.loads(
        (Path(__file__).resolve().parents[2] / native_family["validation_artifact"]).read_text(
            encoding="utf-8"
        )
    )
    assert native_family["recorded_tests"] == artifact["test_count"]
    assert artifact["passed_count"] == artifact["test_count"]
    assert native_family["evidence_status"].startswith("recorded historical")
    assert native_family["status"] == "unsupported-cpu-mex"
    assert "do not certify current CUDA support" in native_family["evidence_status"]
    assert contract["reinforcement_learning_workflow"]
    topology = contract["cad_topology_optimization"]
    assert topology["sensitivity_policy"].startswith("No cell-wise finite differences")
    assert "Cubit Sculpt" in topology["cad_reconstruction_route"]
    assert topology["cubit_validation_gates"] == [
        "cubit_ato_levelset_sculpt_source_replay_gate",
        "cubit_levelset_sculpt_hex_validation_gate",
    ]
    assert "existing hex mesh" in topology["boundary"]
    adjoint = topology["adjoint_optimization"]
    assert adjoint["status"] == "source-only; CUDA acceptance pending"
    assert "radia.topopt.optimizeAdjoint" in adjoint["matlab_api"]
    assert "radia.topopt.optimizeHCurlActivationAdjoint" in adjoint["matlab_api"]
    assert "never" in adjoint["finite_difference_policy"]
    assert topology["sheet_metal"]["two_level_loop"]["inner"].startswith("5-20")
    assert topology["sheet_metal"]["optuna_runner"] == "radia.optuna.SheetMetalRunner"
    assert topology["sheet_metal"]["simulink_block"] == (
        "Optimization/Sheet Metal Optimization"
    )
    assert contract["sampler_quality"]["python_parity_claim"].startswith(
        "Only behavior mapped"
    )
    hcurl = topology["sheet_metal"]["hcurl_eddy_bubble"]
    assert hcurl["status"] == "unsupported-cpu-mex"
    assert hcurl["python_boundary"] == "none in the MATLAB optimization loop"
    assert "radia.topopt.optimizeAdjoint" in hcurl["matlab_api"]
    assert "radia.topopt.optimizeHCurlActivationAdjoint" in hcurl["matlab_api"]
    assert {
        "hcurl.topopt.operator.*",
        "hcurl.topopt.resistance_shape_tangents",
        "hcurl.topopt.cell_curl_grams",
        "hcurl.topopt.multifrequency_joule",
        "hcurl.topopt.activation_multifrequency_joule",
    }.issubset(hcurl["mex_commands"])


def test_root_readme_publishes_separate_cpu_and_gpu_ownership():
    root = Path(__file__).resolve().parents[2]
    readme = (root / "README.md").read_text(encoding="utf-8")
    assert "CPU execution belongs to `radia`" in readme
    assert "GPU kernels belong to `radia-simulink`" in readme
    assert "explicitly selected CPU route compiled with mexcuda" in readme
    assert "creates no CUDA context" in readme
    assert "no implicit fallback" in readme
    assert "Build.ps1 -MatlabMexOnly" not in readme


def test_radia_matlab_opts_into_its_own_tool_namespace():
    from radia_mcp.matlab.server import mcp

    names = {item.name for item in asyncio.run(mcp.list_tools())}
    assert {"matlab_optuna_health", "matlab_optimize_build"} <= names
    assert not names.intersection({"create_study", "ask", "tell", "get_best_trial"})
