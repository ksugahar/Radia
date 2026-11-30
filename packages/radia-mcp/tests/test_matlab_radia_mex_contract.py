"""MATLAB MCP Radia MEX, Optuna route and optimization-build contracts.

Guards: tool registration, upstream-versus-Radia Optuna ownership (the
behavioral oracle follows the pinned upstream Optuna) and generated MATLAB
optimization code.
Assumes: source contracts only; no MATLAB, add-on or native execution.
"""
import asyncio
import json

from radia_mcp.matlab import (
    matlab_cad_topology_build,
    matlab_sheet_metal_topology_build,
)


def test_server_registers_bridge_tools():
    from radia_mcp.matlab.server import matlab_radia_mex_contract as mex_tool
    from radia_mcp.matlab.server import mcp

    tool_names = {item.name for item in asyncio.run(mcp.list_tools())}
    assert "matlab_radia_mex_contract" in tool_names
    assert "matlab_cad_topology_build" in tool_names
    assert "matlab_sheet_metal_topology_build" in tool_names

    payload = json.loads(mex_tool("ngsolve"))
    assert payload["topic"] == "ngsolve"
    assert payload["topic_data"]["owner"] == "NGSolve"


def test_optimize_server_builds_cubit_vim_lp_code():
    payload=matlab_cad_topology_build({
        "design_data":r"C:\temp\design.mat",
        "linearize_fcn":"linearizeMagnetVIM",
        "objective_weights":[1.0,-0.25],
        "volume_fraction":0.4,
        "move_limit":0.1,
        "output_journal":r"C:\temp\density.jou",
    })
    assert payload["status"]=="ready"
    assert "radia.topopt.optimizeVIMLP" in payload["matlab_code"]
    assert "radia.topopt.writeCubitJournal" in payload["matlab_code"]
    assert payload["gradient_policy"].startswith("no cell-wise finite differences")


def test_optimize_server_builds_sheet_metal_mesh_routing_code():
    payload=matlab_sheet_metal_topology_build({
        "design_data":r"C:\temp\sheet.mat","mesh_path":r"C:\temp\sheet.vol",
        "linearize_fcn":"linearizeSheetVIM","deformation_fcn":"makeSheetDeformation",
        "objective_fcn":"evaluateSheetObjective","rebuild_hmatrix_fcn":"rebuildSheetHMatrix",
        "cubit_rebuild_fcn":"rebuildSheetWithCubit","inner_iterations":10,
        "activation_remove_threshold":0.3,"activation_restore_threshold":0.7,
        "cubit_batch_interval":4,"cubit_batch_fraction":0.2,
    })
    assert payload["status"]=="ready"
    assert "radia.topopt.optimizeHexSheetTopology" in payload["matlab_code"]
    assert "InnerIterations=10" in payload["matlab_code"]
    assert payload["inner_iteration_range"]==[5,20]
    assert payload["activation_hysteresis"]=={
        "remove_threshold":0.3,"restore_threshold":0.7}
    assert payload["cubit_batching"]=={
        "maximum_pending_iterations":4,"pending_fraction":0.2}
    assert "CubitBatchInterval=4" in payload["matlab_code"]
    assert payload["hmatrix_rebuild_policy"].startswith("exactly once")
    assert payload["mesh_routes"]==["ngsolve_deform","ngsolve_refine","cubit_rebuild"]


def test_missing_sources_never_report_complete_parity(monkeypatch):
    from radia_mcp.matlab import runtime

    monkeypatch.setattr(runtime, "_radia_repo_root", lambda: None)
    monkeypatch.setattr(runtime, "_pybind_public_names", lambda: [])
    monkeypatch.setattr(runtime, "_pybind_all_top_level_names", lambda: [])
    contract = runtime.matlab_radia_mex_contract("mex")
    assert contract["status"] == "source_unavailable"
    assert contract["parity_status"] == "incomplete"
