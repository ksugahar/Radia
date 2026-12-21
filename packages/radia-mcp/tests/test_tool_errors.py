"""Guards: operational errors through standalone and capability-pack stdio."""

import asyncio
import json
from pathlib import Path
import re
import sys

from mcp import ClientSession, StdioServerParameters
from mcp.client.stdio import stdio_client
import pytest

from radia_mcp.common.error_ids import ERROR_IDS, ErrorId


def test_error_id_registry():
    """Guards: every literal Radia tool error id in production is registered."""
    source = Path(__file__).resolve().parents[1] / "src" / "radia_mcp"
    pattern = re.compile(r"""["'](radia:[a-z0-9_]+:[a-z0-9_]+)["']""")
    ids = {
        value
        for path in source.rglob("*.py")
        for value in pattern.findall(path.read_text(encoding="utf-8"))
    }
    assert ids == set(ERROR_IDS)
    assert len(ERROR_IDS) == len(ErrorId)


@pytest.mark.parametrize(("server", "tool", "bad", "good", "expected"), [
    ("radia-mcp.guide", "radia_mcp_validate_solver_artifact", {"artifact": {}},
     ("radia_mcp_tool_error_ids", {}), ErrorId.CHECK_FAILED),
    ("radia-mcp.gmsh", "lint_gmsh_script", {"filepath": "missing.py"},
     ("gmsh_usage", {}), ErrorId.BAD_PATH),
    ("radia-mcp.analysis", "radia_ngsolve_validation_run", {"name": "missing"},
     ("radia_ngsolve_validation_catalog", {}), ErrorId.INVALID_ARGUMENT),
    ("radia-mcp.acoustic", "radia_acoustic_cq_grid",
     {"num_time": 0, "time_step": 0.1},
     ("radia_acoustic_cq_grid", {"num_time": 16, "time_step": 0.1}), ErrorId.CHECK_FAILED),
    ("radia-mcp.optimize", "optimization_gradient_check",
     {"gradient": [1.0], "reference_gradients": [[2.0], [2.0]],
      "variable_scales": [1.0], "objective_scale": 1.0,
      "reference_method": "central_difference", "steps": [0.001, 0.0001]},
     ("optimization_gradient_check",
      {"gradient": [1.0], "reference_gradients": [[1.0], [1.0]],
       "variable_scales": [1.0], "objective_scale": 1.0,
       "reference_method": "central_difference", "steps": [0.001, 0.0001]}),
     ErrorId.CHECK_FAILED),
    ("cubit-mcp", "cubit_check_vol", {}, ("cubit_docs", {}), ErrorId.INVALID_ARGUMENT),
    ("build123d-mcp", "build123d_print_check", {}, ("build123d_usage", {}), ErrorId.INVALID_ARGUMENT),
    ("radia-mcp.mathematica", "mathematica_evaluate", {},
     ("mathematica_verification_guide", {}), ErrorId.INVALID_ARGUMENT),
    ("matlab-mcp-lab", "matlab_cad_topology_build", {},
     ("matlab_agent_guide", {}), ErrorId.INVALID_ARGUMENT),
    ("radia-mcp.postprocess", "blender_field_animation", {},
     ("blender_usage", {}), ErrorId.INVALID_ARGUMENT),
    ("radia-mcp.ih", "induction_heating_team36_validate", {},
     ("capability_pack_status", {}), ErrorId.INVALID_ARGUMENT),
    ("radia-mcp.maglev", "maglev_validation_run", {"name": "missing"},
     ("maglev_validation_catalog", {}), ErrorId.INVALID_ARGUMENT),
    ("radia-mcp.electromagnet", "accelerator_magnetic_trajectory_pair_gate", {},
     ("capability_pack_status", {}), ErrorId.INVALID_ARGUMENT),
    ("radia-mcp.motor", "motor_validation_run", {"name": "missing"},
     ("motor_validation_catalog", {}), ErrorId.INVALID_ARGUMENT),
    ("radia-mcp.pcb", "litz_proximity_approximation_pair_gate", {},
     ("capability_pack_status", {}), ErrorId.INVALID_ARGUMENT),
    ("radia-mcp.rna", "periodic_hysteresis_loss_energy_gate", {},
     ("capability_pack_status", {}), ErrorId.INVALID_ARGUMENT),
    ("radia-mcp.analysis", "nonlinear_magnetic_spatial_evidence_gate", {},
     ("radia_ngsolve_validation_catalog", {}), ErrorId.INVALID_ARGUMENT),
])
def test_stdio_tool_errors(server, tool, bad, good, expected, tmp_path):
    """Guards: SDK argument failures, failed reports and legacy text errors."""
    profile = "full" if tool == "nonlinear_magnetic_spatial_evidence_gate" else "core"

    async def probe():
        params = StdioServerParameters(
            command=sys.executable,
            args=["-B", "-m", "radia_mcp.maintenance", "serve", server],
            env={"RADIA_MCP_CALL_LOG": "0", "RADIA_MCP_STATE_DIR": str(tmp_path),
                 "RADIA_MCP_TOOL_PROFILE": profile},
        )
        async with stdio_client(params) as (read, write):
            async with ClientSession(read, write) as session:
                await session.initialize()
                failure = await session.call_tool(tool, bad)
                assert failure.is_error, failure
                line, _, report = failure.content[0].text.partition("\n")
                identifier = line.split()[0]
                assert identifier in ERROR_IDS
                assert identifier == expected.value[0]
                if expected is ErrorId.CHECK_FAILED:
                    payload = json.loads(report)
                    assert payload
                success = await session.call_tool(*good)
                assert not success.is_error, success
                if good[0] == "radia_mcp_tool_error_ids":
                    assert success.structured_content == ERROR_IDS

    asyncio.run(asyncio.wait_for(probe(), timeout=30))


@pytest.mark.parametrize(("report", "detail"), [
    ({"status": "error", "message": " first\nline ", "error": "second"}, "first line"),
    ({"status": "failed", "message": " ", "error": "detail", "reason": "last"}, "detail"),
    ({"status": "unsupported_runtime", "reason": "x" * 600}, "x" * 500),
    ("error: first\nline", "error: first line"),
])
def test_tool_authored_error_detail(report, detail):
    from radia_mcp.common.mcp_sdk import types
    from radia_mcp.common.tool_errors import with_tool_errors

    async def tool():
        text = report if isinstance(report, str) else json.dumps(report)
        return types.CallToolResult(content=[types.TextContent(type="text", text=text)])

    result = asyncio.run(with_tool_errors("blender_field_lines", tool()))
    assert result.is_error
    assert result.content[0].text.split(" ", 1)[1] == detail


def test_unexpected_exception_detail_stays_generic(caplog):
    from radia_mcp.common.tool_errors import with_tool_errors

    async def tool():
        raise RuntimeError("local diagnostics only")

    result = asyncio.run(with_tool_errors("blender_field_lines", tool()))
    assert result.is_error
    assert result.content[0].text == " ".join(ErrorId.FAILED.value)
    assert "local diagnostics only" in caplog.text
