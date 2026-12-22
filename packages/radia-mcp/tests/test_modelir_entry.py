"""Guards: ordinary CLI and stdio entry points preserve ModelIR outcomes."""

import asyncio
import hashlib
import json
import subprocess
import sys

import pytest
from mcp import ClientSession, StdioServerParameters
from mcp.client.stdio import stdio_client


def test_missing_case_is_stdio_error(tmp_path):
    async def call():
        server = StdioServerParameters(
            command=sys.executable, args=["-B", "-m", "radia_mcp.electromagnet.server"]
        )
        async with asyncio.timeout(25), stdio_client(server) as (read, write):
            async with ClientSession(read, write) as session:
                await session.initialize()
                return await session.call_tool("modelir_solve", {"path": str(tmp_path / "missing.usda")})

    result = asyncio.run(call())
    assert result.is_error
    assert result.content[0].text.startswith("radia:input:bad_path ")


def test_cli_result_contract(tmp_path):
    pytest.importorskip("pxr")
    pytest.importorskip("radia")
    from radia_mcp.modelir import ModelIR, Output, Source
    from radia_mcp.modelir.usd_io import write_model

    path = tmp_path / "case.usda"
    out = tmp_path / "result.json"
    model = ModelIR(
        "filament",
        sources=[Source("coil", "coil", "air", current=2, geometry={
            "kind": "filaments", "paths": [[[-0.1, 0.1, 0], [0.1, 0.1, 0]]],
        })],
        outputs=[Output("axis", "B_at_point", point=[0, 0, 0])],
    )
    write_model(path, model)
    subprocess.run(
        [sys.executable, "-B", "-m", "radia_mcp.maintenance", "modelir-solve",
         str(path), "--out", str(out)], check=True, timeout=25,
    )
    result = json.loads(out.read_text(encoding="utf-8"))
    assert set(result) == {"schema", "case", "requests", "fields", "integrals", "provenance"}
    assert result["schema"] == "radia-mcp.modelir-result.v1"
    assert result["case"] == {"sha256": hashlib.sha256(path.read_bytes()).hexdigest(), "prim_path": "/Model"}
    assert result["requests"] == model.to_dict()["outputs"]
    assert set(result["fields"][0]) == {"name", "points", "B", "H"}
    assert result["provenance"]["residual_gate"]["passed"] is True


def test_nonlinear_bh_reports_missing_picard_diagnostics(tmp_path, monkeypatch):
    pytest.importorskip("pxr")
    solver = pytest.importorskip("radia.vector_potential_solver")
    from radia_mcp.modelir import Material, ModelIR
    from radia_mcp.modelir.entry import modelir_solve
    from radia_mcp.modelir.usd_io import write_model

    monkeypatch.delattr(solver, "PicardConvergenceError", raising=False)
    case = tmp_path / "nonlinear.usda"
    write_model(case, ModelIR("Nonlinear", materials=[Material("iron", "iron", "nonlinear_BH")]))
    result = modelir_solve(str(case))
    assert result.is_error
    message = result.content[0].text
    assert message.startswith("radia:environment:unavailable ")
    assert "Picard diagnostics" in message
    assert "after 5.6.0" in message


@pytest.mark.parametrize("feature", ["time_multiplier", "amplitude_envelope", "surface_radiation"])
def test_route_refuses_unsupported_record_features(tmp_path, feature):
    """Guards: the common solver entry refuses features even on unused entities.
    Assumes: an otherwise valid filament input with a region outside its route.
    """
    pytest.importorskip("pxr")
    from radia_mcp.modelir import BoundaryCondition, ModelIR, PropertyTable, Source, Study
    from radia_mcp.modelir.solve import _solve_modelir
    from radia_mcp.modelir.usd_io import write_model

    coil = Source("coil", "coil", "air", current=2, geometry={
        "kind": "filaments", "paths": [[[-0.1, 0.1, 0], [0.1, 0.1, 0]]],
    })
    model = ModelIR("filament", sources=[coil])
    if feature == "surface_radiation":
        model.boundary_conditions.append(BoundaryCondition(
            "unused", feature, surface_emissivity=.4, radiation_ambient_temperature=293.15,
        ))
    else:
        table = PropertyTable("time", "multiplier", [[0, 1], [20, 0]], "previous")
        model.sources.append(Source("unused", "current_density", "other", **{feature: table}))
        model.study = (Study("frequency", frequency=10_000, phasor_amplitude="peak")
                       if feature == "amplitude_envelope" else Study("transient"))
    path = tmp_path / "case.usda"
    write_model(path, model)
    with pytest.raises(ValueError, match=feature):
        _solve_modelir(path, None, None)
