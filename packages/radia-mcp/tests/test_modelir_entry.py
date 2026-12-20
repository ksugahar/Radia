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
        "loop",
        sources=[Source("coil", "coil", "air", current=2, geometry={
            "kind": "circular_loop", "radius": 0.1, "width": 0.001, "height": 0.001,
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
