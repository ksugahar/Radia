"""Guards: ordinary CLI and stdio entry points preserve ModelIR outcomes."""

import asyncio
import hashlib
import json
import os
import subprocess
import sys
from pathlib import Path

import pytest
from mcp import ClientSession, StdioServerParameters
from mcp.client.stdio import stdio_client


@pytest.mark.parametrize("malformed", [False, True])
def test_unreadable_case_is_stdio_error(tmp_path, malformed):
    path = tmp_path / "case.usda"
    if malformed:
        pytest.importorskip("pxr")
        path.write_text("invalid USDA", encoding="utf-8")

    async def call():
        source = str(Path(__file__).resolve().parents[1] / "src")
        pythonpath = os.pathsep.join(filter(None, (source, os.environ.get("PYTHONPATH"))))
        server = StdioServerParameters(
            command=sys.executable, args=["-B", "-m", "radia_mcp.electromagnet.server"],
            env={"PYTHONPATH": pythonpath, **{
                name: os.environ[name] for name in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS")
                if name in os.environ
            }},
        )
        async with asyncio.timeout(25), stdio_client(server) as (read, write):
            async with ClientSession(read, write) as session:
                await session.initialize()
                return await session.call_tool("modelir_solve", {"path": str(path)})

    result = asyncio.run(call())
    assert result.is_error
    if malformed:
        assert result.content[0].text.startswith("radia:input:invalid_argument ")
        assert str(path) not in result.content[0].text
    else:
        assert result.content[0].text.startswith("radia:input:bad_path ")


def test_invalid_usd_refusal_from_cli(tmp_path):
    pytest.importorskip("pxr")
    path = tmp_path / "invalid.usda"
    path.write_text("invalid USDA", encoding="utf-8")
    result = subprocess.run(
        [sys.executable, "-B", "-m", "radia_mcp.maintenance", "modelir-solve", str(path),
         "--out", str(tmp_path / "out.json")],
        capture_output=True, text=True, timeout=25,
    )
    assert result.returncode == 2
    assert result.stderr.strip().startswith("radia:input:invalid_argument ")
    assert str(path) not in result.stderr


def test_invalid_usd_refusal_from_geometry_validator(tmp_path):
    pytest.importorskip("pxr")
    from radia_mcp.geometry_ir.usd import check_usd

    path = tmp_path / "invalid.usda"
    path.write_text("invalid USDA", encoding="utf-8")
    with pytest.raises(ValueError, match="^Could not open USD file$") as exc:
        check_usd({"objects": []}, path)
    assert exc.value.__cause__ is not None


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


@pytest.mark.parametrize("feature", ["time_multiplier", "amplitude_envelope", "surface_radiation",
                                     "floating_conductor", "terminal_current"])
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
    elif feature in {"floating_conductor", "terminal_current"}:
        value = 1.0 if feature == "terminal_current" else None
        model.boundary_conditions.append(BoundaryCondition("faces", feature, value))
    else:
        table = PropertyTable("time", "multiplier", [[0, 1], [20, 0]], "previous")
        model.sources.append(Source("unused", "current_density", "other", **{feature: table}))
        model.study = (Study("frequency", frequency=10_000, phasor_amplitude="peak")
                       if feature == "amplitude_envelope" else Study("transient"))
    path = tmp_path / "case.usda"
    write_model(path, model)
    with pytest.raises(ValueError, match=feature):
        _solve_modelir(path, None, None)
