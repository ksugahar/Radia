"""Guards: MATLAB MCP consumer and Radia MEX source contracts."""
import asyncio
import json
import re
from pathlib import Path

from radia_mcp.matlab import (
    matlab_radia_mex_contract,
)

def test_radia_mex_contract_routes_only_to_supported_gpu_owner():
    contract = matlab_radia_mex_contract("all")
    assert contract["schema"] == "radia-mcp.matlab-radia-mex/v2"
    assert contract["cpu_mex_supported"] is False
    assert contract["runtime_checked"] is False
    assert contract["command_names"] == []
    assert contract["mex_entrypoint"] == "radia_cuda_csr_pcg"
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


def test_root_readme_publishes_separate_cpu_and_gpu_ownership():
    root = Path(__file__).resolve().parents[2]
    readme = (root / "README.md").read_text(encoding="utf-8")
    assert "CPU execution belongs to `radia`" in readme
    assert "GPU kernels belong to `radia-simulink`" in readme
    assert "explicitly selected CPU route compiled with mexcuda" in readme
    assert "creates no CUDA context" in readme
    assert "no implicit fallback" in readme
    assert "Build.ps1 -MatlabMexOnly" not in readme
