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
    root = Path(__file__).resolve().parents[4]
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
    root = Path(__file__).resolve().parents[4]
    readme = (root / "README.md").read_text(encoding="utf-8")
    distribution_section = readme.split("### Related distributions", 1)[1].split("\n### ", 1)[0]
    paragraphs = [" ".join(paragraph.split()) for paragraph in distribution_section.split("\n\n")]
    assert any(all(term in paragraph for term in (
        "Windows", "manylinux x86_64", "Radia wheels", "CPU execution", "pybind11",
        "NGSolve", "separate radia-gpu distribution", "published extension interface",
        "CPU/GPU agreement on a workstation GPU", "CPU route remains the GPU agreement reference",
    )) for paragraph in paragraphs)
    assert any(all(term in paragraph for term in (
        "packages/radia-simulink/README.md", "MATLAB and Simulink", "CUDA MEX", "paused",
    )) for paragraph in paragraphs)

    from packaging.requirements import Requirement
    import tomllib

    metadata = tomllib.loads((root / "pyproject.toml").read_text(encoding="utf-8"))
    assert "gpu" not in metadata["project"]["optional-dependencies"]
    companion = tomllib.loads((root / "packages/radia-gpu/pyproject.toml").read_text(encoding="utf-8"))
    requirements = {requirement.name: requirement for requirement in
                    map(Requirement, companion["project"]["dependencies"])}
    assert str(requirements["radia"].specifier) == "==" + metadata["project"]["version"]
    assert str(requirements["nvidia-cufft-cu12"].specifier) == "==11.3.3.41"
    distribution_ci = json.loads((root / "tools/ci_distribution_manifest.json").read_text(encoding="utf-8"))
    assert distribution_ci["lanes"]["radia-simulink-release"]["status"] == "paused"
    assert "Build.ps1 -MatlabMexOnly" not in readme
