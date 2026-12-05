"""Guards: qualification runs all shipped GPU checks from prebuilt inputs.
Assumes: building device checks belongs to the reusable build workflow.
"""

from pathlib import Path
import re

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[3]


def load_workflow(name):
    path = ROOT / ".github" / "workflows" / f"{name}.yml"
    return yaml.safe_load(path.read_text(encoding="utf-8"))["jobs"]


@pytest.mark.parametrize("route", ["ams", "ih", "projection"])
def test_shipped_route_is_required(route):
    job = load_workflow("radia-simulink-a100")["validate"]
    matches = [
        step for step in job["steps"]
        if step.get("name") == f"Verify shipped {route.upper()} GPU route"
    ]
    assert len(matches) == 1, f"Expected one mandatory entry for {route}, found {len(matches)}"
    step = matches[0]
    assert "if" not in step and "continue-on-error" not in step
    command = step["run"]
    assert f"validation_test/ams_cuda/run_shipped_route.py {route} " in command
    assert '--inputs `"$root/checks/routes`"' in command
    assert '--mex `"$root/checks/routes`"' in command
    assert f"{route}-result/result.json" in command
    assert "$result.passed -ne $true" in command
    assert "exit $LASTEXITCODE" in command
    assert re.findall(r"\b(?:return|break|continue)\b", command) == []


@pytest.mark.parametrize(
    "name, harness, arguments, result, verdict",
    [
        ("GPU Poisson precision", "ngsolve_cuda_mex/run_poisson.py",
         '--binary-dir `"$root/checks/routes`" --maxh 0.24 --threads 1', "poisson", "passed"),
        ("FMM physics", "ams_cuda/fmm_physics.py",
         '--binary `"$root/checks/routes`" --matlab `"$matlab`"', "fmm", "accepted"),
    ],
    ids=["poisson", "fmm"],
)
def test_analytic_device_check_is_required(name, harness, arguments, result, verdict):
    job = load_workflow("radia-simulink-a100")["validate"]
    matches = [step for step in job["steps"] if step.get("name") == name]
    assert len(matches) == 1, f"Expected one mandatory entry for {name}, found {len(matches)}"
    step = matches[0]
    assert "if" not in step and "continue-on-error" not in step
    command = step["run"]
    assert f"validation_test/{harness} {arguments}" in command
    assert f"{result}-result/result.json" in command
    assert f"$result.{verdict} -ne $true" in command
    assert "$result.build.source_commit -cne $env:GITHUB_SHA" in command
    assert "exit $LASTEXITCODE" in command
    assert re.findall(r"\b(?:return|break|continue)\b", command) == []
    assert any(
        f"{result}-result/result.json" in step.get("with", {}).get("path", "")
        for step in job["steps"] if step.get("uses") == "actions/upload-artifact@v4"
    )


def test_qualification_consumes_prebuilt_payload():
    qualification = load_workflow("radia-simulink-a100")
    job = qualification["validate"]
    assert job["needs"] == "build-device-checks"
    assert qualification["build-device-checks"]["uses"] == "./.github/workflows/radia-simulink.yml"
    assert any(step.get("uses") == "actions/download-artifact@v4" for step in job["steps"])
    commands = "\n".join(step.get("run", "") for step in job["steps"])
    build_pattern = r"(?im)(?:\b(?:cmake|ninja|nvcc|mexcuda)(?:\.exe)?\s|pip\s+wheel|--build-only|\bBuild\.ps1\b)"
    assert re.search(build_pattern, commands) is None
    assert "pip install --no-index --only-binary=:all:" in commands
    producer = load_workflow("radia-simulink")["build-device-checks"]["steps"]
    build = "\n".join(step.get("run", "") for step in producer)
    assert "cmake --build $cpu --target _radia_pybind radia_mex" in build
    assert "shipped_oracle.py $routes $routes" in build
    assert "real_thermal_fixture.py" in build
    assert 'WriteAllText("$routes/build.json"' in build
    assert 'Get-FileHash -LiteralPath "$routes/radia_mex.mexw64"' in build
