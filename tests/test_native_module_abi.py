"""Guards: native import identity, platform-correct copy suffix, and provenance gates.

Assumes: source workflow inspection and Python's standard _ctypes extension;
these contracts never compile Radia or certify numerical/native solver results.
"""

from __future__ import annotations

import _ctypes
import re
import pytest
import importlib.util
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
CHECKER_PATH = ROOT / "tools" / "check_native_module_abi.py"


def _load_checker():
    spec = importlib.util.spec_from_file_location(
        "check_native_module_abi", CHECKER_PATH
    )
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_probe_accepts_a_native_extension_from_the_requested_directory():
    checker = _load_checker()
    native_root = Path(_ctypes.__file__).resolve().parent

    result = checker.probe_module("_ctypes", native_root)

    assert Path(result["path"]).resolve() == Path(_ctypes.__file__).resolve()
    assert result["python"] == sys.version.split()[0]


def test_probe_rejects_a_python_shim_in_place_of_a_native_module(tmp_path):
    package = tmp_path / "demo"
    package.mkdir()
    (package / "__init__.py").write_text("", encoding="ascii")
    (package / "native.py").write_text("value = 1\n", encoding="ascii")

    completed = subprocess.run(
        [
            sys.executable,
            str(CHECKER_PATH),
            "--source-root",
            str(tmp_path),
            "--module",
            "demo.native",
        ],
        check=False,
        capture_output=True,
        text=True,
        encoding="utf-8",
        errors="replace",
    )

    assert completed.returncode == 1
    assert "not a native extension" in completed.stderr


def test_build_contract_syncs_and_load_checks_peec_matrices():
    cmake = (ROOT / "CMakeLists.txt").read_text(encoding="utf-8")
    build = (ROOT / "Build.ps1").read_text(encoding="utf-8")

    peec_section = cmake[
        cmake.index("add_custom_command(TARGET peec_matrices POST_BUILD") : cmake.index(
            'message(STATUS "peec_matrices module configured")'
        )
    ]
    assert '"${CMAKE_SOURCE_DIR}/src/radia/peec_matrices${RADIA_PYMOD_SUFFIX}"' in peec_section
    assert "ERROR: peec_matrices build failed" in build
    assert 'dst = "peec_matrices.pyd"; required = $true' in build
    assert '"radia.peec_matrices"' in build
    assert "check_native_module_abi.py" in build


def test_native_release_keeps_generated_context_outside_source_tree():
    import yaml

    workflow = yaml.safe_load(
        (ROOT / ".github/workflows/build-test.yml").read_text(encoding="utf-8")
    )
    job = workflow["jobs"]["build-test"]
    steps = {step.get("name"): step for step in job["steps"]}
    context = steps["Record exact CI ref context"]["run"]
    assert "Join-Path $env:RADIA_CI_OUTPUT_DIR 'ci-release-context.json'" in context
    assert "Join-Path $env:GITHUB_WORKSPACE 'ci-release-context.json'" not in context
    assert steps["Upload exact CI ref context"]["with"]["path"] == (
        "${{ env.RADIA_CI_OUTPUT_DIR }}/ci-release-context.json"
    )
    build = steps["Build with MSVC + MKL"]["run"]
    assert "-Rebuild -RequireNativeProvenance" in build
    assert "memory-before-build.json" in build
    assert "memory-after-build.json" in build
    memory = steps["Upload build memory diagnostics"]
    assert memory["if"] == "always()"
    assert memory["with"]["path"] == (
        "${{ env.RADIA_CI_OUTPUT_DIR }}/memory-*-build.json"
    )
    record = steps["Record the CPU natives with their hashes"]["run"]
    assert 'Join-Path $env:RUNNER_TEMP "radia-cpu-natives-' in record, record
    assert "ci_cpu_natives.py record --source-dir src/radia --out $natives" in record, record
    assert '"RADIA_CPU_NATIVES_DIR=$natives" | Out-File $env:GITHUB_ENV' in record, record
    actual_path = steps["Upload native binary artifact"]["with"]["path"]
    expected_path = "${{ env.RADIA_CPU_NATIVES_DIR }}"
    assert actual_path == expected_path, (actual_path, expected_path)
    for key, value in {
        "OMP_NUM_THREADS": "8", "NGS_NUM_THREADS": "8",
        "OPENBLAS_NUM_THREADS": "1", "MKL_NUM_THREADS": "1",
    }.items():
        assert job["env"][key] == value

@pytest.mark.parametrize("win32,expected", [(True, ".pyd"), (False, ".so")])
def test_native_copy_suffix_follows_the_platform(win32, expected):
    """Resolve the actual two-branch copy expression without configuring CMake."""
    text = (ROOT / "CMakeLists.txt").read_text(encoding="utf-8")
    choice = re.search(
        r'if\(WIN32\)\s*set\(RADIA_PYMOD_SUFFIX\s+"([^"]+)"\)\s*'
        r'else\(\)\s*set\(RADIA_PYMOD_SUFFIX\s+"([^"]+)"\)\s*endif\(\)',
        text,
    )
    assert choice is not None, "Missing explicit Windows/Unix module suffix choice"
    suffix = choice.group(1 if win32 else 2)
    assert suffix == expected, (win32, suffix, expected)
    section = text[
        text.index("add_custom_command(TARGET peec_matrices POST_BUILD"):
        text.index('message(STATUS "peec_matrices module configured")')
    ]
    destination = re.search(r'"(\$\{CMAKE_SOURCE_DIR\}/src/radia/peec_matrices[^"]+)"', section)
    assert destination is not None, "Missing peec module copy destination"
    resolved = destination.group(1).replace("${RADIA_PYMOD_SUFFIX}", suffix)
    assert resolved == "${CMAKE_SOURCE_DIR}/src/radia/peec_matrices" + expected, (win32, resolved)


def test_probe_timeout_fails_the_check_with_the_bounded_limit(monkeypatch, capsys, tmp_path):
    """Guards: a hung import fails the ABI check and the probe is bounded."""
    checker = _load_checker()
    seen = {}

    def hang(command, **kwargs):
        seen["timeout"] = kwargs["timeout"]
        raise subprocess.TimeoutExpired(command, kwargs["timeout"])

    monkeypatch.setattr(checker.subprocess, "run", hang)
    status = checker.main(["--source-root", str(tmp_path), "--module", "demo"])
    assert status == 1, capsys.readouterr()
    assert seen["timeout"] == checker.PROBE_TIMEOUT_SECONDS == 90.0
    assert "FAIL" in capsys.readouterr().err
