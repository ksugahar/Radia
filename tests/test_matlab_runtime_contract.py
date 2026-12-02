"""Source-level contracts for the MATLAB/MEX runtime boundary."""

from __future__ import annotations

from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]


def _source(path: str) -> str:
    return (ROOT / path).read_text(encoding="utf-8")


def test_matlab_cpu_gateway_is_resolved_before_call():
    setup = _source("packages/radia-simulink/matlab/+radia/setup.m")
    boundary = _source("packages/radia-simulink/matlab/+radia/+internal/callMex.m")
    assert "which('radia_mex')" in setup
    assert "isfile(expected) && strcmpi(mexPath,expected)" in setup
    assert "radia:mex:Unavailable" in setup
    assert boundary.index("radia.setup(") < boundary.index("radia_mex(char(command), 'cpu'")
    assert "MKL_THREADING_LAYER" not in setup


def test_matlab_release_uses_sequential_mkl_without_changing_python() -> None:
    build = _source("Build.ps1")
    cmake = _source("CMakeLists.txt")
    assert not (ROOT / "tools/package_simulink_release.py").exists()

    assert build.index("$PythonLibrary") < build.index("$env:MKLROOT")
    assert 'MatlabMexOnly' not in build
    assert "mkl_intel_thread" in cmake
    assert "MKL_MATLAB_RUNTIME_DLLS" not in cmake
