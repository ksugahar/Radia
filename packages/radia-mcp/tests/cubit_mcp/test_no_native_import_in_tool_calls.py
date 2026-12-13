"""Tool calls must not import packages with native DLLs into the stdio server.

On Windows, loading NGSolve's DLLs inside a stdio MCP server while a tool call
runs deadlocks the server (seen in cubit_exec through the Cubit locator).
"""
import importlib.util
import os
import subprocess
import sys
from pathlib import Path

import pytest

import radia_mcp

_SRC = str(Path(radia_mcp.__file__).resolve().parents[1])


def _run(code: str) -> str:
    env = dict(os.environ, PYTHONPATH=os.pathsep.join(
        [_SRC, *filter(None, [os.environ.get("PYTHONPATH")])]))
    out = subprocess.run([sys.executable, "-c", code], stdin=subprocess.DEVNULL,
                         capture_output=True, text=True, timeout=120, env=env)
    assert out.returncode == 0, out.stderr
    return out.stdout.strip()


def test_cubit_locator_loads_without_radia_package():
    if importlib.util.find_spec("radia") is None:
        pytest.skip("radia is not installed")
    code = (
        "import sys\n"
        "from radia_mcp.cubit import session\n"
        "session.find_cubit_install()\n"
        "print(sorted(m for m in ('radia', 'ngsolve', 'netgen') if m in sys.modules))\n"
    )
    assert _run(code) == "[]"


def test_check_vol_and_doctor_do_not_import_ngsolve_in_process(tmp_path):
    code = (
        "import sys, json\n"
        "from radia_mcp.cubit import server\n"
        "before = set(sys.modules)\n"
        f"json.loads(server.cubit_check_vol({str(tmp_path / 'missing.vol')!r}))\n"
        "print(sorted(m for m in ('radia', 'ngsolve', 'netgen') if m in sys.modules and m not in before))\n"
    )
    assert _run(code) == "[]"
