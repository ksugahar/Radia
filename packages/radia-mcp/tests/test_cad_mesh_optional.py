"""The build123d server and CAD mesh package start without CAD extras."""
import subprocess
import sys

import pytest


@pytest.mark.parametrize("blocked", ["numpy", "scipy", "build123d", "pxr", "radia"])
def test_cad_mesh_base_import(blocked):
    code = """
import importlib.abc
import sys

blocked = sys.argv[1]

class BlockOptional(importlib.abc.MetaPathFinder):
    def find_spec(self, fullname, path=None, target=None):
        if fullname.partition(".")[0] == blocked:
            raise ModuleNotFoundError(f"blocked {fullname}", name=fullname)

sys.meta_path.insert(0, BlockOptional())
from radia_mcp import cad_mesh
from radia_mcp.build123d.server import mcp

assert callable(mcp.run)
assert blocked not in sys.modules
assert "radia_mcp.cad_mesh.model" not in sys.modules
if blocked == "numpy":
    try:
        cad_mesh.Mesh
    except ImportError as exc:
        assert "radia-mcp[cad-mesh]" in str(exc)
    else:
        raise AssertionError("Mesh loaded without NumPy")
"""
    subprocess.run([sys.executable, "-B", "-c", code, blocked], check=True)
