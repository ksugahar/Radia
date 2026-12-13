"""Helpers for Coreform Cubit export tests.

These tests exercise the current public Cubit path:

    from radia import cubit_to_netgen
    cubit_to_netgen.Build(order=N).Save("model.vol")

``radia.cubit_to_netgen`` (Radia wheel) curves the mesh in-process.
"""

from __future__ import annotations

import os
import re
import sys
import tempfile
from pathlib import Path


_CUBIT_MODULE = None
_DLL_HANDLES = []


def add_cubit_to_path() -> Path:
    """Make Cubit's Python module and DLL directory visible."""
    from radia.cubit_locator import FindCubitBinary

    found = FindCubitBinary()
    if found is None:
        raise FileNotFoundError("Coreform Cubit not found; set CUBIT_BIN_DIR")
    cubit_bin = Path(found)
    if str(cubit_bin) not in sys.path:
        sys.path.insert(0, str(cubit_bin))
    if hasattr(os, "add_dll_directory"):
        for dll_dir in (cubit_bin, cubit_bin / "python3"):
            if dll_dir.is_dir():
                _DLL_HANDLES.append(os.add_dll_directory(str(dll_dir)))
    return cubit_bin


def _required_python_minor(cubit_bin: Path) -> tuple[int, int] | None:
    """Infer Cubit's embedded Python minor version from its DLL name."""
    python_dir = cubit_bin / "python3"
    for dll in python_dir.glob("python3*.dll"):
        match = re.fullmatch(r"python(\d)(\d{2})\.dll", dll.name)
        if match:
            return int(match.group(1)), int(match.group(2))
    return None


def init_cubit():
    """Import and initialize Cubit in batch mode."""
    global _CUBIT_MODULE
    if _CUBIT_MODULE is not None:
        return _CUBIT_MODULE

    cubit_bin = add_cubit_to_path()
    required = _required_python_minor(cubit_bin)
    if required and sys.version_info[:2] != required:
        import pytest

        pytest.skip(
            "Coreform Cubit requires Python "
            f"{required[0]}.{required[1]}; real Cubit import tests must run "
            "in an external Python environment of that version"
        )

    # radia.cubit_to_netgen links the fork nglib, loaded before Cubit.
    import ngsolve  # noqa: F401
    import cubit

    cubit.init(["cubit", "-nojournal", "-batch", "-nographics", "-noinitfile"])
    _CUBIT_MODULE = cubit
    return cubit


def export_vol(cubit, stem: str, order: int = 1) -> Path:
    """Build the current Cubit mesh with radia.cubit_to_netgen, save it, return the .vol path."""
    out_dir = Path(tempfile.mkdtemp(prefix="cubit_export_test_"))
    out = out_dir / f"{stem}_o{order}.vol"
    cmd_path = str(out).replace("\\", "/")
    from radia import cubit_to_netgen
    cubit_to_netgen.Build(order=order, refit=order >= 3).Save(cmd_path)
    if not out.is_file() or out.stat().st_size == 0:
        raise AssertionError(f"cubit_to_netgen did not create {out}")
    return out


def load_ngsolve_mesh(path: Path):
    """Load a .vol file with NGSolve."""
    from ngsolve import Mesh

    return Mesh(str(path))
