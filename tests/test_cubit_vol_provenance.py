"""Guards: the Cubit converter writes and protects versioned VOL provenance.

Assumes: Cubit and Netgen conversion are mocked.
"""

from hashlib import sha256
import importlib
import json
from pathlib import Path
from types import ModuleType, SimpleNamespace
import sys

import pytest


@pytest.fixture
def converter(monkeypatch):
    netgen = ModuleType("netgen")
    meshing = ModuleType("netgen.meshing")
    meshing.AttachCallbackGeometry = None
    meshing.SetCurveSegmentParameters = None
    netgen.meshing = meshing
    monkeypatch.setitem(sys.modules, "netgen", netgen)
    monkeypatch.setitem(sys.modules, "netgen.meshing", meshing)
    # The provenance contract is independent of the native Radia solver.
    package = ModuleType("_provenance_radia")
    package.__path__ = [str(Path(__file__).resolve().parents[1] / "src/radia")]
    monkeypatch.setitem(sys.modules, package.__name__, package)
    module = importlib.import_module(f"{package.__name__}.cubit_to_netgen")
    monkeypatch.setattr(module, "_converter_identity", lambda: {"version": "1.0", "git_sha": None})
    monkeypatch.setattr(module, "version", lambda name: "2.0")
    return module


def test_converter_writes_versioned_provenance(tmp_path, monkeypatch, converter):
    source = tmp_path / "source.cub5"
    source.write_bytes(b"synthetic model")
    out = tmp_path / "mesh.vol"
    opened = []
    monkeypatch.setattr(converter, "_current_cubit", lambda: SimpleNamespace(
        cmd=lambda command: opened.append(command) or True,
        get_cubfile_journal=lambda: ("reset", "mesh volume 1"),
        get_version=lambda: "2026.8",
    ))
    fake_mesh = SimpleNamespace(Save=lambda path: Path(path).write_bytes(b"mesh archive"))
    monkeypatch.setattr(converter, "build_with_metadata", lambda *args: (
        fake_mesh, {"order": 2, "n_elements": 1, "n_points": 4, "boundaries": {"wall": 6.0}},
    ))

    receipt = converter.Save(source, out)
    assert opened == [f'open "{source.as_posix()}"']
    assert json.loads((tmp_path / "mesh.vol.json").read_text(encoding="utf-8")) == receipt
    assert receipt["n_elements"] == 1 and receipt["boundaries"] == {"wall": 6.0}
    provenance = receipt["provenance"]
    assert provenance == {
        "schema": "radia.cubit-vol.v1",
        "cub5_sha256": sha256(b"synthetic model").hexdigest(),
        "journal_commands_sha256": sha256(b"reset\nmesh volume 1").hexdigest(),
        "cubit_version": "2026.8",
        "platform": {"os": converter.platform.system(), "machine": converter.platform.machine()},
        "python_version": converter.platform.python_version(),
        "converter": {"version": "1.0", "git_sha": None},
        "fork": {"netgen-mesher-radia": "2.0", "ngsolve-radia": "2.0"},
        "options": {"order": 2, "refit": False, "periodic": None,
                    "kelvin_translation": None, "kelvin_match": None},
        "vol_sha256": sha256(b"mesh archive").hexdigest(),
    }
    with pytest.raises(FileExistsError):
        converter.Save(source, out)
    assert len(opened) == 1
