"""Check mesh scripts without importing the mesher or checking out a license."""
import ast
import importlib.util
import os
import subprocess
import sys
from types import ModuleType

import pytest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RETIRED_NAMES = {
    "DEFAULT_CUBIT",
    "extract_curved_mesh",
    "extract_mesh_data",
    "export_netgen",
    "name_occ_faces",
    "set_cylinder_geominfo",
    "set_edge_geominfo",
    "set_face_geominfo",
}


def test_mesh_scripts_do_not_use_retired_api():
    candidates = subprocess.run(
        ["git", "grep", "-lzwE", "|".join(sorted(RETIRED_NAMES)), "--",
         ":(glob)validation_test/**/*.py", ":(glob)tools/**/*.py", ":(glob)docs/**/*.py"],
        cwd=ROOT,
        capture_output=True,
    )
    if candidates.returncode == 1:
        return
    candidates.check_returncode()
    violations = []
    for name in candidates.stdout.decode("utf-8").rstrip("\0").split("\0"):
        for node in ast.walk(ast.parse((ROOT / name).read_bytes(), filename=name)):
            if isinstance(node, ast.Attribute):
                symbol = node.attr
            elif isinstance(node, ast.Name):
                symbol = node.id
            elif isinstance(node, ast.alias):
                symbol = node.name
            else:
                continue
            if symbol in RETIRED_NAMES:
                violations.append(f"{name}:{node.lineno}: {symbol}")
    assert not violations, "\n".join(sorted(violations))

@pytest.mark.parametrize("failure", ["worker", "check-vol", "mesh contract", "backup", "publish", None])
def test_checked_export_preserves_previous_bundle(tmp_path, monkeypatch, failure):
    source = ROOT / "validation_test" / "mesh_export_staging.py"
    spec = importlib.util.spec_from_file_location("mesh_export_staging", source)
    staging = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(staging)

    vol = tmp_path / "model.vol"
    sidecar = tmp_path / "model.vol.json"
    report = tmp_path / "model.mesh.json"
    files = {vol: b"old mesh", sidecar: b"old CAD metadata", report: b"old report"}
    for path, content in files.items():
        path.write_bytes(content)

    def worker(journal, candidate, order):
        assert candidate.parent.parent == tmp_path
        candidate.write_bytes(b"new mesh")
        candidate.with_suffix(".vol.json").write_bytes(b"new CAD metadata")
        return {"status": "error" if failure == "worker" else "ok"}

    def check(candidate, **options):
        assert candidate.read_bytes() == b"new mesh"
        assert options["min_curve_order"] == 2
        return None, {"passed": failure != "check-vol", "warnings": ["invalid mesh"]}

    def validate(candidate):
        if failure == "mesh contract":
            raise RuntimeError("invalid mesh contract")

    checker = ModuleType("radia.vol_check")
    checker.LoadCheckedMesh = check
    monkeypatch.setitem(sys.modules, "radia.vol_check", checker)
    def no_hard_links(*args):
        raise OSError("hard links unavailable")

    monkeypatch.setattr(os, "link", no_hard_links)
    replace = os.replace

    def fail_sidecar(source, target):
        if failure == "backup" and source == sidecar:
            raise PermissionError("sidecar backup is locked")
        if failure == "publish" and target == sidecar and source.name == sidecar.name:
            raise PermissionError("sidecar publication failed")
        return replace(source, target)

    monkeypatch.setattr(os, "replace", fail_sidecar)

    if failure:
        with pytest.raises((RuntimeError, PermissionError)):
            staging.checked_export(worker, tmp_path / "model.jou", vol, 2, validate=validate)
        assert {path: path.read_bytes() for path in files} == files
    else:
        staging.checked_export(worker, tmp_path / "model.jou", vol, 2, validate=validate)
        assert vol.read_bytes() == b"new mesh"
        assert sidecar.read_bytes() == b"new CAD metadata"
    assert sorted(tmp_path.iterdir()) == sorted(files)
