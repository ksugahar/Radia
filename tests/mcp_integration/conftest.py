"""Repository evidence contracts: no solver/native imports or shared installs."""

import hashlib
import json
from pathlib import Path
import shutil
import sys

import pytest

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "packages/radia-mcp/src"))


@pytest.fixture(autouse=True)
def selected_repository(monkeypatch):
    """Never inspect a different editable checkout through a user's environment."""
    monkeypatch.setenv("RADIA_REPO_ROOT", str(ROOT))


@pytest.fixture
def optuna_addon(tmp_path, monkeypatch):
    """A temporary add-on folder laid out like the installed radia-optuna .mltbx.

    It holds the pinned source MATLAB tree, the source LICENSE/NOTICE, a
    placeholder MEX (presence and hash only, never executed) with a matching
    receipt, upstream.json and add-on metadata. The pin's expected MEX hash is
    redirected to the placeholder for this test only; every other identity
    value is the real pin. Returns the add-on root.
    """
    from radia_mcp.matlab import optuna_evidence as evidence

    pin = evidence.PIN
    package = evidence.checked_source()
    root = tmp_path / "radia-optuna"
    shutil.copytree(package / pin["source"]["matlab_tree"], root)
    for name in ("LICENSE", "NOTICE"):
        shutil.copy2(package / name, root / name)
    mex = root / pin["addon"]["mex"]
    mex.write_bytes(b"presence-only placeholder for the pinned optuna_mex build\n")
    digest = hashlib.sha256(mex.read_bytes()).hexdigest()
    monkeypatch.setitem(pin["addon"], "mex_sha256", digest)
    (root / pin["addon"]["receipt"]).write_text(json.dumps({
        "schema": pin["addon"]["receipt_schema"], "source_sha": pin["source"]["sha"],
        "mex_sha256": digest, "build_route": pin["addon"]["build_route"]}), encoding="utf-8")
    (root / pin["addon"]["upstream_record"]).write_text(json.dumps({
        "optuna": pin["upstream"]["optuna"], "optuna_mcp": pin["upstream"]["optuna_mcp"]}),
        encoding="utf-8")
    core = root / pin["addon"]["addon_core"]
    core.parent.mkdir(parents=True, exist_ok=True)
    core.write_text(
        '<?xml version="1.0" encoding="UTF-8"?>\n<addonCore>\n  <label>radia-optuna</label>\n'
        f'  <version>{pin["addon"]["version"]}</version>\n'
        f'  <identifier>{pin["addon"]["identifier"]}</identifier>\n</addonCore>\n',
        encoding="utf-8")
    monkeypatch.setenv(evidence.ADDON_ENV, str(root))
    return root
