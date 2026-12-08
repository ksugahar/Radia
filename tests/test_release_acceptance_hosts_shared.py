"""The gate that publishes and the tool that produces evidence name one role list.

Guards: exact-wheel release acceptance is the validation role only. The CPU
build host prepares release candidates and is neither an acceptance target nor
a release_quad runtime role (that runtime installs GPU extras). The promotion
verifier imports the shared list rather than carrying a private copy.
Assumes: tools/release_acceptance.py is the single owner of the list.
"""
from __future__ import annotations

import pytest

import importlib.util
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
TOOLS = ROOT / "tools"


def _load(name):
    if str(TOOLS) not in sys.path:
        sys.path.insert(0, str(TOOLS))
    spec = importlib.util.spec_from_file_location(name, TOOLS / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(module)
    return module


def test_the_shared_list_is_the_policy_list():
    shared = _load("release_acceptance")
    assert shared.RELEASE_ACCEPTANCE_HOSTS == ("validation",), shared.RELEASE_ACCEPTANCE_HOSTS
    assert shared.PUBLIC_RELEASE_ACCEPTANCE_ROLES == {"validation": "validation"}
    assert "100" not in shared.RELEASE_ACCEPTANCE_HOSTS, (
        "the CPU build host prepares candidates; it is not an acceptance target")


def test_release_quad_reaches_every_acceptance_role():
    """Acceptance roles are a subset of the runtime roles release_quad can address."""
    source = (TOOLS / "release_quad.py").read_text(encoding="utf-8")
    assert "from release_acceptance import RELEASE_ACCEPTANCE_HOSTS" in source
    quad = _load("release_quad")
    assert set(quad.RELEASE_ACCEPTANCE_HOSTS) <= set(quad.SOLVER_TARGETS), (
        quad.RELEASE_ACCEPTANCE_HOSTS, tuple(quad.SOLVER_TARGETS))
    assert tuple(quad.SOLVER_TARGETS) == ("validation",), tuple(quad.SOLVER_TARGETS)


def test_the_promotion_gate_has_no_private_host_list():
    """No literal host tuple in the verifier: it must import the shared one."""
    source = (TOOLS / "verify_radia_promotion.py").read_text(encoding="utf-8")
    assert "from release_acceptance import RELEASE_ACCEPTANCE_HOSTS" in source
    assert "for host in RELEASE_ACCEPTANCE_HOSTS" in source
    # And it reports every missing host rather than stopping at the first.
    assert "Acceptance evidence missing for" in source


def test_retired_host_has_no_release_route():
    quad = _load("release_quad")
    for name in ("SSH_MDX1", "SSH_MDX2", "SSH_100", "_deploy_mdx", "_deploy_100",
                 "cmd_phase8e", "cmd_temp_shadows", "SIMULINK_TARGETS"):
        assert not hasattr(quad, name), name


def test_release_all_is_read_only_candidate_verification(monkeypatch):
    quad = _load("release_quad")
    args = object()
    calls = []

    def forbidden(*args):
        pytest.fail("candidate handoff attempted a deployment")

    monkeypatch.setattr(quad, "cmd_phase8", forbidden)
    monkeypatch.setattr(quad, "cmd_phase9", forbidden)
    monkeypatch.setattr(quad, "cmd_done", lambda received: calls.append(received) or 4)
    assert quad.cmd_all(args) == 4
    assert calls == [args]


@pytest.mark.parametrize("defect", [None, "source", "role", "artifact", "acceptance", "ci",
                                    "extra-matlab", "linux-parity", "cpu-only"])
def test_candidate_handoff_binds_required_receipts_to_exact_artifacts(tmp_path, monkeypatch, defect):
    from argparse import Namespace
    import hashlib
    import json

    quad = _load("release_quad")
    source = "a" * 40

    def evidence(name):
        path = tmp_path / name
        path.write_bytes(name.encode("ascii"))
        return {"path": name, "sha256": hashlib.sha256(path.read_bytes()).hexdigest()}

    receipts = {}
    for name, (build_role, validation_role) in quad.RELEASE_LANES.items():
        artifact = evidence(name + ".whl")
        receipts[name] = {
            "build": {"role": build_role, "source_sha": source, "evidence": evidence(name + ".build"),
                      "artifacts": [artifact]},
            "validation": {"role": validation_role, "source_sha": source, "passed": True,
                           "evidence": evidence(name + ".validation"),
                           "checks": {check: evidence(f"{name}.{check}")
                                      for check in quad.REQUIRED_VALIDATION_CHECKS.get(name, ())},
                           "artifact_sha256": {artifact["path"]: artifact["sha256"]}},
        }
    data = {"schema": 1, "source_sha": source, "lanes": receipts,
            "native_ci": {"source_sha": source, "passed": True, "evidence": evidence("ci.json")}}
    if defect == "source":
        receipts["cpu"]["validation"]["source_sha"] = "b" * 40
    elif defect == "extra-matlab":
        receipts["matlab"] = receipts["cpu"]
    elif defect == "role":
        receipts["cpu"]["build"]["role"] = "cpu-build"
    elif defect == "artifact":
        (tmp_path / "linux-python-gpu.whl").write_bytes(b"changed")
    elif defect == "acceptance":
        del receipts["cpu"]
    elif defect == "cpu-only":
        del receipts["linux-python-gpu"]
    elif defect == "ci":
        data["native_ci"]["passed"] = False

    required = {
        "linux-parity": ("linux-python-gpu", "cpu_gpu_parity"),
    }
    if defect in required:
        lane, check = required[defect]
        del receipts[lane]["validation"]["checks"][check]

    manifest = tmp_path / "manifest.json"
    manifest.write_text(json.dumps(data), encoding="utf-8")
    monkeypatch.setattr(quad, "_verify_local_release_source",
                        lambda path, sha: 0 if path == str(tmp_path.resolve()) and sha == source else 4)
    summary = tmp_path / "release-lanes.json"
    args = Namespace(source_sha=source, manifest=manifest, release_source=tmp_path, public_summary=summary)
    assert quad.cmd_done(args) == (0 if defect in (None, "cpu-only") else 4)
    if defect in (None, "cpu-only"):
        written = json.loads(summary.read_text(encoding="utf-8"))
        lanes = quad._release_acceptance.verify_lane_summary(written, source)
        assert set(lanes) == set(receipts)
        assert "evidence" not in summary.read_text(encoding="utf-8")


@pytest.mark.parametrize("defect", [None, "manifest", "source", "binary", "missing"])
def test_cubit_release_handoff_verifies_before_staging(tmp_path, monkeypatch, defect):
    import json

    tool = _load("cubit_converter_release")
    sha = "a" * 40
    name = "cubit_to_netgen.cp312-win_amd64.pyd"
    binary = b"mock converter bytes"
    record = {
        "schema": tool.SCHEMA, "source_sha": "b" * 40 if defect == "source" else sha,
        "cubit_sdk_version": "2026.8", "cubit_sdk_config_sha256": "d" * 64,
        "artifact": name, "artifact_sha256": tool.digest(binary),
        "headless_test_sha256": "e" * 64,
    }
    manifest = json.dumps(record).encode()
    url = "https://example.invalid/inputs/cubit-converter.json"
    monkeypatch.setattr(tool, "source_identity", lambda: sha)
    monkeypatch.setattr(tool, "fetch",
                        lambda location, limit: manifest if location == url else
                        (b"changed" if defect == "binary" else binary))
    manifest_hash = {"manifest": "0" * 64, "missing": ""}.get(defect, tool.digest(manifest))
    if defect:
        with pytest.raises(ValueError):
            tool.stage(sha, url, manifest_hash, tmp_path)
        assert not list(tmp_path.iterdir())
    else:
        tool.stage(sha, url, manifest_hash, tmp_path)
        assert (tmp_path / name).read_bytes() == binary
