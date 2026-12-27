"""CPU natives cross from the CPU build job to the Windows GPU job only as recorded.

Guards: the Windows GPU wheel job stages exactly the file set the CPU build job
recorded, byte for byte, with a clean core receipt for the same commit, and
never accepts CUDA modules, private build records or unlisted files.
Assumes: tools/ci_cpu_natives.py is the only handoff used by build-test.yml.
"""
from __future__ import annotations

import hashlib
import importlib.util
import json
from pathlib import Path

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[1]
SHA = "a" * 40


def _tool():
    spec = importlib.util.spec_from_file_location("ci_cpu_natives", ROOT / "tools/ci_cpu_natives.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def _build_tree(root: Path, sha=SHA, dirty=False):
    root.mkdir()
    core = root / "_radia_pybind.pyd"
    core.write_bytes(b"core")
    (root / "_radia_pybind.pyd.build.json").write_text(json.dumps({
        "source_commit": sha, "source_dirty": dirty,
        "binary_sha256": hashlib.sha256(b"core").hexdigest()}), encoding="utf-8")
    (root / "radia_motor_rom.dll").write_bytes(b"rom")
    (root / "peec_matrices.pyd").write_bytes(b"peec")
    (root / "_radia_pybind.locked-old.pyd").write_bytes(b"old")
    (root / "__init__.py").write_text("", encoding="utf-8")
    return root


def _recorded(tmp_path):
    tool = _tool()
    out = tmp_path / "artifact"
    tool.record(_build_tree(tmp_path / "src"), out, SHA)
    dest = tmp_path / "dest"
    dest.mkdir()
    return tool, out, dest


def test_record_then_stage_copies_exactly_the_listed_files(tmp_path):
    tool, out, dest = _recorded(tmp_path)
    names = {e["name"] for e in json.loads((out / tool.MANIFEST).read_text())["files"]}
    assert names == {"_radia_pybind.pyd", "_radia_pybind.pyd.build.json",
                     "radia_motor_rom.dll", "peec_matrices.pyd"}, names
    tool.stage(out, dest, SHA, tmp_path / "evidence.json")
    assert {p.name for p in dest.iterdir()} == names
    assert (dest / "peec_matrices.pyd").read_bytes() == b"peec"


@pytest.mark.parametrize("defect", ["unlisted", "missing", "bytes", "sha", "cuda", "private", "dest"])
def test_stage_rejects_any_deviation_from_the_record(tmp_path, defect):
    tool, out, dest = _recorded(tmp_path)
    sha = SHA
    if defect == "unlisted":
        (out / "extra.dll").write_bytes(b"x")
    elif defect == "missing":
        (out / "peec_matrices.pyd").unlink()
    elif defect == "bytes":
        (out / "peec_matrices.pyd").write_bytes(b"PEEC")
    elif defect == "sha":
        sha = "b" * 40
    elif defect == "cuda":
        (out / "_radia_hdiv_cuda.pyd").write_bytes(b"gpu")
        manifest = json.loads((out / tool.MANIFEST).read_text())
        manifest["files"].append({"name": "_radia_hdiv_cuda.pyd", "bytes": 3,
                                  "sha256": hashlib.sha256(b"gpu").hexdigest()})
        (out / tool.MANIFEST).write_text(json.dumps(manifest))
    elif defect == "private":
        (out / "x.pyd.private-build.json").write_text("{}")
    elif defect == "dest":
        (dest / "_radia_pybind.pyd").write_bytes(b"stale")
    with pytest.raises(ValueError):
        tool.stage(out, dest, sha, tmp_path / "evidence.json")


@pytest.mark.parametrize("defect", ["dirty", "other-commit", "no-rom"])
def test_record_requires_a_clean_core_receipt_and_required_members(tmp_path, defect):
    tool = _tool()
    src = _build_tree(tmp_path / "src", sha="c" * 40 if defect == "other-commit" else SHA,
                      dirty=defect == "dirty")
    if defect == "no-rom":
        (src / "radia_motor_rom.dll").unlink()
    with pytest.raises(ValueError):
        tool.record(src, tmp_path / "artifact", SHA)


def test_native_release_uses_the_recorded_handoff_on_both_sides():
    jobs = yaml.safe_load((ROOT / ".github/workflows/build-test.yml").read_text(encoding="utf-8"))["jobs"]
    cpu = "\n".join(step.get("run", "") for step in jobs["build-test"]["steps"])
    assert set(jobs) == {"build-test", "release-tests", "release-results"}
    assert jobs["release-results"]["needs"] == ["build-test", "release-tests"]
    assert "ci_cpu_natives.py record" in cpu
    upload = next(step for step in jobs["build-test"]["steps"]
                  if step.get("with", {}).get("name") == "radia-cpu-pyd")
    assert upload["with"]["path"] == "${{ env.RADIA_CPU_NATIVES_DIR }}"


@pytest.mark.parametrize("mutation", [None, "repeated-part", "lost-module", "duplicate-module", "wheel",
                                      "run", "later-attempt", "missing-part"])
def test_windows_release_part_evidence(tmp_path, mutation, monkeypatch):
    import xml.etree.ElementTree as ET

    monkeypatch.syspath_prepend(str(ROOT / "tools"))
    from verify_hosted_cpu_promotion import PARTS, REPORTS, combine_release_results, write_json

    identity = {"source_sha": "a" * 40, "wheel_sha256": "b" * 64,
                "run_id": "123", "run_attempt": "2"}
    inputs = tmp_path / "inputs"
    inventory = inputs / "windows-release-build-evidence" / "release-inventory"
    inventory.mkdir(parents=True)
    expected = {profile: [] for profile in REPORTS}
    for part, profiles in PARTS.items():
        if mutation == "missing-part" and part == "native-field":
            continue
        folder = inputs / f"windows-release-part-{part}"
        folder.mkdir()
        receipt = {**identity, "part": part}
        if mutation == "wheel" and part == "numerics-a":
            receipt["wheel_sha256"] = "c" * 64
        elif part == "numerics-a":
            receipt.update({"repeated-part": {"run_attempt": "1"}, "run": {"run_id": "124"},
                            "later-attempt": {"run_attempt": "3"}}.get(mutation, {}))
        write_json(folder / "part.json", receipt)
        write_json(folder / "suite-wheel-contents.json",
                   {**identity, "runtime_qualified": True})
        for profile in profiles:
            name = "test_" + part.replace("-", "_")
            expected[profile].append((name, "test_case"))
            report = folder / REPORTS[profile]
            report.parent.mkdir(exist_ok=True)
            root = ET.Element("testsuites")
            suite = ET.SubElement(root, "testsuite", tests="1", failures="0", errors="0",
                                  skipped="0", time="0")
            if part == "numerics-a" and mutation == "duplicate-module":
                name = "test_numerics_b"
            ET.SubElement(suite, "testcase", classname=name, name="test_case")
            if part == "numerics-a":
                expected[profile].append(("test_another_module", "test_case"))
                if mutation != "lost-module":
                    ET.SubElement(suite, "testcase", classname="test_another_module", name="test_case")
                    suite.set("tests", "2")
            ET.ElementTree(root).write(report)
    for profile, cases in expected.items():
        write_json(inventory / f"{profile}-expected.json", cases)
    output = tmp_path / "combined"
    if mutation not in {None, "repeated-part"}:
        with pytest.raises((RuntimeError, ValueError), match={
            "run": "identity mismatch",
            "later-attempt": "identity mismatch",
            "lost-module": "missing .*test_another_module",
            "duplicate-module": "unexpected/repeated",
            "wheel": "identity mismatch",
            "missing-part": "Missing Windows release part",
        }[mutation]):
            combine_release_results(inputs, output, identity, False)
    else:
        combine_release_results(inputs, output, identity, False)
        assert len(list(ET.parse(output / "solver-numerics.xml").iter("testcase"))) == 3
        assert json.loads((output / "windows-release-parts.json").read_bytes()) == {
            **identity, "parts": list(PARTS)}
