"""Agreement evidence must include an executed test and may never accept a skip."""
import importlib.util
import hashlib
import json
import sys
from types import SimpleNamespace
from zipfile import ZipFile
from pathlib import Path

import pytest

TOOLS = Path(__file__).resolve().parents[1] / "tools"
spec = importlib.util.spec_from_file_location("gpu_impact", TOOLS / "ams_ci_impact.py")
impact = importlib.util.module_from_spec(spec)
spec.loader.exec_module(impact)


@pytest.fixture
def gate_module(monkeypatch):
    monkeypatch.syspath_prepend(str(TOOLS))
    spec = importlib.util.spec_from_file_location("prequalify", TOOLS / "prequalify_workstation_gpu.py")
    gate = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(gate)
    return gate


def test_agreement_cannot_pass_without_execution(tmp_path, gate_module):
    gate = gate_module
    report = tmp_path / "report.xml"
    for cases in ("", "<testcase><skipped/></testcase>"):
        report.write_text(f"<testsuite>{cases}</testsuite>", encoding="utf-8")
        with pytest.raises(RuntimeError, match="must execute"):
            gate.require_test_passes(report)
    report.write_text("<testsuite><testcase/></testsuite>", encoding="utf-8")
    assert gate.require_test_passes(report) == 1


def test_agreement_requires_the_exact_planned_nodes(tmp_path, gate_module):
    report = tmp_path / "report.xml"
    planned = ["tests/test_gpu.py::test_solve[aca]", "tests/test_gpu.py::test_field"]
    solve = '<testcase file="tests/test_gpu.py" name="test_solve[aca]"/>'
    field = r'<testcase file="tests\test_gpu.py" name="test_field"/>'
    for cases in (solve, solve + solve, solve + field.replace("test_field", "test_other")):
        report.write_text(f"<testsuite>{cases}</testsuite>", encoding="utf-8")
        with pytest.raises(RuntimeError, match="Agreement nodes differ"):
            gate_module.require_test_passes(report, planned)
    report.write_text(f"<testsuite>{field}{solve}</testsuite>", encoding="utf-8")
    assert gate_module.require_test_passes(report, planned) == 2


def test_workflow_accepts_only_main_pushes_or_manual_dispatch():
    import yaml

    workflow = yaml.load((TOOLS.parent / ".github/workflows/gpu-agreement.yml").read_text(encoding="utf-8"),
                         Loader=yaml.BaseLoader)
    events = impact.manifest()["lanes"]["gpu-agreement"]["events"]
    assert events["push"]["branches"] == ["main"]
    assert events["workflow_dispatch"] == {}
    assert workflow["on"] == {"push": events["push"], "workflow_dispatch": ""}
    assert workflow["permissions"] == {"contents": "read"}
    assert workflow["concurrency"] == {"group": "gpu-agreement", "cancel-in-progress": "false"}
    job, = workflow["jobs"].values()
    assert job["if"] == "github.ref == 'refs/heads/main'"
    assert job["runs-on"] == ["self-hosted", "Windows", "X64", "gpu-agreement"]
    checkout, gate, release, receipt = job["steps"]
    assert checkout["with"]["persist-credentials"] == "false"
    assert gate["run"] == "py -3.12 tools/prequalify_workstation_gpu.py --ci"
    # A cancelled run may free only a slot of its own whose process has ended.
    assert release["if"] == "cancelled()"
    assert "-ne 'GPU agreement CI'" in release["run"] and "Get-Process -Id $holder.pid" in release["run"]
    assert receipt["with"]["path"].endswith("/artifact/")


@pytest.mark.parametrize(("change", "required"), [
    ("M\0src/core/radentry.cpp\0", False),
    ("M\0docs/gpu.md\0", False),
    ("M\0src/lib/rad_nanobind_array.h\0", True),
    ("M\0src/ext/ams/include/ams/preconditioners/compact_ams.hpp\0", True),
    ("M\0kernel.cu\0", True),
    ("M\0nested/kernel.cuh\0", True),
    ("M\0packages/radia-gpu/native/hdiv/CMakeLists.txt\0", True),
    ("M\0packages/radia-gpu/src/radia_gpu/_cuda_runtime_windows.py\0", True),
    ("M\0tests/test_hdiv_gpu_linear_material.py\0", True),
    ("R100\0packages/radia-gpu/native/binding.cpp\0archive/binding.cpp\0", True),
])
def test_gpu_agreement_push_selection(change, required):
    event = {"before": "base", "ref": "refs/heads/main"}
    selected, _ = impact.gpu_required_for_event(
        "push", event, lambda *_: change, impact.manifest(),
    )
    assert selected is required

def test_cpu_build_failure_skips_all_cuda_and_exports_diagnostic(tmp_path, monkeypatch, gate_module):
    gate = gate_module
    work = tmp_path / "result"
    source = "a" * 40
    calls = []
    replies = [
        (0, source), (0, ""), (0, "nvcc"), (0, "msvc"),
        (0, "Quadro RTX 5000, 582.78, 7.5"), (0, "fork verified"),
        (1, r"Q:\Example\Runner Account\source\file.cpp(42): fatal error: target missing"),
    ]

    class Process:
        def __init__(self, command, **kwargs):
            calls.append(command)
            self.returncode, self.output = replies[len(calls) - 1]

        def __enter__(self):
            return self

        def __exit__(self, *args):
            pass

        def communicate(self, **kwargs):
            return self.output, None

    monkeypatch.setattr(gate.subprocess, "Popen", Process)
    monkeypatch.setattr(gate, "bound_windows_job", lambda: {})
    monkeypatch.setattr(gate.metadata, "distributions", lambda: ())
    monkeypatch.setattr(sys, "platform", "win32")
    monkeypatch.setattr(sys, "base_prefix", "other")
    admission = tmp_path / "admission.json"
    admission.write_text("{}", encoding="utf-8")
    monkeypatch.setattr(sys, "argv", [
        "gate", "--matlab-root", str(tmp_path), "--host-compiler", str(tmp_path / "cl"),
        "--admission", str(admission), "--admission-sha256", hashlib.sha256(admission.read_bytes()).hexdigest(),
        "--output", str(work), "--gpu-lock", str(tmp_path / "lock"),
        "--component", "_hdiv_cuda", "--cpu-test", "tests/test_gpu_sparse_entry.py",
    ])
    assert gate.main() == 1
    assert len(calls) == len(replies) and calls[-1][0] == "pwsh"
    gate.export_ci_artifact(tmp_path, work, source)
    artifact = tmp_path / "artifact"
    receipt = json.loads((artifact / "result.json").read_text(encoding="utf-8"))
    assert receipt["source_sha"] == source
    assert receipt["steps"]["cpu_build"]["status"] == "failed"
    for name in ("cpu_tests", "cuda_75", "cuda_80", "cuda_100", "gpu_agreement"):
        assert receipt["steps"][name] == {"status": "not_run", "reason": "CPU build failed"}
    log = (artifact / "logs/cpu_build.log").read_text(encoding="utf-8")
    assert "[path](42): fatal error: target missing" in log
    assert "Runner Account" not in log


def test_compiler_diagnostics_export_beside_receipt(tmp_path, gate_module):
    work = tmp_path / "result"
    build = work / "cuda-100"
    build.mkdir(parents=True)
    (build / "compile.log").write_text("compiler diagnostic", encoding="utf-8")
    (build / "private-build.json").write_text("private", encoding="utf-8")
    gate_module.export_ci_artifact(tmp_path, work, "a" * 40)
    logs = tmp_path / "artifact/logs"
    assert (logs / "cuda-100/compile.log").read_text(encoding="utf-8") == "compiler diagnostic"
    assert not (logs / "cuda-100/private-build.json").exists()

def test_agreement_measurements_reach_upload_receipt(tmp_path, gate_module):
    from xml.etree import ElementTree as ET

    work = tmp_path / "result"
    work.mkdir()
    report = work / "agreement.xml"
    root = ET.Element("testsuite")
    properties = ET.SubElement(ET.SubElement(root, "testcase"), "properties")
    comparisons = [
        {"quantity": "solution", "relative": 1e-12, "limit": 1e-8},
        {"quantity": "residual", "relative": 1e-13, "limit": 1e-11},
    ]
    ET.SubElement(properties, "property", name="agreement_comparisons", value=json.dumps(comparisons))
    ET.ElementTree(root).write(report)
    details = gate_module.agreement_comparisons(report)
    (work / "result.json").write_text(json.dumps({"steps": {
        "gpu_agreement": {"status": "passed", "details": details},
    }}), encoding="utf-8")
    gate_module.export_ci_artifact(tmp_path, work, "a" * 40)
    artifact = json.loads((tmp_path / "artifact/result.json").read_text(encoding="utf-8"))
    assert artifact["steps"]["gpu_agreement"] == {
        "status": "passed", "comparisons": comparisons, "worst_relative_difference": comparisons[0],
    }

@pytest.mark.parametrize("stale_member", ["binary", "receipt"])
@pytest.mark.parametrize("abi_tagged", [False, True])
def test_install_replaces_same_version_payload(tmp_path, gate_module, monkeypatch, stale_member, abi_tagged):
    """Guards: same-version native files and receipts must match the new wheel."""
    gate = gate_module
    wheel = tmp_path / "radia-1.0.whl"
    suffix = gate.sysconfig.get_config_var("EXT_SUFFIX") if abi_tagged else ".pyd"
    binary = Path("radia") / ("_radia_pybind" + suffix)
    receipt = binary.with_name(binary.name + ".build.json")
    payload = {binary: b"native", receipt: b"provenance"}
    site = tmp_path / "site-packages"
    (site / "radia").mkdir(parents=True)
    with ZipFile(wheel, "w") as archive:
        for path, contents in payload.items():
            archive.writestr(path.as_posix(), contents)
            (site / path).write_bytes(contents)
    stale = binary if stale_member == "binary" else receipt
    (site / stale).write_bytes(b"stale")
    installed = SimpleNamespace(files=payload, locate_file=lambda name: site / name)
    monkeypatch.setattr(gate.metadata, "distribution", lambda name: installed)

    def pip(*command):
        if "--force-reinstall" in command:
            for path, contents in payload.items():
                (site / path).write_bytes(contents)

    with pytest.raises(RuntimeError, match=f"{stale.name} differs"):
        gate.install_verified_wheel(lambda *args: None, wheel, "radia", "radia",
                                    ("_radia_pybind",), {}, "cpu")
    result = {}
    assert gate.install_verified_wheel(pip, wheel, "radia", "radia",
                                       ("_radia_pybind",), result, "cpu") == site / "radia"
    assert result["installed_cpu_sha256"] == {
        path.as_posix(): gate.hashlib.sha256(contents).hexdigest()
        for path, contents in payload.items()
    }
