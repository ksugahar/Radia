"""Agreement evidence must include an executed test and may never accept a skip."""
import importlib.util
from pathlib import Path

import pytest

TOOLS = Path(__file__).resolve().parents[1] / "tools"


def test_agreement_cannot_pass_without_execution(tmp_path, monkeypatch):
    monkeypatch.syspath_prepend(str(TOOLS))
    spec = importlib.util.spec_from_file_location("prequalify", TOOLS / "prequalify_workstation_gpu.py")
    gate = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(gate)
    report = tmp_path / "report.xml"
    for cases in ("", "<testcase><skipped/></testcase>"):
        report.write_text(f"<testsuite>{cases}</testsuite>", encoding="utf-8")
        with pytest.raises(RuntimeError, match="must execute"):
            gate.require_test_passes(report)
    report.write_text("<testsuite><testcase/></testsuite>", encoding="utf-8")
    assert gate.require_test_passes(report) == 1

def test_workflow_accepts_only_main_pushes_or_manual_dispatch():
    import yaml

    workflow = yaml.load((TOOLS.parent / ".github/workflows/gpu-agreement.yml").read_text(encoding="utf-8"),
                         Loader=yaml.BaseLoader)
    assert workflow["on"] == {"push": {"branches": ["main"], "paths": ["**", "!**/*.md"]},
                              "workflow_dispatch": ""}
    assert workflow["permissions"] == {"contents": "read"}
    assert workflow["concurrency"] == {"group": "gpu-agreement", "cancel-in-progress": "false"}
    job, = workflow["jobs"].values()
    assert job["if"] == "github.ref == 'refs/heads/main'"
    assert job["runs-on"] == ["self-hosted", "Windows", "X64", "gpu-agreement"]
    checkout, gate, receipt = job["steps"]
    assert checkout["with"]["persist-credentials"] == "false"
    assert gate["run"] == "py -3.12 tools/prequalify_workstation_gpu.py --ci"
    assert receipt["with"]["path"].endswith("/artifact/result.json")
