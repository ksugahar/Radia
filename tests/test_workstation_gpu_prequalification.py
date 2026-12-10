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
