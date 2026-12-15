"""Guards: the CUDA MEX route has no CI execution while host assignment is paused.
Assumes: Simulink Python contracts still run on hosted Windows.
"""
from pathlib import Path

import yaml

WORKFLOWS = Path(__file__).resolve().parents[3] / ".github" / "workflows"


def test_cuda_mex_ci_has_no_assigned_gpu_host():
    workflow = yaml.safe_load((WORKFLOWS / "radia-simulink.yml").read_text(encoding="utf-8"))
    jobs = workflow["jobs"]
    assert jobs["python-contracts"]["runs-on"] == "windows-2022"
    assert set(jobs) == {"ci-impact", "python-contracts"}, list(jobs)


def test_toolbox_publication_remains_paused():
    workflow = yaml.safe_load((WORKFLOWS / "radia-simulink-release.yml").read_text(encoding="utf-8"))
    jobs = workflow["jobs"]
    assert jobs["qualify"]["if"] == "${{ false }}"
    assert jobs["publish"]["if"] == "${{ false }}"
    assert workflow["permissions"] == {"contents": "read"}
