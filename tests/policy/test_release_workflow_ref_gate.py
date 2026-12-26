"""Guards: release jobs cannot publish unapproved or substituted artifacts.

Assumes: GitHub enforces the configured environment approval; remote tag and
PyPI availability are independent services, replaced only in offline contracts.
"""
from pathlib import Path

import pytest


ROOT=Path(__file__).resolve().parents[2]
RELEASE_WORKFLOWS=(
    ROOT/".github"/"workflows"/"release.yml",
)
PACKAGE_CI_CONTEXTS=(
    (
        ROOT/".github"/"workflows"/"build-test.yml",
        "radia.ci-release-context.v1",
        "ci-release-context",
    ),
)


def test_pypi_distributions_have_independent_ci_boundaries():
    workflows={
        "Radia": ROOT/".github"/"workflows"/"radia.yml",
        "Radia Native Release": ROOT/".github"/"workflows"/"build-test.yml",
        "radia-mcp": ROOT/".github"/"workflows"/"radia-mcp-matrix.yml",
    }
    texts={name: path.read_text(encoding="utf-8")
           for name, path in workflows.items()}
    for name, text in texts.items():
        assert f"name: {name}" in text

    fast=texts["Radia"]
    native=texts["Radia Native Release"]
    assert "workflow_dispatch:" in fast
    import yaml
    labels = yaml.safe_load(fast)['jobs']['fast-contracts']['runs-on']
    assert labels == 'windows-2022'
    assert "Build with MSVC" not in fast
    assert "compileall -q src/radia" in fast
    assert "compileall -q src/radia packages/radia-mcp/src" not in fast
    assert "workflow_dispatch:" in native
    assert set(yaml.load(native, Loader=yaml.BaseLoader)["on"]) == {"workflow_dispatch"}
    assert "radia-mcp-wheel" not in native
    assert "optuna-matlab" not in native
    assert "tools/run_test_tier.py --profile native-smoke" in native
    assert '-m pip install "setuptools>=77" build wheel pytest' in native
    assert 'build wheel pytest mcp' not in native
    assert 'packages\\radia-mcp\\src' not in native
    assert 'packages\\radia-simulink\\src' not in native
    assert "'tests/'" not in native
    assert "pytest-rerunfailures" not in native
    assert "--reruns" not in native

    policy=(ROOT/".github"/"workflows"/"policy-lint.yml").read_text(
        encoding="utf-8")
    assert "packages/radia-mcp/tools/policy_lint.py" not in policy
    assert "packages/radia-mcp/tools/policy_lint.py" in texts["radia-mcp"]

    assert set(yaml.load(texts["radia-mcp"], Loader=yaml.BaseLoader)["on"]) == {"workflow_dispatch"}


def test_ci_records_exact_ref_context_before_release():
    for path, schema, artifact in PACKAGE_CI_CONTEXTS:
        workflow=path.read_text(encoding="utf-8")
        assert schema in workflow
        assert "GITHUB_REF_TYPE" in workflow
        assert "GITHUB_SHA" in workflow
        assert "GITHUB_RUN_ID" in workflow
        assert f"name: {artifact}" in workflow
        assert "GIT_TERMINAL_PROMPT = '0'" in workflow
        assert "git -c credential.helper= ls-remote" in workflow


def test_pypi_release_requires_a_tag_and_two_successful_producer_runs():
    workflow = RELEASE_WORKFLOWS[0].read_text(encoding="utf-8")
    publish = workflow[workflow.index("  publish-pypi:"):]
    assert "needs: verify-promotion" in publish
    assert "!inputs.dry_run" in publish
    assert "github.ref_type == 'tag'" in publish
    assert "needs.verify-promotion.result == 'success'" in publish
    assert "run-id: ${{ inputs.windows_run_id }}" in publish
    assert "run-id: ${{ inputs.linux_run_id }}" in publish
    assert "--hosted-cpu --stage --verify-native" in publish


def test_radia_mcp_publishes_only_from_its_successful_tag_ci():
    workflow = (ROOT / ".github" / "workflows" / "radia-mcp-matrix.yml").read_text(
        encoding="utf-8"
    )
    assert "workflow_run:" not in workflow
    assert "release-radia-mcp.yml" not in workflow
    assert "radia-mcp-ci-release-context" not in workflow
    import yaml

    jobs = yaml.load(workflow, Loader=yaml.BaseLoader)["jobs"]
    for name in ("release-evidence", "publish"):
        condition = jobs[name]["if"]
        assert "github.event_name == 'workflow_dispatch'" in condition
        assert "startsWith(github.ref, 'refs/tags/')" in condition
        assert "github.ref_type == 'tag'" in condition
        assert "startsWith(github.ref_name, 'radia-mcp-v')" in condition
    assert jobs["publish"]["environment"] == "pypi"
    assert "needs: [ci-impact, scope, selftest, minimum-sdk, release-evidence]" in workflow
    assert "Require a successful full audit on the tagged commit" in workflow
    assert "head_sha=${GITHUB_SHA}&event=workflow_dispatch&status=success" in workflow
    assert "full audit evidence found for ${GITHUB_SHA}" in workflow
    assert "github.ref_type == 'tag'" in workflow
    assert "startsWith(github.ref_name, 'radia-mcp-v')" in workflow
    assert "Download wheel built by this tag CI" in workflow
    assert "${GITHUB_REF_NAME#radia-mcp-v}" in workflow
    assert "pypa/gh-action-pypi-publish@release/v1" in workflow


def test_native_assets_use_accepted_tag_artifact_after_promotion():
    workflow = RELEASE_WORKFLOWS[0].read_text(encoding="utf-8")
    upload = workflow.split("  upload-binaries:", 1)[1].split("  verify-promotion:", 1)[0]
    assert "needs: [verify-promotion, publish-pypi]" in upload
    assert "needs.publish-pypi.result == 'success'" in upload
    assert "environment: pypi" not in upload
    assert "needs.verify-promotion.result == 'success'" in upload
    assert "name: radia-cpu-pyd" in upload
    assert "--stage --verify-native" in upload
    assert "head_branch" not in upload


def test_radia_publication_graph_has_one_approval_and_no_failure_bypass():
    import yaml
    workflow = yaml.safe_load(RELEASE_WORKFLOWS[0].read_text(encoding="utf-8"))
    assert set(workflow.get("on", workflow.get(True))) == {"workflow_dispatch"}
    jobs = workflow["jobs"]
    assert set(jobs) == {"verify-promotion", "publish-pypi", "upload-binaries"}
    assert jobs["publish-pypi"]["environment"] == "pypi"
    assert "environment" not in jobs["verify-promotion"] and "environment" not in jobs["upload-binaries"]
    assert jobs["upload-binaries"]["needs"] == ["verify-promotion", "publish-pypi"]
    for name, job in jobs.items():
        condition = job["if"]
        assert "github.ref_type == 'tag'" in condition
        assert "always(" not in condition
        if name != "verify-promotion":
            assert "!inputs.dry_run" in condition and "||" not in condition
        else:
            assert "inputs.dry_run && github.ref == 'refs/heads/main'" in condition
            assert not any("upload" in step.get("uses", "") for step in job["steps"])
        assert not job.get("continue-on-error")
        for step in job["steps"]:
            assert not step.get("continue-on-error")
            if step.get("uses", "").startswith("actions/checkout"):
                assert step["with"] == {"ref": "${{ github.sha }}", "persist-credentials": False}
        if name != "verify-promotion":
            audit = next(i for i,s in enumerate(job["steps"]) if "--stage --verify-native" in s.get("run", ""))
            write = next(i for i,s in enumerate(job["steps"]) if s.get("uses", "").startswith("pypa/") or "upload_release_asset.py" in s.get("run", ""))
            assert audit < write


def test_radia_publisher_fails_existing_and_uses_env_for_shell_inputs():
    import re
    import yaml
    jobs = yaml.safe_load(RELEASE_WORKFLOWS[0].read_text(encoding="utf-8"))["jobs"]
    publish = jobs["publish-pypi"]
    assert publish["permissions"] == {"actions": "read", "contents": "read", "id-token": "write"}
    upload = next(s for s in publish["steps"] if s.get("uses", "").startswith("pypa/gh-action-pypi-publish"))
    assert upload.get("with", {}).get("skip-existing", False) is False
    for job in jobs.values():
        for step in job["steps"]:
            assert not re.search(r"\$\{\{\s*inputs(?:\.|\[)", step.get("run", "")), step.get("name", step)
    native_upload = next(s for s in jobs["upload-binaries"]["steps"] if "upload_release_asset.py" in s.get("run", ""))["run"]
    # This shell step must itself fail on no files, even if the upstream
    # validator is accidentally weakened; never turn empty publication green.
    assert 'test "${#files[@]}" -gt 0' in native_upload
    assert not re.search(r"exit\s+0", native_upload)


def test_hosted_promotion_dry_run_verifies_both_receipts_without_staging(tmp_path, monkeypatch):
    import hashlib
    import json
    import sys
    from zipfile import ZipFile

    monkeypatch.syspath_prepend(str(ROOT / "tools"))
    import verify_hosted_cpu_promotion as gate

    source = "a" * 40
    cases = {"induction_heating/example"}
    monkeypatch.setattr(gate, "adopted_records", lambda: dict.fromkeys(cases))
    monkeypatch.chdir(tmp_path)
    (tmp_path / "pyproject.toml").write_text('[project]\nversion = "5.5.1"\n', encoding="utf-8")
    runs = {}
    for number, (lane, (workflow, _, _, _)) in enumerate(gate.LANES.items(), 1):
        runs[workflow] = number
        wheel_dir = tmp_path / "candidate" / "dist" / lane
        wheel_dir.mkdir(parents=True)
        tag = "win_amd64" if lane == "windows" else "manylinux_2_28_x86_64"
        wheel = wheel_dir / f"radia-5.5.1-cp312-cp312-{tag}.whl"
        with ZipFile(wheel, "w") as archive:
            archive.writestr("radia-5.5.1.dist-info/METADATA", "Name: radia\nVersion: 5.5.1\n")
            archive.writestr("radia/__init__.py", "# fixture")
            if lane == "windows":
                from python_gpu_payload import MODULES
                archive.writestr("radia/_gpu/__init__.py", "# fixture")
                for module in MODULES:
                    name = f"{module}.cp312-win_amd64.pyd"
                    data = module.encode()
                    archive.writestr(f"radia/_gpu/{name}", data)
                    archive.writestr(f"radia/_gpu/{name}.build.json", json.dumps({
                        "schema": "radia.native-build-provenance.v1",
                        "source_commit": source, "source_dirty": False,
                        "binary_name": name, "binary_sha256": hashlib.sha256(data).hexdigest(),
                        "architectures": ["75"], "ptx_architectures": ["75"],
                        "fault_injection": False, "device_fault_injection": False,
                        "lifecycle_diagnostic": False,
                        "source_hashes": {"kernel.cu": "b" * 64},
                        "nanobind_header_hashes": {"nanobind/header.h": "c" * 64},
                    }))
        sha = hashlib.sha256(wheel.read_bytes()).hexdigest()
        evidence = tmp_path / "candidate" / "evidence" / lane
        evidence.mkdir(parents=True)
        (evidence / "cpu-wheel-contents.json").write_text(json.dumps({
            "cuda_free": lane == "linux", "runtime_qualified": True, "wheel_sha256": sha,
        }), encoding="utf-8")
        (evidence / "adopted-cases.json").write_text(json.dumps({
            "schema": "radia.adopted-cpu-wheel.v1", "passed": True, "wheel": wheel.name,
            "sha256": sha, "source_sha": source, "run_id": str(number), "run_attempt": "1",
            "cases": {case: {"status": "passed"} for case in cases},
            "counts": {"passed": len(cases), "failed": 0, "blocked": 0},
        }), encoding="utf-8")
        monkeypatch.setenv(f"{lane.upper()}_RUN_ID", str(number))
        monkeypatch.setenv(f"{lane.upper()}_WHEEL_SHA256", sha)

    class FixtureAPI:
        mixed_sha = False

        def __init__(self, repo):
            assert repo == "owner/radia"

        def get(self, suffix):
            if not suffix:
                return {"id": 9}
            if suffix.startswith("compare/"):
                return {"status": "identical", "ahead_by": 0}
            if suffix.startswith("actions/workflows/"):
                return {"id": runs[suffix.rsplit("/", 1)[-1]]}
            if "/artifacts?name=" in suffix:
                return {"artifacts": [{"name": suffix.split("=")[-1], "expired": False}]}
            number = int(suffix.rsplit("/", 1)[-1])
            return {"id": number, "workflow_id": number, "repository": {"id": 9},
                    "head_repository": {"id": 9}, "head_branch": "main",
                    "head_sha": "b" * 40 if self.mixed_sha and number == 2 else source,
                    "event": "workflow_dispatch", "status": "completed", "conclusion": "success",
                    "run_attempt": 1}

    monkeypatch.setattr(gate, "GitHub", FixtureAPI)
    for key, value in {"GITHUB_REPOSITORY": "owner/radia", "GITHUB_SHA": source,
                       "GITHUB_REF": "refs/heads/main", "GITHUB_EVENT_NAME": "workflow_dispatch"}.items():
        monkeypatch.setenv(key, value)
    monkeypatch.setattr(sys, "argv", ["verify", "--dry-run"])
    gate.main()
    assert not (tmp_path / "dist").exists()
    FixtureAPI.mixed_sha = True
    with pytest.raises(ValueError, match="exact main candidate"):
        gate.main()


def test_esim_full_grid_checks_the_approved_adjacent_rates():
    import sys

    sys.path.insert(0, str(ROOT / "tools"))
    try:
        from verify_adopted_cpu_wheel import adopted_records, esim_gate
    finally:
        sys.path.pop(0)
    adoption = adopted_records()["induction_heating/20261023_esim_slab_impedance"]
    criterion = adoption["criterion"]
    series = criterion["series"][0]
    rows = {level: {"h_max_over_half_depth": 2.0 ** -i, "impedance": .01 * 4.0 ** -i,
                    "residual": 0.0, "converged": True}
            for i, level in enumerate(series["level_ids"])}
    assert esim_gate(criterion, rows, "impedance")["status"] == "passed"
    rows[series["level_ids"][-1]]["impedance"] *= 4
    assert esim_gate(criterion, rows, "impedance")["status"] == "failed"
