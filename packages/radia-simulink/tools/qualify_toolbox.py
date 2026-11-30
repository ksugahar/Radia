"""Qualify a hash-bound A100 toolbox result for release promotion."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from release_gate import QUALIFIED_WINDOWS_GPU_DEVICES, _repeated_runs_pass, validate_cuda_parity
from check_python_free_toolbox import check_toolbox
from scan_private_paths import require_clean, scan

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "validation_test" / "radia_simulink"))
from check_fld_parity import verify_release as verify_fld_release


def qualify(run, repository, run_id, evidence, expected, output, approved):
    if not (
        str(run.get("id")) == run_id
        and run.get("repository", {}).get("full_name") == repository
        and run.get("path") == ".github/workflows/radia-simulink-a100.yml"
        and run.get("status") == "completed"
        and run.get("run_attempt") == 1
        and run.get("head_repository", {}).get("full_name") == repository
        and run.get("event") == "workflow_dispatch"
        and run.get("head_branch") == "main"
        and run.get("conclusion") == "success"
    ):
        raise ValueError("Expected a successful A100 acceptance run dispatched on main")
    receipt = json.loads((evidence / "toolbox-acceptance.json").read_text(encoding="utf-8"))
    if (
        receipt.get("schema") != "radia.simulink-toolbox-acceptance.v1"
        or receipt.get("run_id") != int(run_id)
        or receipt.get("run_attempt") != run.get("run_attempt")
        or receipt.get("source_sha") != run["head_sha"]
        or not re.fullmatch(r"[0-9a-f]{40}", receipt.get("radia_sha", ""))
        or not re.fullmatch(r"[0-9a-f]{64}", receipt.get("python_oracle_sha256", ""))
    ):
        raise ValueError("Receipt provenance does not match the exact acceptance run")
    gates = (
        "installed", "uninstalled", "cpu_simulink", "gpu_simulink",
        "cpu_no_cuda_context", "gpu_cuda_executed", "matlab_python_free",
        "cpu_field_bitwise",
    )
    if not all(receipt.get("gates", {}).get(gate) is True for gate in gates):
        raise ValueError("A required installed-toolbox gate is incomplete")
    if (
        receipt.get("device") not in QUALIFIED_WINDOWS_GPU_DEVICES
        or not _repeated_runs_pass(receipt.get("simulink_repeated_runs"))
        or receipt.get("simulink_failure_cleanup") is not True
    ):
        raise ValueError("A100 execution and Simulink lifecycle evidence are required")
    solvers = approved.get("cuda_solvers")
    if receipt.get("cuda_solvers") != solvers:
        raise ValueError("Published CUDA solver list differs from the approved inventory")
    validate_cuda_parity(receipt, solvers)
    version = receipt["version"]
    if not re.fullmatch(r"[0-9]+\.[0-9]+\.[0-9]+", version):
        raise ValueError("Invalid toolbox version")
    candidates = list(evidence.glob("*.mltbx"))
    if len(candidates) != 1 or candidates[0].name != f"radia-simulink-{version}.mltbx":
        raise ValueError("Expected exactly one correctly named toolbox")
    toolbox = candidates[0]
    actual = hashlib.sha256(toolbox.read_bytes()).hexdigest()
    if actual != expected or actual != receipt["toolbox_sha256"]:
        raise ValueError("Toolbox SHA-256 mismatch")
    acceptance_file = evidence / "toolbox-acceptance.json"
    if any(approved.get(key) != value for key, value in {
        "source_sha": run["head_sha"],
        "version": version,
        "run_id": int(run_id),
        "toolbox_sha256": actual,
        "acceptance_sha256": hashlib.sha256(acceptance_file.read_bytes()).hexdigest(),
    }.items()):
        raise ValueError("Approved release record differs from the exact toolbox acceptance")
    check_toolbox(toolbox)
    verify_fld_release(evidence, receipt)
    account_names = os.environ.get("RADIA_PRIVATE_BUILD_ACCOUNTS", "").split(",")
    privacy_report = scan([toolbox], account_names)
    require_clean(privacy_report)
    output.mkdir(exist_ok=False)
    (output / "private-path-scan.json").write_text(
        json.dumps(privacy_report, sort_keys=True) + "\n", encoding="utf-8"
    )
    shutil.copyfile(toolbox, output / toolbox.name)
    (output / "SHA256SUMS").write_text(f"{actual}  {toolbox.name}\n", encoding="ascii")
    (output / "toolbox-acceptance.json").write_bytes(
        (evidence / "toolbox-acceptance.json").read_bytes()
    )
    print(f"sha={run['head_sha']}\nversion={version}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run", type=Path, required=True)
    parser.add_argument("--repository", required=True)
    parser.add_argument("--run-id", required=True)
    parser.add_argument("--evidence", type=Path, required=True)
    parser.add_argument("--sha256", required=True)
    parser.add_argument("--approved-record", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    qualify(json.loads(args.run.read_text(encoding="utf-8")), args.repository,
            args.run_id, args.evidence, args.sha256, args.output,
            json.loads(args.approved_record.read_text(encoding="utf-8")))


if __name__ == "__main__":
    main()
