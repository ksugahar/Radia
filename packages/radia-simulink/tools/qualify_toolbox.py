"""Verify an exact-source local CPU qualification and prepare release assets."""
import argparse
import shutil
from pathlib import Path

from release_gate import validate_lifecycle
from scan_private_paths import require_clean, scan
from stage_toolbox import MANIFEST, VERSION, digest, manifest_for, read_json


def qualify(evidence, output, source_sha, expected_sha):
    stage = evidence / "stage"
    manifest = manifest_for(stage, source_sha)
    if read_json(stage / MANIFEST) != manifest:
        raise ValueError("Stage manifest does not match the exact source and files")
    toolbox = evidence / f"radia-simulink-{VERSION}.mltbx"
    receipt = read_json(evidence / "toolbox-acceptance.json")
    oracle = evidence / f"radia-{VERSION}-cp312-cp312-win_amd64.whl"
    expected = {
        "schema": "radia.simulink-toolbox-acceptance.v2",
        "source_sha": source_sha,
        "version": VERSION,
        "matlab_release": "R2026a",
        "toolbox_sha256": digest(toolbox),
        "mex_sha256": manifest["files"]["radia_mex.mexw64"],
        "python_oracle_sha256": digest(oracle),
        "manifest_sha256": digest(stage / MANIFEST),
        "shared_core_sha256": digest(evidence / "shared-core.sha256"),
        "fld_inputs_sha256": digest(evidence / "fld-inputs.json"),
        "runtime_modules_sha256": digest(evidence / "runtime-modules.json"),
        "fld_oracle_sha256": digest(evidence / "fld-oracle.json"),
        "filament_oracle_sha256": digest(evidence / "filament-oracle.json"),
    }
    if expected["toolbox_sha256"] != expected_sha or any(
        receipt.get(key) != value for key, value in expected.items()
    ):
        raise ValueError("Acceptance provenance does not match the exact artifact")
    validate_lifecycle(receipt, read_json(evidence / "fld-oracle.json"),
                       read_json(evidence / "filament-oracle.json"))
    require_clean(scan([toolbox]))
    output.mkdir()
    copy = output / toolbox.name
    shutil.copyfile(toolbox, copy)
    if digest(copy) != expected_sha:
        raise ValueError("Copied toolbox hash mismatch")
    (output / "SHA256SUMS").write_text(
        f"{expected_sha}  {toolbox.name}\n", encoding="ascii", newline="\n"
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--evidence", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--source-sha", required=True)
    parser.add_argument("--sha256", required=True)
    args = parser.parse_args()
    qualify(args.evidence, args.output, args.source_sha, args.sha256)


if __name__ == "__main__":
    main()
