"""Apply the approved Field parity limits to the fixed A100 cases."""

import argparse
import hashlib
import json
import math
import zipfile
from pathlib import Path

SETTINGS = (8, 3, 64)
SMALL_CASES = {"cuboid", "opposed_cuboid_pair"}
SCALE_CASES = {
    1_000: (2, 1_000, "f5420a1f371880b189d4e4252721ddf92c6e9323b62519711ac1ff6906000cac",
            "d0255ff699fc2718a5e487c3e1dea502a4e332f84ea02243459eb527f5790fec"),
    10_000: (4, 10_000, "c4f8e65ad77c304122244b5e8685869c3907a3101facd4de77b8db89bb26c537",
             "54ab3c558d8e796c72b7ce23e78ddc5334835625fbb8efa124eb5dae5d82597d"),
    100_000: (8, 100_000, "86ba4fd945b5fe9a33239f9716078f42e4cdab023a014843bd9cdcd229f61950",
              "cb6bfc69ebdd515012c2b9c2b3973530684982ecf2b9ff20fce2ec424ca355b3"),
    1_000_000: (16, 16_384, "51f378671c85f73b6bf2b167b8ce94c777a03687fcc73da4a97940cc9ac49db6",
                "1a95d047c1520eda2b78b861244ad4af47158998d37a7dd67ba6a5e978b54196"),
}

BOX_SHA256 = {
    1_000: "06d6607f6bfdad6450c453b65d1cbc9162ba20405aedf2ab6b2604bb2e364741",
    10_000: "d7f0e6185fc8d323d167f71d2def00d7dcde5264b5d5f1b907eb6e0e5f563291",
    100_000: "7bb595e4d9dd6914a4868603597ffd0c423e8b0ad224ae23ac6c1983c17b4b16",
    1_000_000: "d0f8627544e0b2868e72230dd9c9aef9912dc5ea935d57a88f52b9cdad212db4",
}


def verify_fixtures(path, expected):
    with path.open("rb") as stream:
        digest = hashlib.file_digest(stream, "sha256").hexdigest()
        if digest != expected:
            raise ValueError("Scale receipt does not match the archived comparison inputs")
        stream.seek(0)
        with zipfile.ZipFile(stream) as archive:
            for targets, box_hash in BOX_SHA256.items():
                _, _, _, index_hash = SCALE_CASES[targets]
                for name, pinned in ((f"boxes-{targets}.csv", box_hash),
                                     (f"indices-{targets}.bin", index_hash)):
                    if hashlib.sha256(archive.read(name)).hexdigest() != pinned:
                        raise ValueError(f"Unexpected fixed Field input: {name}")
    return digest

def accepted_error(row, limit):
    error = row["relative_l2"]
    if isinstance(error, bool) or not math.isfinite(error) or not 0 <= error <= limit:
        raise ValueError(f"Field relative L2 error {error} exceeds the fixed-case limit {limit}")
    if isinstance(row["far_pairs"], bool) or row["far_pairs"] <= 0:
        raise ValueError("CUDA Field must execute far interactions")
    return error


def settings(row):
    return row["order"], row["separation"], row["leaf_capacity"]


def verify(block, scale, *, installed=False):
    expected_status = "validated_installed" if installed else "validated_development"
    if (block["status"] != expected_status or scale["status"] != "measured"
            or block["source_sha"] != scale["source_sha"]
            or block["gpu"]["device"] != scale["device"]
            or scale["device"] != "NVIDIA A100-SXM4-40GB"):
        raise ValueError("Field evidence must come from comparable A100 runs")
    if settings(block["field_criterion"]) != SETTINGS:
        raise ValueError("Simulink block settings differ from the approved Field settings")

    cpu = block["cpu"]["cases"]
    gpu = block["gpu"]["cases"]
    if cpu.keys() != SMALL_CASES or gpu.keys() != SMALL_CASES:
        raise ValueError("Expected the two fixed Simulink cuboid cases")
    small = {}
    for name in sorted(SMALL_CASES):
        if (cpu[name]["bitwise"] is not True
                or cpu[name]["repeated_runs"] < 2 or gpu[name]["repeated_runs"] < 2):
            raise ValueError(f"CPU bitwise or Simulink repetition check failed for {name}")
        small[name] = accepted_error(gpu[name], 1e-8)

    selected = {}
    for row in scale["rows"]:
        if settings(row) != SETTINGS:
            continue
        targets = row["targets"]
        if isinstance(targets, bool) or targets not in SCALE_CASES:
            raise ValueError(f"Unexpected Field target count: {targets}")
        targets = int(targets)
        fixture = (row["boxes"], row["comparison_points"],
                   row["points_sha256"], row["comparison_indices_sha256"])
        if targets in selected or fixture != SCALE_CASES.get(targets):
            raise ValueError(
                f"Field scale fixture at {targets} targets: got {fixture}, "
                f"expected one row with {SCALE_CASES[targets]}"
            )
        selected[targets] = accepted_error(row, 5e-8)
    if selected.keys() != SCALE_CASES.keys():
        raise ValueError("Expected all four fixed scale fixtures at the approved settings")
    return {"source_sha": block["source_sha"], "passed": True,
            "small_relative_l2_max": 1e-8, "scale_relative_l2_max": 5e-8,
            "small_relative_l2": small, "scale_relative_l2": selected}


def verify_release(evidence, acceptance):
    """Check the installed Field block and scale results before promotion."""
    hashes = acceptance["fld_evidence_sha256"]
    records = {}
    for key, name in (("block", "fld-block.json"), ("scale", "fld-scale.json")):
        payload = (evidence / name).read_bytes()
        actual = hashlib.sha256(payload).hexdigest()
        if actual != hashes[key]:
            raise ValueError(f"{name} SHA-256 is {actual}, expected {hashes[key]}")
        record = json.loads(payload)
        for field, expected in (
            ("source_sha", acceptance["source_sha"]),
            ("toolbox_sha256", acceptance["toolbox_sha256"]),
            ("python_oracle_sha256", acceptance["python_oracle_sha256"]),
            ("run_id", acceptance["run_id"]),
            ("entry", "radia.gpu.cuboidField"),
        ):
            if record.get(field) != expected:
                raise ValueError(f"{name} {field}: got {record.get(field)!r}, expected {expected!r}")
        records[key] = record

    verify_fixtures(evidence / "fld-scale-fixtures.zip", hashes["scale_fixtures"])
    if records["scale"]["comparison_data_sha256"] != hashes["scale_fixtures"]:
        raise ValueError("Field scale result references a different comparison archive")
    return verify(records["block"], records["scale"], installed=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--block", type=Path, required=True)
    parser.add_argument("--scale", type=Path, required=True)
    parser.add_argument("--scale-fixtures", type=Path, required=True)
    parser.add_argument("--report", type=Path, required=True)
    args = parser.parse_args()
    block = args.block.read_bytes()
    scale = args.scale.read_bytes()
    scale_record = json.loads(scale)
    receipt = verify(json.loads(block), scale_record)
    fixture_sha = verify_fixtures(args.scale_fixtures, scale_record["comparison_data_sha256"])
    receipt["evidence_sha256"] = {
        "block": hashlib.sha256(block).hexdigest(),
        "scale": hashlib.sha256(scale).hexdigest(),
        "scale_fixtures": fixture_sha,
    }
    with args.report.open("x", encoding="utf-8", newline="\n") as stream:
        json.dump(receipt, stream, indent=2)
        stream.write("\n")


if __name__ == "__main__":
    main()
