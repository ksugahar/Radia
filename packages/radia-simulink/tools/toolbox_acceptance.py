"""Generate the fixed Fld inputs and assemble A100 installed-toolbox evidence."""
import argparse
import hashlib
import json
from pathlib import Path
import shutil
import sys
from zipfile import ZipFile

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "validation_test" / "radia_simulink"))
from check_fld_parity import SCALE_CASES, SETTINGS, SMALL_CASES, verify_fixtures, verify_release
from release_gate import validate_cuda_parity

SMALL_HASH = "a39f9ab74e93500bbe132171a80b92e5aa31798ffed3b85d7d3c6ea8a90e2a57"
SCALE_HASH = "896397f66f0e962218ff0ee2c85db59c997fd0b1cd28fca7359de5f07b8dcbcb"


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def read(path):
    return json.loads(path.read_bytes())


def write(path, data):
    with path.open("x", encoding="utf-8", newline="\n") as stream:
        json.dump(data, stream, allow_nan=False, indent=2)
        stream.write("\n")


def prepare(inputs, scratch):
    import ngsolve
    import numpy as np
    import radia

    ngsolve.SetNumThreads(1)
    source = inputs / "fld-fmm-cpu-quadrature.json"
    if digest(source) != SMALL_HASH:
        raise ValueError("Fixed cuboid input hash mismatch")
    cases = read(source)["cases"]
    oracle = {}

    def field(boxes, points):
        magnets = [radia.magnet_box(row[:3], row[3:6], row[6:9]) for row in boxes]
        model = magnets[0] if len(magnets) == 1 else radia.ObjCnt(magnets)
        with ngsolve.TaskManager():
            return np.asarray(radia.Fld(model, "b", np.ascontiguousarray(points)), dtype="<f8")

    for name in sorted(SMALL_CASES):
        boxes = np.asarray(cases[name]["boxes"], dtype=float).reshape(-1, 9)
        boxes[:, :6] *= 1e-3
        points = np.asarray(cases[name]["points_mm"]) * 1e-3
        result = field(boxes, points)
        oracle[name] = dict(boxes=boxes.tolist(), points=points.tolist(), field=result.tolist(),
                            bits=[f"{v:016x}" for v in result.ravel(order="F").view("<u8")])
    write(scratch / "fld-oracle.json", oracle)

    archive = inputs / "comparison-data.zip"
    verify_fixtures(archive, SCALE_HASH)
    work = scratch / "fld-inputs"
    work.mkdir()
    with ZipFile(archive) as fixed, ZipFile(scratch / "fld-scale-fixtures.zip", "x") as evidence:
        for n, (_, count, points_hash, _) in SCALE_CASES.items():
            for name in (f"boxes-{n}.csv", f"indices-{n}.bin"):
                data = fixed.read(name)
                (work / name).write_bytes(data)
                evidence.writestr(name, data)
            name = f"points-{n}.bin"
            if n == 1_000_000:
                shutil.copyfile(inputs / "scale-points-1000000.bin", work / name)
            else:
                np.loadtxt(inputs / f"scale-points-{n}.csv", delimiter=",").astype("<f8").tofile(work / name)
            if digest(work / name) != points_hash:
                raise ValueError(f"Fixed point input hash mismatch for {n}")
            points = np.fromfile(work / name, dtype="<f8").reshape(n, 3)
            indices = np.fromfile(work / f"indices-{n}.bin", dtype="<i4") - 1
            if len(indices) != count or indices.min() < 0 or indices.max() >= n:
                raise ValueError(f"Invalid comparison indices for {n}")
            boxes = np.loadtxt(work / f"boxes-{n}.csv", delimiter=",", ndmin=2)
            field(boxes, points[indices]).tofile(work / f"cpu-{n}.bin")


def seal(scratch, archive, run_id, attempt):
    if attempt != 1:
        raise ValueError("Toolbox acceptance requires a first attempt")
    manifest = read(scratch / "stage/toolbox-manifest.json")
    cpu, gpu = (read(scratch / f"lifecycle-{backend}.json") for backend in ("cpu", "gpu"))
    cpu_fld, gpu_fld = (read(scratch / f"fld-{backend}.json") for backend in ("cpu", "gpu"))
    raw = read(scratch / "fld-scale-raw.json")
    ic = read(scratch / "cuda-ic.json")
    archive_hash = digest(archive)
    if archive_hash != (scratch / "toolbox.sha256").read_text().strip():
        raise ValueError("Toolbox changed after the producer seal")
    wheel_install = read(scratch / "oracle-install.json")["install"]
    pins = {row["metadata"]["name"].lower().replace("_", "-"):
            row["download_info"]["archive_info"]["hashes"]["sha256"] for row in wheel_install}
    oracle_wheels = read(scratch / "oracle-identity.json")
    installed_versions = {row["metadata"]["name"].lower().replace("_", "-"): row["metadata"]["version"]
                          for row in wheel_install}
    for name in ("radia", "ngsolve-radia", "netgen-mesher-radia"):
        if oracle_wheels.get(name) != {"version": installed_versions[name], "sha256": pins[name]}:
            raise ValueError(f"Oracle identity differs from the installed {name} wheel")
    if not oracle_wheels["radia"]["version"].startswith("5.5."):
        raise ValueError("Toolbox acceptance requires a Radia 5.5.x oracle")
    provenance = dict(source_sha=manifest["source_sha"], toolbox_sha256=archive_hash,
                      python_oracle_sha256=pins["radia"], run_id=run_id)
    if cpu_fld["backend"] != "cpu" or gpu_fld["backend"] != "gpu":
        raise ValueError("Unexpected Fld backend")
    for lane, backend in ((cpu, "cpu"), (gpu, "gpu")):
        if (lane["toolbox_sha256"] != archive_hash or lane["backend"] != backend
                or lane["version"] != manifest["version"]):
            raise ValueError(f"{backend} lifecycle does not match the sealed toolbox")
    settings = dict(zip(("order", "separation", "leaf_capacity"), SETTINGS, strict=True))
    fixture_hash = digest(scratch / "fld-scale-fixtures.zip")
    for row in raw["rows"]:
        targets = row["targets"]
        if isinstance(targets, bool) or targets not in SCALE_CASES:
            raise ValueError(f"Unexpected Fld target count: {targets}")
        n = int(targets)
        row.update(points_sha256=digest(scratch / f"fld-inputs/points-{n}.bin"),
                   comparison_indices_sha256=digest(scratch / f"fld-inputs/indices-{n}.bin"))
    write(scratch / "fld-block.json", dict(provenance, entry="radia.Fld", status="validated_installed",
          field_criterion=settings, cpu=cpu_fld, gpu=gpu_fld))
    write(scratch / "fld-scale.json", dict(provenance, entry="radia.Fld", status="measured",
          comparison_data_sha256=fixture_hash, **raw))
    csr = gpu["cuda_csr"]
    cpu_csr = cpu["cpu_csr"]
    small = max(row["relative_l2"] for row in gpu_fld["cases"].values())
    parity = dict(csr["cpu_parity"], ic=dict(relative_l2=max(row[0] for row in ic["solve_errors"]),
                  true_relative_residual=max(row[1] for row in ic["solve_errors"])),
                  fmm=dict(operation_kind="operator", residual_applicability="not_applicable_operator",
                           true_relative_residual=None, relative_l2=small))
    gates = dict(installed=all(lane["installed"] is True for lane in (cpu, gpu)),
                 uninstalled=all(lane["uninstalled"] is True for lane in (cpu, gpu)),
                 cpu_simulink=cpu_csr["passed"] is True, gpu_simulink=csr["passed"] is True,
                 cpu_no_cuda_context=cpu["cuda_context"]["before"] is False and cpu["cuda_context"]["after"] is False,
                 gpu_cuda_executed=gpu["cuda_context"]["after"] is True and ic["passed"] is True,
                 matlab_python_free=all(lane["matlab_python_free"] is True for lane in (cpu, gpu)),
                 cpu_field_bitwise=cpu["cpu_field_bitwise"] is True)
    if not all(gates.values()):
        raise ValueError(f"Installed toolbox gates failed: {gates}")
    receipt = dict(provenance, schema="radia.simulink-toolbox-acceptance.v1", run_attempt=attempt,
                   version=manifest["version"], radia_sha=manifest["radia_sha"], gates=gates,
                   device=csr["device"], cuda_solvers=sorted(parity), cpu_parity=parity,
                   oracle_wheels=oracle_wheels,
                   oracle_wheel_sha256={name: pins[name] for name in ("radia", "ngsolve-radia", "netgen-mesher-radia")},
                   native_receipt_sha256=manifest["native_receipt_sha256"],
                   release_sdk_receipt_sha256=(scratch / "release-sdk-receipt.sha256").read_text().strip(),
                   simulink_repeated_runs=min(lane["simulink_repeated_runs"] for lane in (cpu_csr, csr)),
                   simulink_failure_cleanup=all(lane["simulink_failure_cleanup"] is True for lane in (cpu_csr, csr)),
                   fld_evidence_sha256=dict(block=digest(scratch / "fld-block.json"),
                                            scale=digest(scratch / "fld-scale.json"), scale_fixtures=fixture_hash))
    validate_cuda_parity(receipt, receipt["cuda_solvers"])
    verify_release(scratch, receipt)
    write(scratch / "toolbox-acceptance.json", receipt)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    setup = commands.add_parser("prepare")
    setup.add_argument("inputs", type=Path)
    setup.add_argument("scratch", type=Path)
    finish = commands.add_parser("seal")
    finish.add_argument("scratch", type=Path)
    finish.add_argument("archive", type=Path)
    finish.add_argument("run_id", type=int)
    finish.add_argument("attempt", type=int)
    args = parser.parse_args()
    if args.command == "prepare":
        prepare(args.inputs, args.scratch)
    else:
        seal(args.scratch, args.archive, args.run_id, args.attempt)


if __name__ == "__main__":
    main()
