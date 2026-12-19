"""Run the same-wheel voxel and cube lattice/H-matrix timing cases."""

import argparse
import hashlib
from importlib.metadata import version
import json
import os
from pathlib import Path
import subprocess
import sys
from time import monotonic

import ngsolve as ng
import numpy as np
import psutil
from threadpoolctl import threadpool_info

from bench_lattice_fft_cube import measure as measure_cube
from bench_voxel_lattice_fft_vs_hmat import OCCUPANCY_RULE, measure as measure_voxel


CASES = [
    ("cube", 30, "lattice-fft"), ("cube", 30, "hmatrix"),
    ("voxel", 30, "lattice-fft"), ("voxel", 30, "hmatrix"),
    *((body, n, "lattice-fft")
      for body, sizes in (("voxel", (20, 25, 35)), ("cube", (35, 40)))
      for n in sizes),
    *((body, n, "hmatrix")
      for body, sizes in (("voxel", (20, 25, 35)), ("cube", (35,)))
      for n in sizes),
]


def write_json(path, data):
    path.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n",
                    encoding="utf-8", newline="\n")


def run_case(body, n, backend, result_path, limit):
    ng.SetNumThreads(8)
    measure = measure_voxel if body == "voxel" else measure_cube
    result = measure(n, limit, hmatrix=backend == "hmatrix")
    result.update(body=body, N=n, backend=backend, affinity=psutil.Process().cpu_affinity(), threads=8)
    result["thread_pools"] = [
        {"api": pool["internal_api"], "threads": pool["num_threads"]}
        for pool in threadpool_info()
    ]
    write_json(result_path, result)


def compare_lattice_reference(result, baseline):
    expected = baseline.get((result["body"], result["N"], result["backend"]))
    if expected is None:
        return {"reference_available": False}
    metrics = {}
    for name in ("demag", "M_avg_A_per_m"):
        if name not in expected or name not in result:
            continue
        reference = np.asarray(expected[name], dtype=float)
        difference = np.linalg.norm(np.asarray(result[name], dtype=float) - reference)
        denominator = np.linalg.norm(reference)
        metrics[name] = None if denominator == 0 else float(difference / denominator)
    tolerance = 1e-12 if result["backend"] == "lattice-fft" else 1e-6
    complete = len(metrics) == 2 and all(value is not None for value in metrics.values())
    return {
        "reference_available": True, "reference_file": expected["reference_file"],
        "relative_difference": metrics, "relative_limit": tolerance,
        "within_limit": all(value <= tolerance for value in metrics.values()) if complete else None,
    }


def read_reference():
    baseline = {}
    for body, backend, filename in (
        ("cube", "hmatrix", "hdiv_cube_analytic_digest_scaling.json"),
        ("cube", "lattice-fft", "hdiv_cube_lattice_fft_scaling.json"),
        ("voxel", "lattice-fft", "hdiv_voxel_lattice_fft_vs_hmat.json"),
    ):
        record = json.loads(Path(__file__).with_name(filename).read_text(encoding="utf-8"))
        for row in record["results"]:
            baseline[body, row["N"], row.get("backend", backend)] = {**row, "reference_file": filename}
        for row in record.get("hmatrix_mesh_equivalence", []):
            baseline[body, row["N"], "hmatrix"] = {**row, "reference_file": filename}
    return baseline


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", nargs=3)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--source-sha")
    parser.add_argument("--wheel", type=Path)
    parser.add_argument("--limit", type=int)
    args = parser.parse_args()
    if args.case:
        body, n, backend = args.case
        run_case(body, int(n), backend, args.output, args.limit)
        return
    if not args.source_sha or not args.wheel:
        parser.error("a source SHA and wheel are required")
    with args.wheel.open("rb") as wheel:
        digest = hashlib.file_digest(wheel, "sha256").hexdigest()
    record = {
        "source_sha": args.source_sha,
        "wheel_sha256": digest,
        "versions": {name: version(name) for name in ("radia", "ngsolve-radia", "netgen-mesher-radia", "mkl")},
        "generator": {"voxel": OCCUPANCY_RULE, "cube": "Uniform full cube from bench_lattice_fft_cube.py"},
        "results": [],
        "incomplete": [],
    }
    env = {**os.environ, "OMP_NUM_THREADS": "8", "MKL_NUM_THREADS": "8",
           "OPENBLAS_NUM_THREADS": "1"}
    baseline = read_reference()
    for body, n, backend in CASES:
        label = f"{body}-{n}-{backend}"
        result_path = args.output.with_name(label + ".json")
        limit = psutil.virtual_memory().available - 2**31
        with args.output.with_name(label + ".log").open("w", encoding="utf-8") as log:
            try:
                command = [sys.executable, "-B", __file__, "--case", body, str(n), backend,
                           "--limit", str(limit), "--output", str(result_path)]
                deadline = monotonic() + 2400
                with subprocess.Popen(command, stdout=log, stderr=subprocess.STDOUT, env=env) as process:
                    while True:
                        try:
                            code = process.wait(timeout=min(5, max(0, deadline - monotonic())))
                            break
                        except subprocess.TimeoutExpired:
                            if monotonic() >= deadline or psutil.virtual_memory().available < 2**31:
                                timed_out = monotonic() >= deadline
                                process.kill()
                                process.wait()
                                if timed_out:
                                    raise subprocess.TimeoutExpired(command, 2400)
                                raise MemoryError("available memory dropped below 2 GiB")
                if code:
                    raise subprocess.CalledProcessError(code, command)
                result = json.loads(result_path.read_text(encoding="utf-8"))
                result["c41d7698_comparison"] = compare_lattice_reference(result, baseline)
                record["results"].append(result)
            except subprocess.TimeoutExpired:
                record["incomplete"].append(dict(case=label, reason="2400-second timeout"))
            except MemoryError as error:
                record["incomplete"].append(dict(case=label, reason=str(error)))
            except subprocess.CalledProcessError as error:
                record["incomplete"].append(dict(case=label, reason=f"exit {error.returncode}"))
        binding = {row["backend"]: row["total_s"] for row in record["results"]
                   if row["body"] == "cube" and row["N"] == 30}
        if len(binding) == 2:
            lattice = binding["lattice-fft"]
            hmatrix = binding["hmatrix"]
            ratio = hmatrix / lattice
            record["binding_comparison"] = dict(
                N=30, body="full_cube", lattice_total_s=lattice, hmatrix_total_s=hmatrix,
                ratio=ratio, ten_times_faster=ratio >= 10,
            )
        write_json(args.output, record)


if __name__ == "__main__":
    main()
