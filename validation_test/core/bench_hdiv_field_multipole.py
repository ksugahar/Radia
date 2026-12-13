"""Compare the affine host multipole route with direct P0 fields on identical probes."""
import radia
import argparse
import hashlib
import json
import os
from pathlib import Path
from time import perf_counter

import ngsolve as ng
import numpy as np

from radia import _radia_pybind, hdiv_gpu, vim
from radia_gpu.gpu import _native
from radia.vim._field_batch import _materialize_field_evaluator


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def timed(call):
    start = perf_counter()
    result = call()
    return result, perf_counter() - start


def error(actual, direct):
    difference = np.linalg.norm(actual-direct, axis=1)
    norm = np.linalg.norm(direct, axis=1)
    valid = norm != 0
    return dict(
        relative_rms=float(np.linalg.norm(difference)/np.linalg.norm(norm)),
        max_relative=float(np.max(difference[valid]/norm[valid], initial=0)),
        zero_references=int(np.count_nonzero(~valid)),
        max_abs_at_zero_reference=float(np.max(difference[~valid], initial=0)),
    )


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--mesh", type=Path, required=True)
    parser.add_argument("--count", type=int, required=True)
    parser.add_argument("--cpu-model", required=True)
    parser.add_argument("--source-sha", required=True)
    parser.add_argument("--gpu", action="store_true")
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    ng.SetNumThreads(16)
    mesh = ng.Mesh(str(args.mesh))
    probes = 1.5 + np.random.default_rng(2048).random((args.count, 3))
    with ng.TaskManager():
        state, setup_time = timed(lambda: radia.Solve(
            mesh, H_ext=ng.CF((0., 0., 1e5)), order=1, gram_eps=1e-10, tol=1e-11, mu_r=11.))
        near = _materialize_field_evaluator(state)
        direct_cpu, direct_seconds = timed(lambda: radia.Field(state, "h", probes, algorithm="direct"))
        far_cpu, far_seconds = timed(lambda: radia.Field(state, "h", probes))
    measurements = [dict(
        backend="cpu", direct_seconds=direct_seconds, far_seconds=far_seconds,
        setup_seconds=setup_time, native_sha256=digest(_radia_pybind.__file__),
        pair_counts=near.field_pair_counts(probes), error=error(far_cpu,direct_cpu),
    )]

    if args.gpu:
        cuda = _native("_hdiv_cuda")
        with ng.TaskManager():
            setup = hdiv_gpu._prepare_device_components(args.mesh, 1, cuda, aca=None, compression="dense")
            operator, prepare_seconds = timed(lambda: cuda._ResidentHDiv.from_flat_charges(
                **setup["charge_gram"], dofs=setup["dofs"], backend="gpu"))
        x = np.ascontiguousarray(state["_m_coefficients"])
        try:
            operator.field(x, probes[:64], "direct")
            operator.field(x, probes[:64])
            exact, gpu_direct = timed(lambda: operator.field(x, probes, "direct"))
            result, gpu_far = timed(lambda: operator.field(x, probes))
        finally:
            operator.close()
        measurements.append(dict(
            backend="gpu", direct_seconds=gpu_direct, far_seconds=gpu_far, setup_seconds=prepare_seconds,
            native_sha256=digest(cuda.__file__), error=error(result["field"], exact["field"]),
            direct_cpu_gpu_error=error(exact["field"],direct_cpu), route=result["route"],
            pair_counts={k:result[k] for k in ("field_rule","far_pairs","exact_pairs")},
        ))
    for row in measurements:
        stats = row["error"]
        row["passed"] = stats["relative_rms"] <= 1e-7 and stats["max_relative"] <= 1e-6
    args.out.write_text(json.dumps(dict(
        source_sha=args.source_sha, mesh_sha=digest(args.mesh), probe_sha=hashlib.sha256(probes).hexdigest(),
        cpu_model=args.cpu_model, affinity=sorted(os.sched_getaffinity(0)), threads=16,
        points=args.count, measurements=measurements,
    ), allow_nan=False, indent=2)+"\n", encoding="utf-8")
    if not all(row["passed"] for row in measurements):
        raise SystemExit(42)


if __name__ == "__main__":
    main()
