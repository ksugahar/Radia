"""Measure a CPU HDiv hysteresis history on a checked Netgen mesh.

The input JSON defines h_steps and either envelope (theta and b_max_T) or
play (branch_count, radii and tables). Timings are diagnostic.
"""

import argparse
import hashlib
import json
import os
from pathlib import Path
import platform
import time

import ngsolve as ng
import numpy as np
import radia


def sha256(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mesh", type=Path)
    parser.add_argument("inputs", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--source-sha", required=True)
    parser.add_argument("--order", type=int, choices=(1, 2), default=1)
    parser.add_argument("--threads", type=int, default=1)
    args = parser.parse_args()
    inputs = json.loads(args.inputs.read_text(encoding="utf-8"))
    native = Path(radia._radia_pybind.__file__)
    report = dict(
        source_sha=args.source_sha, mesh_sha256=sha256(args.mesh),
        input_sha256=sha256(args.inputs), native_sha256=sha256(native),
        order=args.order, threads=args.threads, platform=platform.platform(),
        host_logical_cpus=os.cpu_count(),
    )
    if hasattr(os, "getloadavg"):
        report["host_load_average"] = os.getloadavg()
    if "envelope" in inputs:
        envelope = inputs["envelope"]
        options = dict(material=radia.vim.EnvelopeStopVector3D(
            envelope["theta"], b_max_T=envelope["b_max_T"], dim=3,
            allow_unvalidated_rotation=envelope.get("allow_unvalidated_rotation", False)))
    else:
        play = inputs["play"]
        options = dict(play=(play["branch_count"], play["radii"], play["tables"]))
    ng.SetNumThreads(args.threads)
    start = time.perf_counter()
    try:
        with ng.TaskManager():
            result = radia.SolveHysteresis(
                ng.Mesh(str(args.mesh)), inputs["h_steps"], order=args.order,
                **inputs.get("solver_options", {}), **options,
            )
        report.update({key: result[key] for key in
                       ("ndof", "n_el", "t_setup_s", "charge_gram_wall_s")})
        report["steps"] = []
        for step in result["steps"]:
            row = {key: step[key] for key in (
                "iters", "cg_iters", "rel_step", "t_step_s",
                "hacapk_applies", "hacapk_s", "material_s",
            )}
            row["gmres_iters"] = step.get("gmres_iters", 0)
            row["other_s"] = row["t_step_s"] - row["hacapk_s"] - row["material_s"]
            row["M_avg"] = np.asarray(step["M_avg"]).tolist()
            report["steps"].append(row)
    except Exception as exc:
        report["error"] = str(exc)
        raise
    finally:
        report["elapsed_s"] = time.perf_counter() - start
        args.output.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8", newline="\n")


if __name__ == "__main__":
    main()
