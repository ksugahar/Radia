"""Fresh AMS CPU and GPU benchmark for Linux."""
import argparse
from collections import Counter
import importlib
import json
import os
from pathlib import Path
import resource
import time
import traceback
from unittest.mock import patch

import ngsolve as ng
from ngsolve.meshes import MakeStructured3DMesh
import numpy as np

from radia_gpu import fem_gpu as fem

SIZES = {"hex": (32, 69, 100), "tet": (24, 52, 74), "slab": (10, 21, 30)}
MU = 4 * np.pi * 1e-7
DELTA = 1e-3
SIGMA = 5e6
OMEGA = 2 / (MU * SIGMA * DELTA**2)
RESIDUAL_LIMIT = 1e-10
PARITY_LIMIT = 1e-7


def input_case(case, n, work):
    if case == "bored":
        from validation_test.fem_device import validate_sibc_bored as bored
        model = bored.load_case_module()
        kelvin = importlib.import_module("calc_fem_kelvin")
        vol = work / "air_0.012_0.18.vol"
        return bored, model, kelvin, vol
    if case == "slab":
        from validation_test.fem_device.validate_f1_slab import analytic, HALF, WIDTH

        def slab_map(x, y, z):
            return (4 * DELTA * x - HALF, WIDTH * (y - 0.5), WIDTH * (z - 0.5))

        mesh = MakeStructured3DMesh(hexes=False, nx=16*n, ny=n, nz=n,
                                    secondorder=False, mapping=slab_map)
        space = ng.HCurl(mesh, order=1, nograds=True, complex=True, dirichlet=".*")
        coefficients = fem.Coefficients(stiff=1/MU, mass_im=OMEGA*SIGMA,
                                        stiff_aux=1/MU, mass_aux=OMEGA*SIGMA)
        g = ng.GridFunction(space)
        g.Set(analytic()[0], definedon=mesh.Boundaries(".*"))
        return space, coefficients, np.zeros(space.ndof, dtype=complex), g.vec.FV().NumPy().copy(), (4, 4, 0)
    mesh = MakeStructured3DMesh(hexes=case == "hex", nx=n, ny=n, nz=n, secondorder=False)
    space = ng.HCurl(mesh, order=1, nograds=True, dirichlet=".*")
    v = space.TestFunction()
    f = ng.LinearForm(space)
    f += ng.InnerProduct(ng.CF((0, 0, ng.sin(np.pi * ng.x))), ng.curl(v)) * ng.dx
    with ng.TaskManager():
        f.Assemble()
    coefficients = fem.Coefficients(stiff=1, stiff_aux=1, mass=1, mass_aux=1)
    return space, coefficients, f.vec.FV().NumPy().copy(), None, (0, 0, 0)


def timed_call(timing, name, fn, *args, **kwargs):
    start = time.perf_counter()
    try:
        return fn(*args, **kwargs)
    finally:
        timing[name] = timing.get(name, 0.0) + time.perf_counter() - start


def cpu_route(space, coefficients, rhs, lift, bonus, algorithm, timing):
    assemble_form = fem.AssembleCentralProcessingUnitForm
    make_ams = fem._cpu_ams
    solve_cg = fem._cpu_cg
    import radia.sparsesolv_ngsolve as ssn
    make_cocr = ssn.COCRSolver

    class TimedForm:
        def __init__(self, form, part):
            self.form = form
            self.part = part

        def Assemble(self):
            with ng.TaskManager():
                return timed_call(timing, self.part + "_assembly_seconds", self.form.Assemble)

        def __getattr__(self, name):
            return getattr(self.form, name)

    def make_form(*args, part="system", **kwargs):
        form = assemble_form(*args, part=part, **kwargs)
        return form if algorithm == "bddc" else TimedForm(form, part)

    def cg(*args):
        with ng.TaskManager():
            return timed_call(timing, "krylov_seconds", solve_cg, *args)

    class TimedCOCR:
        def __init__(self, *args, **kwargs):
            self.solver = make_cocr(*args, **kwargs)

        @property
        def iterations(self):
            return self.solver.iterations

        def __mul__(self, rhs_vec):
            with ng.TaskManager():
                out = rhs_vec.CreateVector()
                start = time.perf_counter()
                out.data = self.solver * rhs_vec
                timing["krylov_seconds"] = time.perf_counter() - start
                return out

    with patch.object(fem, "AssembleCentralProcessingUnitForm", make_form), patch.object(fem, "_cpu_cg", cg), \
         patch.object(fem, "_cpu_ams", lambda *a: timed_call(timing, "ams_with_aux_seconds", make_ams, *a)), \
         patch.object(ssn, "COCRSolver", TimedCOCR):
        return fem.SolveOnCentralProcessingUnit(space, coefficients, rhs, lift=lift, preconditioner=algorithm,
                             bonus=bonus, cycles=4, tolerance=1e-11, max_iterations=2000)


def run(args, report):
    started = time.perf_counter()
    inputs = input_case(args.case, args.n, args.work)
    report["input_seconds"] = time.perf_counter() - started
    timing = report["wall_breakdown_seconds"]
    if args.case == "bored":
        bored, model, kelvin, vol = inputs
        selected = {"solver": "ams", "Backend": args.backend}
        result, captured, entry_time = bored.capture_solve(model, kelvin, vol, 1, **selected)
        report.update(ndof=int(captured["fes"].ndof), fresh_seconds=entry_time, algorithm="ams")
        fields = result.get("device_report") or {}
        fields["solution"] = captured["field"]
        fields.setdefault("true_residual", result.get("linear_true_relative_residual"))
    else:
        space, coefficients, rhs, lift, bonus = inputs
        algorithm = "ams" if space.ndof == space.mesh.nedge else "bddc"
        report.update(ndof=int(space.ndof), elements=int(space.mesh.ne), algorithm=algorithm)
        started = time.perf_counter()
        if args.backend == "cpu":
            fields = cpu_route(space, coefficients, rhs, lift, bonus, algorithm, timing)
        else:
            system = timed_call(timing, "device_system_seconds", fem.DeviceSystem, space, coefficients, bonus=bonus)
            timed_call(timing, "device_setup_seconds", system.Setup, algorithm, cycles=4)
            fields = timed_call(timing, "device_solve_seconds", system.Solve, rhs, lift=lift,
                                tolerance=1e-11, max_iterations=2000)
        report["fresh_seconds"] = time.perf_counter() - started

    solution = fields.pop("solution")
    np.save(args.out.with_suffix(".npy"), solution, allow_pickle=False)
    report.update(fields)
    report["residual_pass"] = report["true_residual"] is not None and report["true_residual"] <= RESIDUAL_LIMIT
    if fields.get("iterations"):
        seconds = timing.get("krylov_seconds", fields.get("timing_diagnostic", {}).get("solve_seconds"))
        if seconds is not None:
            report["seconds_per_iteration"] = seconds / fields["iterations"]
    transfers = Counter()
    for row in fields.get("ledger", []):
        transfers[row["direction"]] += row["bytes"]
    report["transfer_bytes"] = dict(transfers)
    if args.reference:
        ref = np.load(args.reference, allow_pickle=False)
        error = float(np.linalg.norm(solution-ref) / np.linalg.norm(ref))
        report.update(relative_coefficient_error=error, parity_pass=error <= PARITY_LIMIT)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", choices=(*SIZES, "bored"), required=True)
    parser.add_argument("--n", type=int, default=4)
    parser.add_argument("--backend", choices=("cpu", "gpu"), required=True)
    parser.add_argument("--threads", type=int, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--work", type=Path, default=Path("."))
    parser.add_argument("--reference", type=Path)
    args = parser.parse_args()
    ng.SetNumThreads(args.threads)
    report = {"schema": "radia.ams.m0.case.v1", "case": args.case, "n": args.n,
              "backend": args.backend, "threads": args.threads,
              "affinity": sorted(os.sched_getaffinity(0)), "wall_breakdown_seconds": {},
              "source_sha": os.environ.get("RADIA_M0_SOURCE_SHA")}
    cpu_start = time.process_time()
    try:
        run(args, report)
    except Exception:
        report["error"] = traceback.format_exc()
        raise
    finally:
        report["host_cpu_seconds"] = time.process_time() - cpu_start
        report["peak_host_rss_bytes"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss * 1024
        args.out.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf8")


if __name__ == "__main__":
    main()
