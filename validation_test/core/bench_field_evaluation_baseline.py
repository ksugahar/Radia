"""Measure field evaluation routes and save checkpointed, diagnostic JSON."""

import argparse
from contextlib import nullcontext
import ctypes
import hashlib
import json
import os
from pathlib import Path
import platform
import sys
from time import perf_counter

import ngsolve as ng
import numpy as np
import radia


def timed(call):
    start = perf_counter()
    value = call()
    return np.asarray(value), perf_counter() - start


def relative_errors(actual, reference):
    if actual.shape != reference.shape:
        raise ValueError(f"Result shape {actual.shape} differs from {reference.shape}")
    vectors = reference.reshape(len(reference), -1)
    differences = (actual - reference).reshape(vectors.shape)
    numerator = np.linalg.norm(differences, axis=1)
    denominator = np.linalg.norm(vectors, axis=1)
    nonzero = denominator != 0
    norm = np.linalg.norm(denominator)
    return {
        "relative_norm": float(np.linalg.norm(numerator) / norm) if norm else None,
        "max_pointwise_relative": float(np.max(numerator[nonzero] / denominator[nonzero], initial=0))
        if np.any(nonzero) else None,
        "zero_reference_points": int(np.count_nonzero(~nonzero)),
        "max_absolute_at_zero_reference": float(np.max(numerator[~nonzero], initial=0)),
    }


def grid(side, coil):
    half = 0.4 / side
    offsets = half * np.array([[-1, -1, -1], [1, -1, -1], [1, 1, -1], [-1, 1, -1],
                               [-1, -1, 1], [1, -1, 1], [1, 1, 1], [-1, 1, 1]])
    centers = (np.indices((side, side, side)).reshape(3, -1).T + 0.5) / side
    elements = [radia.ObjHexahedron((center + offsets).tolist(), [0., 0., 954930.])
                for center in centers]
    if coil:
        elements.append(radia.RacetrackCoil([0.5, 0.5, 1.2], [0.5, 0.55], [0.6, 0.6],
                                        0.05, 16, "man", "z", 1e6))
    return radia.ObjCnt(elements), centers


def probe_points(count, region, side, centers):
    rng = np.random.default_rng(2048)
    if region == "far":
        return 1.5 + 2 * rng.random((count, 3))
    selected = centers[rng.integers(len(centers), size=count)]
    offsets = rng.uniform(-0.38, 0.38, (count, 3))
    offsets[1::2, 0] = rng.uniform(0.41, 0.59, count // 2)
    return selected + offsets / side


def fld_cases(save, sides, counts, existing):
    routes = ("batch_b", "point_loop_b", "batch_bh", "array_bx")
    for side in sorted(set(sides)):
        for coil in (False, True):
            radia.UtiDelAll()
            handle, centers = grid(side, coil)
            for region in ("far", "inside_and_near"):
                history = {(r["points"], r["threads"], r["route"]): r for r in existing
                           if r["suite"] == "radia_fld" and r["elements"] == side**3
                           and r["coil_sources"] == coil and r["region"] == region}
                for count in (*sorted(set(counts)), 1_000_000):
                    if count == 1_000_000:
                        small_eligible = side == 6 and history.get((100_000, 16, "batch_b"), {}).get("seconds", 60) < 60
                        large_selected = side == 17 and not coil and region == "far"
                        if not (small_eligible or large_selected):
                            continue
                    thread_counts = (16,) if side == 17 and count == 1_000_000 else (16, 8, 1)
                    if all((count, threads, route) in history for threads in thread_counts for route in routes):
                        continue
                    case = dict(elements=side**3, coil_sources=int(coil), points=count, region=region)
                    points = probe_points(count, region, side, centers)
                    reference = None
                    for threads in thread_counts:
                        ng.SetNumThreads(threads)
                        for route in routes:
                            key = (count, threads, route)
                            if key in history:
                                continue
                            prior = [item for item in existing if item["suite"] == "radia_fld"
                                     and item["threads"] == threads and item["route"] == route
                                     and item["region"] == region and item["coil_sources"] == coil
                                     and item["points"] * item["elements"] < count * side**3 and "seconds" in item
                                     and item["elements"] <= side**3]
                            row = dict(case, threads=threads, route=route)
                            limit = 120 if route != "batch_b" else 300 if threads == 1 else None
                            if limit is not None and prior:
                                source = max(prior, key=lambda item: item["elements"] * item["points"])
                                n, elements, elapsed = source["points"], source["elements"], source["seconds"]
                                projection = elapsed * count * side**3 / (n * elements)
                                if projection > limit:
                                    row.update(status="projected", projected_seconds=projection,
                                               projection_points=n, projection_elements=elements,
                                               projection_source_seconds=elapsed, projection_limit_seconds=limit)
                                    save("radia_fld", row)
                                    history[key] = row
                                    continue
                            if route == "point_loop_b":
                                values, elapsed = timed(lambda: [radia.Field(handle, "b", p) for p in points])
                            else:
                                field = {"batch_b": "b", "batch_bh": "bh", "array_bx": "bx"}[route]
                                values, elapsed = timed(lambda: radia.Field(handle, field, points))
                            if reference is None:
                                if route == "batch_b":
                                    reference = values
                                else:
                                    ng.SetNumThreads(16)
                                    reference = np.asarray(radia.Field(handle, "b", points))
                                    ng.SetNumThreads(threads)
                            expected = reference[:, 0] if route == "array_bx" else reference
                            components = 1 if values.ndim == 1 else values.shape[1]
                            if route == "batch_bh":
                                # Historical records used the B components as the comparison.
                                values = values[:, :3]
                            row.update(status="measured", seconds=elapsed, reference_route="batch_b",
                                       returned_components=components,
                                       error=relative_errors(values, expected))
                            save("radia_fld", row)
                            history[key] = row

def mapped_points(mesh, points):
    return mesh(*(np.ascontiguousarray(component) for component in points.T))


def coefficient_cases(save, count):
    from netgen.occ import Box, OCCGeometry, Pnt

    radia.UtiDelAll()
    handle, _ = grid(6, False)
    mesh = ng.Mesh(OCCGeometry(Box(Pnt(1.5, 1.5, 1.5), Pnt(2.5, 2.5, 2.5))).GenerateMesh(maxh=0.25))
    points = 1.51 + 0.98 * np.random.default_rng(2048).random((count, 3))
    cf = radia.FieldCoefficient(handle, "b")
    outputs = {}
    for threads in (1, 8, 16):
        ng.SetNumThreads(threads)
        for wrapped in (False, True):
            with (ng.TaskManager() if wrapped else nullcontext()):
                integrated, integrate_seconds = timed(lambda: [ng.Integrate(cf[k], mesh) for k in range(3)])
                values, evaluation_seconds = timed(lambda: cf(mapped_points(mesh, points)))
            reference_integral, reference_values = outputs.setdefault("bare_1", (integrated, values))
            save("coefficient", dict(mesh_elements=mesh.ne, elements=216, points=count, threads=threads,
                                     task_manager=wrapped, integrate_seconds=integrate_seconds,
                                     evaluation_seconds=evaluation_seconds,
                                     integral_error=relative_errors(integrated[None, :], reference_integral[None, :]),
                                     evaluation_error=relative_errors(values, reference_values)))


def mixed_omega_cases(save, counts, source_root):
    sys.path.insert(0, str(source_root / "validation_test" / "fem_device"))
    from validate_mixed_omega import BONUS, MU_R, model, solve_cpu

    mesh, source_h = model(0.3)
    trace_space = ng.H1(mesh, order=1, definedon=mesh.Boundaries("source_total_interface"))
    trace = ng.GridFunction(trace_space)
    with ng.TaskManager():
        trace.Set(-ng.z, definedon=mesh.Boundaries("source_total_interface"))
        solution = solve_cpu(mesh, source_h, trace, mu_r_by_material=MU_R, reduced_materials=("reduced",),
                             total_materials=("total",), interface_boundary="source_total_interface",
                             order=1, dirichlet_boundary="norm_boundary", bonus_intorder=BONUS, solver="direct")
    cf = solution["B_cf"]
    for count in counts:
        points = np.random.default_rng(2048).uniform(-0.99, 0.99, (count, 3))
        for threads in (1, 8, 16):
            ng.SetNumThreads(threads)
            with ng.TaskManager():
                reference, loop_seconds = timed(lambda: [cf(mesh(*point)) for point in points])
                batch, batch_seconds = timed(lambda: cf(mapped_points(mesh, points)))
            save("mixed_omega", dict(elements=mesh.ne, points=count, threads=threads, loop_seconds=loop_seconds,
                                     batch_seconds=batch_seconds, error=relative_errors(batch, reference)))


def hdiv_case(save, family, count, output, profile, hex_side, cpu_only, mesh_input):
    from netgen.csg import CSGeometry, OrthoBrick, Pnt
    from ngsolve.meshes import MakeStructured3DMesh
    from radia import hdiv_gpu, vim
    from radia.gpu import _native

    if mesh_input is not None:
        mesh = ng.Mesh(str(mesh_input))
    elif family == "hex":
        mesh = MakeStructured3DMesh(hexes=True, nx=hex_side, ny=hex_side, nz=hex_side)
    else:
        geometry = CSGeometry()
        geometry.Add(OrthoBrick(Pnt(0, 0, 0), Pnt(1, 1, 1)))
        mesh = ng.Mesh(geometry.GenerateMesh(maxh=0.7))
    path = mesh_input or output.with_suffix(".vol")
    if mesh_input is None:
        mesh.ngmesh.Save(str(path))
    ng.SetNumThreads(16)
    with ng.TaskManager():
        cpu = vim.Solve(mesh, H_ext=ng.CF((0., 0., 1e5)), order=1, gram_eps=1e-10, tol=1e-11, mu_r=11.)
    points = 1.5 + np.random.default_rng(2048).random((count, 3))
    with ng.TaskManager():
        reference, cpu_seconds = timed(lambda: vim.FieldFromSolution(cpu, points, algorithm="direct"))
    if cpu_only:
        save("hdiv_cpu", dict(family=family, elements=mesh.ne, points=count, threads=16,
                              mesh_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
                              cpu_seconds=cpu_seconds))
        return
    cuda = _native("_hdiv_cuda")
    with ng.TaskManager():
        start = perf_counter()
        setup = hdiv_gpu._prepare_device_components(path, 1, cuda, aca=None, compression="dense")
        operator = cuda._ResidentHDiv.from_flat_charges(**setup["charge_gram"], dofs=setup["dofs"], backend="gpu")
        prepare_seconds = perf_counter() - start
    state = np.ascontiguousarray(cpu["_m_coefficients"])
    try:
        operator.field(state, points[:64])
        runtime = None
        if profile:
            runtime = (ctypes.WinDLL("cudart64_12.dll") if os.name == "nt"
                       else ctypes.CDLL("libcudart.so.12"))
        if runtime and runtime.cudaProfilerStart():
            raise RuntimeError("cudaProfilerStart failed")
        try:
            start = perf_counter()
            measured = operator.field(state, points)
            gpu_seconds = perf_counter() - start
        finally:
            if runtime and runtime.cudaProfilerStop():
                raise RuntimeError("cudaProfilerStop failed")
        save("hdiv_resident", dict(family=family, elements=mesh.ne, points=count, threads=16, dofs=setup["dofs"],
                                   native_sha256=hashlib.sha256(Path(cuda.__file__).read_bytes()).hexdigest(),
                                   prepare_operator_seconds=prepare_seconds, cpu_seconds=cpu_seconds,
                                   gpu_seconds=gpu_seconds, profile_capture=profile, route=measured["route"],
                                   kernel_launches=measured["kernel_launches"],
                                   transfer_ledger=measured["transfer_ledger"],
                                   error=relative_errors(np.asarray(measured["field"]), reference)))
    finally:
        operator.close()


def process_affinity():
    if hasattr(os, "sched_getaffinity"):
        return sorted(os.sched_getaffinity(0))
    kernel = ctypes.WinDLL("kernel32", use_last_error=True)
    kernel.GetCurrentProcess.restype = ctypes.c_void_p
    kernel.GetProcessAffinityMask.argtypes = (ctypes.c_void_p, ctypes.POINTER(ctypes.c_size_t),
                                              ctypes.POINTER(ctypes.c_size_t))
    process, system = ctypes.c_size_t(), ctypes.c_size_t()
    if not kernel.GetProcessAffinityMask(kernel.GetCurrentProcess(), ctypes.byref(process), ctypes.byref(system)):
        raise ctypes.WinError(ctypes.get_last_error())
    return hex(process.value)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--source-sha", required=True)
    parser.add_argument("--source-root", type=Path, default=Path(__file__).resolve().parents[2])
    parser.add_argument("--cpu-model", required=True)
    parser.add_argument("--sides", nargs="+", type=int, default=[6, 10, 17])
    parser.add_argument("--counts", nargs="+", type=int, default=[1000, 10000, 100000])
    parser.add_argument("--suite", choices=("all", "fld", "coefficient", "mixed-omega", "hdiv"), default="all")
    parser.add_argument("--hdiv-family", choices=("tet", "hex"), default="tet")
    parser.add_argument("--hdiv-hex-side", type=int, default=2)
    parser.add_argument("--hdiv-cpu-only", action="store_true")
    parser.add_argument("--hdiv-mesh", type=Path)
    parser.add_argument("--cuda-profile-range", action="store_true")
    parser.add_argument("--resume", type=Path)
    args = parser.parse_args()
    from radia import _radia_pybind

    native = Path(_radia_pybind.__file__)
    result = dict(schema="radia.field-evaluation-baseline.v1", source_sha=args.source_sha, cpu_model=args.cpu_model,
                  benchmark_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                  native_sha256=hashlib.sha256(native.read_bytes()).hexdigest(), python=platform.python_version(),
                  radia=radia.__version__, ngsolve=ng.__version__, numpy=np.__version__, affinity=process_affinity(),
                  thread_environment={name: os.environ.get(name) for name in
                                      ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "CMAKE_BUILD_PARALLEL_LEVEL")},
                  cases=[], complete=False)

    if args.resume:
        previous = json.loads(args.resume.read_text(encoding="utf-8"))
        for key in ("source_sha", "native_sha256", "affinity", "thread_environment"):
            if previous[key] != result[key]:
                raise ValueError(f"Checkpoint has a different {key}")
        result["cases"] = previous["cases"]
        result["resumed_from_benchmark_sha256"] = previous["benchmark_sha256"]

    def checkpoint():
        temp = args.out.with_suffix(".partial")
        temp.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8", newline="\n")
        temp.replace(args.out)

    def save(suite, row):
        result["cases"].append(dict(row, suite=suite))
        checkpoint()
        print(json.dumps(result["cases"][-1], allow_nan=False), flush=True)

    if args.suite in ("all", "coefficient") and not args.resume:
        coefficient_cases(save, min(args.counts))
    if args.suite in ("all", "mixed-omega") and not args.resume:
        mixed_omega_cases(save, args.counts, args.source_root)
    if args.suite in ("all", "fld"):
        fld_cases(save, args.sides, args.counts, result["cases"])
    if args.suite == "hdiv":
        hdiv_case(save, args.hdiv_family, min(args.counts), args.out, args.cuda_profile_range,
                  args.hdiv_hex_side, args.hdiv_cpu_only, args.hdiv_mesh)
    radia.UtiDelAll()
    result["complete"] = True
    checkpoint()


if __name__ == "__main__":
    main()
