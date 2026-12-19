"""Generate body-fitted sphere records using the production HDiv solve."""

import argparse
import importlib.metadata
import json
import math
import os
from pathlib import Path

import ngsolve as ng
import numpy as np
import radia
from netgen.occ import OCCGeometry, Pnt, Sphere

from analytic_sphere_ogrid import ogrid
from analytic_sphere_reference import (
    CHI, CHI0, H0, MS, OBSERVATIONS, exact_magnetization, saturation,
)

MU0 = 4 * np.pi * 1e-7


def solve_case(
    mesh, order, geometry_order, nonlinear, nonlinear_solver="energy-newton",
    continuation=1, warmstart="none", preconditioner="auto",
):
    magnetization = exact_magnetization(nonlinear)
    imposed = np.array([0., 0., H0])
    if nonlinear:
        h = np.r_[0., np.geomspace(0.01, 1e7, 2048)]
        table = np.column_stack((h, MU0 * (h + [saturation(s) for s in h])))
        material = {"bh_table": table.tolist(), "nonlinear_solver": nonlinear_solver}
        if nonlinear_solver in ("forward-newton", "picard-energy"):
            material["preconditioner"] = "mass-riesz"
        else:
            material.update(
                newton_continuation=continuation, newton_warmstart=warmstart,
                preconditioner=preconditioner,
            )
    else:
        material = {"mu_r": 1 + CHI}
    with ng.TaskManager():
        result = radia.Solve(
            mesh, order=order, curve_order=2 if geometry_order == 2 else None,
            H_ext=ng.CF(tuple(imposed)), tol=1e-9, **material,
        )
        linear_residual = None
        if not nonlinear:
            gf = result["gfM"]
            coefficients = gf.vec.FV().NumPy().copy()
            load = ng.LinearForm(gf.space)
            load += ng.CF(tuple(imposed)) * gf.space.TestFunction() * ng.dx
            load.Assemble()
            gram = result["_charge_gram"]
            rhs = load.vec.FV().NumPy().copy()
            applied = (
                gram.apply_configured_demag(coefficients, True)
                + gram.apply_configured_geometry_mass(coefficients) / CHI
            )
            linear_residual = float(np.linalg.norm(applied - rhs) / np.linalg.norm(rhs))
            if not np.isfinite(linear_residual) or linear_residual > 1e-6:
                raise ArithmeticError(f"Linear true relative residual: {linear_residual:.6g}")
        points = np.asarray(OBSERVATIONS)
        computed = MU0 * (imposed + radia.Field(result, "h", points, algorithm="direct"))
        radii = np.linalg.norm(points, axis=1)
        directions = points / radii[:, None]
        axial = np.array([0., 0., magnetization])
        reference = MU0 * (
            imposed + (3 * directions * directions[:, 2, None] * magnetization - axial)
            / (3 * radii[:, None] ** 3)
        )
        difference = result["gfM"] - ng.CF(tuple(axial))
        error_sq = ng.Integrate(ng.InnerProduct(difference, difference), mesh, order=10)
        volume = ng.Integrate(ng.CF(1), mesh, order=10)
    error = np.linalg.norm(computed - reference, axis=1)
    scales = np.linalg.norm(reference, axis=1)
    return {
        "order": order, "geometry_order": geometry_order, "nonlinear": nonlinear,
        "elements": mesh.ne, "unknowns": result["gfM"].space.ndof,
        "iterations": result["iters"], "solver": result["linear_solver"],
        "linear_true_relative_residual": linear_residual,
        "nonlinear_solve_stats": result.get("nonlinear_solve_stats"),
        "newton_continuation": continuation if nonlinear else None,
        "newton_warmstart": warmstart if nonlinear else None,
        "preconditioner": result.get("preconditioner"),
        "setup_s": result["setup_wall_s"], "solve_s": result["solve_wall_s"],
        "total_s": result["total_wall_s_internal"], "volume": volume,
        "mean_M": np.asarray(result["M_avg"]).tolist(), "exact_axial_M": magnetization,
        "exterior_B": computed.tolist(), "exact_exterior_B": reference.tolist(),
        "exterior_relative_max": float(np.max(error / scales)),
        "exterior_relative_rms": float(np.linalg.norm(error) / np.linalg.norm(scales)),
        "interior_relative_rms": float(np.sqrt(error_sq / volume) / magnetization),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sha", required=True)
    parser.add_argument("--wheel-hash", required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--sizes", type=float, nargs="+", default=[0.6, 0.4, 0.25])
    parser.add_argument("--smoke", action="store_true")
    parser.add_argument("--hex-sizes", type=int, nargs="+")
    parser.add_argument("--resume", action="store_true")
    parser.add_argument("--body-reference", type=Path)
    parser.add_argument("--nonlinear-solver", choices=("energy-newton", "forward-newton", "picard-energy"), default="energy-newton")
    parser.add_argument("--material", choices=("linear", "nonlinear", "both"), default="both")
    parser.add_argument("--continuation", type=int, default=1)
    parser.add_argument("--warmstart", choices=("none", "linear", "picard"), default="none")
    parser.add_argument("--preconditioner", choices=("auto", "jacobi", "mass-riesz"), default="auto")
    args = parser.parse_args()
    ng.SetNumThreads(6)
    record = {
        "source_sha": args.sha, "wheel_sha256": args.wheel_hash,
        "order_3": f"order 3 not supported by the production capability table at {args.sha}",
        "versions": {key: importlib.metadata.version(key) for key in
                     ("radia", "ngsolve-radia", "netgen-mesher-radia", "mkl")},
        "threads": 6, "mkl_threads": os.environ.get("MKL_NUM_THREADS"),
        "affinity": "processor group 1, logical CPUs 8-19",
        "topology": "hex" if args.hex_sizes else "tet", "radius": 1, "H0_A_per_m": H0, "chi_linear": CHI, "chi0": CHI0,
        "saturation_law": "arctan", "Ms_A_per_m": MS,
        "observations": OBSERVATIONS, "primary_mesh_sizes": args.hex_sizes or args.sizes,
        "cases": [], "failures": [],
    }
    if args.resume:
        previous = json.loads(args.output.read_text(encoding="utf-8"))
        for key in ("source_sha", "wheel_sha256", "topology", "chi0"):
            if previous[key] != record[key]:
                raise ValueError(f"Cannot resume a record with a different {key}")
        record = previous
    completed = {
        (row["size"], row["geometry_order"], row["order"], row["nonlinear"])
        for row in record["cases"] + [
            failure for failure in record["failures"]
            if failure.get("nonlinear_solver", "energy-newton") == args.nonlinear_solver
            and failure.get("newton_continuation", 1) == args.continuation
            and failure.get("newton_warmstart", "none") == args.warmstart
            and failure.get("preconditioner", "auto") == args.preconditioner
        ]
    }

    def write_record():
        coordinate = (lambda row: row["size"]) if args.hex_sizes else (lambda row: -row["size"])
        groups = {}
        for row in record["cases"]:
            row.pop("observed_orders", None)
            if "primary_mesh_sizes" in record and row["size"] not in record["primary_mesh_sizes"]:
                continue
            key = (row["geometry_order"], row["order"], row["nonlinear"])
            groups.setdefault(key, []).append(row)
        for rows in groups.values():
            rows.sort(key=coordinate)
            for prior, row in zip(rows, rows[1:]):
                refinement = (
                    row["size"] / prior["size"] if args.hex_sizes
                    else prior["size"] / row["size"]
                )
                row["observed_orders"] = {
                    key: math.log(prior[key] / row[key]) / math.log(refinement)
                    for key in ("exterior_relative_max", "exterior_relative_rms", "interior_relative_rms")
                }
        record["cases"].sort(key=lambda row: (
            coordinate(row), row["geometry_order"], row["order"], row["nonlinear"],
        ))
        args.output.write_text(
            json.dumps(record, indent=2, allow_nan=False) + "\n",
            encoding="utf-8", newline="\n",
        )

    for size in args.hex_sizes or args.sizes:
        if not args.hex_sizes:
            mesh = ng.Mesh(OCCGeometry(Sphere(Pnt(0, 0, 0), 1)).GenerateMesh(maxh=size))
        for geometry_order in (1, 2):
            if args.hex_sizes:
                mesh = ogrid(size, geometry_order)
            elif geometry_order == 2:
                mesh.Curve(2)
            for order in ((1,) if args.smoke else (1, 2)):
                materials = {"linear": (False,), "nonlinear": (True,), "both": (False, True)}
                for nonlinear in (False,) if args.smoke else materials[args.material]:
                    if (size, geometry_order, order, nonlinear) in completed:
                        continue
                    print(size, geometry_order, order, nonlinear, flush=True)
                    try:
                        case = solve_case(
                            mesh, order, geometry_order, nonlinear,
                            args.nonlinear_solver, args.continuation,
                            args.warmstart, args.preconditioner,
                        )
                    except RuntimeError as error:
                        if not nonlinear or (
                            "tangent CG failed" not in str(error)
                            and "did NOT converge" not in str(error)
                            and "tangent solve exceeded the true residual limit" not in str(error)
                            and "Static cone tangent failed the true residual bound" not in str(error)
                            and "forward-newton residual line search exhausted" not in str(error)
                            and "forward-newton nonlinear iteration limit" not in str(error)
                            and "forward-newton quadrature and configured geometry masses differ" not in str(error)
                        ):
                            raise
                        record["failures"].append({
                            "size": size, "order": order, "geometry_order": geometry_order,
                            "nonlinear": nonlinear, "error": str(error),
                            "nonlinear_solver": args.nonlinear_solver,
                            "newton_continuation": args.continuation,
                            "newton_warmstart": args.warmstart,
                            "preconditioner": args.preconditioner,
                        })
                        write_record()
                        print(type(error).__name__, error, flush=True)
                        continue
                    case["size"] = size
                    record["cases"].append(case)
                    write_record()


    if args.body_reference:
        if not args.hex_sizes:
            raise ValueError("A body reference can only be compared with mapped hexes")
        body = json.loads(args.body_reference.read_text(encoding="utf-8"))
        if body["topology"] != "tet" or any(
            body[key] != record[key] for key in ("source_sha", "wheel_sha256", "chi0", "H0_A_per_m")
        ) or tuple(map(tuple, body["observations"])) != OBSERVATIONS:
            raise ValueError("Body and mapped records must use the same reference")
        comparisons = []
        for mapped in record["cases"]:
            if mapped["size"] != max(args.hex_sizes):
                continue
            for fitted in body["cases"]:
                if fitted["size"] != min(args.sizes) or any(
                    fitted[key] != mapped[key] for key in ("order", "geometry_order", "nonlinear")
                ):
                    continue
                norm = np.linalg.norm
                relative_b = norm(
                    np.asarray(mapped["exterior_B"]) - fitted["exterior_B"]
                ) / norm(mapped["exact_exterior_B"])
                relative_m = norm(
                    np.asarray(mapped["mean_M"]) - fitted["mean_M"]
                ) / abs(mapped["exact_axial_M"])
                comparisons.append({
                    "order": mapped["order"], "geometry_order": mapped["geometry_order"],
                    "nonlinear": mapped["nonlinear"], "body_maxh": fitted["size"],
                    "mapped_subdivisions": mapped["size"],
                    "exterior_B_relative_rms_difference": float(relative_b),
                    "mean_M_relative_difference": float(relative_m),
                })
        record["finest_route_comparison"] = comparisons
    write_record()

if __name__ == "__main__":
    main()
