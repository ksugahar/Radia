"""Record spatial convergence of the first transverse cylinder BDF1 step."""

import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import time

import ngsolve as ng
import numpy as np
from netgen.occ import OCCGeometry, WorkPlane

from radia import MU0
from radia import _radia_pybind
from radia.vim._planar_transient_eddy import PreparePlanarTransientEddy

from references import independent_first_step, linear_bdf1_current


def run(output, threads):
    ng.SetNumThreads(threads)
    grid = np.linspace(-0.8, 0.8, 13)
    points = np.array([(x, y) for x in grid for y in grid if x*x + y*y <= 0.8**2])
    params = {
        "radius": 1., "conductivity": 1e6, "time_step": 0.5,
        "maxh_levels": [0.85, 0.4, 0.28], "threads": threads, "stencil": points.tolist(),
        "fields": {"linear": 1., "nonlinear": 3.},
        "magnetization_tables": {
            "linear": [[0., 0.], [50., 100.], [100., 200.]],
            "nonlinear": [[0., 0.], [0.5, 1.], [1.5, 1.7], [4., 2.5], [8., 3.]],
        },
        "reference_levels": [[0.24, 8.], [0.16, 10.]],
    }
    root = Path(__file__).resolve().parents[2]
    record = {
        "source_sha": subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=root, text=True).strip(),
        "native_sha256": hashlib.sha256(Path(_radia_pybind.__file__).read_bytes()).hexdigest(),
        "input_sha256": hashlib.sha256(json.dumps(params, sort_keys=True).encode()).hexdigest(),
        "parameters": params, "cases": {},
    }
    radius, conductivity, dt = (params[key] for key in ("radius", "conductivity", "time_step"))
    with ng.TaskManager():
        for name, drive in params["fields"].items():
            table = [[h, MU0 * (h + m)] for h, m in params["magnetization_tables"][name]]
            rows = []
            if name == "linear":
                reference = linear_bdf1_current(*points.T, radius, 3., conductivity, dt, drive)
                reference_info = {"kind": "modified Bessel solution"}
            else:
                references, levels = [], []
                for ref_h, outer_radius in params["reference_levels"]:
                    values, info = independent_first_step(
                        points, radius=radius, outer_radius=outer_radius, maxh=ref_h, order=3,
                        table=table, conductivity=conductivity, time_step=dt, drive=drive)
                    references.append(values)
                    levels.append({"maxh": ref_h, "outer_radius": outer_radius, **info})
                reference = references[-1]
                reference_info = {
                    "kind": "independent A_z finite element solve", "levels": levels,
                    "relative_change": float(np.linalg.norm(references[0] - reference)
                                             / np.linalg.norm(reference)),
                }
            for maxh in params["maxh_levels"]:
                geometry = OCCGeometry(WorkPlane().Circle(0, 0, radius).Face(), dim=2)
                mesh = ng.Mesh(geometry.GenerateMesh(maxh=maxh))
                started = time.perf_counter()
                transient = PreparePlanarTransientEddy(mesh, table, Conductivity=conductivity, TimeStep=dt)
                setup_time = time.perf_counter() - started
                started = time.perf_counter()
                step = transient.Advance(ng.CoefficientFunction((drive, 0.)), MU0 * drive * ng.y,
                                         InputJump=True)
                solve_time = time.perf_counter() - started
                current = np.array([step["Jz"](mesh(float(x), float(y))) for x, y in points])
                rows.append({
                    "maxh": maxh, "elements": mesh.ne, "setup_seconds": setup_time, "step_seconds": solve_time,
                    "relative_current_rms": float(np.linalg.norm(current - reference) / np.linalg.norm(reference)),
                    "net_current": step["net_current"].tolist(), "residual": step["residual"],
                    "joule_power_per_length": step["joule_power_per_length"],
                })
            for coarse, fine in zip(rows, rows[1:]):
                fine["observed_rate"] = float(np.log(coarse["relative_current_rms"] / fine["relative_current_rms"])
                                              / np.log(coarse["maxh"] / fine["maxh"]))
            record["cases"][name] = {"reference": reference_info, "levels": rows}
    output.write_text(json.dumps(record, indent=2) + "\n", encoding="utf-8", newline="\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--threads", type=int, default=1)
    options = parser.parse_args()
    run(options.output, options.threads)
