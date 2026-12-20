"""Measure the fixed-box lattice optimizer and its trial-solve oracle."""

import argparse
import json
from pathlib import Path
from time import perf_counter

import ngsolve as ng
import numpy as np

from radia.vim import LatticeSolve
from radia.vim._solve import _h_solve_mass_riesz
from radia.vim.lattice_topology import (
    _field_problem, _lattice_mesh, _LatticeTopologyProblem, _remove_lattice_cell,
)


MU0 = 4e-7 * np.pi
MU_R = 1000.0
ORIGIN = np.full(3, -0.5)
APPLIED = np.array([0.0, 0.0, 200000.0])
PROBES = np.array([[0.75, 0.16, 0.22], [-0.27, 0.72, -0.18], [0.25, -0.13, -0.77]])
TARGET = np.array([[0.04, -0.025, 0.01], [-0.03, 0.015, 0.005], [0.02, -0.025, 0.045]])
H = np.linspace(0.0, 1e7, 12)
TABLE = np.column_stack((H, MU0 * MU_R * H))
BYTE_LIMIT = 8 * 2**30


def objective(induced):
    return float(np.linalg.norm(induced - TARGET) ** 2)


def write(output, record):
    temporary = output.with_suffix(".tmp")
    temporary.write_text(json.dumps(record, indent=2) + "\n", encoding="utf-8", newline="\n")
    temporary.replace(output)


def fixed_box(n, steps, output, cold):
    mask = np.ones((n,) * 3, dtype=bool)
    start = perf_counter()
    problem = _LatticeTopologyProblem(mask, ORIGIN, 1 / n, PROBES, APPLIED, TABLE, BYTE_LIMIT)
    record = dict(n=n, setup_s=perf_counter() - start, steps=[], warm_start=not cold)
    state = adjoint = None
    for _ in range(steps):
        start = perf_counter()
        produced, gradient, state, adjoint, _, _ = problem.evaluate(
            mask, TARGET, None if cold else state, None if cold else adjoint,
        )
        lp_start = perf_counter()
        index = _remove_lattice_cell(mask, gradient)
        record["steps"].append(dict(
            problem.timings, objective=objective(produced), removed=index,
            lp_s=perf_counter() - lp_start, total_s=perf_counter() - start,
        ))
        write(output, record)
    record["total_s"] = record["setup_s"] + sum(row["total_s"] for row in record["steps"])
    record["projected_k1000_s"] = record["setup_s"] + 1000 * float(
        np.mean([row["total_s"] for row in record["steps"]])
    )
    write(output, record)


def trials(n, steps, output):
    mask = np.ones((n,) * 3, dtype=bool)

    def evaluate(pattern):
        mesh = _lattice_mesh(pattern, ORIGIN, 1 / n)
        induced, _ = _field_problem(mesh, PROBES, APPLIED, TABLE, lambda mesh, **kwargs: LatticeSolve(
            mesh, Backend="cpu", ByteLimit=BYTE_LIMIT, **kwargs,
        ))
        return objective(induced)

    started = perf_counter()
    current = evaluate(mask)
    record = dict(n=n, setup_s=perf_counter() - started, steps=[])
    write(output, record)
    for _ in range(steps):
        start = perf_counter()
        row = dict(objective=current, trials=[])
        record["steps"].append(row)
        for cell in np.flatnonzero(mask):
            trial = mask.copy()
            trial.flat[cell] = False
            trial_start = perf_counter()
            score = evaluate(trial)
            row["trials"].append(dict(cell=int(cell), objective=score, seconds=perf_counter()-trial_start))
            write(output, record)
        costs = np.array([entry["objective"] for entry in row["trials"]])
        removed = _remove_lattice_cell(mask, current - costs)
        current = next(entry["objective"] for entry in row["trials"] if entry["cell"] == removed)
        row.update(removed=removed, total_s=perf_counter() - start)
        write(output, record)


def finite_difference(n, output):
    mask = np.ones((n,) * 3, dtype=bool)
    problem = _LatticeTopologyProblem(mask, ORIGIN, 1 / n, PROBES, APPLIED, TABLE, BYTE_LIMIT)
    induced, derivative, state, _, _, _ = problem.evaluate(mask, TARGET)
    fes = problem.space
    local = ng.L2(problem.mesh, order=0)
    scale = ng.GridFunction(local)
    u, v = fes.TnT()
    mass = ng.BilinearForm(fes)
    mass += scale * u * v * ng.dx
    density = np.ones(fes.mesh.ne)

    def perturbed_objective(cell, delta):
        density[cell] = 1.0 + delta
        scale.vec.FV().NumPy()[:] = 1.0 / ((MU_R - 1.0) * density)
        mass.Assemble()
        result = _h_solve_mass_riesz(
            problem.gram, mass.mat, fes.ndof, 1.0, problem.load, 1e-13, 4000, x0=state,
        )
        density[cell] = 1.0
        return objective(problem.probe_loads @ np.asarray(result["m"]))

    cells = np.argsort(np.abs(derivative))[-16:]
    rows = []
    for cell in cells:
        step = 1e-3
        central = (perturbed_objective(cell, step) - perturbed_objective(cell, -step)) / (2 * step)
        value = float(derivative[cell])
        rows.append(dict(cell=int(cell), analytic=value, central=central,
                         relative=abs(central-value)/abs(central)))
    record = dict(n=n, objective=objective(induced), sample="16 largest absolute sensitivities",
                  max_relative=max(row["relative"] for row in rows), cells=rows)
    write(output, record)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("adjoint", "trials", "finite-difference"))
    parser.add_argument("n", type=int, choices=(6, 10, 20, 30))
    parser.add_argument("output", type=Path)
    parser.add_argument("--steps", type=int, default=10)
    parser.add_argument("--cold", action="store_true")
    args = parser.parse_args()
    ng.SetNumThreads(8)
    with ng.TaskManager():
        if args.mode == "adjoint":
            fixed_box(args.n, args.steps, args.output, args.cold)
        elif args.mode == "trials":
            trials(args.n, args.steps, args.output)
        else:
            finite_difference(args.n, args.output)


if __name__ == "__main__":
    main()
