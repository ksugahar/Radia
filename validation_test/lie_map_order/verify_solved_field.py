"""Measure map accuracy against Cartesian tracking through a solved dipole."""
import argparse
import json
from pathlib import Path
from time import perf_counter

import ngsolve as ng
from ngsolve.meshes import MakeStructured3DMesh
import numpy as np
import radia
from radia import beam

from cartesian_reference import cartesian_reference


def solved_dipole():
    coil = radia.Compound([
        radia.RacetrackCoil([0., 0., z], [.035, .045], [.10, .035],
                           .012, 12, "man", "z", 2e7)
        for z in (-.042, .042)
    ])
    mesh = MakeStructured3DMesh(
        hexes=True, nx=2, ny=2, nz=1,
        mapping=lambda u, v, w: (
            -.035 + .07*u, -.018 + .036*v, .014 + .005*v + .018*w))
    iron = radia.SoftIron(mesh, mu_r=100.)
    start = perf_counter()
    iron.Solve(coil, image="-z")
    solve_time = perf_counter() - start
    obj = radia.Compound([iron.container, coil])
    return obj, solve_time


def norm(value):
    return float(np.max(np.abs(value)))


def symplectic_defects(transfer, state):
    form = np.zeros((6, 6))
    for axis, sign in ((0, 1), (2, 1), (4, -1)):
        form[axis, axis + 1] = sign
        form[axis + 1, axis] = -sign
    h = 1e-6
    offsets = h * np.eye(6)
    jacobian = ((transfer.Track(state + offsets) -
                 transfer.Track(state - offsets)) / (2*h)).T
    return [norm(matrix.T @ form @ matrix - form)
            for matrix in (transfer.matrix, jacobian)]


def check_mutations(report):
    """Require each mutation to worsen an independently resolved comparison."""
    amplitudes = np.asarray(report["amplitudes"])
    floor = np.asarray(report["tracker_floor"])
    for order, record in report["orbit_errors"].items():
        baseline = np.asarray(record["errors"])
        resolved = (amplitudes <= .32768) & (baseline > floor)
        for name in ("without_bs", "without_highest_degree"):
            mutated = np.asarray(record[name])
            if not np.any(resolved & (mutated - baseline > floor)):
                raise RuntimeError(f"order {order} comparison did not detect {name}")


def verify(steps, reference_steps):
    obj, solve_time = solved_dipole()
    rigidity = 1.
    length = .24
    start = perf_counter()
    orbit = beam.DesignOrbit(obj, [-.12, 0, 0], [1, 0, 0], rigidity, length, steps)
    orbit_seconds = perf_counter() - start
    amplitudes = np.array([1., .8, .64, .512, .4096, .32768, .24, .16, .10, .06, .04])
    states = amplitudes[:, None] * np.array([.011, .035, .007, -.018, 0., .018])
    coarse = cartesian_reference(obj, orbit, states, reference_steps)
    reference = cartesian_reference(obj, orbit, states, 2*reference_steps)
    report = dict(solve_seconds=solve_time, orbit_seconds=orbit_seconds,
                  steps=steps, reference_steps=reference_steps,
                  amplitudes=amplitudes.tolist(), states=states.tolist(),
                  reference=reference.tolist(),
                  tracker_floor=np.max(abs(reference-coarse), axis=1).tolist())
    report["diagnostics"] = "Slopes and symplectic defects are measured and not judged."
    print(report["diagnostics"], flush=True)
    print("tracker floor", report["tracker_floor"], flush=True)
    start = perf_counter()
    fine = beam.LieMapFromField(obj, orbit, order=6, radius=.008)
    report["field_to_map_seconds"] = perf_counter() - start
    report["orbit_errors"] = {}
    for order in (2, 4, 6):
        field = np.ascontiguousarray(fine.field_taylor[:, :, :order+1, :order+1])
        map_start = perf_counter()
        transfer = beam.LieMap(field, length, rigidity, order)
        map_seconds = perf_counter() - map_start
        errors = np.max(np.abs(transfer.Evaluate(states) - reference), axis=1)
        slopes = np.diff(np.log(errors)) / np.diff(np.log(amplitudes))
        record = dict(map_seconds=map_seconds, errors=errors.tolist(), slopes=slopes.tolist(),
                      symplectic_defects=symplectic_defects(transfer, states[0]))
        for name in ("without_bs", "without_highest_degree"):
            mutation = field.copy()
            if name == "without_bs":
                mutation[:, 2] = 0.
            else:
                for i in range(order + 1):
                    mutation[:, :, i, order - i] = 0.
            changed = beam.LieMap(mutation, length, rigidity, order)
            record[name] = np.max(abs(changed.Evaluate(states) - reference), axis=1).tolist()
        report["orbit_errors"][order] = record
        print(order, record, flush=True)
    coarse_orbit = beam.DesignOrbit(obj, [-.12, 0, 0], [1, 0, 0], rigidity, length, steps//2)
    half = beam.LieMapFromField(obj, coarse_orbit, order=6, radius=.008)
    other_radius = beam.LieMapFromField(obj, orbit, order=6, radius=.010)
    split = beam.LieMapFromField(obj, orbit, order=6, radius=.008, breaks=(length/2,))
    baseline = fine.map.Evaluate(states)
    report.update(
        halved_stations=norm(half.map.Evaluate(states)-baseline),
        changed_radius=norm(other_radius.map.Evaluate(states)-baseline),
        split_intervals=norm(split.map.Evaluate(states)-baseline),
        radii={str(radius): dict(residual=norm(result.residual),
                                 uncertainty=[norm(u) for u in result.uncertainty])
               for radius, result in ((.008, fine), (.010, other_radius))})
    check_mutations(report)
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--steps", type=int, default=128)
    parser.add_argument("--reference-steps", type=int, default=256)
    parser.add_argument("--output", type=Path, required=True)
    arguments = parser.parse_args()
    ng.SetNumThreads(4)
    with ng.TaskManager():
        report = verify(arguments.steps, arguments.reference_steps)
    arguments.output.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
