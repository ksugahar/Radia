"""Measure rotational-cell closure and one-turn map composition."""
import argparse
import json
from pathlib import Path
from time import perf_counter

import ngsolve as ng
from netgen.occ import Axis, Box, Glue, OCCGeometry, Pnt, Vec
import numpy as np
import radia
from radia import beam


def verify():
    field = radia.BackgroundField(lambda point: (0., 0., .1))
    pole = Box(Pnt(.065, .003, .014), Pnt(.075, .011, .023))
    axis = Axis(Pnt(0., 0., 0.), Vec(0., 0., 1.))
    poles = Glue([pole.Rotate(axis, 45*i) for i in range(8)])
    mesh = ng.Mesh(OCCGeometry(poles).GenerateMesh(maxh=.012))
    iron = radia.SoftIron(mesh, mu_r=20.)
    iron.Solve(field, image="-z")
    magnet = radia.Compound([iron.container, field])
    original_field = radia.Field
    calls = 0

    def counted_field(*args, **kwargs):
        nonlocal calls
        calls += 1
        return original_field(*args, **kwargs)

    angle = np.pi/4
    rigidity = -.004
    radia.Field = counted_field
    start = perf_counter()
    try:
        orbit = beam.PeriodicDesignOrbit(magnet, rigidity, angle, .04, steps=16)
    finally:
        radia.Field = original_field
    seconds = perf_counter() - start
    rotation = np.array([[np.cos(angle), -np.sin(angle), 0.],
                         [np.sin(angle), np.cos(angle), 0.], [0., 0., 1.]])
    position_error = np.linalg.norm(orbit.positions[-1] - rotation @ orbit.positions[0])
    tangent_error = np.linalg.norm(orbit.tangents[-1] - rotation @ orbit.tangents[0])
    cell = beam.LieMapFromField(magnet, orbit, order=2, radius=.004).map
    turn = cell @ cell
    turn = turn @ turn
    turn = turn @ turn
    return dict(seconds=seconds, field_calls=calls, length=orbit.path_length_stations[-1],
                position_error=position_error, tangent_error=tangent_error,
                cell_matrix=cell.matrix.tolist(), one_turn_matrix=turn.matrix.tolist(),
                composition_error=float(np.max(abs(
                    turn.matrix - np.linalg.matrix_power(cell.matrix, 8)))))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    arguments = parser.parse_args()
    ng.SetNumThreads(4)
    with ng.TaskManager():
        report = verify()
    arguments.output.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
