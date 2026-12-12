"""Run the public bored copper cylinder against the independent A-form FEM."""

import argparse
import json
from pathlib import Path
import sys
import time

import ngsolve as ng
import numpy as np
from scipy.constants import mu_0

from radia.bem_axisym_sibc import AxisymmetricSIBC
from radia.bem_loop_extension import VectorPotentialFromFilaments
from radia.biot_savart import EvaluateSegmentMagneticFieldBatch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] /
                       "eddy_current_analytical_validation"))
from axisym_sibc_reference import solve as SolveFiniteElement


def compare():
    stamp = time.perf_counter()
    bore, outer, height = .0075, .025, .0125
    frequency, sigma = 1000., 5.8e7
    zs = (1 + 1j)*np.sqrt(2*np.pi*frequency*mu_0/(2*sigma))
    reference = SolveFiniteElement(bore=bore, outer=.3)
    fem_seconds = time.perf_counter() - stamp
    corners = np.array([[bore, -height], [outer, -height],
                        [outer, height], [bore, height]])
    azimuth = np.linspace(0, 2*np.pi, 721)
    offsets = [(0., 0., .25)] + [
        (.0005*np.sqrt(2/3)*np.cos(t), .0005*np.sqrt(2/3)*np.sin(t), .125)
        for t in np.arange(6)*np.pi/3
    ]
    paths, currents = [], []
    for dr, dz, weight in offsets:
        ring = np.column_stack(((.03+dr)*np.cos(azimuth),
                                (.03+dr)*np.sin(azimuth),
                                np.full_like(azimuth, dz)))
        paths.append(np.stack([ring[:-1], ring[1:]], axis=1))
        currents.append(weight)
    rows = []
    for resolution in (8, 16, 32):
        stamp = time.perf_counter()
        points = np.concatenate([
            np.linspace(a, b, resolution, endpoint=False)
            for a, b in zip(corners, np.roll(corners, -1, axis=0))])
        bem = AxisymmetricSIBC(points, closed=True,
                               carrier_anchor=((outer + bore)/2, 0))
        bem_seconds = time.perf_counter() - stamp
        stamp = time.perf_counter()
        nodes, weights = np.polynomial.legendre.leggauss(8)
        step = np.roll(points, -1, axis=0) - points
        quad = points[:, None, :] + (nodes[None, :, None]+1)/2*step[:, None, :]
        def xyz(rz):
            r, z = rz.reshape(-1, 2).T
            return np.column_stack([r, np.zeros_like(r), z])
        obs = xyz(quad)
        h = sum(w*EvaluateSegmentMagneticFieldBatch(path, obs) for path, w in zip(paths, currents))
        integrals = -np.einsum("eqd,ed,q->e", h[:, [0, 2]].reshape(quad.shape),
                              step, weights/2)
        incident = np.r_[0., np.cumsum(integrals[:-1])]
        flux = 2*np.pi*points[:, 0]*VectorPotentialFromFilaments(xyz(points), paths, currents)[:, 1]
        coil_seconds = time.perf_counter() - stamp
        stamp = time.perf_counter()
        actual = bem.Solve(incident, zs, frequency, incident_flux=flux)
        solve_seconds = time.perf_counter() - stamp
        dropped = bem.Solve(incident, zs, frequency, incident_flux=np.zeros_like(flux))
        rows.append({"panels": len(points), "power_W": actual["power"],
                     "signed_power_error": actual["power"]/reference["P_surface"] - 1,
                     "drop_flux_power_W": dropped["power"],
                     "drop_flux_signed_error": dropped["power"]/reference["P_surface"] - 1,
                     "current_A": [actual["loop_current"].real, actual["loop_current"].imag],
                     "wall_time_s": {"setup": bem_seconds, "coil": coil_seconds,
                                     "solve": solve_seconds}})
    return {"fem": reference, "fem_wall_time_s": fem_seconds, "meridian": rows}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    ng.SetNumThreads(1)
    with ng.TaskManager():
        result = compare()
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n",
                           encoding="utf-8")
