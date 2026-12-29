"""Compare copper box decay times and uniform-field residues with exact modes."""
from __future__ import annotations

import json
import math

import numpy as np
from ngsolve import SetNumThreads, TaskManager
from ngsolve.meshes import MakeStructured3DMesh

from radia.maglev.mixed_galerkin import BulkFosterVectorViaEigen

from _cuboid_vector_reference import box_modes
from _validation_output import validation_output

MU_0 = 4 * math.pi * 1e-7
SIGMA_CU = 5.8e7
LENGTHS = (5e-3, 2e-3, 1e-3)
COUNT = 12


def main():
    SetNumThreads(2)
    runs = []
    for subdivisions, order in ((2, 2), (2, 3)):
        a, b, c = LENGTHS
        mesh = MakeStructured3DMesh(
            hexes=False, nx=5*subdivisions, ny=2*subdivisions, nz=subdivisions,
            mapping=lambda x, y, z: (a*x, b*y, c*z))
        with TaskManager():
            _, tau, g, _, lead, capture = BulkFosterVectorViaEigen(
                mesh, SIGMA_CU, MU_0, n_per_dir=COUNT, order=order,
                conductor_bnd=".*", return_capture=True)
        runs.append({
            "subdivisions_per_mm": subdivisions, "order": order, "elements": mesh.ne,
            "tau_us": (tau * 1e6).tolist(),
            "residue_diagonal": np.diagonal(g, axis1=1, axis2=2).tolist(),
            "leading_tau_us": [lead[k] * 1e6 for k in range(3)],
            "captured_residue_fraction": capture.tolist(),
        })
    exact_count = max(len(run["tau_us"]) for run in runs)
    exact_modes = box_modes(LENGTHS, SIGMA_CU, MU_0, exact_count)
    exact_lam, exact_g = map(np.array, zip(*exact_modes))
    exact_diagonal = np.diagonal(exact_g, axis1=1, axis2=2)
    dominant = np.argmax(exact_diagonal, axis=0)
    record = {
        "model": "Homogeneous interior conductor with zero tangential potential",
        "dimensions_m": LENGTHS,
        "sigma": SIGMA_CU,
        "mu": MU_0,
        "exact_tau_us": (1e6 / exact_lam).tolist(),
        "exact_residue_diagonal": exact_diagonal.tolist(),
        "exact_leading_tau_us": (1e6 / exact_lam[dominant]).tolist(),
        "runs": runs,
    }
    output = validation_output("cuboid_vector_bulk_results.json")
    output.write_text(json.dumps(record, indent=2, allow_nan=False) + "\n",
                      encoding="utf-8", newline="\n")
    print(f"Wrote {output}")


if __name__ == "__main__":
    main()
