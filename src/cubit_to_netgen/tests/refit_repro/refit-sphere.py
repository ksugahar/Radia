"""Compare curving and refitting on a CSG sphere."""
import argparse
import json
import math
from pathlib import Path
import sys

import ngsolve as ng
import numpy as np
from netgen.csg import CSGeometry, Pnt, Sphere
from netgen.meshing import Mesh


def measure(mesh, order):
    rule = ng.IntegrationRule(ng.ET.TET, 2 * order + 4)
    points = mesh.MapToAllElements({ng.ET.TET: rule}, ng.VOL)
    jac = np.asarray(ng.specialcf.JacobianMatrix(3)(points)).reshape(mesh.ne, -1, 3, 3)
    det = np.linalg.det(jac)
    scale = np.prod(np.linalg.norm(jac, axis=-2), axis=-1)
    scaled = np.divide(det, scale, out=np.zeros_like(det), where=scale > 0)
    value = ng.Integrate(ng.CF(1), mesh, order=3 * order + 4)
    # Exact Dirichlet energy of u=x²/2: integral over the unit sphere of |grad u|².
    energy = ng.Integrate(ng.x**2, mesh, order=5 * order + 4)
    return {
        "volume": value,
        "volume_relative_error": abs(value / (4 * math.pi / 3) - 1),
        "dirichlet_energy": energy,
        "energy_relative_error": abs(energy / (4 * math.pi / 15) - 1),
        "min_sampled_scaled_jacobian": float(scaled.min()),
        "sampled_invalid_elements": int(np.any(det <= 0, axis=1).sum()),
    }


def run(scratch, refit):
    rows = []
    for maxh in (0.6, 0.35):
        source = CSGeometry()
        source.Add(Sphere(Pnt(0, 0, 0), 1))
        path = scratch / f"sphere-{maxh}.vol"
        source.GenerateMesh(maxh=maxh).Save(str(path))
        for order in range(1, 6):
            mesh = Mesh(dim=3)
            mesh.Load(str(path))
            mesh.SetGeometry(source)
            mesh.Curve(order)
            wrapped = ng.Mesh(mesh)
            before = measure(wrapped, order)
            stats = refit(mesh)
            after = measure(ng.Mesh(mesh), order)
            rows.append({"maxh": maxh, "elements": wrapped.ne, "order": order,
                         "curve": before, "curve_plus_refit": after, "refit": stats})
    coarse = [row for row in rows if row["maxh"] == 0.6 and row["order"] >= 3]
    curve = [row["curve"]["volume_relative_error"] for row in coarse]
    candidate = [row["curve_plus_refit"]["volume_relative_error"] for row in coarse]
    assert candidate[0] > candidate[1] > candidate[2], candidate
    assert candidate[2] < curve[2] and candidate[0] / candidate[2] > curve[0] / curve[2], (
        curve, candidate)
    assert all(row["curve_plus_refit"]["sampled_invalid_elements"] == 0 for row in rows)
    return rows


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--extension", type=Path, required=True)
    parser.add_argument("--scratch", type=Path, required=True)
    parser.add_argument("--report", type=Path, required=True)
    args = parser.parse_args()
    sys.path.insert(0, str(args.extension))
    from _netgen_curving import geometric_refit
    ng.SetNumThreads(1)
    args.scratch.mkdir(parents=True, exist_ok=True)
    with ng.TaskManager():
        result = run(args.scratch, geometric_refit)
    args.report.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
