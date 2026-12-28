"""Coenergy bounds and quadrupole field of the CEFC 2020 magnet from reduced A and mixed total/reduced Omega.

Both formulations use one mesh with the Kelvin exterior, one coil field and one iron law. Reduced A gives the lower and
mixed Omega the upper bound of the coenergy (see the bracket section of ../c_type_three_engine/README.md). The field on
r = 15 mm gives the quadrupole component c2 at z = 0 and its integral over z = -150..150 mm.

Run: python run_qmag_energy_bracket.py --mesh <kelvin.vol> --mesh-name s064 --mode nonlinear --output <json>
then python qmag_energy_golden.py <json> compares it with the golden record of the same mesh.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
C_TYPE = HERE.parent / "c_type_three_engine"
sys.path[:0] = [str(HERE.parents[1] / "src"), str(C_TYPE), str(HERE)]

RADIUS_M, ANGLES = 0.015, 64
PANELS_M = np.array([0, 15, 22, 27, 30, 36, 45, 60, 80, 110, 150]) * 1e-3


def field_points() -> tuple[np.ndarray, np.ndarray]:
    """Circles of radius 15 mm at z = 0 and at 4 Gauss nodes per panel on both sides; weights of the z integral."""
    x, w = np.polynomial.legendre.leggauss(4)
    a, b = PANELS_M[:-1, None], PANELS_M[1:, None]
    z, weight = ((a + b) / 2 + (b - a) / 2 * x).ravel(), ((b - a) / 2 * w).ravel()
    z, weight = np.concatenate([[0.0], z, -z]), np.concatenate([[0.0], weight, weight])
    t = 2 * np.pi * np.arange(ANGLES) / ANGLES
    return np.array([[RADIUS_M * np.cos(u), RADIUS_M * np.sin(u), s] for s in z for u in t]), weight


def quadrupole(field: np.ndarray, weight: np.ndarray) -> dict:
    """c2 of B_y + i B_x = sum c_n ((x + i y) / r)^(n-1)."""
    t = 2 * np.pi * np.arange(ANGLES) / ANGLES
    c2 = (field[:, 1] + 1j * field[:, 0]).reshape(len(weight), ANGLES) @ np.exp(-1j * t) / ANGLES
    return {"c2_center_T": float(abs(c2[0])), "c2_integral_Tm": float(abs(weight @ c2))}


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--mesh", type=Path, required=True)
    p.add_argument("--mesh-name", required=True)
    p.add_argument("--mode", choices=("linear", "nonlinear"), default="nonlinear")
    p.add_argument("--source-bonus", type=int, default=4, help="extra integration order of the coil field in mixed Omega")
    p.add_argument("--energy-quadrature-order", type=int, default=6)
    p.add_argument("--threads", type=int, default=8)
    p.add_argument("--output", type=Path, required=True)
    o = p.parse_args()
    import magnetic_energy
    import qmag_energy_golden
    import ngsolve as ng
    import qmag_case
    import run_three_engine as rte

    ng.SetNumThreads(o.threads)
    started, nonlinear = time.perf_counter(), o.mode == "nonlinear"
    mesh = ng.Mesh(str(o.mesh))
    kelvin = dict(kelvin_center=tuple(map(float, rte.DetectKelvinOffset(mesh))), kelvin_radius=0.16)
    coil, _ = qmag_case.build_qmag_coils(qmag_case.DESIGN_CURRENT_DENSITY_A_PER_MM2)
    law = qmag_case.load_bh_table() if nonlinear else 1000.0
    s, g = RADIUS_M / 2**0.5, 2e-5      # eight points around (15 mm, 45 degrees, z = 0), off the mesh seam
    near = np.array([[s + a * g, s + b * g, c * g] for a in (-1, 1) for b in (-1, 1) for c in (-1, 1)])
    circles, weight = field_points()
    observer = magnetic_energy.CoenergyBracket(mesh, law, o.energy_quadrature_order, source_order=3, **kelvin)
    common = dict(nonlinear=nonlinear, order=2, nonlinear_maximum_iterations=80, nonlinear_verbose=False,
                  points=np.concatenate([near, circles]), energy_observer=observer, **kelvin)
    b_a, d_a = rte.solve_reduced_a(mesh, coil, law, linear_solver="bddc_ams", relax=0.1, nonlinear_method="newton",
                                   nonlinear_tolerance=1e-8, **common)
    print("reduced A", round(d_a["runtime_s"]), "s", flush=True)
    b_o, d_o = rte.solve_omega(mesh, coil, law, source_trace_tolerance=0.05, nonlinear_tolerance=2e-5,
                               bonus_intorder=o.source_bonus, **common)
    print("mixed Omega", round(d_o["runtime_s"]), "s", flush=True)
    fields, stats = [np.asarray(b) for b in (b_a, b_o)], [d.get("nonlinear_stats") or {} for d in (d_a, d_o)]
    if nonlinear and not all(q.get("converged") for q in stats):
        raise RuntimeError("a nonlinear solve did not converge")
    lower, width = d_a["energy_observables"], d_o["energy_observables"]
    u = observer.source_energy(coil)
    result = {
        "schema": "radia.validation.quadrupole-energy-bracket.v1", "mesh": o.mesh_name, "mode": o.mode,
        "bonus_intorder": o.source_bonus, "quadrature": o.energy_quadrature_order, "elements": int(mesh.ne),
        "vol_sha256": hashlib.sha256(o.mesh.read_bytes()).hexdigest(),
        "mesh_content_sha256": qmag_energy_golden.mesh_digest(o.mesh),
        "energy_sha256": hashlib.sha256((C_TYPE / "magnetic_energy.py").read_bytes()).hexdigest(),
        "U_mesh_J": u, "lower_minus_U_J": lower["lower_minus_source_J"], "width_J": width["width_J"],
        "defect_J": u + lower["lower_minus_source_J"] + width["width_J"] - observer.direct_upper(coil),
        "equilibration": width["equilibration"], "converged": [q.get("converged") for q in stats],
        "iterations": [q.get("iterations") for q in stats],
        "trace_residual": d_o["source_trace"]["iron_relative_tangential_residual"],
        "B15_mT": [float(qmag_case.b_perp(b[:8]).mean() * 1e3) for b in fields],
        "field": {k: quadrupole(b[8:], weight) for k, b in zip(("A", "Omega"), fields)},
        "solve_s": [d_a["runtime_s"], d_o["runtime_s"]], "wall_s": time.perf_counter() - started,
    }
    o.output.parent.mkdir(parents=True, exist_ok=True)
    o.output.write_text(json.dumps(result, indent=1, default=float), encoding="utf-8")
    print(json.dumps({k: result[k] for k in ("mesh", "mode", "lower_minus_U_J", "width_J", "defect_J", "B15_mT", "field")}))


if __name__ == "__main__":
    main()
