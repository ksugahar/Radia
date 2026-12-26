"""Reduced-A + Kelvin versus mixed total/reduced Omega + Kelvin on one C-type mesh level.

Both FEM routes solve the same current-excited C-type magnet (same CoilBuilder source, same periodic Kelvin mesh, same
monotone PCHIP B(H) law. Reduced-A keeps div B = 0 and Omega keeps curl H = J. For a current-driven problem with a convex
energy, source work minus stored energy of the A route is a lower bound of the coenergy and the coenergy of H_Omega an
upper bound; both approach the true value under refinement. magnetic_energy.CoenergyBracket evaluates them so that the
coil field cancels outside the iron. The gap-centre Bz has no guaranteed order and is an observation.
analyze_energy_bracket.py reads one result per mesh level.

Run (one level):
python validation_test/c_type_three_engine/run_energy_bracket.py --mesh-dir <level dir> --output <json> --mode nonlinear
"""
from __future__ import annotations

import argparse
import importlib.util
import json
import platform
import sys
import time
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import run_three_engine as rte  # noqa: E402  (same imports, coil, points and solver wrappers as the 3-engine lane)

ng = rte.ng


def _load_energy():
    spec = importlib.util.spec_from_file_location("_radia_energy_validation", HERE / "magnetic_energy.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def gap_centre_b(fields: np.ndarray, points: np.ndarray) -> list[float]:
    """B at the gap centre (x = y = z = 0 is one of the observation points)."""
    k = int(np.argmin(np.linalg.norm(points, axis=1)))
    if np.linalg.norm(points[k]) > 1e-12:
        raise RuntimeError("observation points do not contain the gap centre")
    return fields[k].tolist()


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--mesh-dir", type=Path, required=True)
    p.add_argument("--output", type=Path, required=True)
    p.add_argument("--mode", choices=("linear", "nonlinear"), default="nonlinear")
    p.add_argument("--bh-table", type=Path, default=rte.DEFAULT_BH)
    p.add_argument("--mu-r", type=float, default=1000.0)
    p.add_argument("--fem-order", type=int, default=2)
    p.add_argument("--energy-quadrature-order", type=int, default=6)
    p.add_argument("--source-order", type=int, default=3, help="order of the coil field projection that equilibrates the upper bound")
    p.add_argument("--reduced-a-solver", default="bddc_ams")
    p.add_argument("--reduced-a-method", choices=("newton", "picard"), default="newton")
    p.add_argument("--reduced-a-relax", type=float, default=0.1)
    p.add_argument("--reduced-a-tolerance", type=float, default=1.0e-8, help="Newton decrement (J) or Picard change")
    p.add_argument("--nonlinear-tolerance", type=float, default=2.0e-5)
    p.add_argument("--gap-map", type=Path, help="write the bracket width of every element, to place the refinement")
    p.add_argument("--source-energy", type=float, help="U = int mu0 H_s^2 / 2 of this coil (J), from another mesh of the family")
    p.add_argument("--direct-upper", action="store_true", help="also integrate the coenergy of H_Omega directly")
    p.add_argument("--nonlinear-maximum-iterations", type=int, default=80)
    p.add_argument("--source-trace-tolerance", type=float, default=0.05)
    p.add_argument("--threads", type=int, default=0)
    o = p.parse_args()
    if o.threads > 0:
        ng.SetNumThreads(o.threads)

    mesh_dir = o.mesh_dir.resolve()
    report = json.loads((mesh_dir / "mesh_result.json").read_text(encoding="utf-8"))
    kelvin_vol = mesh_dir / "kelvin_domain.vol"
    if not report.get("passed", False):
        raise RuntimeError("mesh_result.json is not a passing Cubit mesh contract")
    if report["artifacts"]["kelvin_domain_vol_sha256"] != rte.sha256(kelvin_vol):
        raise RuntimeError("kelvin_domain.vol hash differs from mesh_result.json")
    nonlinear = o.mode == "nonlinear"
    material = np.loadtxt(o.bh_table, dtype=float)[:, :2].tolist() if nonlinear else o.mu_r
    coil, coil_manifest = rte.BuildCoil()
    points = rte.observation_points()
    mesh = ng.Mesh(str(kelvin_vol))
    if not rte.HasKelvinIdentification(mesh):
        raise RuntimeError("kelvin_domain.vol has no periodic point identification")
    physical_center = np.asarray(report["kelvin_physical_center_m"], dtype=float)
    kelvin_center = tuple((physical_center + np.asarray(rte.DetectKelvinOffset(mesh), dtype=float)).tolist())
    kelvin_radius = float(report["kelvin_radius_m"])

    energy = _load_energy()
    observer = energy.CoenergyBracket(mesh, material, o.energy_quadrature_order,
                                      kelvin_center=kelvin_center, kelvin_radius=kelvin_radius, source_order=o.source_order)

    common = dict(nonlinear=nonlinear, order=o.fem_order, nonlinear_tolerance=o.nonlinear_tolerance,
                  nonlinear_maximum_iterations=o.nonlinear_maximum_iterations, nonlinear_verbose=False,
                  kelvin_center=kelvin_center, kelvin_radius=kelvin_radius, points=points, energy_observer=observer)
    rows = {}
    started = time.perf_counter()
    rte.progress("engine_start", engine="reduced_a", mesh_elements=int(mesh.ne))
    field, diag = rte.solve_reduced_a(mesh, coil, material, linear_solver=o.reduced_a_solver, relax=o.reduced_a_relax,
                                      nonlinear_method=o.reduced_a_method,
                                      **{**common, "nonlinear_tolerance": o.reduced_a_tolerance})
    rows["reduced_a"] = (field, diag)
    print("reduced_a", diag["runtime_s"], "s, energy", diag["energy_evaluation_s"], "s", flush=True)
    rte.progress("engine_start", engine="mixed_total_reduced_omega", mesh_elements=int(mesh.ne))
    field, diag = rte.solve_omega(mesh, coil, material, source_trace_tolerance=o.source_trace_tolerance,
                                  **common)
    rows["mixed_total_reduced_omega"] = (field, diag)
    lower, width = (rows[k][1]["energy_observables"] for k in rows)
    print("mixed_total_reduced_omega", diag["runtime_s"], "s, energy", diag["energy_evaluation_s"], "s", flush=True)
    source_j = observer.source_energy(coil) if o.source_energy is None else o.source_energy
    bracket = {"source_energy_J": source_j, "source_energy_from": "this mesh" if o.source_energy is None else "argument",
               "lower_minus_source_J": lower["lower_minus_source_J"], "lower_regions_J": lower["regions_J"],
               "width_J": width["width_J"], "width_regions_J": width["regions_J"],
               "width_unequilibrated_J": width["width_unequilibrated_J"], "equilibration": width["equilibration"],
               "coenergy_lower_J": source_j + lower["lower_minus_source_J"]}
    bracket["coenergy_upper_J"] = bracket["coenergy_lower_J"] + bracket["width_J"]
    bracket["width_rel"] = bracket["width_J"] / bracket["coenergy_upper_J"]
    if o.direct_upper:      # needs the coil field at every point; costs hours on the edge meshes
        bracket["direct_upper_J"] = observer.direct_upper(coil)
        bracket["orthogonality_defect_J"] = bracket["coenergy_upper_J"] - bracket["direct_upper_J"]
    if o.gap_map:
        vertices = np.array([v.point for v in mesh.vertices])
        np.savez_compressed(o.gap_map, gap=observer.element_gap, material=np.array([e.mat for e in mesh.Elements(ng.VOL)]),
                            centroid=np.array([vertices[[v.nr for v in e.vertices]].mean(0) for e in mesh.Elements(ng.VOL)]))

    out = {}
    for name, (field, diag) in rows.items():
        stats = diag.get("nonlinear_stats") or {}
        out[name] = {
            "gap_centre_B_T": gap_centre_b(field, points),
            "linear_solver": diag.get("linear_solver"),
            "converged": bool(stats.get("converged", False)) if nonlinear else True,
            "nonlinear_iterations": stats.get("iterations"),
            "runtime_s": diag.get("runtime_s"), "energy_evaluation_s": diag.get("energy_evaluation_s"),
            "nonlinear_stats": {k: v for k, v in stats.items() if isinstance(v, (int, float, str, bool))},
            "source_trace": diag.get("source_trace"),
            "observation_B_T": np.asarray(field).tolist(),
        }
    result = {
        "schema": "radia.validation.c-type-energy-bracket.v2",
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "mode": o.mode, "fem_order": o.fem_order, "energy_quadrature_order": o.energy_quadrature_order,
        "mesh_level": mesh_dir.name, "kelvin_domain_vol_sha256": rte.sha256(kelvin_vol),
        "kelvin_elements": int(mesh.ne), "mu_r": None if nonlinear else o.mu_r,
        "bh_table_sha256": rte.sha256(o.bh_table) if nonlinear else None,
        "energy_contract": observer.contract, "coil": coil_manifest, "observation_points_m": points.tolist(),
        "engines": out, "bracket": bracket, "wall_s": time.perf_counter() - started,
        "platform_class": platform.system(), "radia_module": str(rte.radia.__file__),
        "runner_sha256": rte.sha256(Path(__file__)), "energy_implementation_sha256": rte.sha256(HERE / "magnetic_energy.py"),
    }
    o.output.parent.mkdir(parents=True, exist_ok=True)
    o.output.write_text(json.dumps(result, indent=1, default=float), encoding="utf-8")
    for name, row in out.items():
        print(f"{name:27s} Bz(0) {row['gap_centre_B_T'][2]*1e3:+.6f} mT  conv {row['converged']}", flush=True)
    print(f"bracket [{bracket['coenergy_lower_J']:.9e}, {bracket['coenergy_upper_J']:.9e}] J  width {bracket['width_J']:.4e} J "
          f"({bracket['width_rel']:.4%})  defect {bracket.get('orthogonality_defect_J')}", flush=True)


if __name__ == "__main__":
    main()
