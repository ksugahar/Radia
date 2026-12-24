"""Judge run_energy_bracket.py results: coenergy bounds of reduced A and total Omega over the C-type meshes.

Two refinement series are judged separately, because local edge refinement is no continuation of a uniform scale: the
scale family, and the edge series that starts from the finest mesh of the scale family. The criterion (approved by the
user, 2026-12-24): lower <= upper on every mesh, the width shrinks along each series, and it is at most 0.1 % of the
upper bound on the last mesh of the edge series.

U = int mu0 H_s^2 / 2 is a property of the coil alone, so every bound uses the U of one named record.

python validation_test/c_type_three_engine/analyze_energy_bracket.py --output golden.json --scale a.json b.json ... --edge c.json ...
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

WIDTH_LIMIT = 1.0e-3
DEFECT_LIMIT = 0.05     # orthogonality defect over width, where the upper bound was also integrated directly
RECORD_KEYS = ("mesh_level", "kelvin_elements", "mode", "fem_order", "energy_quadrature_order", "mu_r",
               "kelvin_domain_vol_sha256", "bh_table_sha256", "runner_sha256", "energy_implementation_sha256",
               "generated_at_utc", "wall_s", "bracket")
ENGINE_KEYS = ("gap_centre_B_T", "linear_solver", "converged", "nonlinear_iterations", "nonlinear_stats", "source_trace",
               "runtime_s", "energy_evaluation_s")
SAME = ("mode", "fem_order", "energy_quadrature_order", "mu_r", "bh_table_sha256")


def slim(record: dict) -> dict:
    return {**{k: record.get(k) for k in RECORD_KEYS},
            "engines": {n: {k: e.get(k) for k in ENGINE_KEYS} for n, e in record["engines"].items()}}


def summarize(scale: list[dict], edge: list[dict]) -> dict:
    """``edge`` continues the last scale record."""
    records = [*scale, *edge]
    if len(scale) < 2 or not edge:
        raise ValueError("at least two scale levels and one edge mesh are needed")
    if any(r[k] != scale[0][k] for r in records for k in SAME):
        raise ValueError("the records do not share mode, order, quadrature and material")
    source = scale[-1]["bracket"]["source_energy_J"]
    rows = []
    for r in records:
        b, (a, o) = r["bracket"], (r["engines"][k] for k in ("reduced_a", "mixed_total_reduced_omega"))
        lower = source + b["lower_minus_source_J"]
        upper = lower + b["width_J"]
        defect = b.get("orthogonality_defect_J")
        rows.append({
            "level": r["mesh_level"], "kelvin_elements": r["kelvin_elements"],
            "coenergy_lower_J": lower, "coenergy_upper_J": upper, "width_J": b["width_J"], "width_rel": b["width_J"] / upper,
            "defect_over_width": None if defect is None else defect / b["width_J"],
            "abs_Bz_A_T": abs(a["gap_centre_B_T"][2]), "abs_Bz_Omega_T": abs(o["gap_centre_B_T"][2]),
            "converged": bool(a["converged"] and o["converged"]),
        })
    series = {"scale": rows[:len(scale)], "edge": rows[len(scale) - 1:]}
    falls = lambda key, sign, s: all(sign * (y[key] - x[key]) > 0 for x, y in zip(s, s[1:]))
    checked = [abs(x["defect_over_width"]) for x in rows if x["defect_over_width"] is not None]
    return {
        "source_energy_J": source, "source_energy_level": scale[-1]["mesh_level"],
        "levels": rows, "series": {k: [x["level"] for x in s] for k, s in series.items()},
        "checks": {
            "all_converged": all(x["converged"] for x in rows),
            "lower_below_upper": all(x["width_J"] >= 0 for x in rows),
            **{f"width_shrinks_{k}": falls("width_rel", -1, s) for k, s in series.items()},
            "final_width_within_limit": rows[-1]["width_rel"] <= WIDTH_LIMIT,
            "direct_upper_agrees": bool(checked) and max(checked) <= DEFECT_LIMIT,
        },
        "observations": {   # local remeshing gives no nested spaces, so neither endpoint has to move monotonically
            **{f"lower_rises_{k}": falls("coenergy_lower_J", +1, s) for k, s in series.items()},
            **{f"upper_falls_{k}": falls("coenergy_upper_J", -1, s) for k, s in series.items()},
        },
    }


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--output", type=Path, required=True)
    p.add_argument("--scale", type=Path, nargs="+", required=True, help="scale family, coarse to fine")
    p.add_argument("--edge", type=Path, nargs="+", required=True, help="edge-refined meshes, coarse to fine")
    o = p.parse_args()
    scale, edge = ([slim(json.loads(f.read_text(encoding="utf-8"))) for f in files] for files in (o.scale, o.edge))
    s = summarize(scale, edge)
    o.output.write_text(json.dumps({"schema": "radia.validation.c-type-energy-bracket-golden.v2", "scale": scale,
                                    "edge": edge, "summary": s}, indent=1) + "\n", encoding="utf-8")
    for x in s["levels"]:
        d = "" if x["defect_over_width"] is None else f"  defect/width {x['defect_over_width']:+.1e}"
        print(f"{x['level']:7s} {x['kelvin_elements']:7d}  [{x['coenergy_lower_J']:.6f}, {x['coenergy_upper_J']:.6f}] J  "
              f"width {x['width_rel']:.4%}  |Bz| A {x['abs_Bz_A_T']*1e3:.3f}  Om {x['abs_Bz_Omega_T']*1e3:.3f} mT{d}")
    print(json.dumps({"checks": s["checks"], "observations": s["observations"]}, indent=1))


if __name__ == "__main__":
    main()
