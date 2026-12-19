"""Aggregate run_energy_bracket.py results over a mesh family and report the A / Omega ordering.

For each level: coenergy W'_A <= W'_Omega and the order of |Bz| at the gap centre. W'_Omega (coenergy of H_Omega) is an
upper bound; W'_A is the coenergy density at H(B_A), an empirical value, not the variational lower bound
int J.A - W(B_A), so the ordering checks are measurements. Across levels: W'_A should not decrease and W'_Omega should not increase
under refinement, so the interval [W'_A, W'_Omega] shrinks.

python validation_test/c_type_three_engine/analyze_energy_bracket.py --output summary.json level1.json level2.json ...
(files ordered coarse to fine)
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path


def summarize(records: list[dict]) -> dict:
    rows = []
    for r in records:
        a, o = r["engines"]["reduced_a"], r["engines"]["mixed_total_reduced_omega"]
        wa, wo = a["coenergy_J"], o["coenergy_J"]
        ba, bo = abs(a["gap_centre_B_T"][2]), abs(o["gap_centre_B_T"][2])
        rows.append({
            "level": r["mesh_level"], "kelvin_elements": r["kelvin_elements"],
            "coenergy_A_J": wa, "coenergy_Omega_J": wo, "coenergy_interval_rel": (wo - wa) / (0.5 * (wa + wo)),
            "energy_A_J": a["energy_J"], "energy_Omega_J": o["energy_J"],
            "abs_Bz_A_T": ba, "abs_Bz_Omega_T": bo, "Bz_interval_rel": (bo - ba) / (0.5 * (ba + bo)),
            "coenergy_bracketed": wa <= wo, "Bz_A_below_Omega": ba <= bo,
            "converged": bool(a["converged"] and o["converged"]),
        })
    mono = lambda key, sign: all(sign * (y[key] - x[key]) >= 0 for x, y in zip(rows, rows[1:]))
    widths = [x["coenergy_interval_rel"] for x in rows]
    return {
        "schema": "radia.validation.c-type-energy-bracket-summary.v1",
        "mode": records[0]["mode"], "fem_order": records[0]["fem_order"],
        "levels": rows,
        "checks": {
            "all_converged": all(x["converged"] for x in rows),
            "coenergy_bracketed_every_level": all(x["coenergy_bracketed"] for x in rows),
            "coenergy_A_nondecreasing": mono("coenergy_A_J", +1),
            "coenergy_Omega_nonincreasing": mono("coenergy_Omega_J", -1),
            "coenergy_interval_shrinks": all(b < a for a, b in zip(widths, widths[1:])),
        },
        "observations": {   # not guaranteed by theory
            "Bz_A_below_Omega_every_level": all(x["Bz_A_below_Omega"] for x in rows),
            "abs_Bz_A_nondecreasing": mono("abs_Bz_A_T", +1),
            "abs_Bz_Omega_nonincreasing": mono("abs_Bz_Omega_T", -1),
        },
    }


GOLDEN_KEYS = ("gap_centre_B_T", "energy_J", "coenergy_J", "H_dot_B_J", "fenchel_gap_J", "converged",
               "nonlinear_iterations", "runtime_s", "energy_evaluation_s")
RECORD_KEYS = ("mesh_level", "kelvin_elements", "mode", "fem_order", "energy_quadrature_order", "mu_r",
               "kelvin_domain_vol_sha256", "bh_table_sha256", "runner_sha256", "energy_implementation_sha256",
               "generated_at_utc", "wall_s")


def golden_series(name: str, records: list[dict]) -> dict:
    """One golden series: slim per-level records (values, iterations, times, hashes) and their summary."""
    slim = [{**{k: r.get(k) for k in RECORD_KEYS},
             "engines": {n: {k: e.get(k) for k in GOLDEN_KEYS} for n, e in r["engines"].items()}} for r in records]
    return {"name": name, "levels": [r["mesh_level"] for r in slim], "records": slim, "summary": summarize(slim)}


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--output", type=Path, required=True)
    p.add_argument("results", type=Path, nargs="+")
    o = p.parse_args()
    s = summarize([json.loads(f.read_text(encoding="utf-8")) for f in o.results])
    o.output.write_text(json.dumps(s, indent=1) + "\n", encoding="utf-8")
    for x in s["levels"]:
        print(f"{x['level']:7s} {x['kelvin_elements']:7d}  W'A {x['coenergy_A_J']:.6e}  W'Om {x['coenergy_Omega_J']:.6e} "
              f"({x['coenergy_interval_rel']:+.2e})  |Bz| A {x['abs_Bz_A_T']*1e3:.3f}  Om {x['abs_Bz_Omega_T']*1e3:.3f} mT")
    print(json.dumps({"checks": s["checks"], "observations": s["observations"]}, indent=1))


if __name__ == "__main__":
    main()
