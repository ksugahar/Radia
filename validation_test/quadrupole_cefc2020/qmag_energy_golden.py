"""Judgement of the CEFC 2020 quadrupole golden: bracket summary, field summary, comparison of a new solve.

Needs no FEM package. ``run_qmag_energy_bracket.py`` makes the records.

Run: python qmag_energy_golden.py <result of run_qmag_energy_bracket.py>
"""
from __future__ import annotations

import hashlib
import json
import sys
from pathlib import Path

GOLDEN = Path(__file__).resolve().parent / "results" / "energy_bracket_golden.json"
WIDTH_LIMIT_PERCENT = 0.1       # approved limit on the finest mesh, judged after rounding to one decimal
FIELD_SPREAD = {"linear": {"c2_center_T": 1e-4, "c2_integral_Tm": 4e-4}, "nonlinear": {"c2_center_T": 1e-4, "c2_integral_Tm": 5e-4}}
# The same mesh and settings must repeat the golden far inside these relative differences. They are not accuracy limits.
REPEAT = {"lower_J": 1e-6, "upper_J": 1e-6, "width_J": 1e-3, "field": 1e-5}


def mesh_digest(path: Path) -> str:
    """Hash of a .vol file without its comment lines: the first one names the Netgen version, not the mesh."""
    lines = Path(path).read_bytes().replace(b"\r\n", b"\n").split(b"\n")
    return hashlib.sha256(b"\n".join(x for x in lines if not x.startswith(b"#"))).hexdigest()


def bounds(record: dict, source_energy_J: float) -> dict:
    lower = source_energy_J + record["lower_minus_U_J"]
    return {"lower_J": lower, "upper_J": lower + record["width_J"], "width_J": record["width_J"]}


def summarize_energy(records: dict, source_energy_J: float) -> dict:
    """Bounds of every mesh and the checks. One coil energy U is used for all meshes: it moves both bounds together."""
    levels = {}
    for family, rows in records.items():
        levels[family] = []
        for row in rows:
            b = bounds(row, source_energy_J)
            levels[family].append({"mesh": row["mesh"], "elements": row["elements"], "lower_J": b["lower_J"],
                                   "upper_J": b["upper_J"], "width_rel": b["width_J"] / b["upper_J"]})
    every = [row for rows in records.values() for row in rows]
    edge, finest = levels["edge"], levels["edge"][-1]

    def falls(values):
        return all(b < a for a, b in zip(values, values[1:]))

    return {
        "levels": levels,
        "reference": {"lower_J": finest["lower_J"], "upper_J": finest["upper_J"],
                      "midpoint_J": (finest["lower_J"] + finest["upper_J"]) / 2,
                      "half_width_J": (finest["upper_J"] - finest["lower_J"]) / 2},
        "checks": {
            "lower_below_upper": all(row["width_J"] >= 0 for row in every),
            "width_shrinks_scale": falls([r["width_rel"] for r in levels["scale"]]),
            "width_shrinks_edge": falls([r["width_rel"] for r in edge]),
            "bounds_nested_edge": falls([-r["lower_J"] for r in edge]) and falls([r["upper_J"] for r in edge]),
            "final_width_within_limit": round(100 * finest["width_rel"], 1) <= WIDTH_LIMIT_PERCENT,
            "direct_upper_agrees": all(abs(row["defect_J"]) <= 0.01 * row["width_J"] for row in every),
            "one_global_potential": all(abs(row["equilibration"]["reaction_orthogonality_J"]) <= 1e-9
                                        and row["equilibration"]["discontinuity_rel"] <= 1e-8 for row in every),
        },
    }


def summarize_field(records: dict, mode: str) -> dict:
    """Mean of reduced A and mixed Omega on the finest mesh, with the differences that support its stated spread."""
    meshes = {row["mesh"]: row for row in records["meshes"]}
    finest, repeats, out = meshes["s064e1"], ("s064e2", "s064e2r"), {}
    for name, spread in FIELD_SPREAD[mode].items():
        split = {mesh: row["Omega"][name] / row["A"][name] - 1 for mesh, row in meshes.items()}
        half = abs(split["s064e1"]) / 2
        sampling = max(row[name] for row in records["sampling"].values())
        change = max(abs(finest[k][name] / meshes[m][k][name] - 1) for m in repeats for k in ("A", "Omega"))
        two = [abs(split[m]) for m in repeats]
        out[name] = {
            "reference": (finest["A"][name] + finest["Omega"][name]) / 2, "relative_spread": spread, "omega_minus_A_rel": split,
            "half_difference_rel": half, "sampling_rel": sampling, "largest_change_2mm_to_1mm_rel": change,
            "checks": {"difference_shrinks": max(two) < abs(split["medium"]) and abs(split["s064e1"]) < min(two),
                       "half_difference_plus_sampling_within_spread": half + sampling <= spread,
                       "mesh_change_within_spread": change <= spread},
        }
    return out


def compare(result: dict, golden: dict) -> list[tuple[str, float, float, float, bool]]:
    """Rows (name, new, golden, relative difference, repeats) for the golden records with the mesh and settings of ``result``."""
    mode, rows = result["mode"], []
    names = {name for name, m in golden["meshes"].items() if m["content_sha256"] == result["mesh_content_sha256"]}

    def add(name, new, old, limit):
        rows.append((name, new, old, new / old - 1, abs(new / old - 1) <= limit))

    energy = [r for family in golden["modes"][mode]["records"].values() for r in family
              if r["mesh"] in names and all(r[k] == result[k] for k in ("bonus_intorder", "quadrature"))]
    field = [r for r in golden["field_observations"][mode]["records"]["meshes"]
             if r["mesh"] in names and r["bonus_intorder"] == result["bonus_intorder"]]
    if not energy and not field:
        raise ValueError("the golden has no record with this mesh and these settings")
    if energy:
        new, old = (bounds(r, golden["source_energy_J"]) for r in (result, energy[0]))
        for name in new:
            add(name, new[name], old[name], REPEAT[name])
        for k, name in enumerate(("A", "Omega")):
            add(f"B15_mT {name}", result["B15_mT"][k], energy[0]["B15_mT"][k], REPEAT["field"])
    if field:
        for k in ("A", "Omega"):
            for name in ("c2_center_T", "c2_integral_Tm"):
                add(f"{name} {k}", result["field"][k][name], field[0][k][name], REPEAT["field"])
    return rows


def main() -> int:
    result = json.loads(Path(sys.argv[1]).read_text(encoding="utf-8"))
    rows = compare(result, json.loads(GOLDEN.read_text(encoding="utf-8")))
    for name, new, old, rel, ok in rows:
        print(f"{name:22s} {new:.10g} golden {old:.10g} rel {rel:+.1e}{'' if ok else '  DIFFERS'}")
    return 0 if all(row[-1] for row in rows) else 1


if __name__ == "__main__":
    raise SystemExit(main())
