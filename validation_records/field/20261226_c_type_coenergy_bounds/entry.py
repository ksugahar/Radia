"""Recheck the stored C-type coenergy bounds against the approved 0.1 % width."""
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[3]
RESULTS = ROOT / "validation_test/c_type_three_engine/results"
LIMIT = 1e-3


def series(levels, size):
    rows = [(row[size], row["coenergy_lower_J"], row["coenergy_upper_J"]) for row in levels]
    widths = [(upper - lower) / upper for _, lower, upper in rows]
    ordered = all(lower <= upper for _, lower, upper in rows)
    tighter = all(b < a for a, b in zip(widths, widths[1:]))
    return {"elements": [row[0] for row in rows], "width_rel": widths,
            "ordered": ordered, "width_shrinks": tighter,
            "pass": ordered and tighter and widths[-1] <= LIMIT}


def evaluate():
    golden = json.loads((RESULTS / "coenergy_golden_currents.json").read_text(encoding="utf-8"))
    report = {"limit": LIMIT, "ten_currents": {
        str(row["ampere_turns"]): series(row["levels"], "tets") for row in golden["currents"]}}
    for name, stem in (("nonlinear_mesh_series", "energy_bracket_golden"),
                       ("linear_mesh_series", "energy_bracket_linear_golden")):
        data = json.loads((RESULTS / f"{stem}.json").read_text(encoding="utf-8"))
        report[name] = series(data["summary"]["levels"], "kelvin_elements")
    report["pass"] = all(row["pass"] for row in
                         [*report["ten_currents"].values(), report["nonlinear_mesh_series"],
                          report["linear_mesh_series"]])
    return report


if __name__ == "__main__":
    actual = evaluate()
    path = Path(__file__).with_name("result.json")
    if "--write" in sys.argv:
        path.write_bytes((json.dumps(actual, indent=1) + "\n").encode())
    expected = json.loads(path.read_text(encoding="utf-8"))
    if actual != expected or not actual["pass"]:
        raise SystemExit(f"C-type coenergy bounds: actual={actual} expected={expected}")
    print("PASS")
