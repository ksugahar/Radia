"""Replay the adopted PEEC series against the frozen independent fin reference."""
import argparse
import hashlib
import json
import math
from pathlib import Path
import runpy

RECORD = Path(__file__).resolve().parents[1]
ROOT = RECORD.parents[2]
COLUMNS = {"R": "R_ohm", "partial_L": "L_H", "root_heat": "root_heat_W_per_A2", "tip_heat": "tip_heat_W_per_A2"}


def read(path):
    return json.loads(path.read_text(encoding="utf-8"))


def reference_values(verdict_path=None):
    published = read(RECORD / "adoption-result.json")
    reference = read(RECORD / "reference-values.json")
    expected = {"schema": "radia.fin-peec-reference.v1", "source_sha": published["adoption_result"]["source_sha"],
                **{key: published[key] for key in ("original_verdict_sha256", "verdict_schema",
                                                  "script_sha256", "axifem_sha256", "reference")}}
    if reference != expected or not published["reference_resolved"] or published["physical_verdict"]["status"] != "PASS":
        raise ValueError("Frozen reference differs from the published adoption evidence")
    if verdict_path is not None:
        raw = verdict_path.read_bytes()
        if hashlib.sha256(raw).hexdigest() != reference["original_verdict_sha256"]:
            raise ValueError("Original verdict SHA-256 mismatch")
        archived = runpy.run_path(str(RECORD / "entry.py"))
        actual = archived["certified_reference"](json.loads(raw))
        if any(actual[key] != reference["reference"][key] for key in ("level", "ndof", "exterior_factor", *COLUMNS.values())):
            raise ValueError("Original verdict reference level differs")
    return reference


def evaluate(criterion, reference, levels):
    verdicts = {}
    for series in criterion["series"]:
        quantity = series["id"].removesuffix("-boundary-h")
        column = COLUMNS[quantity]
        expected = reference[column]
        errors = [abs(row[column] / expected - 1.0) for row in levels]
        widths = [row["boundary_h_mm"] for row in levels]
        if (series["level_ids"] != [f"{quantity}-h{h}" for h in widths]
                or (series["axis"], series["direction"], series["rate_model"], series["monotonicity"],
                    series["finest_threshold"]["operator"]) !=
                   ("boundary_h_mm", "decreasing", "log-ratio", "strict-decrease", "le")):
            raise ValueError("Unexpected fin criterion or mesh sequence")
        rates = [math.log(coarse / fine) / math.log(h1 / h2)
                 if math.isfinite(coarse) and coarse > fine > 0 and h1 > h2 > 0 else None
                 for coarse, fine, h1, h2 in zip(errors, errors[1:], widths, widths[1:])]
        passed = (len(rates) == 2 and all(rate is not None and rate >= series["minimum_rate"] for rate in rates)
                  and errors[-1] <= series["finest_threshold"]["value"])
        verdicts[quantity] = {"errors": errors, "rates": rates, "passed": passed}
    residuals_passed = all(0 <= row["true_relative_residual"] <= criterion["residual_threshold"] for row in levels)
    return {"status": "passed" if residuals_passed and all(v["passed"] for v in verdicts.values()) else "failed",
            "levels": levels, "checks": verdicts, "residuals_passed": residuals_passed}


def run(criterion, verdict_path=None):
    reference = reference_values(verdict_path)
    published = read(RECORD / "adoption-result.json")
    runner = runpy.run_path(str(ROOT / "validation_test/induction_heating/axisym_volume_peec_fin.py"))
    conditions = published["conditions"]
    levels = []
    for historic in published["peec_levels"]:
        h = historic["boundary_h_mm"]
        points, tris, region = runner["section_mesh"](conditions["radius_mm"], h, 0.5, 0.25)
        values = runner["solve_peec"](points, tris, region, conditions["frequency_hz"],
                                     conditions["sigma_S_per_m"], 1)
        levels.append({"boundary_h_mm": h, **values})
    return {"reference": reference, **evaluate(criterion, reference["reference"], levels)}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verdict", type=Path)
    parser.add_argument("--verify-reference", action="store_true")
    args = parser.parse_args()
    if args.verify_reference:
        print(json.dumps(reference_values(args.verdict), indent=2))
    else:
        result = run(read(RECORD / "record.json")["adoption"]["criterion"], args.verdict)
        print(json.dumps(result, indent=2, allow_nan=False))
        raise SystemExit(result["status"] != "passed")
