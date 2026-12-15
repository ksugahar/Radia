"""Generate same-input Fld and filament references with the installed CPU wheel."""
import argparse
import json
from pathlib import Path

import ngsolve
import numpy as np
import radia

from toolbox_field_oracle import main as filament_oracle


def generate(fld_inputs, output):
    cases = json.loads(fld_inputs.read_text(encoding="utf-8"))["cases"]
    ngsolve.SetNumThreads(1)
    results = {}
    for name in ("cuboid", "opposed_cuboid_pair"):
        case = cases[name]
        boxes = np.array(case["boxes"], dtype=np.float64).reshape(-1, 9)
        boxes[:, :6] *= 1e-3
        points = np.ascontiguousarray(case["points_mm"], dtype=np.float64) * 1e-3
        magnets = [radia.MagnetBox(row[:3], row[3:6], row[6:9]) for row in boxes]
        model = magnets[0] if len(magnets) == 1 else radia.Compound(magnets)
        with ngsolve.TaskManager():
            field = np.asarray(radia.Field(model, "b", points), dtype=np.float64)
        results[name] = {
            "boxes": boxes.tolist(),
            "points": points.tolist(),
            "bits": [f"{value:016x}" for value in field.ravel(order="F").view(np.uint64)],
        }

    with (output / "fld-oracle.json").open("x", encoding="utf-8", newline="\n") as file:
        json.dump(results, file)
        file.write("\n")
    filament_oracle(output / "filament-oracle.json")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("fld_inputs", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    generate(args.fld_inputs, args.output)


if __name__ == "__main__":
    main()
