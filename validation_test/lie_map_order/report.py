"""Compare the independent CAS probe and report amplitude-halving slopes."""

import argparse
import json
import math
from pathlib import Path


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("validation", type=Path)
    parser.add_argument("oracle_probe", type=Path)
    parser.add_argument("--general-probe", type=Path)
    args = parser.parse_args()
    validation = json.loads(args.validation.read_text(encoding="utf-8-sig"))
    expected = json.loads(Path(__file__).with_name("reference.json").read_text(encoding="utf-8"))
    actual = json.loads(args.oracle_probe.read_text(encoding="utf-8-sig"))
    amplitudes = validation["amplitudes"]
    slopes = {
        key: [math.log2(a[key] / b[key]) for a, b in zip(amplitudes, amplitudes[1:])]
        for key in ("map4", "map5", "map6", "without_f7",
                    "map4_exact_field", "map5_exact_field", "map6_exact_field",
                    "field4", "field5", "field6")
    }
    result = {
        "oracle": {
            key: {"actual": actual[key], "expected": value, "abs_error": abs(actual[key] - value)}
            for key, value in expected.items()
        },
        "slopes": slopes,
        "validation": validation,
    }
    if args.general_probe:
        general_expected = json.loads(
            Path(__file__).with_name("general_reference.json").read_text(encoding="utf-8"))
        general_actual = json.loads(args.general_probe.read_text(encoding="utf-8-sig"))
        result["general_oracle"] = {
            "expected": general_expected,
            "actual": general_actual,
            "h7_direction_abs_error": abs(
                general_expected["h7_direction"] - general_actual["h7_direction"]),
            "map_max_abs_error_by_degree": [
                max(abs(a - b) for a, b in zip(actual_row, expected_row, strict=True))
                for actual_row, expected_row in zip(
                    general_actual["map_taylor"], general_expected["map_taylor"], strict=True)
            ],
        }
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
