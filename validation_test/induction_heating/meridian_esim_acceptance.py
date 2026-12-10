"""Evaluate matched-time power and probe-rise agreement with the 3D route."""

import argparse
import json
import math
from pathlib import Path


POWER_LIMIT = 0.03
RISE_LIMIT = 0.05


def evaluate(data):
    """Evaluate the prescribed heating comparison after the initial state."""
    times = data.get("t_s", data.get("time_s"))
    reference_t = data["probe_3d_C"]
    meridian_t = data["probe_meridian_C"]
    reference_p = data["power_3d_W"]
    meridian_p = data["power_meridian_W"]
    if isinstance(reference_p, (int, float)):
        reference_p = [reference_p] * (len(times) - 1)
        meridian_p = [meridian_p] * (len(times) - 1)
    if (len(times) < 2 or len(reference_t) != len(times)
            or len(meridian_t) != len(times)
            or len(reference_p) != len(times) - 1 or len(meridian_p) != len(reference_p)
            or not all(math.isfinite(x) for series in
                       (times, reference_t, meridian_t, reference_p, meridian_p)
                       for x in series)
            or any(b <= a for a, b in zip(times, times[1:]))):
        raise ValueError("expected finite histories on one aligned, increasing time grid")
    rise = [value - reference_t[0] for value in reference_t[1:]]
    reduced_rise = [value - meridian_t[0] for value in meridian_t[1:]]
    if min(reference_p) <= 0 or min(rise) <= 0:
        raise ValueError("reference power and probe temperature rise must be positive")
    power_error = max(abs(b / a - 1) for a, b in zip(reference_p, meridian_p))
    rise_error = max(abs(b / a - 1) for a, b in zip(rise, reduced_rise))
    return {"max_power_relative_error": power_error,
            "max_probe_rise_relative_error": rise_error,
            "passed": power_error <= POWER_LIMIT and rise_error <= RISE_LIMIT}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("comparison", type=Path)
    args = parser.parse_args()
    result = evaluate(json.loads(args.comparison.read_text(encoding="utf-8")))
    print(json.dumps(result, indent=2, allow_nan=False))
    raise SystemExit(0 if result["passed"] else 1)
