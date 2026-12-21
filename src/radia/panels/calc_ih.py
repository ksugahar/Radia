"""Headless panel entry for the regular PEEC窶摘SIM heating workflow."""

import argparse
import json
from pathlib import Path

from radia.ih_workflow import SolveIHESIMHeat


def Main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", type=Path, help="IH case JSON")
    parser.add_argument("--route", choices=("meridian", "3d"),
                        help="meridian ESIM-T for a solid round bar, or the 3D route")
    args = parser.parse_args(argv)
    from ngsolve import TaskManager

    try:
        case = json.loads(args.case.read_text(encoding="utf-8"))
        options = {"route": args.route} if args.route else {}
        with TaskManager():
            result = SolveIHESIMHeat(case, **options)
    except (KeyError, TypeError, ValueError, RuntimeError, OSError) as exc:
        parser.exit(1, f"IH: {exc}\n")
    print(json.dumps(result, allow_nan=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(Main())
