"""Run a shipped GPU route with a prebuilt MEX and pre-generated fixtures."""

import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("route", choices=("ams", "ih", "projection"))
    for name in ("inputs", "mex", "matlab", "out"):
        parser.add_argument(f"--{name}", required=True, type=Path)
    args = parser.parse_args()
    out = args.out.resolve()
    out.mkdir(parents=True)
    mex = args.mex.resolve() / "radia_mex.mexw64"
    result = {"passed": False, "route": args.route}
    try:
        result["mex_sha256"] = hashlib.sha256(mex.read_bytes()).hexdigest()
        result["source_sha"] = subprocess.check_output(
            ["git", "rev-parse", "HEAD"], cwd=REPO, text=True
        ).strip()
        gpu = subprocess.check_output(
            ["nvidia-smi", "--query-compute-apps=pid", "--format=csv,noheader,nounits"],
            text=True,
        )
        if gpu.strip():
            raise RuntimeError(f"GPU already occupied: {gpu.strip()}")
        prefs = out / "prefs"
        prefs.mkdir()
        env = dict(
            os.environ,
            RADIA_ROUTE_INPUT=str(args.inputs.resolve()),
            RADIA_ROUTE_OUTPUT=str(out),
            RADIA_REPO=str(REPO),
            RADIA_ROUTE=args.route,
            RADIA_ROUTE_MEX=str(mex.parent),
            RADIA_TOOLBOX_WHEEL_PYTHON=sys.executable,
            MATLAB_PREFDIR=str(prefs),
            MKL_THREADING_LAYER="SEQUENTIAL",
            MKL_INTERFACE_LAYER="LP64",
        )
        subprocess.run(
            [str(args.matlab.resolve()), "-wait", "-batch", "run_shipped_route",
             "-logfile", str(out / "matlab.log")],
            cwd=HERE, env=env, check=True,
        )
        matlab = json.loads((out / "matlab.json").read_text(encoding="utf-8"))
        if matlab["accepted"] is not True:
            raise RuntimeError("MATLAB route failed")
        result["matlab"] = matlab
        if args.route in ("ams", "projection"):
            subprocess.run(
                [sys.executable, "-B", str(HERE / "shipped_oracle.py"),
                 str(args.inputs.resolve()), str(out), str(HERE / "native_hcurl_labels.json"),
                 "compare", args.route],
                env=env, check=True,
            )
            result["oracle"] = json.loads((out / "oracle.json").read_text(encoding="utf-8"))
        result["passed"] = True
    except Exception as exc:
        result["error"] = str(exc)
        raise
    finally:
        (out / "result.json").write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
