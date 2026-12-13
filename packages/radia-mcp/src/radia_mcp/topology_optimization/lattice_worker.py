"""Run lattice topology calls outside the MCP stdio server process."""
import json
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory


def call_lattice_worker(operation, request):
    """Keep native solver imports out of the stdio request handler."""
    env = dict(os.environ)
    for name in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
        env[name] = "1"
    with TemporaryDirectory(prefix="radia-lattice-topology-") as scratch:
        output = Path(scratch) / "result.json"
        command = [sys.executable, "-B", "-m", __name__, operation, str(output)]
        result = subprocess.run(command, input=json.dumps(request), env=env, capture_output=True,
                                encoding="utf-8", errors="replace", timeout=1800)
        if result.returncode:
            raise RuntimeError(result.stderr.strip().splitlines()[-1] if result.stderr.strip()
                               else f"Lattice topology worker exited with code {result.returncode}")
        return output.read_text(encoding="utf-8")


def main():
    import argparse

    from ngsolve import SetNumThreads, TaskManager
    from radia.vim import OptimizeLatticeShape, VerifyLatticeShape

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("operation", choices=("design", "verify"))
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    request = json.load(sys.stdin)
    function = OptimizeLatticeShape if args.operation == "design" else VerifyLatticeShape
    SetNumThreads(1)
    with TaskManager():
        result = function(**request)
    args.output.write_text(json.dumps(result, allow_nan=False), encoding="utf-8", newline="\n")


if __name__ == "__main__":
    main()
