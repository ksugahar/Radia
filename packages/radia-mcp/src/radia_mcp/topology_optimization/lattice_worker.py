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

    from ngsolve import SetNumThreads

    from ..modelir import ModelIR
    from ..modelir.solve import SolveModelIR
    from ..modelir.usd_io import write_model

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("operation", choices=("design", "verify"))
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    request = json.load(sys.stdin)
    geometry = _model_geometry(args.operation, request)
    SetNumThreads(1)
    with TemporaryDirectory(prefix="modelir-lattice-", dir=args.output.parent) as scratch:
        layer = Path(scratch) / "case.usda"
        write_model(layer, ModelIR("Lattice topology", geometry=geometry))
        result = SolveModelIR(layer)
    args.output.write_text(json.dumps(result, allow_nan=False), encoding="utf-8", newline="\n")


def _model_geometry(operation, request):
    case = {"operation": operation}
    geometry = {"lattice_topology": case}
    if operation == "design":
        domain = {
            "occupancy": "Occupancy", "origin_m": "Origin", "pitch_m": "Pitch",
            "target_cells": "TargetCells", "bh_table": "BHTable", "byte_limit": "ByteLimit",
        }
        objective = {
            "probes_m": "Probes", "applied_field_a_m": "AppliedField",
            "target_induced_field_t": "TargetInducedField",
        }
        if request.keys() != {*domain.values(), *objective.values(), "Backend"}:
            raise ValueError("Expected the OptimizeLatticeShape keyword arguments")
        if request["Backend"] != "cpu":
            raise ValueError("OptimizeLatticeShape requires explicit Backend='cpu'")
        case["design_domain"] = {name: request[key] for name, key in domain.items()}
        case["objective"] = {name: request[key] for name, key in objective.items()}
    else:
        if request.keys() != {"Design", "BodyFittedVol", "LabelContract", "ShapeSHA256"}:
            raise ValueError("Expected the VerifyLatticeShape keyword arguments")
        geometry["mesh"] = str(Path(request["BodyFittedVol"]).resolve())
        case.update(design=request["Design"], shape_sha256=request["ShapeSHA256"],
                    label_contract=str(Path(request["LabelContract"]).resolve()))
    return geometry


if __name__ == "__main__":
    main()
