"""Write the MATLAB PRIMA reference exchanges using Radia CPU models."""
from __future__ import annotations
from pathlib import Path
import importlib.util
import json
import math
import sys
import numpy as np
import scipy.linalg
# This numerical module itself has no native dependency.
core_source = Path(__file__).resolve().parents[4] / "src/radia/prima_export.py"
spec = importlib.util.spec_from_file_location("radia_prima_export", core_source)
prima_export = importlib.util.module_from_spec(spec)
sys.modules[spec.name] = prima_export
spec.loader.exec_module(prima_export)

DescriptorPortModel = prima_export.DescriptorPortModel
pole_residue = prima_export.ComputePoleResidue
SCHEMA = prima_export.SCHEMA
RECONSTRUCTION_LIMIT = prima_export.RECONSTRUCTION_LIMIT
_QUANTITIES = prima_export._QUANTITIES

def _encode(array: np.ndarray) -> dict:
    array = np.asarray(array, dtype=np.float64)
    return {"shape": list(array.shape), "values": array.reshape(-1).tolist()}


def _check_frequencies(model: DescriptorPortModel) -> np.ndarray:
    alpha, beta = scipy.linalg.eigvals(model.A, model.E, homogeneous_eigvals=True)
    finite = np.abs(beta) > 1e-12 * (np.abs(alpha) + np.abs(beta))
    radius = np.abs(alpha[finite] / beta[finite])
    if radius.size:
        lo, hi = max(radius.min(), 1e-12) / 10.0, max(radius.max(), 1e-12) * 10.0
    else:
        lo, hi = 2.0 * math.pi * 1.0, 2.0 * math.pi * 1e6
    return np.geomspace(lo, hi, 9) / (2.0 * math.pi)


def export_prima_lti_json(model: DescriptorPortModel, path, *,
                          orientation: str | None = None,
                          metadata: dict | None = None) -> Path:
    """Write the exchange read by ``radia.simulink.loadPrimaPortModel``.

    Arrays are row-major ``{shape, values}``.  ``check`` holds the port
    response at a few frequencies; the MATLAB loader refuses the file when
    its ``dss`` object does not reproduce them.
    """
    oriented = model.oriented(orientation or model.orientation)
    frequencies = _check_frequencies(oriented)
    response = np.stack([oriented.response(2j * math.pi * f) for f in frequencies])
    payload = {
        "schema": SCHEMA,
        "orientation": oriented.orientation,
        "input_quantity": oriented.input_quantity,
        "output_quantity": oriented.output_quantity,
        "input_unit": _QUANTITIES[oriented.input_quantity],
        "output_unit": _QUANTITIES[oriented.output_quantity],
        "port_names": list(oriented.port_names),
        "state_count": oriented.state_count,
        "port_count": oriented.port_count,
        "arrays": {key: _encode(getattr(oriented, key)) for key in ("E", "A", "B", "C", "D")},
        "check": {
            "frequency_hz": frequencies.tolist(),
            "response_real": _encode(response.real),
            "response_imag": _encode(response.imag),
            "relative_limit": RECONSTRUCTION_LIMIT,
        },
        "metadata": {**oriented.metadata, **(metadata or {})},
    }
    path = Path(path)
    with path.open("w", encoding="utf-8", newline="\n") as handle:
        json.dump(payload, handle, indent=2, allow_nan=False)
        handle.write("\n")
    return path


def coupled_rl_admittance():
    """Two coupled RL loops driven at loop 1: proper admittance, improper impedance."""
    L = np.array([[1e-3, 4e-4], [4e-4, 2e-3]])
    R = np.diag([0.5, 2.0])
    return DescriptorPortModel(
        L, -R, np.array([[1.0], [0.0]]), np.array([[1.0, 0.0]]), np.zeros((1, 1)),
        "voltage", ("coil",), {"case": "coupled_rl"})


def rc_two_port_impedance():
    """Two-node RC network with both nodes as ports: proper MIMO impedance."""
    C = np.diag([1e-6, 2e-6])
    G = np.array([[1.5e-3, -1e-3], [-1e-3, 3e-3]])
    return DescriptorPortModel(
        C, -G, np.eye(2), np.eye(2), np.zeros((2, 2)), "current",
        ("node1", "node2"), {"case": "rc_two_port"})


def write_all(directory: Path) -> None:
    directory.mkdir(parents=True, exist_ok=True)
    rl = coupled_rl_admittance()
    export_prima_lti_json(rl, directory / "rl_admittance.json")
    export_prima_lti_json(rl, directory / "rl_impedance.json",
                                       orientation="impedance")
    export_prima_lti_json(rc_two_port_impedance(), directory / "rc_impedance.json")


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit("usage: prima_port_model_python_reference.py <output directory>")
    write_all(Path(sys.argv[1]))
