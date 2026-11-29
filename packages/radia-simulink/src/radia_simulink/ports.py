"""MATLAB exchange adapters for CPU-owned descriptor port models."""
from __future__ import annotations
from pathlib import Path
import json
import math
import numpy as np
import scipy.linalg
from radia.prima_export import DescriptorPortModel, pole_residue, SCHEMA, RECONSTRUCTION_LIMIT, _QUANTITIES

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
