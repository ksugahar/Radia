"""Closed-form RL step and conducting-cylinder DC-limit validation."""

import json
import math
from pathlib import Path

from netgen.geom2d import SplineGeometry
import numpy as np

from radia_mcp.modelir.routes.axisym_eddy_circuit import run_vol2d_request


def validate(directory, count=200):
    directory.mkdir(parents=True, exist_ok=True)
    geometry = SplineGeometry()
    points = [geometry.AppendPoint(r, z) for r, z in (
        (0, 0), (0.02, 0), (0.02, 0.02), (0, 0.02),
    )]
    for start, end, name in ((0, 1, "bottom"), (1, 2, "outer"),
                             (2, 3, "top"), (3, 0, "axis")):
        geometry.Append(["line", points[start], points[end]], bc=name)
    geometry.SetMaterial(1, "winding")
    path = directory / "cylinder.vol"
    geometry.GenerateMesh(maxh=0.004).Save(str(path))
    mu = 4e-7 * math.pi
    resistance, voltage = 0.001, 0.001
    base = {
        "formulation": "axisymmetric_henrotte", "element_family": "P1",
        "vol_text": path.read_text(encoding="utf-8"), "dirichlet_boundaries": ["outer"],
        "materials": {"winding": {"permeability_h_per_m": mu, "conductivity_s_per_m": 0}},
        "branches": [{"name": "coil", "material": "winding", "turns": 1}],
    }
    static = run_vol2d_request({
        **base, "operation": "magnetostatic",
        "circuit": {"operation": "series", "branch_impedance_ohm": [resistance], "circuit_current_a": 1},
    })["result"]
    inductance = complex(*static["flux_linkage_wb_turn"][0]).real
    tau = inductance / resistance
    times = np.linspace(0, 5 * tau, count + 1)
    request = {
        **base, "operation": "transient", "time_s": times.tolist(),
        "circuit": {"operation": "branch_voltage", "branch_resistance_ohm": [resistance],
                    "branch_voltage_history_v": [[voltage]] * len(times)},
    }
    air = run_vol2d_request(request)["result"]
    currents = np.asarray(air["branch_current_history_a"])[:, 0]
    expected = -(voltage / resistance) * np.expm1(-times / tau)
    relative = float(np.max(np.abs(currents[1:] - expected[1:]) / expected[1:]))
    if count >= 400:
        assert relative <= 0.01

    # Hold the same voltage until diffusion and current have settled.
    conductor_times = np.linspace(0, max(20 * tau, 0.1), 201)
    conductor = run_vol2d_request({
        **request, "time_s": conductor_times.tolist(),
        "materials": {"winding": {"permeability_h_per_m": mu, "conductivity_s_per_m": 1.6e7}},
        "circuit": {**request["circuit"], "branch_voltage_history_v": [[voltage]] * len(conductor_times)},
    })["result"]
    final_current = conductor["branch_current_history_a"][-1][0]
    assert math.isfinite(final_current)
    print(json.dumps({
        "time_steps": count, "inductance_h": inductance, "air_max_relative_current_error": relative,
        "air_residual": air["true_relative_residual"], "conductor_final_current_a": final_current,
        "conductor_dc_current_a": voltage / resistance,
        "conductor_relative_dc_error": abs(final_current - voltage / resistance) / (voltage / resistance),
        "conductor_residual": conductor["true_relative_residual"],
    }))


if __name__ == "__main__":
    import sys

    validate(Path(sys.argv[1]), int(sys.argv[2]) if len(sys.argv) > 2 else 200)
