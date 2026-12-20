"""Analytic radial Bessel-series reference for a driven conducting cylinder."""

import math
from pathlib import Path

import numpy as np
from netgen.geom2d import SplineGeometry
from scipy.integrate import quad
from scipy.special import jn_zeros, jv

from radia_mcp.modelir.routes.axisym_eddy_circuit import run_vol2d_request


def validate_cylinder(path):
    radius, height, frequency = 0.02, 0.02, 50.0
    mu, conductivity = 4e-7 * math.pi, 1.6e7
    geometry = SplineGeometry()
    points = [geometry.AppendPoint(r, z) for r, z in (
        (0, 0), (radius, 0), (radius, height), (0, height),
    )]
    for start, end, name in ((0, 1, "bottom"), (1, 2, "outer"),
                             (2, 3, "top"), (3, 0, "axis")):
        geometry.Append(["line", points[start], points[end]], bc=name)
    geometry.SetMaterial(1, "conductor")
    geometry.GenerateMesh(maxh=0.002).Save(str(path))
    request = {
        "formulation": "axisymmetric_henrotte", "operation": "harmonic",
        "element_family": "P1", "vol_text": path.read_text(encoding="utf-8"),
        "dirichlet_boundaries": ["outer"],
        "materials": {"conductor": {"permeability_h_per_m": mu, "conductivity_s_per_m": conductivity}},
        "branches": [{"name": "drive", "material": "conductor", "turns": 1}],
        "frequency_hz": frequency, "branch_current_a": [1],
    }
    outcome = run_vol2d_request(request)["result"]
    roots = jn_zeros(1, 60)
    moments = np.array([quad(lambda r: r * jv(1, root * r), 0, 1)[0] for root in roots])
    omega = 2 * math.pi * frequency
    reference = 2 * math.pi * mu / height * np.sum(
        moments**2 / (0.5 * jv(2, roots)**2) / ((roots / radius)**2 + 1j * omega * mu * conductivity)
    )
    value = complex(*outcome["flux_linkage_wb_turn"][0])
    error = abs(value - reference) / abs(reference)
    print(f"flux linkage FEM={value}, Bessel={reference}, relative error={error:.7g}")
    print(f"linear true relative residual={outcome['true_relative_residual']:.7g}")
    assert np.isfinite(error)
    static = run_vol2d_request({
        **request, "operation": "magnetostatic",
        "circuit": {"operation": "series", "branch_impedance_ohm": [1], "circuit_current_a": 1},
    })["result"]
    static_flux = complex(*static["flux_linkage_wb_turn"][0])
    static_reference = math.pi * mu * radius**2 / (18 * height)
    print(f"static flux linkage relative error={abs(static_flux - static_reference) / static_reference:.7g}")
    print(f"static true relative residual={static['true_relative_residual']:.7g}")
    coupled = run_vol2d_request({
        **request,
        "circuit": {"operation": "parallel", "branch_impedance_ohm": [1], "total_current_a": 1},
    })["result"]
    np.testing.assert_allclose(coupled["flux_linkage_wb_turn"], outcome["flux_linkage_wb_turn"], rtol=1e-10)
    print(f"coupled harmonic true relative residual={coupled['true_relative_residual']:.7g}")
    transient = run_vol2d_request({
        **request, "operation": "transient", "time_s": [0.0, 0.001, 0.002],
        "branch_current_history_a": [[0.0], [1.0], [1.0]],
    })["result"]
    assert transient["magnetic_energy_history_j"][-1] > 0.0
    print(f"transient true relative residual={transient['true_relative_residual']:.7g}")


if __name__ == "__main__":
    import sys

    validate_cylinder(Path(sys.argv[1]))
