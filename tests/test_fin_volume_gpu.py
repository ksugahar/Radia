"""CPU/GPU parity of the device-resident fin-volume PEEC solve.

Guards: the GPU route (L assembled, energy-gated, factorised and solved on
the device) reproduces the CPU route on identical bars: the same shared
oriented-box kernel, the same nodal formulation and terminals.
Assumes: the verified CPU route is the reference; device math differs from
the host CRT by a few ulp per entry, so agreement is to 1e-9 relative.
"""
from __future__ import annotations

import json
import os
from pathlib import Path

import numpy as np
import pytest

FIXTURES = Path(__file__).resolve().parent / "coil_from_cad" / "fixtures"
KW = dict(frequency=1000.0, sigma=5.8e7, current_A=2.0, n_layers=2, n_lanes=8,
          n_stations=5, n_outline=128, tip_lanes=8, lane_grading="uniform")


@pytest.fixture(scope="module")
def pair():
    if os.environ.get("RADIA_PEEC_FIN_GPU_TEST") != "1":
        pytest.skip("Optional GPU lane requires RADIA_PEEC_FIN_GPU_TEST=1")
    from radia.fin_volume import SolveFinVolume

    step = FIXTURES / "beak_fin_straight.step"
    return SolveFinVolume(step, backend="cpu", **KW), SolveFinVolume(step, backend="gpu", **KW)


def test_gpu_matches_cpu_on_identical_bars(pair, request):
    cpu, gpu = pair
    meta = gpu["gpu"]
    relative_limit = 1e-9
    residual_limit = 1e-6
    assert gpu["backend"] == "gpu" and meta["backend"] == "gpu", meta
    assert meta["true_relative_residual"] <= residual_limit, meta
    assert meta["kcl_relative_residual"] <= residual_limit, meta
    assert gpu["true_residual"]["kcl_relative"] == meta["kcl_relative_residual"], gpu["true_residual"]
    comparisons = []
    for key in ("R_ohm", "L_H"):
        difference = abs(gpu[key] - cpu[key])
        reference = abs(cpu[key])
        assert difference <= relative_limit * reference, (key, gpu[key], cpu[key])
        comparisons.append({"quantity": key, "relative": float(difference / reference) if reference else 0.0,
                            "limit": relative_limit})
    current_difference = np.linalg.norm(gpu["current"] - cpu["current"]) / np.linalg.norm(cpu["current"])
    assert current_difference <= relative_limit, current_difference
    assert meta["cholesky"] == cpu["inductance_energy"]["cholesky"], (meta, cpu["inductance_energy"])
    comparisons.append({"quantity": "branch_current", "relative": float(current_difference),
                        "limit": relative_limit})
    request.node.user_properties.append(("agreement_comparisons", json.dumps(comparisons)))

def test_gpu_route_moves_no_matrix(pair):
    _, gpu = pair
    m, n = gpu["n_branches"], gpu["n_nodes"]
    meta = gpu["gpu"]
    # inputs: 13 doubles + 1 byte + 2 ints per bar, one int per node, rules, injection
    assert meta["bytes_to_device"] < 200 * (m + n) + 64 * 1024, meta
    assert meta["bytes_to_host"] < 64 * (m + n) + 64 * 1024, meta


@pytest.mark.skipif(os.environ.get("RADIA_SOURCE_ONLY_CONTRACTS") == "1",
                    reason="Requires native Radia dependencies")
def test_backend_is_explicit():
    from radia.fin_volume import SolveFinVolume

    with pytest.raises(ValueError, match="backend must be"):
        SolveFinVolume(FIXTURES / "beak_fin_straight.step", backend="auto", **KW)


def _gate():
    if os.environ.get("RADIA_PEEC_FIN_GPU_TEST") != "1":
        pytest.skip("Optional GPU lane requires RADIA_PEEC_FIN_GPU_TEST=1")
    from radia._gpu.gpu import _native

    return _native("_peec_fin_cuda").energy_gate


def test_device_energy_gate_branches():
    """Guards: the device gate admits SPD L by Cholesky, admits a PSD L with
    an exact null space through the checked spectrum, and raises on negative
    energy instead of using unchecked eigenvalues.
    Assumes: small dense symmetric controls with known spectra."""
    gate = _gate()
    rng = np.random.default_rng(7)
    q, _ = np.linalg.qr(rng.standard_normal((12, 12)))
    spd = (q * np.linspace(1.0, 2.0, 12)) @ q.T
    g = gate(np.ascontiguousarray(spd))
    assert g["cholesky"] and g["n_null"] == 0, g
    psd = (q * np.r_[-1e-16, -1e-16, np.linspace(1.0, 2.0, 10)]) @ q.T  # null to roundoff
    g = gate(np.ascontiguousarray(0.5 * (psd + psd.T)))
    assert not g["cholesky"] and g["n_null"] == 2, g
    assert abs(g["min_eig_over_max"]) <= 12 * np.finfo(float).eps, g
    neg = (q * np.r_[-1e-3, np.linspace(1.0, 2.0, 11)]) @ q.T
    with pytest.raises(RuntimeError, match="negative energy"):
        gate(np.ascontiguousarray(0.5 * (neg + neg.T)))
