"""Provisional range boundaries for the swept fin-volume PEEC entry points."""

from types import SimpleNamespace

import pytest
from radia import fin_volume


@pytest.mark.parametrize(
    "layers, first_limit, interior_limit", [(2, 0.657, 6.403), (3, 1.350, 21.952)]
)
@pytest.mark.parametrize("depth", ["first", "interior"])
def test_fin_volume_range_limits(layers, first_limit, interior_limit, depth):
    # These inputs give a skin depth of one metre.
    sigma = 2 / (2 * fin_volume.math.pi * 4e-7 * fin_volume.math.pi)
    at = {"first": first_limit, "interior": interior_limit}
    lattice = SimpleNamespace(
        rho=[1.0] * layers,
        gates={"first_layer_depth_m": {"min": at["first"]},
               "max_interior_step_m": at["interior"]},
    )
    limits = fin_volume._fin_volume_range_limits(layers, 2)
    fin_volume._check_fin_volume_range(lattice, sigma, (1.0,), limits)
    if depth == "first":
        lattice.gates["first_layer_depth_m"]["min"] *= 1.000001
    else:
        lattice.gates["max_interior_step_m"] *= 1.000001
    with pytest.raises(ValueError, match="outside provisional usable range.*skin depth"):
        fin_volume._check_fin_volume_range(lattice, sigma, (1.0,), limits)


@pytest.mark.parametrize("backend", ["cpu", "gpu"])
def test_unsupported_profile_rejected_before_step_import(backend):
    with pytest.raises(ValueError, match="requires exponent 2 and 2 or 3 layers"):
        fin_volume.SolveFinVolume(
            None, frequency=1, sigma=1, current_A=1, n_layers=4,
            n_lanes=8, n_stations=7, backend=backend,
        )


@pytest.mark.parametrize("reduced", [False, True], ids=["dense", "prima"])
def test_sweep_rejects_later_out_of_range_frequency_before_assembly(monkeypatch, reduced):
    lattice = SimpleNamespace(
        rho=[1.0, 0.75],
        gates={"first_layer_depth_m": {"min": 0.4}, "max_interior_step_m": 5.0},
    )
    monkeypatch.setattr(fin_volume, "_fin_volume_lattice", lambda *a, **k: (None, lattice))
    def unexpected_builder(*args, **kwargs):
        pytest.fail("The rejected sweep entered native assembly")
    monkeypatch.setattr("radia.peec_matrices.PEECBuilder", unexpected_builder)
    sigma = 2 / (2 * fin_volume.math.pi * 4e-7 * fin_volume.math.pi)
    if reduced:
        solve = fin_volume.SolveFinVolumePassiveReducedOrderInterconnectMacromodelingAlgorithmSweep
        options = dict(expansion_frequency=1, prima_order=4)
    else:
        solve = fin_volume.SolveFinVolume
        options = {}
    with pytest.raises(ValueError, match="4 Hz.*max interior step/skin depth=10"):
        solve(None, frequencies=(1, 4), sigma=sigma, current_A=1, n_layers=2,
              n_lanes=8, n_stations=7, **options)
