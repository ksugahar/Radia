"""Guards: power identity, analytic layer impedance, ridge penalty and rank checks.

Assumes: one-dimensional layer with a rear face at zero vector potential.
"""

import pytest

np = pytest.importorskip("numpy")

from radia_mcp.mor.heated_steel import MU0, Layer, demo, energy_pod, material, restore, solve


def test_uniform_layer_matches_the_analytic_impedance():
    layer = Layer(cells=400)
    t = np.full(layer.h.size, 300.0)
    mur, sigma = material(300.0)
    w = 2 * np.pi * 1e3
    q = np.sqrt(1j * w * MU0 * mur * sigma)
    expected = (1j * w * MU0 * mur * np.tanh(q * 0.01) / q).real
    actual = solve(layer.cell_forms(np.eye(layer.h.size)), layer.load, t, 1e3)[1]
    assert actual == pytest.approx(expected, rel=1e-3)


def test_power_identity_and_training_fields_with_any_basis():
    layer = Layer(cells=60)
    full = layer.cell_forms(np.eye(60))
    fields = [20 + s * np.exp(-layer.center / 3e-3) for s in (100, 600, 900)]
    shots = np.array([solve(full, layer.load, t, 1e4)[0] for t in fields]).T
    metric = np.tensordot(np.ones(60), full[0], 1) + 1e5 * np.tensordot(np.full(60, 2e6), full[1], 1)
    basis = energy_pod(shots, metric, 6)
    assert np.allclose(basis.T @ metric @ basis, np.eye(6), atol=1e-7)
    forms = layer.cell_forms(basis)
    for t in fields:
        r, p = solve(full, layer.load, t, 1e4)[1:]
        rn, pn = solve(forms, basis.T @ layer.load, t, 1e4)[1:]
        assert rn == pytest.approx(r, rel=1e-6)
        assert np.allclose(pn, p, rtol=1e-5, atol=1e-8 * p.max())
    rn, pn = solve(forms, basis.T @ layer.load, np.full(60, 500.0), 3e3)[1:]
    assert pn.sum() == pytest.approx(rn, rel=1e-10) and (pn >= 0).all()


def test_dependent_snapshots_are_refused():
    with pytest.raises(ValueError):
        energy_pod(np.ones((5, 2)) + 0j, np.eye(5), 2)


@pytest.mark.parametrize("modes", [0, -1, 1.5, True, 11])
def test_invalid_rank_is_refused(modes):
    with pytest.raises(ValueError):
        energy_pod(np.random.default_rng(1).normal(size=(5, 5)) + 0j, np.eye(5), modes)


def test_zero_snapshots_and_temperature_range_are_refused():
    with pytest.raises(ValueError, match="zero"):
        energy_pod(np.zeros((5, 2)) + 0j, np.eye(5), 1)
    with pytest.raises(ValueError, match="1200"):
        material([20.0, 1300.0])


def test_ridge_penalty_with_duplicate_training_fields():
    # One observation (first cell) of two equal fields (3, 6): 2*3*(3, 6) / (2*9 + 2**2).
    mapping = restore(np.array([[3.0, 3.0], [6.0, 6.0]]), np.array([[1.0, 0.0]]), noise=2.0)
    assert np.allclose(mapping[:, 0], [18 / 22, 36 / 22])
    with pytest.raises(ValueError, match="positive"):
        restore(np.eye(2), np.eye(2), noise=0.0)


def test_restore_recovers_a_training_field_without_noise():
    x = np.linspace(0, 1, 30)
    fields = np.array([500 * np.exp(-x / d) for d in (.2, .5, 1)]).T
    observe = np.kron(np.eye(5), np.full((1, 6), 1 / 6))
    back = restore(fields, observe, noise=1e-3) @ (observe @ fields[:, 1])
    assert np.allclose(back, fields[:, 1], atol=0.1)


def test_error_falls_with_modes_outside_the_training_set():
    rows = demo()
    resistance, heat = np.array(rows)[:, 1], np.array(rows)[:, 2]
    assert (np.diff(resistance) < 0).all() and (np.diff(heat) < 0).all(), rows
    assert resistance[-1] < 1 and heat[-1] < 2, rows


def test_mor_topic():
    from radia_mcp.mor.server import mor_systematic

    assert "| 983 K | 3.7 % | 3.5 % | 15.3 % |" in mor_systematic("heated_steel_pod")
    assert "heated_steel_pod" in mor_systematic("lab_recommendation")
