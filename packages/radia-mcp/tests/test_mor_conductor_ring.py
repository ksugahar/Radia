import pytest

np = pytest.importorskip("numpy")
pytest.importorskip("scipy.special")

from radia_mcp.mor.conductor_ring import Ring


@pytest.fixture(scope="module")
def ring():
    return Ring(8)


def test_dc_matches_closed_form(ring):
    impedance = ring.observables(ring.full(0))[0]
    assert impedance == pytest.approx(ring.dc_resistance(), rel=1e-4)


def test_fixed_real_basis_preserves_passivity(ring):
    basis = ring.orthogonalize(np.column_stack([ring.dc, ring.snapshots()]))
    resistance, inductance = ring.projected_operators(basis)
    assert np.isrealobj(basis)
    np.testing.assert_allclose(resistance, np.eye(basis.shape[1]), atol=1e-12)
    np.testing.assert_allclose(inductance, inductance.T, atol=1e-15)
    assert np.linalg.eigvalsh(inductance)[0] >= -1e-15
    assert np.linalg.eigvalsh(ring.inductance)[0] >= -1e-15


def test_surface_columns_and_five_mode_pod(ring):
    basis = ring.orthogonalize(np.column_stack([ring.dc, ring.snapshots()]))
    volume = ring.orthogonalize(ring.polynomials())
    for ratio in (0.5, 1, 1.5, 2, 3, 4, 5):
        full = ring.observables(ring.full(ratio))[[0, 2]]
        enriched = ring.observables(ring.reduced(ratio, basis))[[0, 2]]
        assert np.max(abs(enriched / full - 1)) < 0.012
    bare = ring.observables(ring.reduced(5, volume))[0]
    assert bare / full[0] < 0.8

    modes = ring.pod(basis, 5)
    np.testing.assert_allclose(
        modes @ (modes.T @ (ring.resistance * ring.dc)), ring.dc, atol=1e-18
    )
    reduced = ring.observables(ring.reduced(5, modes))[[0, 2]]
    assert np.max(abs(reduced / full - 1)) < 0.015
    extrapolated = ring.observables(ring.reduced(10, modes))[0]
    assert extrapolated / ring.observables(ring.full(10))[0] < 0.85


@pytest.mark.parametrize("gap, missing_fraction", [(0.002, 0.10), (0.0005, 0.30)])
def test_neighbour_must_be_present_in_training(ring, gap, missing_fraction):
    pair = Ring(8, gap=gap)
    full = pair.observables(pair.full(5))[0]
    isolated = pair.orthogonalize(np.column_stack([pair.dc, ring.snapshots()]))
    coupled = pair.orthogonalize(np.column_stack([pair.dc, pair.snapshots()]))
    assert pair.observables(pair.reduced(5, isolated))[0] / full < 1 - missing_fraction
    assert pair.observables(pair.reduced(5, coupled))[0] / full == pytest.approx(1, rel=0.02)
