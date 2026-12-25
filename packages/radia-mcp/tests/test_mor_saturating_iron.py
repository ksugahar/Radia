"""Guards: saturation feasibility, constitutive tangent and original residual."""

import pytest

np = pytest.importorskip("numpy")

from radia_mcp.mor.saturating_iron import material, solve


def test_material_tangent():
    state = np.array([0.2, -0.4, 0.5])
    _, tangent, _ = material(state)
    axes = 1e-6 * np.eye(3)
    numerical = np.column_stack([
        (material(state + axis)[0] - material(state - axis)[0]) / 2e-6
        for axis in axes
    ])
    np.testing.assert_allclose(tangent, numerical, rtol=1e-8, atol=1e-9)


METHODS = ("plain", "common", "separate")


@pytest.mark.parametrize("amplitude, ms", [
    (0.2, 1.0), (3.0, 1.0), (30.0, 1.0), (100.0, 1.0), (3.0, 1.7), (30.0, 0.4)])
def test_against_scalar_bisection(amplitude, ms):
    # For parallel loading the transverse equations vanish by symmetry.
    lower, upper = 0.0, ms
    for _ in range(50):
        midpoint = (lower + upper) / 2
        if 0.7 * midpoint + 0.8 * midpoint / (2 * (1 - midpoint / ms)) < amplitude:
            lower = midpoint
        else:
            upper = midpoint
    expected = [(lower + upper) / 2, 0, 0]
    solutions = []
    for method in METHODS:
        state, _, converged = solve(0.7 * np.eye(3), np.array([0.8]), np.eye(3)[None],
                                     np.array([amplitude, 0, 0]), method=method, ms=ms)
        assert converged
        radius = np.linalg.norm(state)
        assert radius < ms
        assert abs(0.7 * radius + 0.8 * radius / (2 * (1 - radius / ms)) - amplitude) <= (
            1e-10 * max(1, amplitude)
        )
        np.testing.assert_allclose(state, expected, atol=1e-11, rtol=0)
        solutions.append(state)
    for state in solutions[1:]:
        np.testing.assert_allclose(state, solutions[0], atol=1e-11, rtol=0)


@pytest.mark.parametrize("method", METHODS)
def test_inadmissible_start(method):
    with pytest.raises(ValueError, match="Initial magnetization"):
        solve(np.eye(3), np.ones(1), np.eye(3)[None], np.zeros(3),
              method=method, start=[0, 1, 0])


@pytest.mark.parametrize("seed", [11, 19, 29])
def test_coupled_reduced_problems(seed):
    rng = np.random.default_rng(seed)
    basis = rng.normal(size=(12, 3, 5)) / 3
    factors = rng.normal(size=(5, 5)) / 4
    coupling = 0.2 * np.eye(5) + factors.T @ factors
    weights = rng.uniform(0.1, 1.0, size=12)
    load = rng.normal(size=5) / 3
    states = []
    for method in METHODS:
        state, steps, converged = solve(coupling, weights, basis, load, method=method)
        assert converged, (method, steps)
        points = basis @ state
        assert np.max(np.linalg.norm(points, axis=1)) < 1
        fields = np.array([material(point)[0] for point in points])
        internal = coupling @ state + np.einsum("pik,pi,p->k", basis, fields, weights)
        np.testing.assert_allclose(internal, load, atol=2e-10, rtol=0)
        states.append(state)
    for state in states[1:]:
        np.testing.assert_allclose(state, states[0], atol=2e-10, rtol=0)


def test_step_fractions_are_distinct():
    positions = np.linspace(-1.0, 1.0, 200)
    basis = np.einsum("pk,ij->pikj", np.polynomial.legendre.legvander(positions, 4),
                      np.eye(3)).reshape(200, 3, 15)
    load = 10 * np.random.default_rng(119).normal(size=15) / np.repeat(np.arange(1, 6), 3)**2
    steps = {}
    for method in METHODS:
        _, steps[method], converged = solve(0.02 * np.eye(15), np.full(200, 1 / 200), basis,
                                            load, method=method)
        assert converged, method
    assert steps["separate"] < steps["common"] < steps["plain"], steps


@pytest.mark.parametrize("method", METHODS)
def test_extreme_loads_never_report_a_zero_solution(method):
    def run(amplitude):
        return solve(np.eye(3), np.ones(1), np.eye(3)[None], np.array([amplitude, 0, 0]),
                     method=method)

    # Far below saturation H = M / chi, so (1 + 1/2) M equals the load.
    state, _, converged = run(1e-170)
    assert converged
    np.testing.assert_allclose(state, [1e-170 / 1.5, 0, 0], rtol=1e-10)
    for amplitude in (np.inf, np.nan):
        with pytest.raises(ValueError, match="load must be finite"):
            run(amplitude)
    for amplitude in (1e155, 1e300):
        _, _, converged = run(amplitude)
        assert not converged, amplitude


@pytest.mark.parametrize("signs", [(1, -1), (1, 1)])
def test_an_overflowing_residual_is_not_converged(signs):
    # Finite input whose products overflow: opposite signs give NaN, equal signs infinity.
    coupling = 1e308 * np.outer(np.ones(6), np.repeat(signs, 3))
    basis = np.tile(np.eye(3), 2)[None]
    with np.errstate(all="ignore"):
        assert not np.isfinite(coupling @ np.full(6, 0.9)).any()
        try:
            _, _, converged = solve(coupling, np.ones(1), basis / 4, np.ones(6),
                                    start=np.full(6, 0.9))
        except np.linalg.LinAlgError:
            return
    assert not converged


@pytest.mark.parametrize("ms", [-1.0, 0.0, np.nan])
def test_material_rejects_an_invalid_saturation(ms):
    with pytest.raises(ValueError, match="positive and finite"):
        material([0, 0, 0], ms=ms)


def test_mor_topic():
    from radia_mcp.mor.server import mor_systematic

    assert "331 of 12,960" in mor_systematic("saturating_iron_pod")
    assert "saturating_iron_pod" in mor_systematic("conductor_surface_snapshots")
