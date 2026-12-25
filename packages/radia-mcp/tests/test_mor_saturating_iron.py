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


@pytest.mark.parametrize("amplitude", [0.2, 3.0, 30.0, 100.0])
def test_against_scalar_bisection(amplitude):
    # For parallel loading the transverse equations vanish by symmetry.
    lower, upper = 0.0, 1.0
    for _ in range(50):
        midpoint = (lower + upper) / 2
        if 0.7 * midpoint + 0.8 * midpoint / (2 * (1 - midpoint)) < amplitude:
            lower = midpoint
        else:
            upper = midpoint
    expected = [(lower + upper) / 2, 0, 0]
    solutions = []
    for method in METHODS:
        state, _, converged = solve(0.7 * np.eye(3), np.array([0.8]), np.eye(3)[None],
                                     np.array([amplitude, 0, 0]), method=method)
        assert converged
        radius = np.linalg.norm(state)
        assert radius < 1
        assert abs(0.7 * radius + 0.8 * radius / (2 * (1 - radius)) - amplitude) <= (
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


def test_mor_topic():
    from radia_mcp.mor.server import mor_systematic

    assert "331 of 12,960" in mor_systematic("saturating_iron_pod")
    assert "saturating_iron_pod" in mor_systematic("conductor_surface_snapshots")
