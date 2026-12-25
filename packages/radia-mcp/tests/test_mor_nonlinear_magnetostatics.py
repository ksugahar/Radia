import pytest

np = pytest.importorskip("numpy")

from radia_mcp.mor.nonlinear_magnetostatics import MagnetostaticExample, material


def test_tangent_eigenvalues():
    state = np.array([0.2, -0.7, 0.4])
    axes = np.eye(3) * 1e-6
    difference = np.column_stack([
        (material(state + axis)[0] - material(state - axis)[0]) / 2e-6
        for axis in axes
    ])
    _, tangent = material(state)
    np.testing.assert_allclose(tangent, difference, atol=1e-9)
    squared_radius = state @ state
    np.testing.assert_allclose(
        np.linalg.eigvalsh(difference), 0.2 + squared_radius * np.array([1, 1, 3])
    )


def test_full_residual_bounds_reduced_error():
    example = MagnetostaticExample()
    rng = np.random.default_rng(29)
    basis = example.pod(rng.normal(size=(8, 12)))
    wrong_alpha_fails = False
    for amplitude in (0.001, 0.1, 1, 3):
        for load in amplitude * rng.normal(size=(8, 12)):
            reference = example.solve(load)
            for rank in (1, 3, 6):
                reduced = example.solve(load, basis[:, :rank])
                delta = reduced - reference
                error = np.sqrt(delta @ example.metric @ delta)
                bound = example.bound(reduced, load)
                assert bound / error >= 1
                wrong_alpha_fails |= bound * example.beta / example.nu < error
    assert wrong_alpha_fails


def test_topic_serves_training_and_sampling_guidance():
    from radia_mcp.mor.server import mor_systematic

    text = mor_systematic("nonlinear_magnetostatics_pod")
    for heading in ("Snapshot choice", "POD inner product", "Choice of training points",
                    "Element sampling on other meshes", "keeps the sign of dissipation"):
        assert text.count(heading) == 1, heading
