"""Check the documented signed harmonic convention with a two-axis calculation."""
import numpy as np


def test_harmonic_coriolis_signs():
    omega = 2 * np.pi * 1000
    acceleration = np.array([0.0, 2e5])
    static_matrix = -omega**2 * np.eye(2)
    cross = np.array([[0.0, -1000.0], [1000.0, 0.0]])
    rotating = static_matrix + 2j * omega * cross
    stationary = np.linalg.solve(static_matrix, acceleration)
    positive = np.linalg.solve(rotating, acceleration)
    negative_spin = np.linalg.solve(rotating.conjugate(), acceleration)
    negative_force = np.linalg.solve(static_matrix, -acceleration)
    np.testing.assert_allclose(stationary, [0.0, -5.066e-3], atol=5e-7, rtol=0)
    np.testing.assert_allclose(positive, [1.794e-3j, -5.637e-3], atol=5e-7, rtol=0)
    np.testing.assert_allclose(negative_spin, [-1.794e-3j, -5.637e-3], atol=5e-7, rtol=0)
    np.testing.assert_allclose(negative_force, [0.0, 5.066e-3], atol=5e-7, rtol=0)
