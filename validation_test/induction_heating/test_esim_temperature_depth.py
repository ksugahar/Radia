"""Independent Bessel solutions of the axial-field magnetic diffusion equation."""

import numpy as np
from scipy.special import iv, kv

from radia.em_material import CurieScaledBH, EMMaterial, MU_0
from radia.esim_cell_problem import ESIMFiniteSlabSolver


def _two_layer_impedance(radius, interface, frequency, sigma, mu):
    """Match axial H and tangential E = H'/sigma at the interface."""
    inner, outer = np.sqrt(2j * np.pi * frequency * mu * sigma)
    s_inner, s_outer = sigma
    a, b, c = np.linalg.solve([
        [iv(0, inner * interface), -iv(0, outer * interface),
         -kv(0, outer * interface)],
        [inner * iv(1, inner * interface) / s_inner,
         -outer * iv(1, outer * interface) / s_outer,
         outer * kv(1, outer * interface) / s_outer],
        [0, iv(0, outer * radius), kv(0, outer * radius)],
    ], [0, 0, 1])
    return outer * (b * iv(1, outer * radius) - c * kv(1, outer * radius)) / s_outer


def test_depth_temperature_bessel_convergence():
    radius, frequency = .005, 7000
    sigma, mu = 2e6, 10 * MU_0
    reference = EMMaterial("linear", sigma, mu / MU_0)
    gamma = np.sqrt(2j * np.pi * frequency * mu * sigma)
    uniform = gamma / sigma * iv(1, gamma * radius) / iv(0, gamma * radius)
    interface = .75 * radius
    layered = _two_layer_impedance(radius, interface, frequency,
                                   np.array([sigma, sigma / 2]), np.array([mu, MU_0]))
    material = CurieScaledBH(reference, [[20, sigma], [750, sigma],
                                        [750.01, sigma / 2]], [[750, 1]])
    cell = ESIMFiniteSlabSolver(radius, frequency=frequency, geometry="cylinder",
                               material=material)
    for profile, expected in [
        (lambda r: np.full_like(r, 20), uniform),
        (lambda r: np.where(r > interface, 800, 20), layered),
    ]:
        errors = []
        for n in (32, 64, 128):
            mesh = np.linspace(0, radius, n + 1)
            temperatures = profile(mesh)
            if expected == layered:
                # The two-layer law changes on either side of the shared node.
                temperatures[3*n//4] = 750
            result = cell.SolveTemperature(100, temperatures, nodes=mesh)
            errors.append(abs(result["Z"] / expected - 1))
        assert all(fine < coarse / 3 for coarse, fine in zip(errors, errors[1:]))
