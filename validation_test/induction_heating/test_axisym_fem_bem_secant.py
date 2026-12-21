"""Independent frozen-reluctivity block check of coupled meridian Newton."""

import numpy as np
import pytest

from radia.em_material import CurieScaledBH, EMMaterial
from radia.ih_axisym_esim import MeridianFEMBEMSource, _ordered_boundary

pytestmark = pytest.mark.usefixtures("ngsolve_taskmanager")


def test_coupled_newton_matches_secant_block():
    """Compare two nonlinear solution methods on the same synthetic BEM/FEM discretization."""
    import ngsolve as ng
    from netgen.geom2d import SplineGeometry
    from scipy.linalg import solve
    from scipy.sparse import csr_matrix

    geo = SplineGeometry()
    geo.AddRectangle((0, 0), (.01, .03), bcs=["surface", "surface", "surface", "axis"])
    mesh = ng.Mesh(geo.GenerateMesh(maxh=.005))
    points, _, _ = _ordered_boundary(mesh, {"surface"})
    material = CurieScaledBH(
        EMMaterial("synthetic", 2e6, 1., [[0., 0.], [100., .002], [500., .008],
                                         [1000., .013], [5000., .025]]),
        [[20., 2e6], [800., 1e6]], [[20., 1.], [750., .1]])
    drive = (-1000 * points[:, 1] * (1 + .2j), 7000, None, None)
    solver = MeridianFEMBEMSource(mesh, {"surface"}, drive, material, order=2)
    temperature = 40 + 1000 * ng.y
    solver.Update(temperature)
    expected = solver.coefficients[:, solver.free].copy()
    expected = expected[0] + 1j * expected[1]

    space = ng.H1(mesh, order=2, complex=True, dirichlet="axis")
    u, v = space.TnT()

    def curl(a):
        return ng.CF((-ng.grad(a)[1], ng.grad(a)[0] + a / ng.x))

    form = ng.BilinearForm(space)
    form += (solver.secant * ng.InnerProduct(curl(u), curl(v))
             + 1j * solver.omega * solver.sigma * u * v) * ng.x * solver.measure
    trace = solver.trace.toarray()
    free = solver.free
    secant = solver.secant.vec.FV().NumPy()
    temperature_values = solver.temperature.vec.FV().NumPy()
    secant[:] = material.Reluctivity(temperature_values, np.zeros(solver.nq))[0]
    iterate = np.zeros_like(expected)
    for _ in range(80):
        form.Assemble()
        values, columns, offsets = (np.asarray(item) for item in form.mat.CSR())
        dense = csr_matrix((values, columns, offsets),
                           shape=(space.ndof, space.ndof))[free][:, free].toarray()
        responses = solve(dense, trace)
        block = trace.T @ responses
        field = solve(np.eye(trace.shape[1]) + solver.reaction @ block, solver.incident)
        next_iterate = responses @ field
        if np.linalg.norm(next_iterate - iterate) <= 1e-10 * np.linalg.norm(next_iterate):
            break
        iterate = next_iterate
        solver.coefficients[:, free] = np.vstack([iterate.real, iterate.imag])
        solver.flux.Interpolate(solver.curl)
        amplitude = np.linalg.norm(solver.flux.vec.FV().NumPy().reshape(4, solver.nq), axis=0)
        updated, _ = material.Reluctivity(temperature_values, amplitude)
        secant[:] = .5 * (secant + updated)
    else:
        pytest.fail("synthetic secant block did not converge")
    np.testing.assert_allclose(next_iterate, expected, rtol=1e-6,
                               atol=1e-7 * np.linalg.norm(expected))
