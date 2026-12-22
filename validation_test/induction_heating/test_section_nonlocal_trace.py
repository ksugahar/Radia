"""Independent static trace qualification for parallel plates."""

import numpy as np

from radia.bem.near_trace import IntegrateRT0TracePairs


def test_static_trace_against_rectangular_solid_angle():
    """An axial unit sheet gives the integrated solid angle across the gap."""
    rectangle = np.array([
        [-.0025, -.005, 0], [.0025, -.005, 0],
        [.0025, .005, 0], [-.0025, .005, 0],
    ])
    triangles = rectangle[[[0, 1, 2], [0, 2, 3]]]
    source = np.tile(triangles, (2, 1, 1))
    gap = .0005
    target = np.repeat(triangles, 2, axis=0) + [0, 0, gap]
    signs = np.ones((4, 3))

    def axial_flux(tri):
        opposite_edges = np.roll(tri, -1, axis=1) - np.roll(tri, 1, axis=1)
        return opposite_edges[..., 1]

    blocks = IntegrateRT0TracePairs(target, source, signs, signs, order=24)
    observed = np.einsum("pi,pij,pj->", axial_flux(target), blocks, axial_flux(source))
    nodes, weights = np.polynomial.legendre.leggauss(100)
    x, y = np.meshgrid(nodes*.0025, nodes*.005, indexing="ij")
    solid_angle = sum(a*b*np.arctan2((a*.0025-x)*(b*.005-y), gap*np.sqrt(
        (a*.0025-x)**2+(b*.005-y)**2+gap**2)) for a in (-1, 1) for b in (-1, 1))
    expected = weights @ (solid_angle/(4*np.pi)) @ weights * .0025 * .005
    np.testing.assert_allclose(observed, expected, rtol=1e-7)
