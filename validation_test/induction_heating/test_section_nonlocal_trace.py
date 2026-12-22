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
    from radia.bem.near_trace import _AssembleNearBlocks

    panel_indices = np.arange(len(target), dtype=np.intp)
    native_blocks = _AssembleNearBlocks(
        np.concatenate((target, source)), np.concatenate((signs, signs)),
        panel_indices, panel_indices + len(target), 24, len(target), None,
    )
    np.testing.assert_allclose(native_blocks, blocks, rtol=1e-12, atol=1e-17)
    observed = np.einsum("pi,pij,pj->", axial_flux(target), blocks, axial_flux(source))
    nodes, weights = np.polynomial.legendre.leggauss(100)
    x, y = np.meshgrid(nodes*.0025, nodes*.005, indexing="ij")
    solid_angle = sum(a*b*np.arctan2((a*.0025-x)*(b*.005-y), gap*np.sqrt(
        (a*.0025-x)**2+(b*.005-y)**2+gap**2)) for a in (-1, 1) for b in (-1, 1))
    expected = weights @ (solid_angle/(4*np.pi)) @ weights * .0025 * .005
    np.testing.assert_allclose(observed, expected, rtol=1e-7)


def test_bend_metric_uses_physical_trace_and_reference_work():
    """A constant RT0 trace and metric-weighted E pair once through the bend."""
    from scipy.sparse import diags

    from radia.bem.nonlocal_sibc import _SectionTracePairing

    radius = .030
    offset = np.array([-.004, .005])
    chord = .002
    contour_edge = .001
    reference_area = np.full(2, chord * contour_edge)
    physical_area = reference_area * (1 + offset / radius)
    average, test = _SectionTracePairing(diags(physical_area), physical_area, reference_area)
    field = np.array([2., 3.])
    u = np.array([4., 5.])
    np.testing.assert_allclose(average @ field, field, rtol=1e-13)
    np.testing.assert_allclose(field @ (test @ u), field @ (reference_area * u), rtol=1e-13)
    former = diags(1 / reference_area) @ diags(physical_area)
    assert np.linalg.norm(former @ field - field) > .1 * np.linalg.norm(field)


def test_swept_bend_resistance(tmp_path):
    """The complete bent-coil solve preserves the corrected strip pairing."""
    from math import cos, sin

    from radia.bem.nonlocal_sibc import SolveSweptSurface
    from radia.bem.swept_surface import WriteSweptSurface

    contour = [[0, 0], [.001, 0], [.001, .001], [0, .001]]
    caps = [[0, 1, 2], [0, 2, 3]]
    frames = [
        [[.03*cos(t), .03*sin(t), 0], [0, 0, 1], [cos(t), sin(t), 0]]
        for t in (0, .1, .2)
    ]
    path = tmp_path / "bend.vol"
    WriteSweptSurface(path, contour, frames, caps, omega=44000, conductivity=5.8e7)
    result = SolveSweptSurface(path, 44000, 5.8e7)
    assert result["relative_residual"] < 1e-6
    np.testing.assert_allclose(result["R"], 0.00010073621503950651, rtol=0.005)
