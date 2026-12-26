"""Line integrals and surface forces against analytic values and independent quadrature of radia.Field.

Guards: radia.IntegrateField and radia.Force integrate the field that radia.Field returns, for every source.
Assumes: radia.Field itself is right; other tests cover it.
"""
import ngsolve as ng
import numpy as np
import pytest
from ngsolve.meshes import MakeStructured3DMesh

import radia

MU0 = 4e-7 * np.pi


def coil(z=0.):
    return radia.RacetrackCoil([0., 0., z], [.03, .04], [.04, .05], .02, 4, "man", "z", 1e7)


def magnet(center=(0., 0., 0.), size=.02):
    return radia.MagnetBox(list(center), [size] * 3, [0., 0., 1e6])


def quadrature(source, kind, start, stop, breaks=()):
    """Composite Gauss rule on 200 cells between consecutive breaks."""
    start, stop = np.array(start, float), np.array(stop, float)
    nodes, weights = np.polynomial.legendre.leggauss(16)
    edges = np.array([0., *breaks, 1.])
    grid = np.concatenate([np.linspace(a, b, 201)[:-1] for a, b in zip(edges[:-1], edges[1:])] + [[1.]])
    width = np.diff(grid)
    position = (grid[:-1, None] + width[:, None] * (nodes + 1) / 2).ravel()
    field = np.asarray(radia.Field(source, kind, start + position[:, None] * (stop - start)))
    return (width[:, None] * weights / 2).ravel() @ field * np.linalg.norm(stop - start)


def test_straight_current_matches_the_subtended_angle():
    """Guards: H of a long filament integrates to I times the angle over 2 pi."""
    wire = radia.FilamentCurrent([[0., 0., -1000.], [0., 0., 1000.]], 100.)
    start, stop = [-.3, .02, 0.], [.5, .02, 0.]
    angle = np.arctan2(.02, .5) - np.arctan2(.02, -.3)
    assert radia.IntegrateField(wire, "hx", start, stop) == pytest.approx(100. * angle / (2 * np.pi), rel=1e-7)
    assert radia.IntegrateField(wire, "bx", start, stop) == pytest.approx(MU0 * 100. * angle / (2 * np.pi), rel=1e-7)


def test_magnet_axis_matches_the_closed_field():
    """Guards: B on the axis of a cube magnet integrates like the closed expression, with mu0."""
    half, top = .01, 1e6
    nodes, weights = np.polynomial.legendre.leggauss(40)
    z = .04 + .01 * nodes

    def angle(d):
        return np.arctan(half**2 / (d * np.sqrt(2 * half**2 + d**2)))
    expected = .01 * weights @ (MU0 * top / np.pi * (angle(z - half) - angle(z + half)))
    assert radia.IntegrateField(magnet(), "bz", [0., 0., .03], [0., 0., .05]) == pytest.approx(expected, rel=1e-8)


@pytest.mark.parametrize("name", ["magnet", "coil", "nested"])
def test_integral_matches_independent_quadrature(name):
    """Guards: the integral follows radia.Field for magnets, coils and nested Compounds."""
    source = {"magnet": magnet, "coil": coil,
              "nested": lambda: radia.Compound([radia.Compound([coil()]), magnet()])}[name]()
    start, stop = [.003, .002, .012], [.02, -.01, .07]
    for kind in ("b", "h"):
        actual = radia.IntegrateField(source, kind, start, stop)
        expected = quadrature(source, kind, start, stop)
        np.testing.assert_allclose(actual, expected, rtol=0, atol=1e-8 * np.linalg.norm(expected))


def test_segment_through_a_magnet():
    """Guards: jumps of H on the faces are resolved, and B - mu0 H integrates to mu0 M times the thickness."""
    source = magnet()
    start, stop = [.001, .002, -.05], [.001, .002, .05]
    b, h = (np.array(radia.IntegrateField(source, kind, start, stop)) for kind in "bh")
    np.testing.assert_allclose(b - MU0 * h, [0., 0., MU0 * 1e6 * .02], rtol=0, atol=1e-8 * MU0 * 1e6 * .02)
    expected = quadrature(source, "h", start, stop, breaks=(.4, .6))
    np.testing.assert_allclose(h, expected, rtol=0, atol=1e-6 * 1e6 * .02)


def test_small_magnet_on_a_long_segment_is_found():
    """Guards: a 1 mm magnet away from the middle of a 4 m segment is not missed beside a larger source."""
    small = magnet((.3, 0., .4321), .001)
    start, stop = [.3001, .0002, -2.], [.3001, .0002, 2.]
    both = radia.Compound([magnet(), small])
    found = radia.IntegrateField(both, "bz", start, stop) - radia.IntegrateField(magnet(), "bz", start, stop)
    # The flux of B through the segment is almost all inside: mu0 M times the thickness.
    assert found == pytest.approx(MU0 * 1e6 * .001, rel=1e-3)


def test_selectors_direction_and_length():
    """Guards: component order, the same value from either end, one float for one component, and zero length."""
    source = coil()
    start, stop = [.01, .02, .03], [0., .01, .05]
    b, h = (radia.IntegrateField(source, kind, start, stop) for kind in "bh")
    assert radia.IntegrateField(source, "bh", start, stop) == b + h
    assert radia.IntegrateField(source, "hzbx", start, stop) == [h[2], b[0]]
    single = radia.IntegrateField(source, "bz", stop, start)
    assert isinstance(single, float) and single == pytest.approx(b[2], rel=1e-8)
    assert radia.IntegrateField(source, "b", start, start) == [0., 0., 0.]
    for wrong in ("", "m", "bq"):
        with pytest.raises(ValueError, match="selector"):
            radia.IntegrateField(source, wrong, start, stop)


def test_unresolved_integrand_raises(monkeypatch):
    """Guards: an integral that does not converge is not returned."""
    from radia import field_integral
    rng = np.random.default_rng(1)
    noisy = radia.BackgroundField(lambda p: [0., 0., 1. + rng.uniform()])
    monkeypatch.setattr(field_integral, "_MAX_POINTS", 10000)
    with pytest.raises(RuntimeError, match="did not converge"):
        radia.IntegrateField(noisy, "bz", [0., 0., 0.], [1., 0., 0.])


@pytest.mark.parametrize("start, stop", [
    ([-.01, 0., 0.], [.01, 0., 0.]), ([-.0123, 0., .1], [.0217, 0., .13]), ([-.01, -.007, 0.], [.013, .0091, .02]),
    ([0., 0., 0.], [.02, 0., 0.]), ([0., 0., -.1], [0., 0., .2]), ([-2., 0., 0.], [1.7, 0., .3])])
def test_line_current_on_the_path_raises(start, stop):
    """Guards: a path through, ending on or along a line current gives an error instead of a number."""
    wire = radia.FilamentCurrent([[0., 0., -1.], [0., 0., 1.]], 100.)
    for source in (wire, radia.Compound([wire, magnet((.1, .1, 0.))])):
        with pytest.raises(RuntimeError, match="line current"):
            radia.IntegrateField(source, "h", start, stop)


def test_path_close_to_a_line_current():
    """Guards: a path that misses a line current by 10 micrometres is integrated, not rejected."""
    wire = radia.FilamentCurrent([[0., 0., -1000.], [0., 0., 1000.]], 100.)
    actual = radia.IntegrateField(wire, "hx", [-.01, 1e-5, 0.], [.013, 1e-5, 0.])
    expected = -100. / (2 * np.pi) * (np.arctan(1300.) + np.arctan(1000.))
    assert actual == pytest.approx(expected, rel=1e-7)


def surface_force(source, z, half, cells=24):
    """Tensor Gauss rule with cells graded toward the center."""
    nodes, weights = np.polynomial.legendre.leggauss(8)
    edges = .02 * np.sinh(np.linspace(-1, 1, cells + 1) * np.arcsinh(half / .02))
    width = np.diff(edges)
    x = (edges[:-1, None] + width[:, None] * (nodes + 1) / 2).ravel()
    w = (width[:, None] * weights / 2).ravel()
    points = np.stack(np.meshgrid(x, x, [z], indexing="ij"), -1).reshape(-1, 3)
    field = np.asarray(radia.Field(source, "b", points))
    traction = (field[:, 2:] * field - .5 * np.sum(field**2, axis=1)[:, None] * [0., 0., 1.]) / MU0
    return np.outer(w, w).ravel() @ traction


@pytest.mark.parametrize("name", ["magnets", "magnet and coil"])
def test_force_matches_independent_quadrature(name):
    """Guards: the force resolves surfaces close to a source."""
    other = {"magnets": lambda: magnet((.004, 0., .03)), "magnet and coil": lambda: coil(.03)}[name]()
    source = radia.Compound([magnet(), other])
    actual = radia.Force(source, radia.ForceSurface([0., 0., .015], [.1, .1]))
    expected = surface_force(source, .015, .05)
    np.testing.assert_allclose(actual, expected, rtol=0, atol=1e-5 * np.linalg.norm(expected))


def test_magnetization_ends_at_the_iron_surface():
    """Guards: B just outside the iron has no mu0 M, on every face and on both sides of a reentrant edge."""
    from netgen.occ import Box, OCCGeometry, Pnt
    from radia.vim._field_batch import magnetization_from_solution
    rng = np.random.default_rng(0)
    skew = np.array([[1., .1, .05], [.02, .9, -.1], [.1, .03, 1.2]])
    for options in (dict(hexes=True), dict(hexes=False), dict(hexes=False, prism=True)):
        mesh = MakeStructured3DMesh(nx=2, ny=2, nz=2, mapping=lambda u, v, w: tuple(skew @ [u, v, w]), **options)
        constant = ng.GridFunction(ng.VectorL2(mesh, order=0))
        constant.Set((1., 2., 3.))
        for axis in range(3):
            for side in (0., 1.):
                for step in (-1e-6, 1e-6):
                    points = rng.uniform(.01, .99, (20, 3))
                    points[:, axis] = side + (2 * side - 1) * step
                    values = magnetization_from_solution({"gfM": constant}, points @ skew.T)
                    expected = [1., 2., 3.] if step < 0 else [0., 0., 0.]
                    np.testing.assert_allclose(values, np.tile(expected, (20, 1)), atol=1e-9)
    shape = Box(Pnt(0, 0, 0), Pnt(2, 2, 1)) - Box(Pnt(1, 1, -1), Pnt(3, 3, 2))
    constant = ng.GridFunction(ng.VectorL2(ng.Mesh(OCCGeometry(shape).GenerateMesh(maxh=.6)), order=0))
    constant.Set((1., 2., 3.))
    points = [1., 1., .5] + rng.uniform(-1e-5, 1e-5, (200, 3))
    values = magnetization_from_solution({"gfM": constant}, points)
    np.testing.assert_array_equal(values[:, 0] > .5, np.min(points[:, :2], axis=1) < 1.)


@pytest.mark.parametrize("options, points", [
    ({"image": "+x"}, [[-.007, .009, .011]]),
    ({"image": "-z"}, [[.007, .009, -.011]]),
    ({"image": "+x-z"}, [[-.007, .009, .011], [.007, .009, -.011], [-.007, .009, -.011]])])
def test_magnetization_of_the_images_is_in_b(options, points):
    """Guards: inside the image copies of the iron B includes mu0 M, matching the complete mesh."""
    def solve(low, **image):
        mesh = MakeStructured3DMesh(hexes=True, nx=round((.02 - low[0]) / .01), ny=round((.02 - low[1]) / .01),
                                    nz=round((.02 - low[2]) / .01), mapping=lambda u, v, w: tuple(
                                        a + (.02 - a) * t for a, t in zip(low, (u, v, w))))
        iron = radia.SoftIron(mesh, mu_r=100.)
        iron.Solve(radia.BackgroundField(lambda p: [0., 0., .1]), **image)
        return iron.container
    text = options.get("image", "xy")
    low = [-.02 if axis in text else 0. for axis in "xyz"]
    with ng.TaskManager():
        part, full = solve([0., 0., 0.], **options), solve(low)
        for kind in "mb":
            actual, expected = (np.asarray(radia.Field(iron, kind, points)) for iron in (part, full))
            np.testing.assert_allclose(actual, expected, rtol=0, atol=1e-4 * np.max(np.abs(expected)))


def test_magnetization_of_the_rotated_images():
    """Guards: M in the rotated and mirrored copies of a sector follows the rotation and the image sign."""
    from radia.vim._field_batch import magnetization_from_solution
    mesh = MakeStructured3DMesh(hexes=True, nx=1, ny=1, nz=1, mapping=lambda u, v, w: (
        .01 + .01 * u, .002 + .01 * v, .001 + .01 * w))
    with ng.TaskManager():
        result = radia.Solve(mesh, mu_r=100., H_ext=ng.CF((0., 0., 1e4)), image="-z", image_cyclic=4)
        point = np.array([.014, .005, .006])
        inside = magnetization_from_solution(result, point)[0]
        assert np.min(np.abs(inside)) > 1.
        for turn in range(4):
            c, s = round(np.cos(turn * np.pi / 2)), round(np.sin(turn * np.pi / 2))
            rotation = np.array([[c, -s, 0.], [s, c, 0.], [0., 0., 1.]])
            np.testing.assert_allclose(magnetization_from_solution(result, rotation @ point)[0],
                                       rotation @ inside, rtol=1e-12)
            mirrored = (rotation @ point) * [1., 1., -1.]
            np.testing.assert_allclose(magnetization_from_solution(result, mirrored)[0],
                                       (rotation @ inside) * [-1., -1., 1.], rtol=1e-12)


def test_force_is_the_same_on_every_plane_between_the_sources():
    """Guards: large surfaces at different heights, also close to a magnet or coil, give one force."""
    for other, planes in ((magnet((.004, 0., .03)), (.0101, .0105, .011, .015, .019, .0199)),
                          (coil(.03), (.013, .017))):
        source = radia.Compound([magnet(), other])
        forces = [radia.Force(source, radia.ForceSurface([0., 0., z], [.4, .4]))[2] for z in planes]
        assert np.ptp(forces) < 1e-4 * np.mean(forces), forces


def test_force_finds_a_small_pair_on_a_large_surface():
    """Guards: 1 mm magnets far from the first quadrature nodes are resolved on a 1 m rectangle."""
    pair = [magnet((.1234, .2345, z), .001) for z in (0., .002)]
    actual = radia.Force(radia.Compound([magnet((0., 0., -.3)), *pair]), radia.ForceSurface([0., 0., .001], [1., 1.]))
    # The far magnet adds its small force on the lone upper magnet; the pair force dominates.
    alone = radia.Force(radia.Compound(pair), radia.ForceSurface([.1234, .2345, .001], [.02, .02]))
    assert alone[2] > 1e-2
    assert actual[2] == pytest.approx(alone[2], rel=1e-3)


def test_magnetization_beside_an_inner_face_comes_from_the_right_element():
    """Guards: a tangential jump of M between elements sits at the face for every element type."""
    from radia.vim._field_batch import magnetization_from_solution
    for options in (dict(hexes=True), dict(hexes=False), dict(hexes=False, prism=True)):
        mesh = MakeStructured3DMesh(nx=2, ny=2, nz=2, **options)
        steps = ng.GridFunction(ng.VectorL2(mesh, order=0))
        steps.Set((0., ng.IfPos(ng.x - .5, 2., 1.), 0.))
        for offset, expected in ((-1e-6, 1.), (1e-6, 2.)):
            points = np.random.default_rng(3).uniform(.01, .99, (30, 3))
            points[:, 0] = .5 + offset
            np.testing.assert_allclose(magnetization_from_solution({"gfM": steps}, points)[:, 1], expected)


def test_solved_iron_uses_its_solution():
    """Guards: integral and force of solved soft iron in a nested Compound use the HDiv field."""
    mesh = MakeStructured3DMesh(hexes=True, nx=1, ny=1, nz=1, mapping=lambda u, v, w: (
        .02 * u - .01, .02 * v - .01, .02 * w - .01))
    iron = radia.SoftIron(mesh, mu_r=100.)
    source = coil(.03)
    with ng.TaskManager():
        iron.Solve(source)
        top = radia.Compound([radia.Compound([iron.container]), source])
        start, stop = [.001, .002, -.03], [.001, .002, .05]
        actual = radia.IntegrateField(top, "bz", start, stop)
        expected = quadrature(top, "bz", start, stop, breaks=(.25, .5))
        assert actual == pytest.approx(expected, rel=1e-7)
        assert abs(actual - quadrature(source, "bz", start, stop)) > 1e-2 * abs(actual)
        force = radia.Force(top, radia.ForceSurface([0., 0., .015], [.1, .1]))
        reference = surface_force(top, .015, .05)
    np.testing.assert_allclose(force, reference, rtol=0, atol=1e-5 * np.linalg.norm(reference))
