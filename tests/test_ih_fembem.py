"""Focused checks for the volume FEM-BEM induction-heating discretization."""

from concurrent.futures import ThreadPoolExecutor
from contextlib import ExitStack
from threading import get_ident
from types import SimpleNamespace

import numpy as np
import pytest
from scipy.linalg import lu_factor, lu_solve
from scipy.sparse import csr_matrix
from scipy.sparse import linalg as sparse_linalg

ng = pytest.importorskip("ngsolve")

from radia.ih_fembem import (
    ClosedSurfaceComponents, RevolveLayeredMesh, VolumeFEMBEMSource, _HarmonicFactor, _RevolvedBoundary,
    _HarmonicOwners, _PeriodCurl, _RotationInverse, _check_revolved_boundary, _csr, _rotation_blocks, _rotation_orbits,
)
from tests.thread_limit import LimitThreads


MERIDIAN = [(0.015, -0.015), (0.030, -0.015), (0.030, 0.015), (0.015, 0.015)]


@pytest.mark.parametrize("planes", [4, 7])
def test_revolved_mesh_refuses_invalid_planes(planes):
    with pytest.raises(ValueError, match="even number of planes"):
        RevolveLayeredMesh(MERIDIAN, [0.001], 0.008, planes)


def test_revolved_mesh_refuses_folded_layers():
    with pytest.raises(ValueError, match="layer"):
        RevolveLayeredMesh(MERIDIAN, [0.008], 0.008, 6)


def test_rotation_boundary_preserves_complex_phase():
    LimitThreads(2)
    with ng.TaskManager():
        mesh = RevolveLayeredMesh(MERIDIAN, [0.001], 0.008, 6)
        boundary = _RevolvedBoundary(mesh, 1, 6, dense_bytes_limit=2**25)
        rhs = np.random.default_rng(19).standard_normal(boundary.flux.ndof)
        phase = np.exp(0.7j)
        np.testing.assert_allclose(boundary.Apply(phase * rhs), phase * boundary.Apply(rhs),
                                   rtol=1e-12, atol=1e-12)


def test_harmonic_factor_keeps_signed_imaginary_offsets():
    stiffness = csr_matrix([[3, 1j], [-1j, 4]])
    mass = csr_matrix([[2, -0.4j], [0.4j, 3]])
    rng = np.random.default_rng(11)
    rhs = rng.normal(size=(2, 5)) + 1j * rng.normal(size=(2, 5))
    LimitThreads(2)
    with ng.TaskManager():
        factor = _HarmonicFactor(stiffness, mass)
        solution = factor.Solve(rhs)
        opposite = factor.Solve(rhs, transpose=True)
    reference = lu_factor((stiffness + 1j * mass).toarray())
    np.testing.assert_allclose(solution, lu_solve(reference, rhs), atol=1e-13)
    np.testing.assert_allclose(opposite, lu_solve(reference, rhs, trans=1), atol=1e-13)


@pytest.mark.parametrize("planes", [6, 8])
def test_rotation_inverse_matches_unreduced_coupled_operator(planes, monkeypatch):
    caller = get_ident()
    threaded = planes == 8
    lifetimes = []
    splu = sparse_linalg.splu

    class TrackedFactor:
        def __init__(self, *args, **kwargs):
            self.factor = splu(*args, **kwargs)
            self.creator = get_ident()

        def solve(self, *args, **kwargs):
            if threaded:
                assert self.creator == get_ident()
            return self.factor.solve(*args, **kwargs)

        def __del__(self):
            lifetimes.append((self.creator, get_ident()))

    monkeypatch.setattr(sparse_linalg, "splu", TrackedFactor)
    LimitThreads(2)
    with ng.TaskManager():
        mesh = RevolveLayeredMesh(MERIDIAN, [0.001], 0.02, planes)
        boundary = _RevolvedBoundary(mesh, 1, planes, dense_bytes_limit=2**25)
        u, v = boundary.volume.TnT()
        mu0 = 4e-7 * np.pi
        k = _csr(ng.BilinearForm(ng.curl(u) * ng.curl(v) / (20 * mu0) * ng.dx).Assemble().mat)
        m = _csr(ng.BilinearForm((2 * np.pi * 7000 * 5e6) * u * v * ng.dx).Assemble().mat)
        rng = np.random.default_rng(7)
        loop = np.zeros(k.shape[0])
        loop[boundary.volume_orbits] = rng.normal(size=boundary.volume_orbits.shape[1])
        rhs = rng.normal(size=len(loop)) + 1j * rng.normal(size=len(loop))
        orbits = boundary.volume_orbits
        stiffness_blocks = _rotation_blocks(k, orbits, orbits, "Curl stiffness")
        mass_blocks = _rotation_blocks(m, orbits, orbits, "Conductive mass")
        with ExitStack() as stack:
            pool = stack.enter_context(ThreadPoolExecutor(max_workers=2))
            owners = _HarmonicOwners(stack, 2) if threaded else None
            for _ in range(3):
                inverse = _RotationInverse(
                    boundary, stiffness_blocks, mass_blocks, loop, pool.map, owners)
                result = inverse(rhs)
                del inverse
        assert len(lifetimes) == 3 * (len(orbits) // 2 + 1)
        assert all(creator == releaser for creator, releaser in lifetimes)
        worker_ids = {creator for creator, _ in lifetimes}
        if threaded:
            assert len(worker_ids) == 2 and caller not in worker_ids
        else:
            assert worker_ids == {caller}
    trace = boundary.trace
    coupled = ((k + 1j * m) @ result + loop * (loop @ result)
               + trace.T @ boundary.Apply(trace @ result) / mu0)
    np.testing.assert_allclose(coupled, rhs, rtol=1e-9, atol=1e-9)


@pytest.mark.parametrize("order", [1, 2])
def test_point_rules_in_heat_load_and_assembly(order):
    LimitThreads(2)
    with ng.TaskManager():
        mesh = RevolveLayeredMesh(MERIDIAN, [0.001], 0.008, 6)
        rule = ng.comp.IntegrationRuleSpace(mesh, order=2 * order)
        rules = rule.GetIntegrationRules()
        assert ng.ET.PRISM in rules and ng.ET.HEX in rules
        coefficient = ng.GridFunction(rule)
        points = coefficient.vec.FV().NumPy()
        points[:] = np.random.default_rng(17).uniform(1, 2, len(points))
        space = ng.H1(mesh, order=order)
        u, v = space.TnT()
        expression = coefficient * u * v
        scalar = ng.SymbolicBFI(expression, simd_evaluate=False)
        for kind, quadrature in rules.items():
            scalar.SetIntegrationRule(kind, quadrature)
        reference = ng.BilinearForm(space)
        reference += scalar
        expected = _csr(reference.Assemble().mat)
        simd = ng.BilinearForm(expression * ng.dx(intrules=rules))
        actual = _csr(simd.Assemble().mat)
        assert abs(actual - expected).max() < 1e-12 * abs(expected).max()
        source = object.__new__(VolumeFEMBEMSource)
        source.loss, source._loss_rules = coefficient, rules
        load = ng.LinearForm(space)
        load += source.heat_load(v)
        linear = ng.GridFunction(space)
        linear.Set(1 + 10 * ng.z)
        weak = load.Assemble().vec.InnerProduct(linear.vec)
        integral = ng.Integrate(coefficient * linear * ng.dx(intrules=rules), mesh)
        assert weak == pytest.approx(integral, rel=1e-12)
        points[:] = np.roll(points, 1)
        assert abs(_csr(simd.Assemble().mat) - expected).max() > 1e-5 * abs(expected).max()


def test_source_boundary_refuses_wrong_plane_count():
    LimitThreads(2)
    with ng.TaskManager():
        mesh = RevolveLayeredMesh(MERIDIAN, [0.001], 0.008, 6)
        with pytest.raises(ValueError, match="plane count|rotation period|rotation sectors"):
            _check_revolved_boundary(mesh, 8)


@pytest.mark.parametrize("mutation", ["missing_strip", "wrong_label"])
def test_source_boundary_refuses_missing_or_mislabeled_faces(mutation):
    LimitThreads(2)
    with ng.TaskManager():
        mesh = RevolveLayeredMesh(MERIDIAN, [0.001], 0.008, 6)
        boundary = list(mesh.Elements(ng.BND))
        if mutation == "missing_strip":
            per_sector = len(boundary) // 6
            boundary = [face for i, face in enumerate(boundary) if i % per_sector != 0]
            expected = "missing exterior faces"
        else:
            boundary[0] = SimpleNamespace(faces=boundary[0].faces, mat="surface")
            expected = "Boundary labels"
        altered = SimpleNamespace(Elements=lambda region: boundary if region == ng.BND else mesh.Elements(region))
        with pytest.raises(ValueError, match=expected):
            _check_revolved_boundary(altered, 6)


def test_source_boundary_refuses_incomplete_volume_orbits(monkeypatch):
    import radia.ih_fembem as fembem

    def incomplete_orbits(space, region, periods):
        orbits = _rotation_orbits(space, region, periods)
        return orbits[:, :-1] if region == ng.VOL else orbits

    monkeypatch.setattr(fembem, "_rotation_orbits", incomplete_orbits)
    LimitThreads(2)
    with ng.TaskManager():
        mesh = RevolveLayeredMesh(MERIDIAN, [0.001], 0.008, 6)
        with pytest.raises(ValueError, match="cover every workpiece DOF"):
            _RevolvedBoundary(mesh, 1, 6, dense_bytes_limit=2**25)


@pytest.mark.parametrize(("order", "planes"), [(1, 6), (2, 8), (3, 10)])
def test_period_curl_matches_direct_assembly(order, planes):
    LimitThreads(2)
    with ng.TaskManager():
        mesh = RevolveLayeredMesh(MERIDIAN, [0.001], 0.015, planes)
        volume = ng.HCurl(mesh, order=order)
        orbits = _rotation_orbits(volume, ng.VOL, planes // 2)
        rule = ng.comp.IntegrationRuleSpace(mesh, order=2 * order)
        rules = rule.GetIntegrationRules()
        operator = _PeriodCurl(volume, rule, rules, orbits)
        rng = np.random.default_rng(604)
        x = (rng.normal(size=volume.ndof) + 1j * rng.normal(size=volume.ndof)) * 1e-3
        y = (rng.normal(size=volume.ndof) + 1j * rng.normal(size=volume.ndof)) * 1e-3
        periods, points = operator.periods, operator.points
        computed = operator.Curl(x)
        vector = ng.VectorValued(rule, dim=3)
        reference = ng.GridFunction(vector)
        g = ng.GridFunction(volume)
        for offset, component in ((0, x.real), (periods, x.imag)):
            g.vec.FV().NumPy()[:] = component
            reference.Interpolate(ng.curl(g))
            expected = np.asarray(reference.vec).reshape(3, periods, points)
            for period in range(periods):
                angle = 2 * np.pi * period / periods
                c, s = np.cos(angle), np.sin(angle)
                rotation = np.array([[c, -s, 0], [s, c, 0], [0, 0, 1]])
                np.testing.assert_allclose(rotation @ computed[..., offset + period],
                                           expected[:, period], rtol=1e-9, atol=1e-9)

        nu = ng.GridFunction(rule)
        temperature = ng.GridFunction(rule)
        temperature.Interpolate(450 + 3000 * ng.x + 1700 * ng.y)
        values = 1 + temperature.vec.FV().NumPy().reshape(periods, points) / 500
        dual = rng.normal(size=computed.shape)
        weighted_dual = dual * operator.weight[None, :, None]
        np.testing.assert_allclose(np.vdot(computed, weighted_dual),
                                   np.vdot(x, operator.Transpose(weighted_dual)).real, rtol=1e-10)
        nu.vec.FV().NumPy()[:] = values.ravel()
        u, v = volume.TnT()
        integrator = ng.SymbolicBFI(nu * ng.curl(u) * ng.curl(v), simd_evaluate=False)
        for kind, quadrature in rules.items():
            integrator.SetIntegrationRule(kind, quadrature)
        form = ng.BilinearForm(volume)
        form += integrator
        expected = _csr(form.Assemble().mat) @ x
        actual = operator.Transpose(computed * np.tile(values.T * operator.weight[:, None], 2))
        np.testing.assert_allclose(actual, expected, rtol=1e-9, atol=1e-9)

        average = values.mean(axis=0)
        nu.vec.FV().NumPy()[:] = np.tile(average, periods)
        expected_blocks = _rotation_blocks(_csr(form.Assemble().mat), orbits, orbits, "Curl")
        for actual, expected in zip(operator.Blocks(average), expected_blocks):
            assert abs(actual - expected).max() <= 1e-9 * max(1, abs(expected).max())

        mass_integrator = ng.SymbolicBFI(nu * u * v, simd_evaluate=False)
        for kind, quadrature in rules.items():
            mass_integrator.SetIntegrationRule(kind, quadrature)
        mass_form = ng.BilinearForm(volume)
        mass_form += mass_integrator
        average_mass = _csr(mass_form.Assemble().mat)
        nu.vec.FV().NumPy()[:] = values.ravel()
        mass = _csr(mass_form.Assemble().mat)
        expected_mass = _rotation_blocks(average_mass, orbits, orbits, "Mass")
        for actual, expected in zip(operator.AverageMassBlocks(mass), expected_mass):
            assert abs(actual - expected).max() <= 1e-9 * abs(average_mass).max()

        def reluctivity(curl):
            norm_squared = np.sum(curl[..., :periods]**2 + curl[..., periods:]**2, axis=0)
            return 1 + 0.1 * norm_squared

        def residual(field):
            curl = operator.Curl(field)
            return operator.Transpose(curl * np.tile(reluctivity(curl) * operator.weight[:, None], 2))

        magnitude_squared = np.sum(computed[..., :periods]**2 + computed[..., periods:]**2, axis=0)
        magnitude = np.tile(np.sqrt(magnitude_squared), 2)
        unit_flux = np.divide(computed, magnitude, out=np.zeros_like(computed), where=magnitude > 0)
        tangent = operator.PrepareTangent(unit_flux, reluctivity(computed), 0.2 * magnitude_squared)
        epsilon = 1e-5
        numerical = (residual(x + epsilon * y) - residual(x - epsilon * y)) / (2 * epsilon)
        np.testing.assert_allclose(operator.Tangent(y, tangent), numerical, rtol=1e-7, atol=1e-7)


def _mesh_with_holes(holes, detached=False):
    from netgen.occ import Box, Cylinder, Glue, OCCGeometry, Pnt, Z

    body = Box(Pnt(-1., -.8, -.35), Pnt(1., .8, .35))
    body.faces.name = "exterior"
    for x in holes:
        bore = Cylinder(Pnt(x, 0., -.35), Z, r=.18, h=.7)
        bore.faces.name = "bore"
        body -= bore
    if detached:
        unit = Box(Pnt(1.3, -.3, -.2), Pnt(1.8, .3, .2))
        body = Glue([body, unit])
    LimitThreads(2)
    with ng.TaskManager():
        return ng.Mesh(OCCGeometry(body).GenerateMesh(maxh=.45))


@pytest.mark.parametrize(("holes", "detached", "genera"), [
    ([], False, [0]), ([0.], False, [1]), ([-.5, .5], False, [2]), ([0.], True, [0, 1]),
])
def test_surface_genera(holes, detached, genera):
    mesh = _mesh_with_holes(holes, detached)
    assert sorted(genus for genus, _ in ClosedSurfaceComponents(mesh)) == genera


@pytest.mark.parametrize(("holes", "loops"), [([0.], ()), ([], ((None, None),))])
def test_requires_one_loop_per_handle(holes, loops):
    mesh = _mesh_with_holes(holes)
    field = ng.CF((0, 0, 0))
    with pytest.raises(ValueError, match="requires .* auxiliary loop pairs"):
        VolumeFEMBEMSource(mesh, None, 1., field, field, loops=loops)


def test_general_closed_source_rotates_with_complex_drive():
    class LinearMaterial:
        def Conductivity(self, temperature):
            return 5e6

        def Reluctivity(self, temperature, amplitude):
            value = np.full_like(amplitude, 1 / (2 * 4e-7 * np.pi))
            return value, value

    from netgen.occ import OCCGeometry, Pnt, Sphere

    LimitThreads(2)
    with ng.TaskManager():
        mesh = ng.Mesh(OCCGeometry(Sphere(Pnt(0, 0, 0), .02)).GenerateMesh(maxh=.02))
        mesh.Curve(3)
        h = ng.CF((0., 0., 100.))
        a = 2e-7 * np.pi * 100 * ng.CF((-ng.y, ng.x, 0.))
        source = VolumeFEMBEMSource(mesh, LinearMaterial(), 60., h, a, order=1)
        source.Update(293.)
        initial = source.gf.vec.FV().NumPy().copy().reshape(2, -1)
        power = source.power
        phase = np.exp(.7j)
        source.UpdateDrive(phase * h, phase * a)
        source.Update(293.)
        rotated = source.gf.vec.FV().NumPy().reshape(2, -1)

    assert power > 0
    assert source.power == pytest.approx(power, rel=1e-6, abs=0)
    assert source.update_work["relative_residuals"][-1] <= 1e-6
    field = initial[0] + 1j * initial[1]
    difference = rotated[0] + 1j * rotated[1] - phase * field
    assert np.linalg.norm(difference) <= 1e-6 * np.linalg.norm(field)


def test_general_closed_order_two_sphere_loss():
    """Guards: order-two boundary preconditioner assembly and Joule loss."""
    from netgen.occ import OCCGeometry, Pnt, Sphere

    mu0 = 4e-7 * np.pi
    radius = .01
    frequency = 50.
    sigma = 5e6
    field = 200.

    class LinearMaterial:
        def Conductivity(self, temperature):
            return sigma

        def Reluctivity(self, temperature, amplitude):
            value = np.full_like(amplitude, 1 / mu0)
            return value, value

    LimitThreads(2)
    with ng.TaskManager():
        geometry = OCCGeometry(Sphere(Pnt(0, 0, 0), radius))
        mesh = ng.Mesh(geometry.GenerateMesh(maxh=.012)).Curve(3)
        h = ng.CF((0, 0, field))
        a = mu0 * field / 2 * ng.CF((-ng.y, ng.x, 0))
        source = VolumeFEMBEMSource(mesh, LinearMaterial(), frequency, h, a, order=2)
        source.Update(20.)

    # Analytic loss from integrating sigma * omega**2 * abs(A_phi)**2 / 2.
    # A_phi = (3 mu0 H R / (2 x j0(x))) j1(x r / R) sin(theta),
    # with x = R sqrt(-i omega mu0 sigma) and j0, j1 spherical Bessel functions.
    assert source.power == pytest.approx(6.525998326263649e-7, rel=.01, abs=0)


def test_two_handles_can_be_driven_independently():
    class LinearMaterial:
        def Conductivity(self, temperature):
            return 1e5

        def Reluctivity(self, temperature, amplitude):
            value = np.full_like(amplitude, 1 / (8e-7 * np.pi))
            return value, value

    def winding(x, radius, horizontal=False):
        h = a = ng.CF((0., 0., 0.))
        for q in 2 * np.pi * np.arange(192) / 192:
            y, z = radius * np.cos(q), radius * np.sin(q)
            d = ng.CF((ng.x - x, ng.y - radius - y, ng.z - z))
            dl = (2 * np.pi / 192) * ng.CF((0., -z, y))
            if horizontal:
                d = ng.CF((ng.x - x - y, ng.y - z, ng.z))
                dl = (2 * np.pi / 192) * ng.CF((-z, y, 0.))
            distance = ng.sqrt(d * d)
            h += ng.Cross(dl, d) / (4 * np.pi * distance**3)
            a += 1e-7 * dl / distance
        return h.Compile(), a.Compile()

    mesh = _mesh_with_holes([-.5, .5])
    loops = [winding(-.5, .31, horizontal=True), winding(.5, .31, horizontal=True)]
    drives = [winding(-.45, .85), winding(.45, .85)]
    zero = ng.CF((0., 0., 0.))
    LimitThreads(2)
    with ng.TaskManager():
        source = VolumeFEMBEMSource(mesh, LinearMaterial(), 1., *drives[0],
                                    loops=loops, order=1)
        fields = []
        for h, a in drives:
            source.UpdateDrive(h, a)
            source.Update(293.)
            assert source.power > 0
            assert source.update_work["relative_residuals"][-1] <= 1e-6
            fields.append(source.gf.vec.FV().NumPy().copy())
        with pytest.raises(ValueError, match="Stokes"):
            source.UpdateDrive(drives[0][0], zero)
        with pytest.raises(ValueError, match="independent workpiece handles"):
            VolumeFEMBEMSource(mesh, LinearMaterial(), 1., *drives[0],
                               loops=[loops[0], loops[0]], order=1)
        with pytest.raises(ValueError, match="independent workpiece handles"):
            VolumeFEMBEMSource(mesh, LinearMaterial(), 1., *drives[0],
                               loops=[loops[0], (zero, zero)], order=1)
    assert np.linalg.matrix_rank(fields) == 2


def test_reaction_multipoles_match_direct_kernel():
    from radia.ih_fembem import _ReactionExpansion

    rng = np.random.default_rng(729)
    locations = rng.uniform(-.01, .01, (36, 3))
    currents = rng.standard_normal((36, 3)) + 1j * rng.standard_normal((36, 3))
    moments = .001 * (rng.standard_normal((36, 3)) + 1j * rng.standard_normal((36, 3)))
    points = np.array([[.011, -.002, .003], [.025, .03, .01], [.05, -.005, 0.]])
    displacement = points[:, None] - locations
    radius = np.linalg.norm(displacement, axis=2)[..., None]
    direct_a = 1e-7 * np.sum(currents / radius + np.cross(moments, displacement) / radius**3, axis=1)
    direct_h = np.sum(
        (np.cross(currents, displacement) - moments) / radius**3
        + 3 * np.sum(displacement * moments, axis=2)[..., None] * displacement / radius**5,
        axis=1,
    ) / (4 * np.pi)
    LimitThreads(2)
    with ng.TaskManager():
        potential, field = _ReactionExpansion(locations, currents, moments).Evaluate(points)
    for actual, expected in [(potential, direct_a), (field, direct_h)]:
        assert np.linalg.norm(actual - expected) <= 1e-6 * np.linalg.norm(expected)


def test_general_source_updates_conductivity_with_temperature():
    from netgen.occ import OCCGeometry, Pnt, Sphere

    class LinearMaterial:
        def Conductivity(self, temperature):
            return 1e3 * temperature

        def Reluctivity(self, temperature, amplitude):
            value = np.full_like(amplitude, 1 / (4e-7 * np.pi))
            return value, value

    LimitThreads(2)
    with ng.TaskManager():
        mesh = ng.Mesh(OCCGeometry(Sphere(Pnt(0, 0, 0), .02)).GenerateMesh(maxh=.025))
        h = ng.CF((0., 0., 100.))
        a = 2e-7 * np.pi * 100 * ng.CF((-ng.y, ng.x, 0.))
        source = VolumeFEMBEMSource(mesh, LinearMaterial(), 1., h, a, order=1)
        source.Update(300.)
        first = source.power
        source.Update(600.)
    assert first > 0
    assert source.power / first == pytest.approx(2., rel=1e-3)


def test_linear_solves_stop_at_the_remaining_newton_tolerance():
    """Guards: the last linear solve reaches only what the Newton stop still needs.

    Solving each step to a tenth of its residual hit the iteration limit on fine meshes.
    """
    from netgen.occ import OCCGeometry, Pnt, Sphere

    class SaturatingMaterial:
        def Conductivity(self, temperature):
            return 5e6

        def Reluctivity(self, temperature, amplitude):
            scale, growth = 1 / (200 * 4e-7 * np.pi), 4 * amplitude**2
            return scale * (1 + growth), scale * (1 + 3 * growth)

    LimitThreads(2)
    results = []
    with ng.TaskManager():
        mesh = ng.Mesh(OCCGeometry(Sphere(Pnt(0, 0, 0), .02)).GenerateMesh(maxh=.02))
        h = ng.CF((0., 0., 2e5))
        a = 2e-7 * np.pi * 2e5 * ng.CF((-ng.y, ng.x, 0.))
        for tolerance in (1e-3, 1e-6):
            source = VolumeFEMBEMSource(mesh, SaturatingMaterial(), 60., h, a, order=1,
                                        nonlinear_tolerance=tolerance)
            source.Update(293.)
            assert source.update_work["relative_residuals"][-1] <= tolerance
            results.append((source.power, source.update_work["krylov_steps"]))
    (power, steps), (reference, strict) = results
    assert power == pytest.approx(reference, rel=1e-3)
    assert steps[-1] < strict[len(steps) - 1], (steps, strict)
