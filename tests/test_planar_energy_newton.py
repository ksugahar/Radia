"""Guards: closed-ball constitutive derivatives on both sides of saturation."""
import numpy as np
import pytest

from radia import MU0
from radia.vim._planar_energy import _PlanarMaterial


@pytest.mark.parametrize("q", [np.array([[1., 2.]]), np.array([[1.7, 2.3]])])
def test_planar_energy_material_derivatives(q):
    law = _PlanarMaterial([[0., 0.], [1., 3. * MU0], [2., 5. * MU0]])
    direction = np.array([[0.6, -0.8]])
    epsilon = 1e-5
    gradient, tangent, _ = law.evaluate(q)
    plus, _, upper = law.evaluate(q + epsilon * direction)
    minus, _, lower = law.evaluate(q - epsilon * direction)
    assert (upper - lower) / (2 * epsilon) == pytest.approx(
        np.sum(gradient * direction), rel=1e-8)
    np.testing.assert_allclose((plus - minus) / (2 * epsilon),
                               np.einsum("nij,nj->ni", tangent, direction), rtol=1e-8)


@pytest.mark.parametrize("geometry_order", [1, 2])
def test_planar_energy_uniform_cylinder_saturation(geometry_order):
    """Guards: the public solve enforces the finite-field saturation plateau."""
    import ngsolve as ng
    import radia
    from netgen.geom2d import SplineGeometry

    from radia.vim._planar_energy import _PlanarEnergy

    geometry = SplineGeometry()
    geometry.AddCircle((0, 0), 1.)
    mesh = ng.Mesh(geometry.GenerateMesh(maxh=0.4))
    mesh.Curve(geometry_order)
    table = [[0., 0.], [1., 3. * MU0], [2., 5. * MU0]]
    with ng.TaskManager():
        full = radia.Solve(mesh, H_ext=ng.CoefficientFunction((6., 0.)),
                           bh_table=table, newton_tangent_reuse=False)
        result = radia.Solve(mesh, H_ext=ng.CoefficientFunction((6., 0.)), bh_table=table)
        energy = _PlanarEnergy(result["body"].fes, table)
        energy.evaluate(result["m"])
        samples = energy.samples.vec.FV().NumPy().reshape(2, -1).T
        if geometry_order == 1:
            assert energy.vertices is not None
            vertices = energy.vertices.sample(energy.magnetization)
            assert np.all(np.linalg.norm(vertices, axis=1) <= energy.vertices.caps)
    # H_int = H_ext - M/2 for a long circular cylinder in transverse H.
    # At M=3, H_int=4.5 is beyond the last table row (H=2).
    np.testing.assert_allclose(result["M_avg"], [3., 0.], atol=3e-5)
    assert np.all(np.linalg.norm(samples, axis=1) <= energy.caps)
    assert result["solve_timings"]["tangent_assemblies"] <= result["iters"]
    assert full["solve_timings"]["tangent_assemblies"] == full["iters"]
    assert np.linalg.norm(result["m"] - full["m"]) <= 1e-6 * np.linalg.norm(full["m"])

def test_energy_tangent_refresh_tracks_contraction():
    """Guards: tangent refresh follows accepted residual contraction."""
    from radia.vim._solve import _refresh_energy_tangent

    residuals = [10., 5., 0.4, 0.05, 0.001]
    previous = [None, *residuals[:-1]]
    assert [_refresh_energy_tangent(True, p, r) for p, r in zip(previous, residuals)] == [
        True, True, False, True, False]
    assert all(_refresh_energy_tangent(False, p, r) for p, r in zip(previous, residuals))


def test_planar_static_material_setup_tracks_table_content():
    """Guards: a body reuses equal material data and rebuilds after an in-place edit."""
    import ngsolve as ng
    import radia
    from netgen.geom2d import SplineGeometry

    geometry = SplineGeometry()
    geometry.AddCircle((0, 0), 1.)
    mesh = ng.Mesh(geometry.GenerateMesh(maxh=0.4))
    applied = ng.CoefficientFunction((1., 0.))
    table = [[0., 0.], [1., 3. * MU0], [2., 6. * MU0]]
    with ng.TaskManager():
        first = radia.Solve(mesh, H_ext=applied, bh_table=table)
        body = first["body"]
        load = body.project(applied)
        prepared = body._material_energy[1]
        repeated, _, _ = body.SolveNonlinear([row[:] for row in table], load)
        assert body._material_energy[1] is prepared
        assert np.linalg.norm(repeated - first["m"]) <= 1e-6 * np.linalg.norm(first["m"])

        table[1][1] = 4. * MU0
        table[2][1] = 8. * MU0
        changed, _, _ = body.SolveNonlinear(table, load)
        assert body._material_energy[1] is not prepared
        fresh = radia.Solve(mesh, H_ext=applied, bh_table=table)
        assert np.linalg.norm(changed - fresh["m"]) <= 1e-6 * np.linalg.norm(fresh["m"])

@pytest.mark.parametrize("nonlinear", [False, True])
def test_planar_two_material_cylinder_normal_trace(nonlinear):
    """Guards: recover the exact coated cylinder field with distinct material laws."""
    import ngsolve as ng
    from netgen.geom2d import SplineGeometry

    import radia

    radius = .1
    geometry = SplineGeometry()
    geometry.AddCircle((0., 0.), radius / 2, leftdomain=1, rightdomain=2)
    geometry.AddCircle((0., 0.), radius, leftdomain=2, rightdomain=0)
    geometry.SetMaterial(1, "inner")
    geometry.SetMaterial(2, "shell")
    mesh = ng.Mesh(geometry.GenerateMesh(maxh=.05))
    laws = {"inner": 4., "shell": 2.}
    if nonlinear:
        h = np.array([0., 10., 20.])
        options = {"bh_table": {label: np.column_stack((h, MU0 * mu * h))
                                for label, mu in laws.items()}}
    else:
        options = {"mu_r": laws}
    x = ng.CF((ng.x, ng.y))
    radius2 = x * x
    direction = ng.CF((1., 0.))
    dipole = (direction - 2 * ng.x * x / radius2) / radius2
    # Match tangential H and normal B at r=R/2 and r=R with unit applied H.
    exact = mesh.MaterialCF({
        "inner": (64 / 37) * direction,
        "shell": 2 * ((24 / 37) * direction - (2 * radius**2 / 37) * dipole),
    })
    with ng.TaskManager():
        result = radia.Solve(mesh, H_ext=direction, order=1, **options)
        body = result["body"]
        magnetization = ng.GridFunction(body.fes)
        coordinates = body._coordinates
        magnetization.vec.FV().NumPy()[:] = (result["m"] if coordinates is None
                                            else coordinates.lift @ result["m"])
        difference = mesh.MaterialCF({"inner": 4 / 3, "shell": 2.}) * magnetization - exact
        error = np.sqrt(ng.Integrate(difference * difference, mesh, order=8)
                        / ng.Integrate(exact * exact, mesh, order=8))
    assert error < .03, error


@pytest.mark.parametrize("stiffness, warm, expected", [
    (5., False, [1., 10., 100., 100.]), (20., False, [1., 10., 100., 100.]), (60., False, [1., 10., 100., 1e3]),
    (1000., False, [1., 10., 100., 1e3, 1e4]), (5., True, [1e3, 1e4])])
def test_the_penalty_grows_only_while_the_magnetization_stays_off_its_proximal_points(stiffness, warm, expected):
    """Guards: from a cold start the penalty ramps to 100 and is then held while each stage takes off three quarters of the
    distance; a stiff body still raises it, and a warm start takes the full growth.
    Assumes: one capped unknown of cap 1 with the linear field ``stiffness`` M, solved by M = 1 with the field 2."""
    from radia.vim._planar_energy import _PlanarEnergy, _ProximalSites

    penalties = []

    class Energy(_PlanarEnergy):
        multiplier = [np.array([[1.]])] if warm else None
        penalty, previous_rhs = 1e3, np.array([stiffness + 1.])
        mass = mat = property(lambda self: self)

        def __init__(self):
            pass

        def Assemble(self):
            pass

        def _stage(self, state, multiplier, penalty, margin):
            penalties.append(penalty)
            return [_ProximalSites(state[:, None], np.ones(1), np.ones(1), multiplier and multiplier[0], penalty, margin)]

        def _change(self, direction):
            return [direction[:, None]]

        def evaluate(self, state, stage=None, change=None, fraction=0.):
            [(self.tensor, density)] = self._respond(stage, change, fraction)
            return density.sum(), stage[0].field.ravel()

    class Body:
        ndof = 1
        last_solve_timings = {}

        def apply_demag(self, state):
            return stiffness * state

        def _solve_mass_preconditioned_tangent(self, mass, right):
            direction = right / (stiffness + energy.tensor[:, 0, 0])
            return direction, stiffness * direction

    energy = Energy()
    state, _, _ = energy.solve(Body(), np.array([stiffness + 2.]), 1e-7, 60, initial=np.array([1.]) if warm else None,
                               input_jump=not warm)
    assert state[0] == pytest.approx(1., abs=2e-7)
    assert penalties[:len(expected)] == pytest.approx(expected), penalties


def _diagonal_energy(stiffness, weights, radial=None):
    """Production proximal Newton for uncoupled unknowns of cap 1, so the exact minimum clips each one."""
    from radia.vim._planar_energy import _PlanarEnergy, _ProximalSites

    class Energy(_PlanarEnergy):
        ndof = len(weights)
        last_solve_timings = {}
        mass = mat = property(lambda self: self)

        def __init__(self):
            self.multiplier = None

        def Assemble(self):
            pass

        def _stage(self, state, multiplier, penalty, margin):
            return [_ProximalSites(state[:, None], np.ones(self.ndof), weights, multiplier and multiplier[0], penalty,
                                   margin, radial)]

        def _change(self, direction):
            return [direction[:, None]]

        def evaluate(self, state, stage=None, change=None, fraction=0.):
            if stage is None:
                return 0., np.zeros_like(state)
            [(self.tensor, density)] = self._respond(stage, change, fraction)
            return weights @ density, weights * stage[0].field.ravel()

        def apply_demag(self, state):
            return stiffness * state

        def _solve_mass_preconditioned_tangent(self, mass, right):
            direction = right / (stiffness + weights * self.tensor[:, 0, 0])
            return direction, stiffness * direction

    return Energy()


@pytest.mark.parametrize("weight", [1., 1e-4, 1e-6, 1e-7, 1e-8])
@pytest.mark.parametrize("warm", [False, True])
def test_light_site_cannot_hide_inward_overshoot(weight, warm):
    """Diagonal stiffness gives the exact constrained minimum by clipping each coordinate."""
    stiffness, rhs, weights, tol = np.array([2., 10.]), np.array([3., 20.]), np.array([1., weight]), 1e-6
    energy = _diagonal_energy(stiffness, weights)
    initial = None
    if warm:
        # Restart independently of whether the cold solve can finish.
        initial = np.array([1. - .25 * tol, .999702227417])
        energy.previous_rhs, energy.penalty = rhs, 1e8
        energy.multiplier = [((rhs - stiffness * initial) / weights)[:, None]]
    try:
        state, _, _ = energy.solve(energy, rhs, tol, 300, initial=initial, input_jump=not warm)
    except RuntimeError as error:
        assert weight < 1e-4
        assert "did not settle after 99 multiplier updates" in str(error)
        assert "Newton steps" in str(error) and "law mismatch inf" not in str(error)
    else:
        np.testing.assert_allclose(state, np.clip(rhs / stiffness, -1., 1.), atol=tol, rtol=0.)


def test_a_small_load_step_keeps_a_light_site_on_the_cap():
    """Guards: a warm start after a small load change does not return a light site inside the cap as converged.
    Assumes: linear laws of slope 1 and 0.1 below the cap; both loads hold both unknowns at the cap."""
    slopes = np.array([1., .1])

    def radial(size, points):
        slope = slopes[points]
        return slope * size, slope, .5 * slope * size**2

    energy, state = _diagonal_energy(np.array([1., .1]), np.array([1., 1e-9]), radial), None
    for load in (.2, .1971, .1971):
        state, _, _ = energy.solve(energy, np.array([3., load]), 1e-6, 300, initial=state, input_jump=state is None)
        np.testing.assert_allclose(state, 1., atol=1e-6, rtol=0., err_msg=f"load {load}")


@pytest.mark.parametrize("kind", ["jump", "steep", "tangential", "inward"])
def test_retained_field_requires_local_agreement(kind):
    """A tiny weight cannot excuse a displaced proximal point or a misdirected cap reaction."""
    from radia.vim._planar_energy import _ProximalSites

    def radial(size, points):
        if kind == "jump":
            return np.where(size < .9999, 0., 1e6), np.zeros_like(size), 1e6 * np.maximum(size - .9999, 0.)
        return 2e8 * size, np.full_like(size, 2e8), 1e8 * size**2

    penalty = 1e8
    if kind in ("jump", "steep"):
        state = np.array([[.9996]])
        field = 5e5 if kind == "jump" else 2e8 * .9999
        multiplier = np.array([[field + penalty * (.9999 - .9996)]])
    else:
        radial = None
        state = np.array([[1., 0.]])
        shifted = np.array([[0., 2.]]) if kind == "tangential" else np.array([[-2., 0.]])
        multiplier = penalty * (shifted - state)
    sites = _ProximalSites(state, np.ones(1), np.array([1e-8]), multiplier, penalty, 2.5e-7, radial)
    sites.evaluate(sites.offset)
    assert sites.jump[0] == (kind == "jump")
    assert sites.capped[0] == (radial is None)
    sites.at_law()
    assert sites.local_error > 1e-4


def test_rotating_cap_normal_reaches_the_disk_projection():
    """A small load rotation keeps the site capped but changes its normal."""
    from radia.vim._planar_energy import _PlanarEnergy, _ProximalSites

    class Disk(_PlanarEnergy):
        ndof = 2
        last_solve_timings = {}
        mass = mat = property(lambda self: self)

        def __init__(self):
            self.penalty = 1e8
            self.multiplier = [np.array([[1., 0.]])]

        def Assemble(self):
            self.matrix = np.eye(2) + self.tensor[0]

        def _stage(self, state, multiplier, penalty, margin):
            return [_ProximalSites(state[None], np.ones(1), np.ones(1), multiplier[0], penalty, margin)]

        def _change(self, direction):
            return [direction[None]]

        def evaluate(self, state, stage=None, change=None, fraction=0.):
            [(self.tensor, density)] = self._respond(stage, change, fraction)
            return density[0], stage[0].field[0]

        def apply_demag(self, state):
            return state.copy()

        def _solve_mass_preconditioned_tangent(self, mass, right):
            direction = np.linalg.solve(self.matrix, right)
            return direction, direction.copy()

    disk = Disk()
    disk.previous_rhs = np.array([2., 0.])
    rhs = np.array([2., 1e-3])
    tol = 1e-8
    initial = np.array([1. - .25 * tol, 0.])
    state, _, residual = disk.solve(disk, rhs, tol, 8, initial=initial, input_jump=False)
    assert residual <= tol
    assert np.linalg.norm(state) <= 1.
    np.testing.assert_allclose(state, rhs / np.linalg.norm(rhs), rtol=0., atol=tol)


def test_cap_crossing_below_energy_resolution():
    """An oblique site can raise the residual while the energy still decreases."""
    from radia.vim._planar_energy import _PlanarEnergy, _ProximalSites

    row = np.array([1., 3000.])
    rhs = np.array([1., 1. / 3000.])
    tol = 1e-6

    class Strip(_PlanarEnergy):
        ndof = 2
        last_solve_timings = {}
        mass = mat = property(lambda self: self)

        def __init__(self):
            self.previous_rhs = rhs
            self.penalty = 1e4
            self.multiplier = [np.zeros((1, 1))]

        def _change(self, direction):
            return [np.array([[row @ direction]])]

        def _stage(self, state, multiplier, penalty, margin):
            caps = np.array([(1. + 1e-11) / (1. - .25 * tol)])
            return [_ProximalSites(self._change(state)[0], caps, np.ones(1), multiplier[0], penalty, margin)]

        def evaluate(self, state, stage=None, change=None, fraction=0.):
            [(self.tensor, density)] = self._respond(stage, change, fraction)
            # Constant energy from the rest of the body.
            return 2.**44 + density[0], row * stage[0].field.item()

        def Assemble(self):
            self.matrix = np.eye(2) + self.tensor.item() * np.outer(row, row)

        def apply_demag(self, state):
            return state.copy()

        def _solve_mass_preconditioned_tangent(self, mass, right):
            direction = np.linalg.solve(self.matrix, right)
            return direction, direction.copy()

    strip = Strip()
    initial = np.array([0., 1. / 3000.])
    state, _, residual = strip.solve(strip, rhs, tol, 8, initial=initial, input_jump=False)
    assert residual <= tol
    assert abs(row @ state) <= strip.accepted[0].caps.item()
    projected = rhs - row * ((row @ rhs - 1.) / (row @ row))
    np.testing.assert_allclose(state, projected, atol=tol, rtol=0.)
