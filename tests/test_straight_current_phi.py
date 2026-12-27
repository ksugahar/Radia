"""Guards: straight current sources reject magnetic scalar potential queries."""
import ngsolve
from netgen.csg import CSGeometry, OrthoBrick, Pnt
import numpy as np
import pytest
import radia
from radia.coil_builder import CoilBuilder


def make_source(kind):
    if kind == "box":
        return radia.BoxCurrent([0, 0, 0], [.02, .03, .04], [0, 1e6, 0])
    if kind == "filament":
        return radia.FilamentCurrent([[0, 0, 0], [.1, 0, 0]], 100)
    if kind == "racetrack":
        return radia.RacetrackCoil([0, 0, 0], [.03, .05], [.1, .1],
                                   .08, 4, "man", "z", 1e6)
    coil = radia.Compound(CoilBuilder(100).SetCrossSection(.004, .006).AddStraight(.02).ToRadia())
    if kind == "compound":
        return radia.Compound([radia.MagnetBox([0, 0, 0], [.01]*3, [0, 0, 1e5]), coil])
    return coil


ERROR = "scalar potential is not available for straight current conductors"


@pytest.mark.parametrize("kind", ["box", "filament", "racetrack", "builder", "compound"])
@pytest.mark.parametrize("batch", [False, True])
def test_straight_current_phi_raises(kind, batch):
    source = make_source(kind)
    point = [.25, .01, .007]
    points = np.tile(point, (4096, 1)) if batch else point
    ngsolve.SetNumThreads(2)
    with ngsolve.TaskManager(), pytest.raises(RuntimeError, match=ERROR):
        radia.Field(source, "phi", points)


@pytest.mark.parametrize("kelvin", [False, True])
def test_straight_current_coefficient_raises(kelvin):
    source = make_source("box")
    geometry = CSGeometry()
    geometry.Add(OrthoBrick(Pnt(.2, .1, .1), Pnt(.3, .2, .2)))
    mesh = ngsolve.Mesh(geometry.GenerateMesh(maxh=.1))
    ngsolve.SetNumThreads(2)
    with ngsolve.TaskManager(), pytest.raises(RuntimeError, match=ERROR):
        cf = (radia.KelvinRadiaScalarPotential(source, [0., 0., 0.], 1.) if kelvin
              else radia.FieldCoefficient(source, "phi"))
        cf(mesh(.25, .15, .15))


@pytest.mark.parametrize("r,z", [(.06, .01), (.16, .01), (.06, .08), (.25, .01)])
def test_ring_phi_gradient(r, z):
    ring = radia.ArcCurrent([0, 0, 0], [.12, .20], [0, 2*np.pi],
                            .08, 40, "man", "z", 1e6, Perturb=False)
    point = np.array([r, 0., z])
    delta = 1e-6*np.eye(3)
    minus_grad = (radia.Field(ring, "phi", point - delta)
                  - radia.Field(ring, "phi", point + delta))/(2e-6)
    expected = np.asarray(radia.Field(ring, "h", point.tolist()))
    if abs(z) < .04 and r < .20:
        expected[2] -= 1e6*(.20 - max(.12, r))
    np.testing.assert_allclose(minus_grad, expected, rtol=2e-6, atol=.02)



def test_racetrack_reduced_solver_uses_h_without_phi(monkeypatch):
    from radia.scalar_potential_solver import ScalarPotentialSolver

    geometry = CSGeometry()
    geometry.Add(OrthoBrick(Pnt(.18, .02, .03), Pnt(.27, .11, .12)).mat("iron"))
    mesh = ngsolve.Mesh(geometry.GenerateMesh(maxh=.04))
    solver = ScalarPotentialSolver(mesh, order=1)
    source = make_source("racetrack")
    field = radia.Field
    components = []

    def record_field(obj, component, points):
        components.append(component)
        return field(obj, component, points)

    monkeypatch.setattr(radia, "Field", record_field)
    ngsolve.SetNumThreads(2)
    with ngsolve.TaskManager():
        solver.SetSourceFromRadia(source)
        solution = solver.SolveSinglePotential()
    assert components == ["h"], components
    assert np.all(np.isfinite(solution.vec.FV().NumPy()))


def test_tetrahedron_current_rejects_scalar_potential_alias():
    source = radia.TetrahedronCurrent(
        [[0., 0., 0.], [.1, 0., 0.], [0., .1, 0.], [0., 0., .1]],
        [0., 0., 1e6],
    )
    with pytest.raises(RuntimeError, match=ERROR):
        radia.Field(source, "p", [.25, .01, .007])
