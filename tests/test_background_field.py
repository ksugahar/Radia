"""Callable background fields validate their results at each evaluation entry point."""

import ngsolve as ng
import numpy as np
import pytest
from netgen.libngpy._meshing import NgException
from ngsolve.meshes import MakeStructured3DMesh

import radia


def broken(point):
    raise ValueError("applied field failed")


@pytest.mark.parametrize("batch", [False, True])
@pytest.mark.parametrize("compound", [False, True])
@pytest.mark.parametrize(("callback", "selector", "message"), [
    (broken, "b", "ValueError.*applied field failed"),
    (lambda p: [1., 2.], "b", "3"),
    (lambda p: [1., 2., 3.], "a", "vector potential"),
    (lambda p: [1., 2., 3.], "phi", "scalar potential"),
    (lambda p: [1., np.inf, 3.], "h", "finite"),
    (lambda p: [1. + 2.j, 2., 3.], "b", "real"),
    (lambda p: np.array([1. + 2.j, 2., 3.]), "b", "real"),
    (lambda p: {"B": [1., 2., 3.], "A": np.array([1., 2.j, 3.], np.complex64)}, "a", "real"),
    (lambda p: {"B": [1., 2., 3.], "extra": 0}, "b", "key"),
])
def test_bad_background(callback, selector, message, batch, compound, capfd):
    source = radia.BackgroundField(callback)
    if compound:
        magnet = radia.MagnetBox([0.] * 3, [.02] * 3, [0., 0., 1e5])
        source = radia.Compound([magnet, source])
    point = [.03, .04, .05]
    ng.SetNumThreads(2)
    with ng.TaskManager():
        with pytest.raises((ValueError, RuntimeError), match=message):
            radia.Field(source, selector, [point] * 32 if batch else point)
        good = radia.BackgroundField(lambda p: [1., 2., 3.])
        np.testing.assert_allclose(radia.Field(good, "b", point), [1., 2., 3.])
    assert capfd.readouterr() == ("", "")


@pytest.mark.parametrize("batch", [False, True])
def test_array_background(batch):
    source = radia.BackgroundField(lambda p: np.array([1., 2., 3.]))
    point = [.03, .04, .05]
    expected = [1., 2., 3.]
    if batch:
        point, expected = [point] * 32, [expected] * 32
    np.testing.assert_allclose(radia.Field(source, "b", point), expected)


@pytest.mark.parametrize("entry", ["solve", "soft_iron", "coefficient", "kelvin"])
def test_callback_failure_propagates(entry):
    source = radia.BackgroundField(broken)
    mesh = MakeStructured3DMesh(hexes=True, nx=1, ny=1, nz=1)
    ng.SetNumThreads(2)
    with ng.TaskManager(), pytest.raises((RuntimeError, NgException), match="ValueError.*applied field failed"):
        if entry == "solve":
            iron = radia.SoftIron(mesh, mu_r=100.)
            radia.Solve(radia.Compound([iron.container, source]))
        elif entry == "soft_iron":
            radia.SoftIron(mesh, mu_r=100.).Solve(source)
        elif entry == "coefficient":
            radia.FieldCoefficient(source, "h")(mesh(.5, .5, .5))
        else:
            radia.KelvinRadiaFieldStrength(source, [0., 0., 0.], .5, [0., 0., 0.])(
                mesh(.5, .5, .5))
