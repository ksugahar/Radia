"""Guards: the production SIBC space resolves the analytic current trace."""

import math

import ngsolve as ng
from netgen.occ import Box, OCCGeometry, X
import pytest

from radia.panels.calc_common import (ImpedanceBoundaryNames,
                                      ResolveImpedanceBoundary,
                                      SurfaceImpedanceHCurl)

pytestmark = pytest.mark.usefixtures("ngsolve_taskmanager")


def _errors(order, maxh, reg):
    length = 0.02
    mu0 = 4e-7 * math.pi
    omega = 2 * math.pi * 1e4
    sigma = 5e6
    delta = math.sqrt(2 / (omega * mu0 * 100 * sigma))
    zs = (1 + 1j) / (sigma * delta)
    robin = 1j * omega / zs
    box = Box((0, 0, 0), (length,) * 3)
    box.faces.name = "exterior"
    box.faces.Min(X).name = "sibc"
    mesh = ng.Mesh(OCCGeometry(box).GenerateMesh(maxh=maxh))
    trace = ResolveImpedanceBoundary(mesh, "sibc")
    space = SurfaceImpedanceHCurl(mesh, order, trace, complex=True)
    u, v = space.TnT()
    normal = ng.specialcf.normal(3)
    k = 100
    b = mu0 * robin / k
    f = ng.cosh(k * ng.x) + b * ng.sinh(k * ng.x)
    df = k * (ng.sinh(k * ng.x) + b * ng.cosh(k * ng.x))
    exact_a = ng.CF((0, f * ng.cos(k * ng.z), 0))
    exact_b = ng.CF((k * f * ng.sin(k * ng.z), 0, df * ng.cos(k * ng.z)))
    form = ng.BilinearForm(space)
    form += ng.curl(u) * ng.curl(v) / mu0 * ng.dx(bonus_intorder=4)
    form += reg / mu0 * u * v * ng.dx
    form += robin * u.Trace() * v.Trace() * ng.ds(definedon=trace)
    load = ng.LinearForm(space)
    load += ng.Cross(exact_b / mu0, normal) * v.Trace() * ng.ds(
        "exterior", bonus_intorder=6
    )
    form.Assemble()
    load.Assemble()
    result = ng.GridFunction(space)
    result.vec.data = form.mat.Inverse(
        space.FreeDofs(), inverse="sparsecholesky"
    ) * load.vec

    def squared_norm(cf, region=None):
        return ng.Integrate(
            ng.InnerProduct(cf, cf).real, mesh, definedon=region, order=12
        )

    return (
        math.sqrt(squared_norm(result.Trace() - exact_a, trace)
                  / squared_norm(exact_a, trace)),
        squared_norm(result.Trace(), trace) / squared_norm(exact_a, trace) - 1,
        math.sqrt(squared_norm(ng.curl(result) - exact_b)
                  / squared_norm(exact_b)),
        space.ndof,
    )


@pytest.mark.parametrize("order", [2, 3])
def test_impedance_current_and_loss_converge(order):
    coarse = _errors(order, 0.010, 2.5e-5)
    fine = _errors(order, 0.005, 2.5e-5)
    assert fine[0] < min(0.01, coarse[0] / 3), (coarse, fine)
    assert abs(fine[1]) < 0.003, fine


@pytest.mark.parametrize("order", [2, 3])
def test_impedance_selector_keeps_gradients_on_every_robin_face(order):
    box = Box((0, 0, 0), (1, 1, 1))
    box.faces.name = "exterior"
    box.faces.Min(X).name = "sibc.1"
    box.faces.Max(X).name = "sibcX1"
    mesh = ng.Mesh(OCCGeometry(box).GenerateMesh(maxh=0.33))
    trace = ResolveImpedanceBoundary(mesh, "sibc.1")
    assert ImpedanceBoundaryNames(mesh, trace) == ("sibc.1", "sibcX1")
    with pytest.raises(ValueError, match="Unknown impedance boundary"):
        ResolveImpedanceBoundary(mesh, "sibc.*")

    space = SurfaceImpedanceHCurl(mesh, order, trace, complex=True)
    u, v = space.TnT()
    exact = ng.CF((0, 0, ng.z**(order - 1)))
    robin = (1 + 1j) * (1 + ng.x)
    boundary = ng.ds(definedon=trace)
    form = ng.BilinearForm(space)
    form += (ng.curl(u) * ng.curl(v) + u * v) * ng.dx
    form += robin * u.Trace() * v.Trace() * boundary
    load = ng.LinearForm(space)
    load += exact * v * ng.dx
    load += robin * exact * v.Trace() * boundary
    form.Assemble()
    load.Assemble()
    result = ng.GridFunction(space)
    result.vec.data = form.mat.Inverse(
        space.FreeDofs(), inverse="sparsecholesky"
    ) * load.vec
    error = result.Trace() - exact
    for name in ("sibc[.]1", "sibcX1"):
        region = mesh.Boundaries(name)
        error_sq = ng.Integrate(
            ng.InnerProduct(error, error).real, mesh, definedon=region, order=10
        )
        assert error_sq < 1e-4
