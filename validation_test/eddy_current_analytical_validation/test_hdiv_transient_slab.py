"""Analytic tangential step response for a conducting magnetic slab."""

import numpy as np
import ngsolve as ng
from netgen.occ import Box, OCCGeometry, Pnt

from radia import MU0
from radia.vim import PrepareHDivTransientEddy


def _slab_series(x, t, a, mu, sigma, h0, terms=100):
    k = (np.arange(terms) + .5) * np.pi / a
    amplitude = (2 * (-1.)**np.arange(terms) / (a*k)) * np.exp(-k*k*t/(mu*sigma))
    hx = h0 * (1 - np.cos(np.outer(x, k)) @ amplitude)
    # J_y = -dH_z/dx.
    jy = -h0 * (np.sin(np.outer(x, k)) @ (k*amplitude))
    return hx, jy


def slab_diagnostic(aspect, maxh, step_fraction, steps):
    a, mu_r, sigma, h0 = .02, 2., 1e6, 1.
    mu = MU0 * mu_r
    box = Box(Pnt(-a, -aspect*a, -aspect*a), Pnt(a, aspect*a, aspect*a))
    box.mat("slab")
    mesh = ng.Mesh(OCCGeometry(box).GenerateMesh(maxh=maxh))
    step = step_fraction * mu*sigma*a*a
    owner = PrepareHDivTransientEddy(
        mesh, {"slab": {"magnetic": mu_r, "conductivity": sigma}},
        TimeStep=step, Backend="cpu")
    for _ in range(steps):
        result = owner.Advance((0., 0., h0), (0., MU0*h0*ng.x, 0.))
    x = a*np.linspace(-.9, .9, 19)
    points = [mesh(float(value), 0., 0.) for value in x]
    target_h, target_j = _slab_series(x, step*steps, a, mu, sigma, h0)
    target_j_vec = np.column_stack((np.zeros_like(x), target_j, np.zeros_like(x)))
    target_b = np.column_stack((np.zeros_like(x), np.zeros_like(x), mu*target_h))
    j = np.asarray([result["J"](point) for point in points])
    b = np.asarray([result["M"](point) for point in points]) * mu/(mu_r-1)
    return dict(cells=mesh.ne, current_rms=float(np.linalg.norm(j-target_j_vec)/np.linalg.norm(target_j_vec)),
                field_rms=float(np.linalg.norm(b-target_b)/np.linalg.norm(target_b)),
                joule_w=result["joule_loss_w"], net_time_s=step*steps, aspect=aspect, maxh=maxh,
                step_fraction=step_fraction, steps=steps)


def test_slab_boundary_and_diffusion_equation():
    a, mu, sigma, h0, t = .02, 2*MU0, 1e6, 1., .0004
    h, _ = _slab_series(np.array([-a,a]), t, a, mu, sigma, h0)
    np.testing.assert_allclose(h, h0, atol=1e-13)
    x = np.linspace(-.8*a,.8*a,9)
    dx, dt = 1e-6, 1e-9
    h, j = _slab_series(x,t,a,mu,sigma,h0)
    hi, ji = _slab_series(x+dx,t,a,mu,sigma,h0)
    lo, jl = _slab_series(x-dx,t,a,mu,sigma,h0)
    np.testing.assert_allclose(j, -(hi-lo)/(2*dx), atol=1e-7)
    ht = (_slab_series(x,t+dt,a,mu,sigma,h0)[0] -
          _slab_series(x,t-dt,a,mu,sigma,h0)[0])/(2*dt)
    np.testing.assert_allclose(mu*sigma*ht, -(ji-jl)/(2*dx), rtol=1e-6)


def test_slab_diagnostic_samples_central_fields():
    """Exercise the finite-domain comparison and its loss receipt."""
    with ng.TaskManager():
        result = slab_diagnostic(2., .035, .04, 12)
    assert np.isfinite(result["current_rms"])
    assert np.isfinite(result["field_rms"])
    assert result["joule_w"] > 0.
