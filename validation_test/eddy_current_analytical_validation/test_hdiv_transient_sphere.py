"""Bulk conducting sphere reference for the fixed-step HDiv transient."""

import math

import ngsolve as ng
import numpy as np
from netgen.occ import OCCGeometry, Pnt, Sphere
from scipy.special import spherical_in

from radia import MU0
from radia.vim import PrepareHDivTransientEddy


def _reference(points, mu_r, sigma, omega, radius, b0):
    """Match A_phi and tangential H to the outside uniform field and dipole."""
    k = np.sqrt(1j * omega * MU0 * mu_r * sigma)
    x = k * radius
    i1 = spherical_in(1, x)
    radial_flux = i1 + x * spherical_in(1, x, derivative=True)
    # A*i1 = B0*a/2 + d/a^2, A*(i1+x*i1')/mu_r = B0*a-d/a^2.
    coefficient = 1.5 * b0 * radius / (i1 + radial_flux / mu_r)
    r = np.linalg.norm(points, axis=1)
    factor = np.full(len(points), k/3, dtype=complex)
    np.divide(spherical_in(1, k*r), r, out=factor, where=r>0.)
    j = -1j * omega * sigma * coefficient * factor[:, None] * np.cross([0., 0., 1.], points)
    return j, coefficient


def sphere_diagnostic(mu_r, skin_ratio, maxh, steps_per_period):
    radius, sigma, b0 = .1, 1e6, MU0
    omega = 2 * skin_ratio**2 / (MU0 * mu_r * sigma * radius**2)
    period = 2 * math.pi / omega
    solid = Sphere(Pnt(0, 0, 0), radius)
    solid.mat("sphere")
    mesh = ng.Mesh(OCCGeometry(solid).GenerateMesh(maxh=maxh))
    owner = PrepareHDivTransientEddy(
        mesh, {"sphere": {"magnetic": mu_r, "conductivity": sigma}},
        TimeStep=period/steps_per_period, Backend="cpu")
    space = owner.CurrentSpace.Space
    phasor = np.zeros(space.ndof, dtype=complex)
    magnetic_phasor = None if mu_r == 1 else np.zeros(owner.MagneticSpace.ndof, dtype=complex)
    for i in range(1, 3*steps_per_period+1):
        angle = 2*math.pi*i/steps_per_period
        strength = math.sin(angle)
        result = owner.Advance((0., 0., b0/MU0*strength),
                               (-.5*b0*strength*ng.y, .5*b0*strength*ng.x, 0.))
        if i > 2*steps_per_period:
            weight = 2j/steps_per_period * np.exp(-1j*angle)
            phasor += weight * result["J"].vec.FV().NumPy()
            if magnetic_phasor is not None:
                magnetic_phasor += weight * result["M"].vec.FV().NumPy()
    fields = [ng.GridFunction(space), ng.GridFunction(space)]
    fields[0].vec.FV().NumPy()[:] = phasor.real
    fields[1].vec.FV().NumPy()[:] = phasor.imag
    sample_space = ng.comp.IntegrationRuleSpace(mesh, order=4)
    rule = ng.dx(intrules=sample_space.GetIntegrationRules())
    weights_form = ng.LinearForm(sample_space)
    weights_form += sample_space.TestFunction() * rule
    weights_form.Assemble()
    weights = weights_form.vec.FV().NumPy()
    samples = ng.GridFunction(ng.VectorValued(sample_space, dim=3))
    samples.Interpolate(ng.CF((ng.x, ng.y, ng.z)))
    points = samples.vec.FV().NumPy().reshape(3,-1).T.copy()
    samples.Interpolate(fields[0])
    real = samples.vec.FV().NumPy().reshape(3,-1).T.copy()
    samples.Interpolate(fields[1])
    actual = real + 1j*samples.vec.FV().NumPy().reshape(3,-1).T
    expected, coefficient = _reference(points, mu_r, sigma, omega, radius, b0)
    denominator = weights @ np.sum(abs(expected)**2, axis=1)
    actual_norm = weights @ np.sum(abs(actual)**2, axis=1)
    rms = np.sqrt(weights @ np.sum(abs(actual-expected)**2, axis=1) / denominator)
    if magnetic_phasor is None:
        from radia.vim._hdiv_material_operator import _apply
        from radia.vim._transient import _load

        observation = ng.HDiv(mesh, order=1)
        couple = owner.CurrentSpace.MagnetizationCoupling(observation, Backend="cpu", quadrature_order=3)
        u,v = observation.TnT()
        mass = ng.BilinearForm(observation, symmetric=True)
        mass += ng.InnerProduct(u,v)*ng.dx
        mass.Assemble()
        inverse = mass.mat.Inverse(observation.FreeDofs(), inverse="sparsecholesky")
        active = owner.CurrentSpace.ActiveDofs
        weak = _load(observation, ng.CF((0.,0.,b0/MU0)))
        b_coefficients = MU0 * (_apply(inverse, weak+couple.Apply(phasor.real[active]))
                                +1j*_apply(inverse,couple.Apply(phasor.imag[active])))
    else:
        observation = owner.MagneticSpace
        b_coefficients = MU0*mu_r/(mu_r-1)*magnetic_phasor
    bfield = ng.GridFunction(observation)
    bfield.vec.FV().NumPy()[:] = b_coefficients.real
    samples.Interpolate(bfield)
    real_b = samples.vec.FV().NumPy().reshape(3,-1).T.copy()
    bfield.vec.FV().NumPy()[:] = b_coefficients.imag
    samples.Interpolate(bfield)
    actual_b = real_b + 1j*samples.vec.FV().NumPy().reshape(3,-1).T
    k = np.sqrt(1j * omega * MU0 * mu_r * sigma)
    r = np.linalg.norm(points,axis=1)
    ratio = np.full_like(r, k/3, dtype=complex)
    np.divide(spherical_in(1,k*r),r,out=ratio,where=r>0.)
    radial_derivative = k*spherical_in(1,k*r,derivative=True)
    unit = np.divide(points,r[:,None],out=np.zeros_like(points),where=r[:,None]>0.)
    z = np.array([0.,0.,1.])
    exact_b = coefficient * ((ratio+radial_derivative)[:,None]*z
               + (ratio-radial_derivative)[:,None]*unit*unit[:,2,None])
    field_rms = float(np.sqrt((weights @ np.sum(abs(actual_b-exact_b)**2,axis=1))
                              /(weights @ np.sum(abs(exact_b)**2,axis=1))))
    gauss_x, gauss_w = np.polynomial.legendre.leggauss(48)
    radial = .5 * radius * (gauss_x + 1)
    equator = np.column_stack((radial, np.zeros_like(radial), np.zeros_like(radial)))
    ref_equator, _ = _reference(equator, mu_r, sigma, omega, radius, b0)
    exact_loss = (4*math.pi/(3*sigma)) * .5*radius * float(
        gauss_w @ (radial**2 * np.sum(abs(ref_equator)**2, axis=1)))
    return dict(cells=mesh.ne, current_dofs=space.ndof, current_rms=float(rms), field_rms=field_rms,
                joule_loss_w=float(actual_norm/(2*sigma)),
                sampled_reference_loss_w=float(denominator/(2*sigma)), exact_reference_loss_w=exact_loss,
                relative_loss_error=float(abs(actual_norm/denominator-1)),
                maxh=maxh, mu_r=mu_r, skin_ratio=skin_ratio, steps_per_period=steps_per_period)


def test_bulk_reference_low_frequency_limit():
    points = np.array([[.05, 0., 0.], [0., .05, 0.]])
    mu_r, b0, radius, sigma, omega = 2., 1e-4, .1, 1e6, 1e-8
    expected = -1j*omega*sigma*(3*mu_r/(mu_r+2))*b0/2*np.cross([0.,0.,1.],points)
    np.testing.assert_allclose(_reference(points, mu_r, sigma, omega, radius, b0)[0], expected,
                               atol=1e-19, rtol=1e-9)


def test_sphere_diagnostic_recovers_sampled_fields():
    """Exercise the sampled solution and independent bulk comparison."""
    with ng.TaskManager():
        result = sphere_diagnostic(1., .5, .13, 8)
    assert np.isfinite(result["current_rms"])
    assert np.isfinite(result["field_rms"])
    assert result["exact_reference_loss_w"] > 0.
    assert result["joule_loss_w"] > 0.
