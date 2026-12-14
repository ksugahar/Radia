"""Independent axisymmetric vector-potential BDF1 reference."""

import math

import ngsolve as ng
import numpy as np
from netgen.geom2d import SplineGeometry

from radia import MU0


def _stencil(radius):
    """Use common interior samples with revolved cylindrical weights."""
    return [(radius*r,radius*z,r) for r in (.15,.3,.45,.6,.75)
            for z in (-.6,-.3,0.,.3,.6) if r*r+z*z < .8**2]

def _core_bh_table(chi, cap):
    h = (cap / chi) * np.array([0., .5, 1., 2., 20.])
    return np.column_stack((h, MU0 * (h + np.minimum(chi * h, cap))))


def _core_field_energy(norm2, chi, cap):
    if cap is None:
        return .5 * norm2 / (MU0 * (1. + chi))

    # Share the constitutive data with HDiv. The reference still assembles and
    # solves the independent A_phi weak form in B variables.
    from radia.vim._nonlinear import _native_material_law

    table = _core_bh_table(chi, cap)
    cap = table[-1, 1] / MU0 - table[-1, 0]
    law = _native_material_law(*table.T)
    fractions = np.r_[np.linspace(0., 1., 1025), 1. - np.geomspace(1e-13, .1, 512)]
    magnetization = cap * np.unique(fractions)
    field = law.evaluate(magnetization)[:, 0]
    flux = field + magnetization
    if np.any(np.diff(flux) <= 0.):
        raise ValueError("The reference requires monotone B along the HDiv inverse curve")
    # Interpolate H as a function of B/mu0, then integrate the interpolant.
    # Beyond the cap H increases with slope 1 in these scaled coordinates.
    knots = np.r_[flux[0], flux, flux[-1]]
    coefficients = np.r_[field, field[-1]]
    energy = ng.BSpline(2, knots.tolist(), coefficients.tolist()).Integrate()
    scaled_b = ng.sqrt(norm2 + (1e-16 * MU0)**2) / MU0
    excess = scaled_b - float(flux[-1])
    saturated = float(energy(float(flux[-1]))) + float(field[-1]) * excess + .5 * excess**2
    return MU0 * ng.IfPos(excess, saturated, energy(scaled_b))


def axisymmetric_sphere(radius, outer_radius, maxh, order, sigma, chi, cap, step, drives):
    """Solve A_phi=r*u on a meridian with a distant uniform-field boundary."""
    geo = SplineGeometry()
    for size in (radius, 1.3*radius, outer_radius):
        for r, z in ((0., -size), (size, -size), (size, 0.), (size, size), (0., size)):
            geo.AppendPoint(r,z)
    for first, inside, outside in ((0,1,2),(5,2,3),(10,3,0)):
        boundary = {"bc":"outer"} if outside == 0 else {}
        geo.Append(["spline3",first,first+1,first+2], leftdomain=inside, rightdomain=outside, **boundary)
        geo.Append(["spline3",first+2,first+3,first+4], leftdomain=inside, rightdomain=outside, **boundary)
    for start, stop, domain in ((4,0,1),(9,4,2),(0,5,2),(14,9,3),(5,10,3)):
        geo.Append(["line",start,stop], leftdomain=domain, rightdomain=0, bc="axis")
    geo.SetMaterial(1,"sphere")
    geo.SetMaterial(2,"shell")
    geo.SetMaterial(3,"vacuum")
    geo.SetDomainMaxH(1,maxh)
    geo.SetDomainMaxH(2,maxh)
    geo.SetDomainMaxH(3,3*maxh)
    mesh = ng.Mesh(geo.GenerateMesh(maxh=3*maxh))
    mesh.Curve(order)
    space = ng.H1(mesh, order=order, dirichlet="outer")
    u, v = space.TnT()
    current, previous = ng.GridFunction(space), ng.GridFunction(space)
    b = ng.CF((-ng.x*ng.grad(u)[1], 2*u+ng.x*ng.grad(u)[0]))
    norm2 = ng.InnerProduct(b,b)
    magnetic_energy = _core_field_energy(norm2, chi, cap)
    iron = ng.dx(definedon=mesh.Materials("sphere"))
    shell = ng.dx(definedon=mesh.Materials("shell"))
    air = ng.dx(definedon=mesh.Materials("vacuum"))
    measure = 2*math.pi*ng.x
    potential = ng.BilinearForm(space, symmetric=True)
    potential += ng.Variation(
        (magnetic_energy + .5*sigma/step*ng.x**2*(u-previous)**2)*measure*iron)
    potential += ng.Variation(.25/MU0*norm2*measure*shell)
    potential += ng.Variation(.5/MU0*norm2*measure*air)
    free = space.FreeDofs()
    mask = np.asarray(free,dtype=bool)
    residual = current.vec.CreateVector()
    answer = []
    for drive in drives:
        current.Set(MU0*drive/2, definedon=mesh.Boundaries("outer"))
        scale = None
        for iteration in range(40):
            potential.Apply(current.vec,residual)
            size = float(np.linalg.norm(residual.FV().NumPy()[mask]))
            if scale is None:
                scale = max(size,1e-12)
            if size < 1e-9*scale:
                break
            potential.AssembleLinearization(current.vec)
            update = potential.mat.Inverse(free,inverse="sparsecholesky")*residual
            correction = current.vec.CreateVector()
            correction.data = update
            saved = current.vec.CreateVector()
            saved.data = current.vec
            initial = potential.Energy(saved)
            for reduction in range(16):
                factor = .5**reduction
                current.vec.data = saved-factor*correction
                if potential.Energy(current.vec) <= initial + 1e-14*max(1.,abs(initial)):
                    break
            else:
                raise RuntimeError("A_phi reference line search failed")
        else:
            raise RuntimeError(f"A_phi reference failed at H={drive}: residual {size/scale:.3e}")
        density = -sigma*ng.x*(current-previous)/step
        samples = [mesh(r,z) for r,z,_ in _stencil(radius)]
        axial = 2*current+ng.x*ng.grad(current)[0]
        radial = -ng.x*ng.grad(current)[1]
        power = ng.Integrate(density*density/sigma*measure,mesh,definedon=mesh.Materials("sphere"))
        answer.append(dict(steps=iteration, relative_residual=size/scale, joule_w=power,
                           b_cylindrical=[[radial(point),0.,axial(point)] for point in samples],
                           j_cylindrical=[[0.,density(point),0.] for point in samples]))
        previous.vec.data = current.vec
    return dict(dofs=space.ndof,cells=mesh.ne,outer_radius=outer_radius,maxh=maxh,order=order,weights=[w for _,_,w in _stencil(radius)],history=answer)


def hdiv_sphere(radius, maxh, sigma, chi, cap, step, drives):
    """Evaluate the same drive and interior samples using the 3D HDiv route."""
    from netgen.occ import Glue, OCCGeometry, Pnt, Sphere
    from radia.vim import PrepareHDivTransientEddy

    solid = Sphere(Pnt(0,0,0),radius)
    solid.mat("sphere")
    shell = Sphere(Pnt(0,0,0),1.3*radius) - solid
    shell.mat("shell")
    mesh = ng.Mesh(OCCGeometry(Glue([solid,shell])).GenerateMesh(maxh=maxh))
    table = 1. + chi if cap is None else _core_bh_table(chi, cap)
    owner = PrepareHDivTransientEddy(
        mesh, {"sphere":{"magnetic":table,"conductivity":sigma},
               "shell":{"magnetic":2.,"conductivity":0.}}, TimeStep=step, Backend="cpu")
    samples = []
    for r,z,_ in _stencil(radius):
        for angle in (0., math.pi/2, math.pi, 3*math.pi/2):
            cosine, sine = math.cos(angle), math.sin(angle)
            position = mesh(r*cosine,r*sine,z)
            basis = np.array([[cosine,sine,0.],[-sine,cosine,0.],[0.,0.,1.]])
            samples.append((position,basis))
    answer = []
    for drive in drives:
        field_a = (-.5*MU0*drive*ng.y, .5*MU0*drive*ng.x,0.)
        result = owner.Advance((0.,0.,drive),field_a,MagneticFluxDensity=True)
        answer.append(dict(steps=result["magnetic_iterations"],
                           relative_residual=result["magnetic_relative_residual"],
                           joule_w=result["joule_loss_w"],
                           b_cylindrical=[(basis@result["B"](point)).tolist() for point,basis in samples],
                           j_cylindrical=[(basis@result["J"](point)).tolist() for point,basis in samples]))
    return dict(cells=mesh.ne,current_dofs=owner.CurrentSpace.Space.ndof,
                magnetic_dofs=owner.MagneticSpace.ndof,maxh=maxh,history=answer)


def two_region_frequency_diagnostic(steps_per_period):
    """Compare the post-startup BDF1 phasor against the original complex rows."""
    from netgen.occ import Box, Glue, OCCGeometry, Pnt
    from scipy.linalg import null_space
    from radia.vim import PrepareHDivTransientEddy
    from radia.vim._hdiv_material_operator import _apply
    from radia.vim._transient import _load

    first=Box(Pnt(0,0,0),Pnt(.1,.1,.1))
    first.mat("first")
    second=Box(Pnt(.1,0,0),Pnt(.2,.1,.1))
    second.mat("second")
    mesh=ng.Mesh(OCCGeometry(Glue([first,second])).GenerateMesh(maxh=.13))
    materials={"first":{"magnetic":2.,"conductivity":1e6},
               "second":{"magnetic":3.,"conductivity":2e6}}
    period=.25
    h=period/steps_per_period
    omega=2*math.pi/period
    owner=PrepareHDivTransientEddy(mesh,materials,TimeStep=h,Backend="cpu")
    space=owner.MagneticSpace
    current=owner.CurrentSpace
    z=null_space(current.Incidence.toarray())
    inducing=current.Inductance(Backend="cpu",Compression="dense")
    l=z.T@inducing@z
    r=z.T@(current.Resistance@z)
    u,v=space.TnT()
    material=ng.BilinearForm(space)
    material+=mesh.MaterialCF({"first":1.,"second":.5})*ng.InnerProduct(u,v)*ng.dx
    material.Assemble()
    a=np.column_stack([_apply(material.mat,column)+_apply(owner._demag.mat,column) for column in np.eye(space.ndof)])
    c=np.column_stack([owner._coupling.Apply(column) for column in z.T])
    lift=owner._coordinates.lift
    a=lift.T@a@lift
    c=lift.T@c
    multiplicity=np.asarray(lift.sum(axis=0)).ravel()
    field_h=ng.CF((0.,0.,1.))
    field_a=ng.CF((-.5*MU0*ng.y,.5*MU0*ng.x,0.))
    drive_m=lift.T@_load(space,field_h)
    drive_j=z.T@_load(current.Space,field_a)[current.ActiveDofs]

    def exact(symbol):
        lhs=np.block([[a,-c],[MU0*symbol*c.T,r+symbol*l]])
        return np.linalg.solve(lhs,np.r_[drive_m,-symbol*drive_j])

    discrete=exact((1-np.exp(-1j*omega*h))/h)
    continuous=exact(1j*omega)
    actual=np.zeros_like(discrete)
    for i in range(1,3*steps_per_period+1):
        phase=i*omega*h
        load=math.cos(phase)
        result=owner.Advance(load*field_h,load*field_a,Tolerance=1e-8)
        if i>2*steps_per_period:
            actual+=2/steps_per_period*np.exp(-1j*phase)*np.r_[(lift.T@result["m"])/multiplicity,z.T@result["j"]]
    n=lift.shape[1]

    def comparison(other):
        return dict(magnetization=float(np.linalg.norm(actual[:n]-other[:n])/np.linalg.norm(other[:n])),
                    current=float(np.linalg.norm(actual[n:]-other[n:])/np.linalg.norm(other[n:])))
    return dict(steps_per_period=steps_per_period, cells=mesh.ne,
                discrete=comparison(discrete),continuous=comparison(continuous))


def test_axisymmetric_reference_resolves_reversal():
    """Solve only the independent reference and check its free residual."""
    with ng.TaskManager():
        result=axisymmetric_sphere(.1,.4,.035,2,2e6,1.5,3.,.002,[1.,3.,5.,-5.])
    history=result["history"]
    assert max(row["relative_residual"] for row in history) < 1.e-9
    assert all(row["joule_w"] > 0 for row in history)
    assert np.sum(np.asarray(history[0]["j_cylindrical"])[:,1]) < 0.
    assert np.sum(np.asarray(history[-1]["j_cylindrical"])[:,1]) > 0.
