"""Finite conducting cylinder compared with an independent meridian FE solve."""

import math

import ngsolve as ng
import numpy as np
from netgen.geom2d import SplineGeometry
from netgen.occ import Cylinder, OCCGeometry, Pnt, Z

from radia import MU0
from radia.vim import PrepareHDivTransientEddy


def _reference(radius, half_length, exterior, mesh_h, step, drives, sigma, permeability, stencil):
    geometry = SplineGeometry()
    points = [(0.,-exterior),(exterior,-exterior),(exterior,exterior),(0.,exterior),
              (0.,-half_length),(radius,-half_length),(radius,half_length),(0.,half_length)]
    for point in points:
        geometry.AppendPoint(*point)
    for start, stop in [(0,1),(1,2),(2,3)]:
        geometry.Append(["line",start,stop],leftdomain=2,rightdomain=0,bc="outer")
    for start, stop in [(3,7),(4,0)]:
        geometry.Append(["line",start,stop],leftdomain=2,rightdomain=0,bc="axis")
    geometry.Append(["line",7,4],leftdomain=1,rightdomain=0,bc="axis")
    for start, stop in [(4,5),(5,6),(6,7)]:
        geometry.Append(["line",start,stop],leftdomain=1,rightdomain=2)
    geometry.SetMaterial(1,"cylinder")
    geometry.SetMaterial(2,"vacuum")
    geometry.SetDomainMaxH(1,mesh_h)
    geometry.SetDomainMaxH(2,3*mesh_h)
    mesh=ng.Mesh(geometry.GenerateMesh(maxh=3*mesh_h))
    space=ng.H1(mesh,order=3,dirichlet="outer")
    u,v=space.TnT()
    conductor=ng.dx(definedon=mesh.Materials("cylinder"))
    weight=2*math.pi*ng.x
    constitutive=mesh.MaterialCF({"cylinder":1/(MU0*permeability),"vacuum":1/MU0})
    def curl(field):
        return ng.CF((-ng.x*ng.grad(field)[1],2*field+ng.x*ng.grad(field)[0]))
    form=ng.BilinearForm(space,symmetric=True)
    form+=constitutive*(curl(u)*curl(v))*weight*ng.dx
    form+=sigma/step*ng.x**2*u*v*weight*conductor
    form.Assemble()
    inverse=form.mat.Inverse(space.FreeDofs(),inverse="sparsecholesky")
    field,previous=ng.GridFunction(space),ng.GridFunction(space)
    rhs=ng.LinearForm(space)
    rhs+=sigma/step*ng.x**2*previous*v*weight*conductor
    points=[mesh(r,z) for r,z in stencil]
    records=[]
    for drive in drives:
        field.Set(MU0*drive/2,definedon=mesh.Boundaries("outer"))
        rhs.Assemble()
        field.vec.data+=inverse*(rhs.vec-form.mat*field.vec)
        b=curl(field)
        j=-sigma*ng.x*(field-previous)/step
        records.append(dict(B=[b(point) for point in points],J=[j(point) for point in points],
                            loss=ng.Integrate(j*j/sigma*weight,mesh,definedon=mesh.Materials("cylinder"))))
        previous.vec.data=field.vec
    return records


def cylinder_diagnostic(mesh_h, reference_h, exterior, count):
    radius,half_length,sigma,mu_r=.1,.08,1e6,2.
    drives=[math.sin(math.pi*i/(2*count))**2 for i in range(1,count+1)]
    step=.04/count
    stencil=[(radius*r,half_length*z) for r in (.2,.4,.6,.8) for z in (-.6,-.3,0.,.3,.6)]
    reference=_reference(radius,half_length,exterior,reference_h,step,drives,sigma,mu_r,stencil)
    solid=Cylinder(Pnt(0,0,-half_length),Z,radius,2*half_length)
    solid.mat("cylinder")
    mesh=ng.Mesh(OCCGeometry(solid).GenerateMesh(maxh=mesh_h))
    owner=PrepareHDivTransientEddy(mesh,{"cylinder":{"magnetic":mu_r,"conductivity":sigma}},
                                 TimeStep=step,Backend="cpu")
    points=[mesh(r,0.,z) for r,z in stencil]
    history=[]
    for drive in drives:
        solution=owner.Advance((0.,0.,drive),(-.5*MU0*drive*ng.y,.5*MU0*drive*ng.x,0.),
                               MagneticFluxDensity=True)
        b=[solution["B"](point) for point in points]
        j=[solution["J"](point) for point in points]
        history.append(dict(B=[[row[0],row[2]] for row in b],J=[row[1] for row in j],
                            loss=solution["joule_loss_w"]))
    def relative(name):
        a=np.asarray([row[name] for row in history])
        b=np.asarray([row[name] for row in reference])
        return float(np.linalg.norm(a-b)/np.linalg.norm(b))
    return dict(cells=mesh.ne,step_s=step,field_rms=relative("B"),current_rms=relative("J"),
                loss_relative=abs(sum(row["loss"] for row in history)/sum(row["loss"] for row in reference)-1))


def test_cylinder_reference_resolves_induced_current():
    """Exercise the independent finite-domain reference at positive conductivity."""
    with ng.TaskManager():
        rows=_reference(.1,.08,.5,.04,.004,[.25,.75,1.],1e6,2.,[(.04,0.)])
    assert all(row["loss"]>0 for row in rows)
    assert all(row["J"][0]<0 for row in rows)
