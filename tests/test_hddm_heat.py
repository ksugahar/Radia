"""Guards: mixed-element heat, residual, repeat solves, and METIS coexistence.
Assumes: a synthetic layered mesh and a sparsecholesky reference on identical forms.
"""
import math

from netgen.meshing import Element3D, Mesh, MeshPoint, Pnt

import importlib.util

import ngsolve as ng
import pytest

if importlib.util.find_spec("radia.hddm") is None:
    pytest.skip("HDDM extension has not been built", allow_module_level=True)
from radia.hddm import HDDM

def layered(n):
    native = Mesh(dim=3)
    native.SetMaterial(1, "air")
    native.SetMaterial(2, "cond")
    points = {(i,j,k): native.Add(MeshPoint(Pnt(.01*i/n,.01*j/n,.01*k/n)))
              for i in range(n+1) for j in range(n+1) for k in range(n+1)}
    for k in range(n):
        for i in range(n):
            for j in range(n):
                corners = [(i,j), (i+1,j), (i+1,j+1), (i,j+1)]
                for tri in ((0,1,2),(0,2,3)):
                    xy = sorted(corners[t] for t in tri)
                    a,b,c = [points[x,y,k] for x,y in xy]
                    A,B,C = [points[x,y,k+1] for x,y in xy]
                    if k < n//2:
                        native.Add(Element3D(1,[a,b,c,A,B,C]))
                    else:
                        for tet in ([a,b,c,C],[a,b,B,C],[a,A,B,C]):
                            native.Add(Element3D(2,tet))
    native.Update()
    return ng.Mesh(native)

@pytest.mark.parametrize("order", [0, 2])
def test_heat_and_partition(order):
    mesh = layered(5)
    native = mesh.ngmesh
    native.Partition(4)
    labels = list(native.GetVolumePartition())

    def partition():
        native.Partition(4)
        assert list(native.GetVolumePartition()) == labels

    names = mesh.GetMaterials()
    kinds = {str(e.type) for e in mesh.Elements()}
    assert "air" in names and "cond" in names, names
    assert len(kinds) == 2, kinds
    space = ng.HCurl(mesh, order=order, type1=True, complex=True,
                     dirichlet="outer", gradientdomains=[int(m!="air") for m in names])
    edges = round(sum(space.FreeDofs()) / 9)
    print('dofs and partition target', space.ndof, sum(space.FreeDofs()), edges, flush=True)
    u,v = space.TnT()
    omega = 2*math.pi*283e3
    mu0 = 4e-7*math.pi
    sigma = mesh.MaterialCF({m: 0 if m=="air" else 5e6 for m in names})
    nu = mesh.MaterialCF({m: 1/mu0 if m=="air" else 1/(mu0*1000) for m in names})
    J = mesh.MaterialCF({m: (0,0,0) if m=="air" else (-ng.y,ng.x,0) for m in names})
    form = ng.BilinearForm(space)
    form += (nu*ng.curl(u)*ng.curl(v) + (1e-6/mu0/.01**2 + 1j*omega*sigma)*u*v)*ng.dx
    rhs = ng.LinearForm(space)
    rhs += J*v*ng.dx
    ng.SetNumThreads(2)
    with ng.TaskManager():
        form.Assemble()
        rhs.Assemble()
        expected = ng.GridFunction(space)
        expected.vec.data = form.mat.Inverse(space.FreeDofs(), inverse="sparsecholesky") * rhs.vec
        solver = HDDM(form, EdgesPerSubdomain=edges)
        actual = ng.GridFunction(space)
        actual.vec.data = solver.Solve(rhs.vec)
        report = solver.Report
        assert report["status"] == "converged", report
        assert report["subdomains_per_level"][0] >= 8, report
        assert solver.TrueResidual <= 1e-8, report
        partition()
        repeated = solver.Solve(rhs.vec)
        assert solver.Report["seconds"]["setup"] == report["seconds"]["setup"]
        difference = repeated.CreateVector()
        difference.data = repeated - actual.vec
        assert ng.Norm(difference) <= 1e-12 * ng.Norm(actual.vec)
        partition()
        net_totals = [0.0, 0.0]
        for m in names:
            if m == "air":
                continue
            for net in (False, True):
                def heat(g):
                    field = J/5e6 - 1j*omega*g if net else -1j*omega*g
                    return ng.Integrate(.5*sigma*ng.InnerProduct(field,field).real, mesh,
                                        definedon=mesh.Materials(m), order=2*max(1,order))
                a = heat(actual)
                b = heat(expected)
                print(m, "net" if net else "eddy", a,b, "expected relative <=1e-5", flush=True)
                assert abs(a-b) <= 1e-5*abs(b), (m,net,a,b,1e-5)
                if net:
                    net_totals[0] += a
                    net_totals[1] += b
        a,b = net_totals
        print('total net heat', a, b, 'expected relative <=1e-5', flush=True)
        assert abs(a-b) <= 1e-5*abs(b), (a,b,1e-5)


@pytest.mark.parametrize("n, order, edges", [(5, 3, 1000), (4, 0, 60)])
def test_partition_with_empty_metis_parts(n, order, edges):
    mesh = layered(n)
    space = ng.HCurl(mesh, order=order, type1=True, complex=True,
                     gradientdomains=[int(m != "air") for m in mesh.GetMaterials()])
    u, v = space.TnT()
    mu = 4e-7 * math.pi
    sigma = mesh.MaterialCF({"air": 0, "cond": 5e6})
    nu = mesh.MaterialCF({"air": 1 / mu, "cond": 1 / (100 * mu)})
    source = mesh.MaterialCF({"air": (0, 0, 0), "cond": (-ng.y, ng.x, 0)})
    form = ng.BilinearForm(space)
    form += (nu * ng.curl(u) * ng.curl(v)
             + (1e-6 / mu / 1e-4 + 1j * 2 * math.pi * 150e3 * sigma) * u * v) * ng.dx
    rhs = ng.LinearForm(space)
    rhs += source * v * ng.dx
    ng.SetNumThreads(2)
    with ng.TaskManager():
        form.Assemble()
        rhs.Assemble()
        reference = rhs.vec.CreateVector()
        reference.data = form.mat.Inverse(space.FreeDofs(), inverse="sparsecholesky") * rhs.vec
        solver = HDDM(form, EdgesPerSubdomain=edges)
        actual = solver.Solve(rhs.vec)
        error = actual.CreateVector()
        error.data = actual - reference
        assert ng.Norm(error) <= 1e-5 * ng.Norm(reference)
        assert solver.TrueResidual <= 1e-8
