"""Guards: mixed-element heat, residual, repeat solves, and METIS coexistence.
Assumes: a synthetic layered mesh and a sparsecholesky reference on identical forms.
"""

from radia._region_names import exact_keys
import math
from pathlib import Path
import subprocess
import sys

from netgen.meshing import Element2D, Element3D, FaceDescriptor, Mesh, MeshPoint, Pnt


import ngsolve as ng
import pytest

from radia.hddm import HDDM

def layered(n, *, outer=False):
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
    if outer:
        boundary = {}
        for element in native.Elements3D():
            vertices = list(element.vertices)
            faces = ((0, 2, 1), (0, 1, 3), (1, 2, 3), (2, 0, 3)) if len(vertices) == 4 else (
                (0, 2, 1), (3, 4, 5), (0, 1, 4, 3), (1, 2, 5, 4), (2, 0, 3, 5))
            for face in faces:
                nodes = [vertices[i] for i in face]
                key = tuple(sorted(node.nr for node in nodes))
                if key in boundary:
                    del boundary[key]
                else:
                    boundary[key] = (element.index, nodes)
        for domain in (1, 2):
            descriptor = native.Add(FaceDescriptor(surfnr=domain, domin=domain, bc=1))
            for material, nodes in boundary.values():
                if material == domain:
                    native.Add(Element2D(descriptor, nodes))
        native.SetBCName(0, "outer")
    native.Update()
    return ng.Mesh(native)

@pytest.mark.parametrize("order", [0, 2])
def test_heat_and_partition(order):
    check_heat_and_partition(order)


def check_heat_and_partition(order, *, hddm_first=False):
    mesh = layered(5, outer=True)
    native = mesh.ngmesh
    labels = None

    def partition():
        nonlocal labels
        native.Partition(4)
        current = list(native.GetVolumePartition())
        if labels is None:
            labels = current
        else:
            assert current == labels

    if not hddm_first:
        partition()

    names = mesh.GetMaterials()
    kinds = {str(e.type) for e in mesh.Elements()}
    assert "air" in names and "cond" in names, names
    assert len(kinds) == 2, kinds
    space = ng.HCurl(mesh, order=order, type1=True, complex=True,
                     dirichlet="outer", gradientdomains=[int(m!="air") for m in names])
    assert 0 < sum(space.FreeDofs()) < space.ndof
    edges = round(sum(space.FreeDofs()) / 9)
    print('dofs and partition target', space.ndof, sum(space.FreeDofs()), edges, flush=True)
    u,v = space.TnT()
    omega = 2*math.pi*283e3
    mu0 = 4e-7*math.pi
    sigma = mesh.MaterialCF(exact_keys({m: 0 if m=="air" else 5e6 for m in names}))
    nu = mesh.MaterialCF(exact_keys({m: 1/mu0 if m=="air" else 1/(mu0*1000) for m in names}))
    J = mesh.MaterialCF(exact_keys({m: (0,0,0) if m=="air" else (-ng.y,ng.x,0) for m in names}))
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
        if hddm_first:
            second = HDDM(form, EdgesPerSubdomain=edges)
            rebuilt = second.Solve(rhs.vec)
            difference = rebuilt.CreateVector()
            difference.data = rebuilt - actual.vec
            assert second.Report["partition_label_hash"] == report["partition_label_hash"]
            assert ng.Norm(difference) <= 1e-12 * ng.Norm(actual.vec)
        repeated = solver.Solve(rhs.vec)
        assert solver.Report["seconds"]["setup"] == report["seconds"]["setup"]
        difference = repeated.CreateVector()
        difference.data = repeated - actual.vec
        assert ng.Norm(difference) <= 1e-12 * ng.Norm(actual.vec)
        partition()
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

    try:
        for threads in (1, 4):
            ng.SetNumThreads(threads)
            with ng.TaskManager():
                repeated = solver.Solve(rhs.vec)
                difference.data = repeated - actual.vec
                assert solver.Report["threads"] == threads
                assert ng.Norm(difference) <= 1e-12 * ng.Norm(actual.vec)
    finally:
        ng.SetNumThreads(2)


@pytest.mark.parametrize("frequency", [7e3, 283e3])
def test_small_air_mass_keeps_the_gauge_faces_positive(frequency):
    """The face energies are positive for any positive air mass; roundoff must not hide it."""
    mesh = layered(10, outer=True)
    space = ng.HCurl(mesh, order=0, type1=True, complex=True, dirichlet="outer")
    u, v = space.TnT()
    nu = 1 / (4e-7 * math.pi)
    omega = 2 * math.pi * frequency
    rhs = ng.LinearForm(space)
    rhs += ng.CF((ng.y - .005, .005 - ng.x, 0)) * 1e8 * v * ng.dx("cond")
    ng.SetNumThreads(2)
    with ng.TaskManager():
        rhs.Assemble()
        for mass in (1e-2, 1e-6):
            form = ng.BilinearForm(space)
            form += nu * ng.curl(u) * ng.curl(v) * ng.dx
            form += 1j * omega * 5e6 * u * v * ng.dx("cond")
            form += mass * nu * u * v * ng.dx("air")
            form.Assemble()
            direct = ng.GridFunction(space)
            direct.vec.data = form.mat.Inverse(space.FreeDofs(), inverse="sparsecholesky") * rhs.vec
            solver = HDDM(form, EdgesPerSubdomain=500)
            actual = ng.GridFunction(space)
            actual.vec.data = solver.Solve(rhs.vec)
            assert solver.Report["subdomains_per_level"][0] > 1, solver.Report
            assert solver.TrueResidual <= 1e-8, solver.Report
            heats = [ng.Integrate(ng.InnerProduct(g, g).real * ng.dx("cond"), mesh)
                     for g in (actual, direct)]
            assert abs(heats[0] - heats[1]) <= 1e-5 * abs(heats[1]), (mass, heats)


def test_hddm_partitions_before_netgen():
    subprocess.run([sys.executable, str(Path(__file__).resolve())], check=True, timeout=900)


if __name__ == "__main__":
    check_heat_and_partition(0, hddm_first=True)


@pytest.mark.parametrize("n, order, edges", [(5, 3, 1000), (4, 0, 60), (4, 0, 1)])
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
        if (n, order, edges) == (4, 0, 60):
            assert 0 < solver.Report["partition_coarse_pieces"] < 8
        if edges == 1:
            target = min(mesh.ne, sum(space.FreeDofs()))
            assert 0 < solver.Report["subdomains_per_level"][0] < target
        error = actual.CreateVector()
        error.data = actual - reference
        assert ng.Norm(error) <= 1e-5 * ng.Norm(reference)
        assert solver.TrueResidual <= 1e-8
