"""Guards: supported form and RHS requirements, source divergence and stale forms.
Assumes: native complex HCurl forms on small synthetic meshes.
"""
import numpy as np
from netgen.csg import unit_cube
from netgen.meshing import Element3D, Mesh, MeshPoint, Pnt


import ngsolve as ng
import pytest

from radia.hddm import HDDM

pytestmark = pytest.mark.usefixtures("ngsolve_taskmanager")


def mesh_case(mixed):
    if not mixed:
        return ng.Mesh(unit_cube.GenerateMesh(maxh=1))
    mesh = Mesh(dim=3)
    nodes = [mesh.Add(MeshPoint(Pnt(*xyz))) for xyz in
             [(0,0,0),(1,0,0),(0,1,0),(0,0,1),(1,0,1),(0,1,1),(0,0,2)]]
    mesh.SetMaterial(1, "conductor")
    mesh.Add(Element3D(1, nodes[:6]))
    mesh.Add(Element3D(1, [nodes[i] for i in [3,4,5,6]]))
    return ng.Mesh(mesh)

def reject(call, expected):
    try:
        call()
    except (ValueError, TypeError, RuntimeError) as error:
        print(str(error), "expected", expected, flush=True)
        assert expected in str(error), (str(error), expected)
    else:
        raise AssertionError(("accepted", expected))

def test_refusals():
    mesh = mesh_case(False)
    def make(space, **flags):
        u,v=space.TnT()
        form=ng.BilinearForm(space, **flags)
        form += (1+2j)*u*v*ng.dx
        return form
    space = ng.HCurl(mesh, order=0, complex=True)
    reject(lambda: HDDM(None), "incompatible")
    reject(lambda: HDDM(42), "incompatible")
    reject(lambda: HDDM(ng.BilinearForm(ng.HCurl(mesh))), "complex HCurl")
    reject(lambda: HDDM(make(ng.H1(mesh, complex=True))), "complex HCurl")
    reject(lambda: HDDM(make(ng.HCurl(mesh, complex=True,order=4))), "order <= 3")
    reject(lambda: HDDM(make(ng.Periodic(space))), "complex HCurl")
    reject(lambda: HDDM(make(ng.Compress(space))), "complex HCurl")
    reject(lambda: HDDM(ng.BilinearForm(space)), "element matrices")
    reject(lambda: HDDM(make(space, condense=True)), "static condensation")
    reject(lambda: HDDM(make(ng.HCurl(mesh_case(True), complex=True, definedon="absent"))), "free DOF")
    u, v = space.TnT()
    asym = ng.BilinearForm(space)
    asym += u[0] * v[1] * ng.dx
    reject(lambda: HDDM(asym), "symmetric matrix")
    tiny = ng.BilinearForm(space)
    tiny += 1e-15 * u[0] * v[1] * ng.dx
    reject(lambda: HDDM(tiny), "symmetric matrix")
    real = ng.BilinearForm(space)
    real += (ng.curl(u)*ng.curl(v) + u*v)*ng.dx
    insulating_solver = HDDM(real)
    zero = ng.CreateVVector(space.ndof, complex=True)
    zero.FV().NumPy()[:] = 0
    endpoints = {
        tuple(sorted(vertex.nr for vertex in mesh[edge].vertices)): space.GetDofNrs(edge)[0]
        for edge in mesh.edges
    }
    a,b,c = sorted(vertex.nr for vertex in list(next(iter(mesh.Elements())).vertices)[:3])
    for edge, sign in [((a,b),1), ((b,c),1), ((a,c),-1)]:
        zero.FV().NumPy()[endpoints[edge]] = sign
    values = zero.FV().NumPy()
    tiny = next(i for pair, i in endpoints.items() if not set(pair) & {a, b, c})
    values[tiny] = np.finfo(float).eps / 4
    insulating_solver.Solve(zero)
    assert insulating_solver.SourceDivergence == 0
    values[endpoints[a,b]] = (1 + .000999) / (1 - .000999)
    insulating_solver.Solve(zero)
    assert abs(insulating_solver.SourceDivergence - .000999) < 1e-14
    values[endpoints[a,b]] = (1 + .001001) / (1 - .001001)
    reject(lambda: insulating_solver.Solve(zero), "exceeds limit")
    assert abs(insulating_solver.SourceDivergence - .001001) < 1e-14
    assert insulating_solver.Report["source_divergence"] == insulating_solver.SourceDivergence
    assert insulating_solver.Iterations == 0
    assert insulating_solver.Report["true_residual"] is None
    order1 = ng.HCurl(mesh, order=1, type1=False, complex=True)
    a,b = order1.TnT()
    real_order1 = ng.BilinearForm(order1)
    real_order1 += a*b*ng.dx
    reject(lambda: HDDM(real_order1), "gradientdomains")
    bad = ng.BilinearForm(space)
    bad += float("nan") * u * v * ng.dx
    reject(lambda: HDDM(bad), "finite element matrix")
    for enabled in (True, False):
        higher = ng.HCurl(mesh, order=2, complex=True, gradientdomains=[int(enabled)])
        a, b = higher.TnT()
        insulating = ng.BilinearForm(higher)
        insulating += (ng.curl(a) * ng.curl(b) + a*b) * ng.dx
        if enabled:
            reject(lambda: HDDM(insulating), "gradientdomains")
        else:
            HDDM(insulating)
    solver=HDDM(make(space))
    reject(lambda: solver.Solve(ng.CreateVVector(1, complex=True)), "got length 1")
    vec=ng.CreateVVector(space.ndof, complex=True)
    vec.FV().NumPy()[:] = np.nan
    reject(lambda: solver.Solve(vec), "finite RHS")


def test_stale_form_and_parameter():
    mesh = mesh_case(False)
    space = ng.HCurl(mesh, order=0, complex=True)
    u, v = space.TnT()
    coefficient = ng.Parameter(1)
    form = ng.BilinearForm(space)
    form += (ng.curl(u) * ng.curl(v) + (coefficient + 2j) * u * v) * ng.dx
    rhs = ng.LinearForm(space)
    rhs += ng.CF((1, 2, 3)) * v * ng.dx
    form.Assemble()
    rhs.Assemble()
    solver = HDDM(form)
    solver.Solve(rhs.vec)
    coefficient.Set(5)
    form.Assemble()
    with pytest.raises(ValueError, match="assembled again"):
        solver.Solve(rhs.vec)
    coefficient.Set(5.000001)
    admitting = HDDM(form, Tolerance=1e-5)
    solution = admitting.Solve(rhs.vec)
    residual = rhs.vec.CreateVector()
    residual.data = rhs.vec - form.mat * solution
    measured = ng.Norm(residual) / ng.Norm(rhs.vec)
    assert admitting.TrueResidual == pytest.approx(measured, rel=1e-6, abs=1e-12)
    assert admitting.Report["true_residual"] == admitting.TrueResidual
    coefficient.Set(4)
    retained = HDDM(form)
    del form
    with pytest.raises(RuntimeError, match="residual check"):
        retained.Solve(rhs.vec)


def test_unconverged_solve_raises():
    mesh = ng.Mesh(unit_cube.GenerateMesh(maxh=.3))
    space = ng.HCurl(mesh, order=0, complex=True)
    u, v = space.TnT()
    form = ng.BilinearForm(space)
    form += (ng.curl(u) * ng.curl(v) + (1 + 2j) * u * v) * ng.dx
    rhs = ng.LinearForm(space)
    rhs += ng.CF((1, 2, 3)) * v * ng.dx
    form.Assemble()
    rhs.Assemble()
    solver = HDDM(form, Tolerance=1e-18, EdgesPerSubdomain=60)
    with pytest.raises(RuntimeError, match="did not converge"):
        solver.Solve(rhs.vec)
    report = solver.Report
    assert report["status"] == "not_converged", report
    assert "did not converge" in report["reason"], report
    assert solver.TrueResidual > 1e-18


def test_corrected_coil_current_is_accepted():
    from netgen.occ import Box, Cylinder, Glue, OCCGeometry, Z
    from netgen.occ import Pnt as Corner
    from radia.meshed_current import CorrectCoilCurrent
    coil = Cylinder(Corner(0,0,-.5), Z, r=2, h=1) - Cylinder(Corner(0,0,-.5), Z, r=1, h=1)
    air = Box(Corner(-4,-4,-4), Corner(4,4,4))
    air.faces.name = "outer"
    air -= coil
    coil.mat("coil")
    air.mat("air")
    mesh = ng.Mesh(OCCGeometry(Glue([coil, air])).GenerateMesh(maxh=1))
    space = ng.HCurl(mesh, order=0, complex=True, dirichlet="outer")
    u, v = space.TnT()
    form = ng.BilinearForm(space)
    form += (ng.curl(u)*ng.curl(v) + 1e-6*u*v)*ng.dx
    current = ng.CF((-ng.y, ng.x, 0))/ng.sqrt(ng.x**2 + ng.y**2)
    plain = ng.LinearForm(space)
    plain += current*v*ng.dx("coil")
    plain.Assemble()
    solver = HDDM(form)
    reject(lambda: solver.Solve(plain.vec), "radia.meshed_current.CorrectCoilCurrent")
    corrected = CorrectCoilCurrent(space, current)
    solver.Solve(corrected["rhs"].vec)
    print("source divergence", solver.SourceDivergence, "expected <=1e-12; residual", solver.TrueResidual,
          "expected <=1e-8;", corrected["stats"], flush=True)
    assert solver.SourceDivergence <= 1e-12
    assert solver.TrueResidual <= 1e-8


def constant_drive(space, reluctivity=1, mass=1+2j):
    u, v = space.TnT()
    form = ng.BilinearForm(space)
    form += (reluctivity*ng.curl(u)*ng.curl(v) + mass*u*v)*ng.dx
    rhs = ng.LinearForm(space)
    rhs += ng.CF((1, 2, 3))*v*ng.dx
    form.Assemble()
    rhs.Assemble()
    return form, rhs


@pytest.mark.parametrize("constrain", [True, False])
@pytest.mark.parametrize("solved_before", [True, False])
def test_changed_constraints_are_refused(constrain, solved_before):
    mesh = ng.Mesh(unit_cube.GenerateMesh(maxh=.45))
    space = ng.HCurl(mesh, order=0, complex=True)
    form, rhs = constant_drive(space)
    probe = int(np.argmax(np.abs(HDDM(form).Solve(rhs.vec).FV().NumPy())))
    space.FreeDofs()[probe] = not constrain
    solver = HDDM(form, EdgesPerSubdomain=50)
    if solved_before:
        solver.Solve(rhs.vec)
    space.FreeDofs()[probe] = constrain
    space.FreeDofs()[probe] = not constrain
    solver.Solve(rhs.vec)  # changed back: the same constraints again
    space.FreeDofs()[probe] = constrain
    reject(lambda: solver.Solve(rhs.vec), "FreeDofs of the space changed")
    assert solver.TrueResidual is None and solver.SourceDivergence is None
    fresh = HDDM(form, EdgesPerSubdomain=50)
    solution = fresh.Solve(rhs.vec)
    rest = rhs.vec.CreateVector()
    rest.data = ng.Projector(space.FreeDofs(), True)*(rhs.vec - form.mat*solution)
    print("free residual", ng.Norm(rest)/ng.Norm(rhs.vec), "expected <=1e-8")
    assert ng.Norm(rest) <= 1e-8*ng.Norm(rhs.vec)
    assert (solution[probe] == 0) == (not constrain)


def test_complex_reluctivity_does_not_switch_the_source_check_off():
    mesh = ng.Mesh(unit_cube.GenerateMesh(maxh=.45))
    for order in (0, 2):
        space = ng.HCurl(mesh, order=order, complex=True, gradientdomains=[0])
        form, rhs = constant_drive(space, 1 + .01j, 1e-3)
        solver = HDDM(form)
        reject(lambda: solver.Solve(rhs.vec), "exceeds limit")
        assert solver.Report["source_checked_vertices"] == mesh.nv
    keeps = ng.HCurl(mesh, order=2, complex=True)
    reject(lambda: HDDM(constant_drive(keeps, 1 + .01j, 1e-3)[0]), "gradientdomains")
    # A weak conductor beside a complex reluctivity stays a conductor.
    form, rhs = constant_drive(ng.HCurl(mesh, order=0, complex=True), 1 + .01j, 1 + 1e-7j)
    solver = HDDM(form)
    solver.Solve(rhs.vec)
    assert solver.Report["source_checked_vertices"] == 0 and solver.SourceDivergence is None


def test_first_kind_order_one_has_no_higher_gradients():
    mesh = mesh_case(False)
    for enabled in (0, 1):
        space = ng.HCurl(mesh, order=1, type1=True, complex=True, gradientdomains=[enabled])
        assert space.ndof == mesh.nedge
        HDDM(constant_drive(space, 1, 1e-6)[0])


def test_unusable_rhs_is_described_and_leaves_no_result():
    space = ng.HCurl(mesh_case(False), order=0, complex=True)
    form, rhs = constant_drive(space)
    solver = HDDM(form)
    assert solver.TrueResidual is None and solver.SourceDivergence is None
    solver.Solve(rhs.vec)
    assert solver.TrueResidual <= 1e-8
    reject(lambda: solver.Solve(ng.CreateVVector(space.ndof)), "got a real one")
    assert solver.TrueResidual is None and solver.Report["true_residual"] is None
    reject(lambda: solver.Solve(ng.CreateVVector(space.ndof, complex=True, entrysize=2)), "several components")


def test_each_solve_uses_its_own_rhs():
    space = ng.HCurl(ng.Mesh(unit_cube.GenerateMesh(maxh=.45)), order=0, complex=True)
    form, first = constant_drive(space)
    second = ng.LinearForm(space)
    second += ng.CF((ng.y*ng.z, 1j*ng.x, ng.x*ng.y))*space.TestFunction()*ng.dx
    second.Assemble()
    zero = first.vec.CreateVector()
    zero[:] = 0
    solver = HDDM(form, EdgesPerSubdomain=30)
    rest = first.vec.CreateVector()
    for load in (first.vec, second.vec, zero, first.vec):
        solution = solver.Solve(load)
        rest.data = load - form.mat*solution
        print("residual", ng.Norm(rest), "expected <=", 1e-8*ng.Norm(load))
        assert ng.Norm(rest) <= 1e-8*ng.Norm(load)


def test_boundary_integrals_are_refused():
    space = ng.HCurl(mesh_case(False), order=0, complex=True)
    u, v = space.TnT()
    form = ng.BilinearForm(space)
    form += (ng.curl(u)*ng.curl(v) + (1+2j)*u*v)*ng.dx + 1j*u.Trace()*v.Trace()*ng.ds
    reject(lambda: HDDM(form), "volume integrators")
