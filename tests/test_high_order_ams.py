"""Guards: high-order AMS heat, physical residual, reuse, and input rejection.
Assumes: the mixed prism/tet fixture and NGSolve's sparsecholesky oracle.
"""

import ngsolve as ng
import numpy as np
import pytest

from radia.ams import HighOrderAMS
from netgen.meshing import Element2D, Element3D, FaceDescriptor, Mesh, MeshPoint, Pnt


def layered(n, *, outer=False, kind="mixed"):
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
                    if kind == "prism" or (kind == "mixed" and k < n//2):
                        native.Add(Element3D(1 + int(k >= n//2),[a,b,c,A,B,C]))
                    else:
                        for tet in ([a,b,c,C],[a,b,B,C],[a,A,B,C]):
                            native.Add(Element3D(1 + int(k >= n//2),tet))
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


def problem(order, gradients, *, singular=False, mass=100, kind="mixed"):
    mesh = layered(2, outer=True, kind=kind)
    space = ng.HCurl(mesh, order=order, complex=True, dirichlet="outer", **gradients)
    u, v = space.TnT()
    conductivity = mesh.MaterialCF({"air": 0, "cond": 1})
    form = ng.BilinearForm(space, symmetric=False)
    if singular:
        form += (ng.curl(u) * ng.curl(v)) * ng.dx
    else:
        form += (ng.curl(u) * ng.curl(v) + (mass + 3e4j * conductivity) * u * v) * ng.dx
    rhs = ng.LinearForm(space)
    rhs += 1e6 * ng.CoefficientFunction((-ng.y, ng.x, 0.1)) * v * ng.dx
    form.Assemble()
    rhs.Assemble()
    return mesh, space, form, rhs.vec, conductivity


@pytest.fixture(autouse=True)
def limit_threads():
    ng.SetNumThreads(2)
    yield
    ng.SetNumThreads(2)


@pytest.mark.parametrize(("order", "gradients", "kind"), [
    (1, {}, "mixed"),
    (1, {}, "prism"),
    (1, {}, "tet"),
    (2, {"nograds": True}, "mixed"),
    (3, {"gradientdomains": [0, 1]}, "mixed"),
    (3, {}, "mixed"),
])
def test_heat_residual_and_reuse(order, gradients, kind):
    with ng.TaskManager():
        mesh, space, form, rhs, sigma = problem(order, gradients, kind=kind)
        solver = HighOrderAMS(form)
        inverse = form.mat.Inverse(space.FreeDofs(), inverse="sparsecholesky")
        expected = ng.GridFunction(space)
        actual = ng.GridFunction(space)
        free = np.array(list(space.FreeDofs()), dtype=bool)
        source = rhs.CreateVector()
        residual = rhs.CreateVector()
        rng = np.random.default_rng(29)
        for turn in range(2):
            source.data = rhs
            data = source.FV().NumPy()
            if turn:
                data[free] += 1e4 * rng.standard_normal(free.sum())
            data[~free] = 50j
            before = data.copy()
            actual.vec.data = solver.Solve(source)
            np.testing.assert_array_equal(data, before)
            expected.vec.data = inverse * source
            residual.data = source - form.mat * actual.vec
            if turn:
                source.data = solver.Solve(source)
                np.testing.assert_array_equal(source.FV().NumPy(), actual.vec.FV().NumPy())
                source.FV().NumPy()[:] = before
            measured = np.linalg.norm(residual.FV().NumPy()[free]) / np.linalg.norm(data[free])
            assert measured <= 1e-8
            assert solver.TrueResidual == pytest.approx(measured, abs=1e-14)

            def heat(field):
                return ng.Integrate(sigma * ng.InnerProduct(field, field).real, mesh,
                                    order=2 * order + 2)

            reference = heat(expected)
            assert np.isfinite(reference) and reference > 0
            assert heat(actual) == pytest.approx(reference, rel=1e-5, abs=0.0)


def test_invalid_source_and_stale_form():
    with ng.TaskManager():
        mass = ng.Parameter(100)
        mesh, space, form, rhs, _ = problem(2, {"nograds": True}, mass=mass)
        solver = HighOrderAMS(form)
        zero = rhs.CreateVector()
        zero[:] = 0
        assert ng.Norm(solver.Solve(zero)) == 0
        assert solver.Iterations == 0
        with pytest.raises(ValueError, match="matching"):
            solver.Solve(ng.CreateVVector(space.ndof + 1, complex=True))
        zero.FV().NumPy()[0] = np.nan
        with pytest.raises(ValueError, match="finite"):
            solver.Solve(zero)
        mass.Set(200)
        with pytest.raises(ValueError, match="coefficient changed"):
            solver.Solve(rhs)
        mass.Set(100)
        form.Assemble()
        with pytest.raises(ValueError, match="changed"):
            solver.Solve(rhs)

        solver = HighOrderAMS(form)
        free = space.FreeDofs()
        dof = next(i for i, active in enumerate(free) if active)
        free[dof] = False
        try:
            with pytest.raises(ValueError, match="FreeDofs changed"):
                solver.Solve(rhs)
        finally:
            free[dof] = True
        entries = form.mat.AsVector().FV().NumPy()
        original = entries[0]
        entries[0] += 1
        try:
            with pytest.raises(ValueError, match="Assembled matrix changed"):
                solver.Solve(rhs)
        finally:
            entries[0] = original
        mesh.Refine()
        with pytest.raises(ValueError, match="mesh or space changed"):
            solver.Solve(rhs)


def test_rejects_singular_and_unsupported_order():
    with ng.TaskManager():
        _, _, form, _, _ = problem(2, {}, singular=True)
        with pytest.raises(RuntimeError, match="singular|mass term|Invalid pivot"):
            HighOrderAMS(form)
        _, _, form, _, _ = problem(4, {})
        with pytest.raises(ValueError, match="order"):
            HighOrderAMS(form)


def test_reports_nonconvergence():
    with ng.TaskManager():
        _, _, form, rhs, _ = problem(3, {})
        solver = HighOrderAMS(form, MaxIterations=1)
        with pytest.raises(RuntimeError, match="did not converge"):
            solver.Solve(rhs)
        assert solver.Iterations == 1
        assert np.isnan(solver.TrueResidual)
        assert solver.Report["solve_seconds"] > 0
        with pytest.raises(ValueError, match="matching"):
            solver.Solve(ng.CreateVVector(rhs.size + 1, complex=True))
        assert solver.Iterations == 0
        assert np.isnan(solver.TrueResidual)
        assert solver.Report["solve_seconds"] > 0


def test_rejects_non_hcurl_and_surface_forms():
    with ng.TaskManager():
        mesh, space, _, _, _ = problem(2, {})
        u, v = space.TnT()
        form = ng.BilinearForm(space)
        form += (u.Trace() * v.Trace()) * ng.ds
        with pytest.raises(ValueError, match="volume integrators only"):
            HighOrderAMS(form)
        with pytest.raises(ValueError, match="plain complex HCurl"):
            HighOrderAMS(ng.BilinearForm(ng.H1(mesh, complex=True)))


def test_thread_count_parity():
    import os

    counts = (1, int(os.environ.get("RADIA_HIGH_ORDER_AMS_TEST_THREADS", "2")))
    with ng.TaskManager():
        _, _, form, rhs, _ = problem(3, {})
        solver = HighOrderAMS(form)
        expected = solver.Solve(rhs)

    def check(got):
        difference = got.CreateVector()
        difference.data = got - expected
        assert ng.Norm(difference) <= 1e-8 * ng.Norm(expected)

    for count in counts:
        ng.SetNumThreads(count)
        with ng.TaskManager():
            check(solver.Solve(rhs))
            # Test balancing and patch setup with each thread count as well.
            _, _, fresh_form, fresh_rhs, _ = problem(3, {})
            check(HighOrderAMS(fresh_form).Solve(fresh_rhs))

def test_sphere_geometry_changes():
    from netgen.csg import CSGeometry, Pnt, Sphere

    geo = CSGeometry()
    geo.Add(Sphere(Pnt(0, 0, 0), 1))
    mesh = ng.Mesh(geo.GenerateMesh(maxh=0.65))
    with ng.TaskManager():
        space = ng.HCurl(mesh, order=1, complex=True, dirichlet=".*")
        u, v = space.TnT()
        form = ng.BilinearForm(space, symmetric=False)
        form += (ng.curl(u) * ng.curl(v) + (10 + 2j) * u * v) * ng.dx
        form.Assemble()
        rhs = ng.GridFunction(space).vec
        rhs[:] = 1
        old = HighOrderAMS(form)
        old.Solve(rhs)
        mesh.Curve(3)
        with pytest.raises(ValueError, match="geometry changed"):
            old.Solve(rhs)
        form.Assemble()
        curved = HighOrderAMS(form)
        curved.Solve(rhs)
        deformation = ng.GridFunction(ng.VectorH1(mesh, order=2))
        deformation.Set(ng.CF((0.01 * ng.x, 0, 0)))
        mesh.SetDeformation(deformation)
        with pytest.raises(ValueError, match="geometry changed"):
            curved.Solve(rhs)


@pytest.mark.parametrize("split", [False, True])
def test_opposing_imaginary_signs(split):
    with ng.TaskManager():
        _, space, _, _, _ = problem(2, {})
        u, v = space.TnT()
        curl = (1 - 0.1j) * ng.curl(u) * ng.curl(v)
        mass = (100 + 30000j) * u * v
        form = ng.BilinearForm(space, symmetric=False)
        if split:
            form += curl * ng.dx
            form += mass * ng.dx
        else:
            form += (curl + mass) * ng.dx
        form.Assemble()
        with pytest.raises((ValueError, RuntimeError), match="imaginary"):
            HighOrderAMS(form)
