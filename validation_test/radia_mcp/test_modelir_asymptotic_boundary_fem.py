"""First-order asymptotic open boundary against the exact point-charge potential."""
import pytest


def test_sphere_in_cube_fem():
    ng = pytest.importorskip("ngsolve")
    from netgen.occ import Box, OCCGeometry, Sphere

    cube = Box((-2, -2, -2), (2, 2, 2))
    cube.faces.name = "outer"
    sphere = Sphere((0, 0, 0), 1)
    sphere.faces.name = "sphere"
    ng.SetNumThreads(1)
    with ng.TaskManager():
        mesh = ng.Mesh(OCCGeometry(cube - sphere).GenerateMesh(maxh=0.42))
        mesh.Curve(3)
        fes = ng.H1(mesh, order=3, dirichlet="sphere")
        u, v = fes.TnT()
        r = ng.CF((ng.x, ng.y, ng.z))
        radius_squared = ng.InnerProduct(r, r)
        exact = 1 / ng.sqrt(radius_squared)
        normal = ng.specialcf.normal(3)
        coefficient = ng.InnerProduct(normal, r) / radius_squared
        norm_squared = ng.Integrate(exact**2, mesh, order=10)

        def solve(eps, robin):
            form = ng.BilinearForm(fes, symmetric=True)
            form += eps * ng.InnerProduct(ng.grad(u), ng.grad(v)) * ng.dx
            if robin:
                form += eps * coefficient * u * v * ng.ds("outer")
            form.Assemble()
            solution = ng.GridFunction(fes)
            solution.Set(1, definedon=mesh.Boundaries("sphere"))
            inverse = form.mat.Inverse(fes.FreeDofs(), inverse="sparsecholesky")
            solution.vec.data -= inverse * (form.mat * solution.vec)
            error = ng.Integrate((solution - exact)**2, mesh, order=10)
            return (error / norm_squared)**0.5

        assert solve(1, True) < 1e-3
        assert solve(5, True) < 1e-3
        assert solve(1, False) > 0.1
