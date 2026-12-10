"""Surrogate checks for the CPU complex AMG and COCR apply paths."""


def test_paired_dense_coarse_preserves_complex_ams_solution():
    """Guards: paired dense coarse correction keeps the reference HCurl solve.

    Assumes: the unit-cube terminal levels reach the paired solve, and both
    parts of the right-hand side contribute to the solution.
    """
    import ngsolve as ng
    from netgen.csg import unit_cube
    from radia.sparsesolv_ngsolve import COCRSolver, ComplexHypreBasedAMSPreconditioner

    mesh = ng.Mesh(unit_cube.GenerateMesh(maxh=0.22))
    forms = []
    for complex_space in (True, False):
        space = ng.HCurl(mesh, order=1, nograds=True, dirichlet=".*", complex=complex_space)
        u, v = space.TnT()
        mass = (0.1 + 1j) if complex_space else 1.1
        form = ng.BilinearForm((ng.curl(u) * ng.curl(v) + mass * u * v) * ng.dx)
        form.Assemble()
        forms.append(form)

    system, auxiliary = forms
    space = system.space
    gradient, _ = auxiliary.space.CreateGradient()
    coordinates = [tuple(vertex.point) for vertex in mesh.vertices]
    preconditioner = ComplexHypreBasedAMSPreconditioner(
        auxiliary.mat, gradient, auxiliary.space.FreeDofs(),
        *(list(axis) for axis in zip(*coordinates)),
    )
    free_dofs = space.FreeDofs()
    projector = ng.Projector(free_dofs, True)
    rhs = ng.LinearForm((1 + 1j) * ng.CF((ng.y, -ng.x, 1)) * space.TestFunction() * ng.dx)
    solution = ng.GridFunction(space)
    with ng.TaskManager():
        rhs.Assemble()
        free_rhs = rhs.vec.CreateVector()
        free_rhs.data = projector * rhs.vec
        solver = COCRSolver(system.mat, preconditioner, freedofs=free_dofs, maxiter=400, tol=1e-11)
        solution.vec.data = solver * free_rhs
        residual = free_rhs.CreateVector()
        residual.data = free_rhs - projector * (system.mat * solution.vec)
    assert solver.iterations == 19
    assert ng.Norm(residual) / ng.Norm(free_rhs) <= 1e-11
