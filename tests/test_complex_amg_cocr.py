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
    assert 0 < solver.iterations <= 19
    assert ng.Norm(residual) / ng.Norm(free_rhs) <= 1e-11


def test_fused_cocr_preserves_complex_sparse_recurrence():
    """Guards: fused sparse products and residual reductions preserve COCR.

    Assumes: the complex H1 matrix is stored in scalar CSR and its active
    spectrum requires more than one COCR iteration.
    """
    import ngsolve as ng
    from netgen.geom2d import unit_square
    from radia.sparsesolv_ngsolve import COCRSolver

    mesh = ng.Mesh(unit_square.GenerateMesh(maxh=0.4))
    space = ng.H1(mesh, order=1, dirichlet=".*", complex=True)
    u, v = space.TnT()
    form = ng.BilinearForm((ng.grad(u) * ng.grad(v) + (2 + 1j) * u * v) * ng.dx)
    rhs = ng.LinearForm((1 + ng.x + 1j * ng.y) * v * ng.dx)
    free_dofs = space.FreeDofs()
    projector = ng.Projector(free_dofs, True)
    solution = ng.GridFunction(space)
    with ng.TaskManager():
        form.Assemble()
        rhs.Assemble()
        free_rhs = rhs.vec.CreateVector()
        free_rhs.data = projector * rhs.vec
        solver = COCRSolver(form.mat, projector, freedofs=free_dofs, tol=1e-11)
        solution.vec.data = solver * free_rhs
        residual = free_rhs.CreateVector()
        residual.data = free_rhs - projector * (form.mat * solution.vec)
    assert 0 < solver.iterations <= 3
    assert ng.Norm(residual) / ng.Norm(free_rhs) <= 1e-11
