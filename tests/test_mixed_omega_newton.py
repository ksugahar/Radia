"""Nonlinear residual, field and failure contracts of mixed Omega Newton."""
import importlib.util
from pathlib import Path
import numpy as np
import pytest

import ngsolve as ng
from radia._isotropic_newton import radial_hessian_form
from radia.scalar_potential_solver import _build_bh_spline_law
from radia.vector_potential_solver import VectorPotentialSolver, _coercive_bh_law
from radia.mixed_omega_newton import (
    SolveMagnetostaticMixedTotalReducedOmegaNewtonKelvin as solve,
    MixedOmegaNewtonNotConverged)


@pytest.fixture(scope='module')
def case():
    return _case()


@pytest.fixture
def serial_case():
    """The same problem, built and solved on one thread for reproducible counts."""
    with ng.TaskManager():
        threads = ng.GetNumThreads()  # one outside a TaskManager region
    ng.SetNumThreads(1)
    yield _case()
    ng.SetNumThreads(threads)


def _case():
    spec = importlib.util.spec_from_file_location('mixed_helpers', Path(__file__).with_name('test_kelvin_mixed_omega.py'))
    helper = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(helper)
    from netgen.meshing import Element0D
    from radia.kelvin_solver import ProjectSourceInterfacePotential
    mesh, source, _, table = helper._picard_case(maxh=0.65)
    material = mesh.GetMaterials().index('total') + 1
    vertex = next(v for e in mesh.ngmesh.Elements3D() if e.index == material
                  for v in e.vertices if mesh.ngmesh.Points()[v].p[0] > 0.)
    gauge_index = len(mesh.GetBBBoundaries()) + 1
    mesh.ngmesh.Add(Element0D(vertex, index=gauge_index))
    mesh.ngmesh.SetCD3Name(gauge_index, 'GND')
    with ng.TaskManager():
        mesh = ng.Mesh(mesh.ngmesh)
        potential = ProjectSourceInterfacePotential(
            mesh, source, 'source_total_interface', order=2)['potential']
    return mesh, source, potential, table


def run(case, **options):
    mesh, source, potential, table = case
    args = dict(bh_table=table, nonlinear_materials=('total',),
                reduced_materials=('reduced',), total_materials=('total',),
                interface_boundary='source_total_interface', dirichlet_bbbnd='GND',
                kelvin_mats=(), tolerance=1e-6, residual_tolerance=1e-9)
    args.update(options)
    with ng.TaskManager():
        return solve(mesh, source, potential, 1., (3., 0., 0.), **args)


def test_matching_trace_newton_uses_complete_cpu_amg(serial_case, monkeypatch):
    """Guards: initial and tangent CG use the pinned-pair full-space AMG."""
    from ngsolve import krylovspace

    original = krylovspace.CGSolver
    preconditioners = []

    def capture(*args, **kwargs):
        preconditioners.append(type(kwargs["pre"]).__name__)
        return original(*args, **kwargs)

    monkeypatch.setattr(krylovspace, "CGSolver", capture)
    with ng.TaskManager():
        threads = ng.GetNumThreads()
    try:
        ng.SetNumThreads(2)
        result = run(serial_case, order=2, condense_matching_trace=True, linear_solver="cg")
    finally:
        ng.SetNumThreads(threads)
    stats = result["nonlinear_stats"]
    assert stats["converged"]
    assert preconditioners == ["AMGPreconditionerImpl"] * (1 + len(stats["history"]))


@pytest.mark.parametrize('order', [1, 2])
def test_newton_solves_the_quadrature_law_and_reduces_the_residual(case, order):
    result = run(case, order=order)
    stats = result['nonlinear_stats']
    assert stats['converged']
    assert stats['residual_relative'] <= 1e-9
    assert result['constitutive_field_audit']['relative_B_constitutive_L2'] < 1e-8
    assert all(row['line_search_accepted'] for row in stats['history'])
    assert all(row['residual_relative'] <= row['residual_relative_before']
               for row in stats['history'])


def test_newton_linear_law_agrees_with_linear_mixed_solver(case):
    from radia.kelvin_solver import SolveMagnetostaticMixedTotalReducedOmegaKelvin
    mesh, source, potential, _ = case
    mu0 = 4e-7 * np.pi
    table = [[0., 0.], [1000., mu0 * 500. * 1000.]]
    result = run(case, bh_table=table)
    with ng.TaskManager():
        reference = SolveMagnetostaticMixedTotalReducedOmegaKelvin(
            mesh, source, potential, 1., (3., 0., 0.), mu_r_by_material={'total':500.},
            reduced_materials=('reduced',), total_materials=('total',),
            interface_boundary='source_total_interface', dirichlet_bbbnd='GND', kelvin_mats=())
    for p in [(0.5, 0.1, 0.2),(-0.5, 0.1, 0.2)]:
        np.testing.assert_allclose(result['B_cf'](mesh(*p)), reference['B_cf'](mesh(*p)), rtol=1e-7, atol=1e-13)


def test_current_free_certificate_survives_newton_linear_options(case):
    # Use an independently curl-free manufactured source, not the fixture's
    # additional rotational field in the total region.
    r=ng.CoefficientFunction((ng.x-2.5,ng.y,ng.z))
    r2=ng.InnerProduct(r,r)
    manufactured=(case[0],r/r2**1.5,1/ng.sqrt(r2),case[3])
    result=run(manufactured,current_free_total_source_boxes=[[[2.,-.1,-.1],[3.,.1,.1]]])
    assert result['current_free_total_certificate']['passed']
    assert result['current_free_total_certificate']['betti_1_GF2']==0
    assert result['nonlinear_stats']['converged']


def test_material_quadrature_is_set_apart_from_the_assembly_bonus(case):
    mesh = case[0]
    default = run(case, order=2, bonus_intorder=6)
    same = run(case, order=2, bonus_intorder=6, material_bonus_intorder=6)
    lower = run(case, order=2, bonus_intorder=6, material_bonus_intorder=2)
    assert default['nonlinear_stats']['material_bonus_intorder'] == 6
    assert lower['nonlinear_stats']['material_bonus_intorder'] == 2
    assert lower['nonlinear_stats']['bonus_intorder'] == 6
    assert lower['nonlinear_stats']['converged']
    for point in [(0.5, 0.1, 0.2), (-0.5, 0.1, 0.2)]:
        # None keeps the assembly bonus (threaded assembly rounds run to run).
        np.testing.assert_allclose(same['B_cf'](mesh(*point)), default['B_cf'](mesh(*point)),
                                   rtol=1e-12, atol=1e-18)
        # A lower co-energy rule changes only the quadrature of a smooth law.
        np.testing.assert_allclose(lower['B_cf'](mesh(*point)), default['B_cf'](mesh(*point)),
                                   rtol=1e-3, atol=1e-10)
    for bad in (-1, 2.0):
        with pytest.raises(ValueError, match='material_bonus_intorder'):
            run(case, material_bonus_intorder=bad)


def test_spline_law_is_the_pchip_law_and_its_coenergy():
    from radia.esrf_examples import GetESRFBHTable
    from radia.scalar_potential_solver import (
        _build_bh_coefficient_function, _build_bh_coenergy_coefficient_function,
        _build_bh_spline_law)
    table = np.asarray(GetESRFBHTable(6), dtype=float)
    b_of, coenergy_of, limit = _build_bh_spline_law(table)
    mesh = ng.Mesh(ng.unit_cube.GenerateMesh(maxh=0.5))
    point = mesh(0.5, 0.5, 0.5)
    h = ng.Parameter(0.0)
    pairs = ((b_of(h), _build_bh_coefficient_function(h, table)),
             (coenergy_of(h), _build_bh_coenergy_coefficient_function(h, table)))
    # Every knot, the tail piece, H_limit itself (where an NGSolve BSpline is
    # zero) and the analytic continuation beyond it.
    for value in np.concatenate([table[:, 0], np.geomspace(1e-6, 5 * limit, 400), [limit]]):
        h.Set(float(value))
        for spline, reference in pairs:
            expected = reference(point)
            assert spline(point) == pytest.approx(expected, rel=1e-13, abs=1e-300)
    with pytest.raises(ValueError, match=r'\[0, 0\]'):
        _build_bh_spline_law([[1., 0.], [2., 1.]])


def test_iron_integrals_never_evaluate_the_air_source(case):
    """A compiled MaterialCF evaluates every entry; the coil lives in the air one."""
    from radia.esrf_examples import GetESRFBHTable
    from radia.scalar_potential_solver import _build_bh_coefficient_function
    mesh, source, potential, table = case
    # A costly air-only addition (221-interval nested IfPos) of negligible size.
    costly = 1e-30 * _build_bh_coefficient_function(
        ng.sqrt(ng.x * ng.x + 1.0), GetESRFBHTable(6))
    cheap = run(case, order=2)
    heavy = run((mesh, source + ng.CF((costly, costly, costly)), potential, table), order=2)
    cheap_s = sum(row['field_change_s'] for row in cheap['nonlinear_stats']['history'])
    heavy_s = sum(row['field_change_s'] for row in heavy['nonlinear_stats']['history'])
    # Evaluating the air entry at iron points costs about 80 times more here.
    assert heavy_s < 5.0 * cheap_s + 0.05
    point = mesh(0.5, 0.1, 0.2)
    np.testing.assert_allclose(heavy['B_cf'](point), cheap['B_cf'](point), rtol=1e-9, atol=1e-16)


def test_public_workflow_rejects_material_bonus_without_bh_iron():
    from radia.static_electromagnet import SolveStaticElectromagnetMixedTotalReducedOmega
    with pytest.raises(ValueError, match='nonlinear \\(bh_table\\) solve only'):
        SolveStaticElectromagnetMixedTotalReducedOmega(
            None, None, None, 1., (0., 0., 0.), order=1,
            linear_mu_r_by_material={'iron': 100.}, nonlinear_material_bonus_intorder=2)


@pytest.mark.parametrize('order', [1, 2])
def test_hybrid_linear_total_material_keeps_its_permeability(order):
    """A linear total material needs its own mu_r; a nonlinear one cannot be overridden."""
    from netgen.occ import Box, Pnt, Glue, OCCGeometry, X
    from radia.kelvin_material import MU_0
    air = Box(Pnt(-1, -1, -1), Pnt(0, 1, 1))
    iron = Box(Pnt(0, -1, -1), Pnt(1, 1, 1))
    pole = Box(Pnt(1, -1, -1), Pnt(2, 1, 1))
    air.mat('reduced'); iron.mat('total'); pole.mat('pole')
    air.faces.name = iron.faces.name = pole.faces.name = 'outer'
    air.faces.Max(X).name = iron.faces.Min(X).name = 'source_total_interface'
    mesh = ng.Mesh(OCCGeometry(Glue([air, iron, pole])).GenerateMesh(maxh=1))
    from netgen.meshing import Element0D
    material = mesh.GetMaterials().index('pole') + 1
    vertex = next(e.vertices[0] for e in mesh.ngmesh.Elements3D() if e.index == material)
    gauge = len(mesh.GetBBBoundaries()) + 1
    mesh.ngmesh.Add(Element0D(vertex, index=gauge))
    mesh.ngmesh.SetCD3Name(gauge, 'GND')
    mesh = ng.Mesh(mesh.ngmesh)
    options = dict(bh_table=[(0, 0), (1, 100*MU_0), (2, 150*MU_0)], nonlinear_materials=('total',),
                   reduced_materials=('reduced',), total_materials=('total', 'pole'),
                   interface_boundary='source_total_interface', dirichlet_bbbnd='GND',
                   kelvin_mats=(), order=order, tolerance=1e-6)
    zero = ng.CF((0., 0., 0.))
    with ng.TaskManager():
        # Before the check existed, the pole was silently solved as air.
        with pytest.raises(ValueError, match='linear total materials'):
            solve(mesh, zero, ng.CF(0.), 1., (3., 0., 0.), **options)
        result = solve(mesh, zero, ng.CF(0.), 1., (3., 0., 0.),
                       mu_r_by_material={'pole': 5000.}, **options)
        with pytest.raises(ValueError, match='override nonlinear'):
            solve(mesh, zero, ng.CF(0.), 1., (3., 0., 0.),
                  mu_r_by_material={'pole': 5000., 'total': 1.}, **options)
    assert result['mu_cf'](mesh(1.5, .13, .17)) / MU_0 == pytest.approx(5000.)


def test_iteration_limit_never_returns_an_accepted_field(case):
    with pytest.raises(MixedOmegaNewtonNotConverged) as exc:
        run(case, max_iterations=1)
    stats = exc.value.state['nonlinear_stats']
    assert not stats['converged']
    assert stats['history'][-1]['relative_B_change'] is None
    assert stats['relative_B_change'] > 0


def test_iteration_limit_measures_last_step_after_a_measured_step(case):
    class ResidualGate(float):
        limit = 1e-9

        def __ge__(self, residual):
            return self.limit >= residual

    gate = ResidualGate(1e-9)
    rows = []

    def progress(row):
        rows.append(row)
        gate.limit = 0.0

    # Select a gate between the initial residual and the first accepted residual.
    with pytest.raises(MixedOmegaNewtonNotConverged) as first:
        run(case, max_iterations=1)
    step = first.value.state['nonlinear_stats']['history'][0]
    gate.limit = (step['residual_relative_before'] + step['residual_relative']) / 2
    with pytest.raises(MixedOmegaNewtonNotConverged) as exc:
        run(case, max_iterations=2, residual_tolerance=gate, tolerance=1e-15,
            progress_callback=progress)
    assert rows[0]['relative_B_change'] > 0
    assert rows[1]['relative_B_change'] is None
    summary = exc.value.state['nonlinear_stats']['relative_B_change']
    assert summary > 0
    assert summary != rows[0]['relative_B_change']


def test_invalid_law_is_rejected_before_assembly(case):
    with pytest.raises(ValueError, match=r'B\(H\)'):
        run(case, bh_table=[[0.,0.],[1.,-1.]])


@pytest.mark.parametrize('order', [1, 2])
def test_matching_trace_newton_preserves_the_field(case, order):
    from radia.kelvin_solver import ProjectSourceInterfacePotential
    mesh, source, _, table = case
    with ng.TaskManager():
        trace = ProjectSourceInterfacePotential(mesh, source, 'source_total_interface',
                                                  order=order)['potential']
    consistent = mesh, source, trace, table
    options = dict(order=order)
    reference = run(consistent, **options)
    condensed = run(consistent, condense_matching_trace=True, linear_solver='cg', **options)
    assert condensed['nonlinear_stats']['converged']
    assert condensed['fes'].ndof < reference['fes'].ndof
    for point in [(0.5,0.1,0.2),(-0.5,0.1,0.2)]:
        np.testing.assert_allclose(condensed['B_cf'](mesh(*point)),
                                   reference['B_cf'](mesh(*point)), rtol=2e-6, atol=1e-12)


def test_matching_trace_rejects_a_missing_point_gauge(case):
    with pytest.raises(ValueError, match=r"dirichlet_bbbnd pattern .* selects no regions"):
        run(case, order=2, condense_matching_trace=True, linear_solver='cg',
            dirichlet_bbbnd='missing')


@pytest.mark.parametrize('options, message', [
    ({'Backend': 'tpu'}, 'Backend must be'),
    ({'Backend': 'gpu', 'condense_matching_trace': False, 'linear_solver': 'cg'}, 'needs condense_matching_trace'),
    ({'Backend': 'gpu', 'condense_matching_trace': True, 'linear_solver': 'direct'}, 'needs condense_matching_trace'),
])
def test_device_backend_raises_instead_of_substituting_a_route(options, message):
    with pytest.raises(ValueError, match=message):
        solve(None, None, None, 1.0, (0.0, 0.0, 0.0), bh_table=None, nonlinear_materials=(), reduced_materials=(),
              total_materials=(), interface_boundary='interface', **options)


@pytest.mark.parametrize("route", ["omega", "a"])
def test_radial_hessian_at_origin_knot_and_tail(route):
    table = [[0., 0.], [100., 0.5], [2000., 1.]]
    if route == "omega":
        _, energy, endpoint = _build_bh_spline_law(table)
        knot, smoothing = 2000., 1e-24
    else:
        _, energy, tail = _coercive_bh_law(*np.asarray(table)[:, ::-1].T)
        endpoint = tail["B_max_ext"]
        knot, smoothing = 1., 1e-12

    mesh = ng.Mesh(ng.unit_cube.GenerateMesh(maxh=1.))
    fes = ng.VectorL2(mesh, order=0)
    u, v = fes.TnT()
    state = ng.GridFunction(fes)
    radius = ng.sqrt(ng.InnerProduct(u, u) + smoothing)
    reference = ng.BilinearForm(fes)
    reference += ng.SymbolicEnergy(energy(radius))
    tangent = ng.BilinearForm(fes)
    tangent += ng.SymbolicBFI(radial_hessian_form(energy, state, u, v, smoothing))

    for field in (0., knot * (1 - 1e-8), knot, knot * (1 + 1e-8), 2 * endpoint):
        state.Set(ng.CF((field, 0., 0.)))
        reference.AssembleLinearization(state.vec)
        tangent.Assemble()
        expected = reference.mat.AsVector().FV().NumPy()
        actual = tangent.mat.AsVector().FV().NumPy()
        relative = np.linalg.norm(actual - expected) / np.linalg.norm(expected)
        assert relative <= 1e-12, (route, field, relative)


def _newton_against_ad(monkeypatch, solve, linear_slack=0):
    """Use the live residual integrators as the previous assembly oracle."""
    assemble = ng.BilinearForm.Assemble
    apply = ng.BilinearForm.Apply
    energy = ng.BilinearForm.Energy
    linearize = ng.BilinearForm.AssembleLinearization
    current = None
    ad_calls = 0

    def remember_apply(form, vec, out):
        nonlocal current
        current = form, vec
        return apply(form, vec, out)

    def remember_energy(form, vec):
        nonlocal current
        current = form, vec
        return energy(form, vec)

    def assemble_ad(form, *args, **kwargs):
        nonlocal ad_calls
        result = assemble(form, *args, **kwargs)
        if current is not None:
            residual, vec = current
            linearize(residual, vec)
            form.mat.AsVector().data = residual.mat.AsVector()
            ad_calls += 1
        return result

    def unexpected_ad(*args, **kwargs):
        pytest.fail("Newton tangent called AssembleLinearization")

    with monkeypatch.context() as patch:
        patch.setattr(ng.BilinearForm, "AssembleLinearization", unexpected_ad)
        actual, stats = solve()

    with monkeypatch.context() as patch:
        patch.setattr(ng.BilinearForm, "Apply", remember_apply)
        patch.setattr(ng.BilinearForm, "Energy", remember_energy)
        patch.setattr(ng.BilinearForm, "Assemble", assemble_ad)
        expected, reference = solve()
    assert ad_calls == reference["iterations"] > 0
    relative = np.linalg.norm(actual - expected) / np.linalg.norm(expected)
    assert relative <= 1e-12, relative
    assert stats["iterations"] == reference["iterations"]
    for key in ("linear_iterations", "cg_iterations"):
        counts = [[row.get(key) for row in s["history"]] for s in (stats, reference)]
        assert all(a == b or abs(a - b) <= linear_slack
                   for a, b in zip(*counts, strict=True)), (key, counts)


def test_mixed_omega_newton_ad_parity(serial_case, monkeypatch):
    def solve():
        result = run(serial_case, order=2, condense_matching_trace=True, linear_solver="cg")
        points = [(0.5, 0.1, 0.2), (-0.5, 0.1, 0.2)]
        return np.array([result["B_cf"](serial_case[0](*p)) for p in points]), result["nonlinear_stats"]

    # The CG count of one route varies by one between threaded runs. A
    # difference of one is accepted (user 2026-12-28).
    _newton_against_ad(monkeypatch, solve, linear_slack=1)


def test_reduced_a_newton_ad_parity(monkeypatch):
    from tests.test_vector_potential_newton_source_quadrature import _tet_mesh

    mesh = _tet_mesh()

    def solve():
        solver = VectorPotentialSolver(mesh, iron_domains="iron", order=1)
        solver.SetSourceCoefficientFunction(ng.CF((0.1, 0., 0.7)))
        solver.SolveNonlinearNewton(
            [[0., 0.], [100., 0.25], [2000., 1.]], dirichlet="outer",
            solver="ams", verbose=False, task_manager=ng.TaskManager)
        field = solver.GetFluxDensity()
        return np.array([np.asarray(ng.Integrate(field[i], mesh, element_wise=True))
                         for i in range(3)]), solver._last_nonlinear_stats

    _newton_against_ad(monkeypatch, solve)


@pytest.mark.parametrize("condensed", [False, True])
def test_cpu_amg_rebuilds_for_each_newton_step(case, monkeypatch, condensed):
    """Guards: each nonlinear SPD tangent gets a fresh AMG setup and matches direct."""
    import radia.ams as native

    matrices = []
    if condensed:
        make_preconditioner = ng.Preconditioner

        def track(form, name, **kwargs):
            matrices.append(name)
            return make_preconditioner(form, name, **kwargs)

        monkeypatch.setattr(ng, "Preconditioner", track)
    else:
        make_preconditioner = native.AMGPreconditioner

        def track(matrix):
            matrices.append(np.array(matrix.AsVector().FV().NumPy(), copy=True))
            return make_preconditioner(matrix)

        monkeypatch.setattr(native, "AMGPreconditioner", track)

    options = dict(order=2, condense_matching_trace=condensed, mu_r_initial=5000.)
    direct = run(case, **options)
    result = run(case, linear_solver="cg", **options)
    history = result["nonlinear_stats"]["history"]
    assert len(history) == direct["nonlinear_stats"]["iterations"] > 1
    if condensed:
        assert matrices and set(matrices) == {"radia_amg"}
    else:
        # One setup for the initial linear solve, then one per Newton tangent.
        assert len(matrices) == 1 + len(history)
        assert not np.array_equal(matrices[1], matrices[2])
    assert all(0 < row["linear_iterations"] < 3000 for row in history)
    mesh = case[0]
    for point in [(0.5, 0.1, 0.2), (-0.5, 0.1, 0.2)]:
        np.testing.assert_allclose(result["B_cf"](mesh(*point)),
                                   direct["B_cf"](mesh(*point)), rtol=2e-6, atol=1e-12)
