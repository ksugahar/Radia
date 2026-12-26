"""Real NGSolve weak-form derivative checks without a Radia native binary."""
import ast
import importlib.util
from pathlib import Path

import numpy as np
import pytest

import ngsolve as ng
from ngsolve.meshes import MakeStructured3DMesh

ROOT = Path(__file__).resolve().parents[1]
# Load the real pure-Python law directly, avoiding radia.__init__ and its
# native extension in a clean, unbuilt checkout. No constitutive math is mocked.
law_spec = importlib.util.spec_from_file_location("energy_bh_law", ROOT / "src/radia/bh_law.py")
law_module = importlib.util.module_from_spec(law_spec)
law_spec.loader.exec_module(law_module)
constants_spec = importlib.util.spec_from_file_location("physical_constants", ROOT / "src/radia/_constants.py")
constants = importlib.util.module_from_spec(constants_spec)
constants_spec.loader.exec_module(constants)
source = ROOT / "src/radia/vim/_nonlinear.py"
tree = ast.parse(source.read_text(encoding="utf-8"))
tree.body = [node for node in tree.body if not (
    isinstance(node, ast.ImportFrom) and node.module in {"radia.bh_law", "radia._constants"})]
from types import ModuleType
material_module = ModuleType("energy_material_under_test")
material_module.MonotoneBHPiecewiseCubicHermiteInterpolator = law_module.MonotoneBHPiecewiseCubicHermiteInterpolator
material_module._MU0 = constants.MU0
exec(compile(tree, str(source), "exec"), material_module.__dict__)


def _table():
    h = np.array([0., 10., 100., 1000., 10000., 100000.])
    return np.column_stack((h, 4e-7*np.pi*(h + 1e6*h/(h+300))))


def test_inverse_curve_energy_and_tangent_are_derivatives():
    table = _table()
    fields, energy, maximum = material_module._bh_inverse_funcs(*table.T)
    for m in (maximum*.1, maximum*.5, maximum*1.01):
        step = max(m*1e-6, 1e-4)
        secant, tangent = fields(np.array([m]))
        derivative = (energy(np.array([m+step]))-energy(np.array([m-step])))/(2*step)
        hplus = fields(np.array([m+step]))[0]*(m+step)
        hminus = fields(np.array([m-step]))[0]*(m-step)
        np.testing.assert_allclose(derivative, secant*m, rtol=2e-7)
        np.testing.assert_allclose((hplus-hminus)/(2*step), tangent, rtol=2e-7)
    secant, tangent = fields(np.array([0.]))
    assert secant[0] > 0
    np.testing.assert_allclose(secant, tangent)
    assert energy(np.array([0.]))[0] == 0


@pytest.mark.parametrize("kind", ["tet", "hex", "wedge"])
@pytest.mark.parametrize("order", [1, 2])
@pytest.mark.parametrize("curved", [False, True])
def test_discrete_material_energy_gradient_and_hessian(kind, order, curved):
    kwargs = {"hexes": kind == "hex", "prism": kind == "wedge"}
    mesh = MakeStructured3DMesh(nx=1, ny=1, nz=1, **kwargs)
    if curved:
        deformation = ng.GridFunction(ng.VectorH1(mesh, order=2), novisual=True)
        deformation.Set(ng.CF((.05*ng.x*ng.z, .04*ng.x*ng.y, .03*ng.y*ng.z)))
        mesh.SetDeformation(deformation)
    fes = ng.HDiv(mesh, order=order)
    field, direction = ng.GridFunction(fes, novisual=True), ng.GridFunction(fes, novisual=True)
    with ng.TaskManager():
        field.Set(ng.CF((2e5+1e5*ng.x, 1e5*ng.y, 1e5*ng.z)))
        direction.Set(ng.CF((1e5*ng.y, 1e5*ng.x, 1e5*(1+ng.z))))
        law = material_module._EnergyMaterialQuadrature(
            fes, {name: _table() for name in mesh.GetMaterials()})
        m = field.vec.FV().NumPy().copy()
        d = direction.vec.FV().NumPy().copy()
        u, v = fes.TnT()

        def gradient(values):
            law.update(values)
            f = ng.LinearForm(fes)
            f += law.field*v*law.measure
            f.Assemble()
            return f.vec.FV().NumPy().copy()

        g = gradient(m)
        hessian = ng.BilinearForm(fes)
        hessian += law.bilinear_integrator(ng.InnerProduct(law.tangent*u, v))
        hessian.Assemble()
        result = direction.vec.CreateVector()
        hessian.mat.Mult(direction.vec, result)
        hd = result.FV().NumPy().copy()
        step = 1e-5
        de = (law.update(m+step*d)-law.update(m-step*d))/(2*step)
        np.testing.assert_allclose(de, g@d, rtol=2e-6)
        dg = (gradient(m+step*d)-gradient(m-step*d))/(2*step)
        np.testing.assert_allclose(dg, hd, rtol=3e-6, atol=1e-7)


def test_distinct_materials_and_zero_field_tangent(monkeypatch):
    monkeypatch.setattr(material_module._EnergyMaterialQuadrature, "_chunk_size", 7)
    from netgen.occ import Box, Pnt, Glue, OCCGeometry
    first = Box(Pnt(0, 0, 0), Pnt(1, 1, 1)).mat("first")
    second = Box(Pnt(1, 0, 0), Pnt(2, 1, 1)).mat("second")
    mesh = ng.Mesh(OCCGeometry(Glue([first, second])).GenerateMesh(maxh=1))
    fes = ng.HDiv(mesh, order=2)
    table = _table()
    other = table.copy()
    other[:, 0] *= 2
    with ng.TaskManager():
        law = material_module._EnergyMaterialQuadrature(fes, {"first": table, "second": other})
        assert law.update(np.zeros(fes.ndof)) == 0
        assert set(law.regions) == {0, 1}
        for i, values in enumerate((table, other)):
            slope = material_module._bh_inverse_funcs(*values.T)[0](np.array([0.]))[1][0]
            tensor = law.tensor_samples.vec.FV().NumPy().reshape(9, law.npoints).T
            np.testing.assert_allclose(tensor[law.regions == i],
                                       np.tile((slope*np.eye(3)).ravel(), ((law.regions == i).sum(), 1)))
        mixed = material_module._EnergyMaterialQuadrature(fes, {"first": table, "second": 4.})
        np.testing.assert_allclose(mixed.laws[1].evaluate(np.array([0., 1., 4.])),
                                   [[0., 1/3, 1/3, 0.], [1/3, 1/3, 1/3, 1/6],
                                    [4/3, 1/3, 1/3, 16/6]])
        assert np.isinf(mixed.capacity[1])
        g = ng.GridFunction(fes, novisual=True)
        g.Set(ng.CF((2e5, 1e5*ng.x, 0.)))
        m = g.vec.FV().NumPy().copy()
        law.update(m)
        load = ng.LinearForm(fes)
        load += law.field*fes.TestFunction()*law.measure
        load.Assemble()
        h = 1e-5
        de = (law.update((1+h)*m)-law.update((1-h)*m))/(2*h)
        np.testing.assert_allclose(de, load.vec.FV().NumPy()@m, rtol=2e-6)


def _line_search(material_energy):
    """The production `_line_search` closure with N = 0, so E(m) = W(m) - rhs.m."""
    source = ROOT / "src/radia/vim/_solve.py"
    tree = ast.parse(source.read_text(encoding="utf-8"))
    outer = next(n for n in tree.body if isinstance(n, ast.FunctionDef)
                 and n.name == "_solve_nonlinear_energy_cpp")
    inner = next(n for n in outer.body if isinstance(n, ast.FunctionDef)
                 and n.name == "_line_search")
    helper = next(n for n in tree.body if isinstance(n, ast.FunctionDef)
                  and n.name == "_energy_armijo_line_search")
    from types import SimpleNamespace
    # Keep a non-root residual so these tests isolate Armijo. Root-certificate
    # acceptance is covered separately by the Newton residual regression.
    namespace = dict(np=np, material=SimpleNamespace(field=None, update=material_energy),
                     _feasible=lambda trial: True, _bH=lambda field: np.ones(2),
                     _N_apply=lambda trial: np.zeros(2),
                     nl_tol=1e-8, residual_scale=1., stats={})
    exec(compile(ast.Module(body=[helper, inner], type_ignores=[]), str(source), "exec"), namespace)
    return namespace["_line_search"]


@pytest.mark.parametrize("value", [2., float("nan"), float("inf")])
def test_armijo_exhaustion_never_returns_a_step(value):
    search = _line_search(lambda m: value)
    step, energy, count = search(np.ones(2), -np.ones(2), np.zeros(2), 1., 1., np.zeros(2))
    assert step is None and energy is None and count == 34


@pytest.mark.parametrize("decrement", [0., -1., float("nan")])
def test_armijo_requires_a_finite_descent_direction(decrement):
    search = _line_search(lambda m: 0.)
    assert search(np.ones(2), -np.ones(2), None, decrement, 0., None) == (None, None, 0)


def test_armijo_accepts_an_evaluated_step():
    search = _line_search(lambda m: float(m@m)/2)
    assert search(np.ones(2), -np.ones(2), np.zeros(2), 2., 1., np.zeros(2)) == (1., 0., 0)


def _outer_solver(mass, *, reject_steps=False):
    """Real production Newton orchestration, with a dense SPD demag test double."""
    source = ROOT / "src/radia/vim/_solve.py"
    tree = ast.parse(source.read_text(encoding="utf-8"))
    outer = next(n for n in tree.body if isinstance(n, ast.FunctionDef)
                 and n.name == "_solve_nonlinear_energy_cpp")
    outer.body = [n for n in outer.body if not isinstance(n, ast.ImportFrom)]
    from radia.vim._hdiv_material_operator import _HDivConeEnergy

    captured, calls = [], []

    class Demag:
        def apply_configured_demag(self, v, configured):
            return .005*mass@v

    def solve_native(operator, matrix, n, factor, rhs, tolerance, limit, **kwargs):
        import scipy.sparse as sparse
        if matrix is not None:
            rows, cols, values = matrix.COO()
            operator.tangent = sparse.coo_matrix((values, (rows, cols)), shape=mass.shape).toarray()
        calls.append(np.linalg.norm(rhs))
        answer = np.linalg.solve(operator.tangent+.005*mass, rhs)
        if reject_steps:
            answer *= -1
        return {"m": answer, "iters": 1}

    namespace = dict(np=np, ng=ng, _EnergyMaterialQuadrature=material_module._EnergyMaterialQuadrature,
                     _HDivConeEnergy=_HDivConeEnergy,
                     _geometry_mass_apply=lambda op, h: mass@h,
                     _h_solve_mass_riesz=solve_native, _h_solve_auto_prec=solve_native,
                     _capture_cpp_solve_timings=lambda result: None,
                     _capture_nonlinear_solve_stats=lambda stats: captured.append(dict(stats)),
                     _f64=lambda v: np.asarray(v, dtype=float))
    checked_budget = next(n for n in tree.body if isinstance(n, ast.FunctionDef)
                          and n.name == "_checked_compensated_memory_mb")
    line_search = next(n for n in tree.body if isinstance(n, ast.FunctionDef)
                       and n.name == "_energy_armijo_line_search")
    refresh = next(n for n in tree.body if isinstance(n, ast.FunctionDef)
                   and n.name == "_refresh_energy_tangent")
    exec(compile(ast.Module(body=[checked_budget, line_search, refresh, outer], type_ignores=[]), str(source), "exec"),
         namespace)
    return namespace[outer.name], Demag(), captured, calls


@pytest.mark.parametrize("mode", ["linear", "m0", "continuation", "zero", "reject"])
def test_production_newton_requires_a_residual_root(mode):
    import scipy.sparse as sparse
    mesh = MakeStructured3DMesh(nx=1, ny=1, nz=1, hexes=True)
    fes = ng.HDiv(mesh, order=2)
    with ng.TaskManager():
        u, v = fes.TnT()
        a = ng.BilinearForm(fes)
        a += ng.InnerProduct(u, v)*ng.dx
        a.Assemble()
        rows, cols, values = a.mat.COO()
        mass = sparse.coo_matrix((values, (rows, cols)), shape=(fes.ndof, fes.ndof)).toarray()
        solve, demag, captured, calls = _outer_solver(mass, reject_steps=mode == "reject")
        source = ng.GridFunction(fes, novisual=True)
        source.Set(ng.CF((0., 0., 0.)) if mode == "zero"
                   else ng.CF((1000.+100.*ng.x, 0., 100.*ng.z)))
        h = source.vec.FV().NumPy().copy()
        table = _table()
        if mode == "linear":
            table = np.array([[0., 0.], [1e5, 4e-7*np.pi*101.*1e5]])
        options = dict(tangent_reuse=True, inner_preconditioner="mass-riesz")
        if mode in ("m0", "reject"):
            options["m0"] = np.zeros(fes.ndof)
        if mode == "continuation":
            options["continuation_steps"] = 3
        if mode == "reject":
            with pytest.raises(RuntimeError, match="Armijo line search failed") as exc:
                solve(mesh, fes, table, demag, fes.ndof, h, 1e-10, 500, 80, 1e-8, **options)
            assert captured[-1]["nonlinear_converged_final_stage"] is False
            assert captured[-1]["nonlinear_line_search_exhausted"] is True
            assert captured[-1]["nonlinear_convergence_mode"] == "line-search-exhausted"
            assert exc.value.nonlinear_stats == captured[-1]
            assert captured[-1]["nonlinear_rejected_newton_step_norm"] > 0
            assert captured[-1]["nonlinear_rejected_relative_newton_step"] is None
            return
        m, _ = solve(mesh, fes, table, demag, fes.ndof, h, 1e-10, 500, 80, 1e-8, **options)
        assert captured[-1]["nonlinear_final_relative_residual"] <= 1e-8
        assert captured[-1]["nonlinear_convergence_mode"] == "tolerance"
        assert captured[-1]["nonlinear_line_search_exhausted"] is False
        law = material_module._EnergyMaterialQuadrature(fes, table)
        law.update(m)
        load = ng.LinearForm(fes)
        load += law.field*v*law.measure
        load.Assemble()
        residual = load.vec.FV().NumPy()+.005*mass@m-mass@h
        assert np.linalg.norm(residual) <= 1e-8*max(np.linalg.norm(mass@h), 1.)
        if mode == "zero":
            assert calls == []
            np.testing.assert_array_equal(m, 0.)
        if mode == "linear":
            np.testing.assert_allclose(m, h/(.01+.005), rtol=1e-7, atol=1e-7)


def test_prepared_hdiv_reduced_weak_forms():
    """Guards: public reduced equations agree with the full weak assembly."""
    import radia
    from radia.vim._nonlinear import _EnergyMaterialQuadrature, _bh_inverse_data

    mesh = MakeStructured3DMesh(hexes=False, nx=1, ny=1, nz=1)
    fes = ng.HDiv(mesh, order=1)
    h = np.array([0., 10., 100., 1000., 10000.])
    table = np.column_stack((h, radia.MU0 * (h + 1e6 * h / (h + 300.))))
    identity = np.eye(fes.ndof)
    state = np.linspace(-30., 40., fes.ndof)
    direction = np.cos(np.arange(fes.ndof))
    with ng.TaskManager():
        owner = radia.vim.PrepareHDivMaterialOperator(
            fes, table, Backend="cpu", GramBackend="exact-dense", ExactDenseMemoryMB=64)
        B, G, _ = radia.vim.ChargeGram(
            fes, nonlinear=True, gram_backend="exact-dense", exact_dense_memory_mb=64)
        # Assemble the charge-space reference from independent native entries.
        dense_charge = np.array([[G.entry(i, j) for j in range(G.ndof())]
                                 for i in range(G.ndof())])
        gram = B.T @ dense_charge @ B.toarray()
        projected, stats = owner.ProjectDemagnetization(identity)
        np.testing.assert_allclose(projected, gram, atol=1e-12)
        assert stats["host_to_device_bytes"] == 0

        q = _EnergyMaterialQuadrature(fes, table)
        energy = q.update(state)
        trial, test = fes.TnT()
        gradient = ng.LinearForm(fes)
        gradient += (q.field * test) * q.measure
        gradient.Assemble()
        tangent = ng.BilinearForm(fes)
        tangent += q.bilinear_integrator((q.tangent * trial) * test)
        tangent.Assemble()
        dense_tangent = np.zeros_like(gram)
        rows, cols, vals = tangent.mat.COO()
        np.add.at(dense_tangent, (np.asarray(rows), np.asarray(cols)), np.asarray(vals))

        reduced = owner.PrepareReducedAssembly(identity)
        actual_energy, residual, jacobian = reduced.Evaluate(state)
        np.testing.assert_allclose(actual_energy, energy + .5 * state @ gram @ state)
        np.testing.assert_allclose(residual, gram @ state + gradient.vec.FV().NumPy(),
                                   rtol=1e-10, atol=1e-10)
        np.testing.assert_allclose(jacobian, gram + dense_tangent, rtol=1e-10, atol=1e-11)
        plus = reduced.Evaluate(state + 1e-3 * direction, Tangent=False)[1]
        minus = reduced.Evaluate(state - 1e-3 * direction, Tangent=False)[1]
        np.testing.assert_allclose((plus - minus) / 2e-3, jacobian @ direction,
                                   rtol=1e-7, atol=1e-9)

        elements = [el.nr for el in mesh.Elements(ng.VOL)]
        sample = owner.PrepareReducedAssembly(identity, Elements=elements[:1],
                                               Weights=np.array([2.]))
        e, r = reduced.EvaluateMaterialByElement(state, elements)
        sampled_energy, sampled_residual, _ = sample.Evaluate(state)
        np.testing.assert_allclose(sampled_energy, 2 * e[0] + .5 * state @ gram @ state)
        np.testing.assert_allclose(sampled_residual, 2 * r[0] + gram @ state, atol=1e-10)
        np.testing.assert_allclose(e.sum(), energy)
        np.testing.assert_allclose(r.sum(axis=0), gradient.vec.FV().NumPy(), atol=1e-10)

        polynomial, integral, derivative, _, barrier, cap, hcap, offset = _bh_inverse_data(*table.T)
        amplitude = np.array([0., cap / 2, cap, cap * 1.01])
        points = np.column_stack((amplitude, np.zeros((len(amplitude), 2))))
        field, _, differential, density = owner.EvaluateMaterial(points)
        clipped = np.minimum(amplitude, cap)
        extra = amplitude - clipped
        np.testing.assert_allclose(field[:, 0], polynomial(clipped) + barrier * extra)
        np.testing.assert_allclose(differential, np.where(extra > 0, barrier, derivative(clipped)))
        np.testing.assert_allclose(density, integral(clipped) - offset + hcap * extra + .5 * barrier * extra**2)
        np.testing.assert_allclose(owner.EvaluateMagnetization(field), points, atol=1e-8)

        load = owner.AssembleLoad(ng.CF((1., 0., 0.)))
        linear = owner.SolveWithReluctivity(load, 1.)
        linear_residual = gram @ linear + _prepared_test_mass_action(fes, linear) - load
        assert np.linalg.norm(linear_residual) <= 1e-6 * np.linalg.norm(load)
        nonlinear = owner.Solve(load)
        nonlinear_residual = reduced.Evaluate(nonlinear, Tangent=False, ReducedLoad=load)[1]
        assert np.linalg.norm(nonlinear_residual) <= 1e-6 * np.linalg.norm(load)
        with pytest.raises(ValueError, match="distinct"):
            owner.PrepareReducedAssembly(identity, Elements=[elements[0]] * 2, Weights=np.ones(2))


def _prepared_test_mass_action(fes, state):
    trial, test = fes.TnT()
    mass = ng.BilinearForm(fes)
    mass += (trial * test) * ng.dx
    mass.Assemble()
    field = ng.GridFunction(fes)
    field.vec.FV().NumPy()[:] = state
    result = field.vec.CreateVector()
    mass.mat.Mult(field.vec, result)
    return result.FV().NumPy().copy()

def test_affine_hdiv_cone_vertex_values_and_saturation():
    """Guards: the exact closed ball applies at vertices on affine BDM1 tetrahedra."""
    import ngsolve as ng
    from netgen.occ import OCCGeometry, Pnt, Sphere

    import radia
    from radia.vim._hdiv_material_operator import _HDivConeEnergy

    mesh = ng.Mesh(OCCGeometry(Sphere(Pnt(0, 0, 0), 1)).GenerateMesh(maxh=1.6, curvaturesafety=1.0))
    h = np.array([0., .5, 1., 2., 3., 10., 40.])
    table = np.column_stack((h, radia.MU0 * (h + np.minimum(1.5 * h, 3.))))
    with ng.TaskManager():
        space = ng.HDiv(mesh, order=1)
        energy = _HDivConeEnergy(space, table)
        field = ng.GridFunction(space)
        field.Set(ng.CF((0., 0., 1.)))
        unit = field.vec.FV().NumPy().copy()
        energy.sample(unit)
        np.testing.assert_allclose(energy.sites, np.broadcast_to((0., 0., 1.), energy.sites.shape), atol=1e-11)
        base = unit * 2.75
        multiplier = np.broadcast_to((0., 0., 50.), energy.sites.shape)
        stage = energy._stage(base, [None, multiplier], 100., 0.)
        change = energy._change(unit)
        _, gradient = energy.evaluate(base, stage)
        np.testing.assert_allclose(stage[1].field[:, 2], 25., rtol=1e-9)
        energy.Assemble()
        direction = energy.mat.CreateRowVector()
        response = energy.mat.CreateColVector()
        direction.FV().NumPy()[:] = unit
        energy.mat.Mult(direction, response)
        delta = 1e-5
        ep, fp = energy.evaluate(base + delta * unit, stage, change, delta)
        em, fm = energy.evaluate(base - delta * unit, stage, change, -delta)
        np.testing.assert_allclose((ep - em)/(2 * delta), gradient @ unit, rtol=2e-6)
        np.testing.assert_allclose((fp - fm)/(2 * delta), response.FV().NumPy(), rtol=5e-6, atol=1e-9)
        result = radia.Solve(mesh, order=1, bh_table=table, H_ext=ng.CF((0., 0., 33.)))
        energy.sample(result["gfM"].vec.FV().NumPy())
        actual = np.linalg.norm(energy.sites, axis=1).max()
        assert actual <= 3. + 4 * np.finfo(float).eps, (actual, 3.)
        assert 2.999 < result["M_avg"][2] <= 3., (result["M_avg"][2], 3.)


def test_prepared_hdiv_reduced_newton_and_ecsw():
    """Guards: Galerkin projection, consistent ECSW derivatives and Newton failures.

    Assumes: an affine tetrahedral HDiv mesh with an unconstrained nonlinear law.
    """
    import radia

    from radia.vim._solve import hdiv_demag_solve

    mesh = MakeStructured3DMesh(hexes=False, nx=1, ny=1, nz=1)
    fes = ng.HDiv(mesh, order=1)
    h = np.array([0., 10., 100., 1000., 10000.])
    table = np.column_stack((h, radia.MU0 * (h + 1e3 * h / (h + 300.))))
    elements = [el.nr for el in mesh.Elements(ng.VOL)]
    identity = np.eye(fes.ndof)
    basis = np.linalg.qr(np.random.default_rng(4).normal(size=(fes.ndof, 3)))[0]
    coords = np.array([40., -20., 10.])
    with ng.TaskManager():
        owner = radia.vim.PrepareHDivMaterialOperator(fes, table, Backend="cpu", GramEps=1e-10)
        applied = ng.CF((10., 0., 0.))
        load = owner.AssembleLoad(applied)
        full = owner.PrepareReducedAssembly(identity, Elements=elements, Weights=np.ones(len(elements)))
        reduced = owner.PrepareReducedAssembly(basis)
        result = hdiv_demag_solve(mesh, bh_table=table, H_ext=applied)
        expected = result["gfM"].vec.FV().NumPy()
        actual = full.Solve(full.ProjectLoad(load))
        residual = full.Evaluate(actual, ReducedLoad=load)[1]
        assert np.linalg.norm(residual) <= 1e-6 * np.linalg.norm(load)
        load_norm = np.linalg.norm(load)
        reference_residual = full.Evaluate(expected, ReducedLoad=load)[1]
        relative_state_error = np.linalg.norm(actual - expected) / np.linalg.norm(expected)
        print("Full and reduced relative residuals:",
              np.linalg.norm(reference_residual) / load_norm, np.linalg.norm(residual) / load_norm)
        print("Relative state difference:", relative_state_error)
        assert np.linalg.norm(reference_residual) <= 1e-6 * load_norm
        assert relative_state_error <= 1e-6

        _, residual, tangent = full.Evaluate(basis @ coords, ReducedLoad=load)
        _, projected_residual, projected_tangent = reduced.Evaluate(
            coords, ReducedLoad=reduced.ProjectLoad(load))
        matrix, _ = owner.ProjectDemagnetization(basis)
        reference = basis.T @ np.column_stack([owner.ApplyDemagnetization(v) for v in basis.T])
        print("Gram, residual, tangent maximum absolute defects:",
              np.max(np.abs(matrix - reference)),
              np.max(np.abs(projected_residual - basis.T @ residual)),
              np.max(np.abs(projected_tangent - basis.T @ tangent @ basis)))
        np.testing.assert_allclose(matrix, reference, atol=1e-13, rtol=1e-13)
        np.testing.assert_allclose(projected_residual, basis.T @ residual, atol=1e-13, rtol=1e-13)
        np.testing.assert_allclose(projected_tangent, basis.T @ tangent @ basis, atol=1e-13, rtol=1e-13)

        energies, rows = reduced.EvaluateMaterialByElement(coords, elements)
        full_state = np.sin(np.arange(fes.ndof))
        full_energies, full_rows = full.EvaluateMaterialByElement(full_state, elements)
        snapshot_energy, snapshot_rows = reduced.ProjectMaterialByElement(full_state, elements)
        np.testing.assert_allclose(snapshot_energy, full_energies, atol=1e-13, rtol=1e-13)
        np.testing.assert_allclose(snapshot_rows, full_rows @ basis, atol=1e-13, rtol=1e-13)
        energy, force, _ = reduced.EvaluateMaterial(coords)
        np.testing.assert_allclose(energies.sum(), energy, rtol=1e-13)
        np.testing.assert_allclose(rows.sum(axis=0), force, atol=1e-13, rtol=1e-13)
        single = owner.PrepareReducedAssembly(basis, Elements=elements[:1], Weights=np.ones(1))
        weighted = owner.PrepareReducedAssembly(basis, Elements=elements[:1], Weights=np.array([2.5]))
        for actual_part, expected_part in zip(weighted.EvaluateMaterial(coords),
                                             single.EvaluateMaterial(coords), strict=True):
            np.testing.assert_allclose(actual_part, 2.5 * expected_part, atol=1e-13, rtol=1e-13)

        with pytest.raises(ValueError, match="nonnegative"):
            owner.PrepareReducedAssembly(basis, Elements=elements[:1], Weights=np.array([-1.]))
        with pytest.raises(ValueError, match="basis"):
            owner.PrepareReducedAssembly(basis[:-1])
        with pytest.raises(RuntimeError, match="iteration limit"):
            full.Solve(load, MaxIterations=0)
        singular = owner.PrepareReducedAssembly(np.zeros_like(basis))
        with pytest.raises(RuntimeError, match="positive definite"):
            singular.Solve(np.zeros(basis.shape[1]))
