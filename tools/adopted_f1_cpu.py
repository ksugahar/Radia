"""Replay the adopted CPU F1 slab with the installed Radia wheel."""
import cmath
from concurrent.futures import ProcessPoolExecutor
import json
import math
import multiprocessing
from pathlib import Path
import runpy
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parents[1]
RECORD = ROOT / "validation_records/induction_heating/20261024_ams_linear_slab"
MU, SIGMA, DELTA, H0 = 4 * math.pi * 1e-7, 5e6, 1e-3, 1000.0
OMEGA = 2 / (MU * SIGMA * DELTA**2)
HALF, WIDTH, K = 2 * DELTA, DELTA / 4, (1 + 1j) / DELTA
Z_REFERENCE = K / SIGMA * cmath.tanh(K * HALF)
# Solver settings, not acceptance criteria. The smallest mesh reaches its
# rounding limit slightly above 1e-10.
HIGH_ORDER_TOLERANCE = {1: 1e-9, 2: 1e-10, 3: 1e-10}


def solve(m, p, settings, high_order=False):
    import numpy as np
    import ngsolve as ng
    from ngsolve.meshes import MakeStructured3DMesh
    from radia import ams as ams

    mesh = MakeStructured3DMesh(hexes=False, nx=16*m, ny=m, nz=m, secondorder=False,
                               mapping=lambda x, y, z: (4*DELTA*x-HALF, WIDTH*(y-.5), WIDTH*(z-.5)))
    space = ng.HCurl(mesh, order=p, nograds=(p == 1 and not high_order), complex=True, dirichlet=".*")
    u, v = space.TnT()
    form = ng.BilinearForm(space, symmetric=not high_order)
    form += (ng.InnerProduct(ng.curl(u), ng.curl(v))/MU
             + 1j*OMEGA*SIGMA*ng.InnerProduct(u, v))*ng.dx(bonus_intorder=2*p+2)
    if p > 1 and not high_order:
        pre = ng.Preconditioner(form, "bddc", coarsetype="radia_ams", coarseflags={"cycles": 4})
    with ng.TaskManager():
        form.Assemble()
    if p == 1 and not high_order:
        auxiliary_space = ng.HCurl(mesh, order=1, nograds=True, dirichlet=".*")
        ur, vr = auxiliary_space.TnT()
        auxiliary = ng.BilinearForm(auxiliary_space, symmetric=True)
        auxiliary += (ng.InnerProduct(ng.curl(ur), ng.curl(vr))/MU
                      + OMEGA*SIGMA*ng.InnerProduct(ur, vr))*ng.dx
        with ng.TaskManager():
            auxiliary.Assemble()
        grad, _ = auxiliary_space.CreateGradient()
        x, y, z = zip(*(tuple(vertex.point) for vertex in mesh.vertices))
        pre = ams.ComplexAMSPreconditioner(
            auxiliary.mat, grad, freedofs=auxiliary_space.FreeDofs(),
            coord_x=list(x), coord_y=list(y), coord_z=list(z), ndof_complex=space.ndof,
            cycle_type=1, print_level=0)
    ay = MU*H0*(ng.exp(K*ng.x)-ng.exp(-K*ng.x))/(2*K*cmath.cosh(K*HALF))
    hz = H0*(ng.exp(K*ng.x)+ng.exp(-K*ng.x))/(2*cmath.cosh(K*HALF))
    exact_a, exact_h = ng.CF((0, ay, 0)), ng.CF((0, 0, hz))
    field = ng.GridFunction(space)
    field.Set(exact_a, definedon=mesh.Boundaries(".*"))
    lift = field.vec.CreateVector()
    lift.data = field.vec
    rhs = field.vec.CreateVector()
    rhs.data = -form.mat*lift
    direct = ng.GridFunction(space)
    with ng.TaskManager():
        if high_order:
            solver = ams.HighOrderAMS(form, Tolerance=HIGH_ORDER_TOLERANCE[p])
            field.vec.data += solver.Solve(rhs)
            iterations = solver.Iterations
        else:
            solver = ams.GMRESSolver(form.mat, pre, freedofs=space.FreeDofs(), tol=settings["GMRES_tol"],
                                     maxiter=settings["maxiter"], restart=settings["restart"])
            field.vec.data += solver*rhs
            iterations = solver.iterations
        direct.vec.data = lift + form.mat.Inverse(space.FreeDofs(), inverse=settings["direct"])*rhs
    free = np.asarray(list(space.FreeDofs()), dtype=bool)
    if not np.array_equal(field.vec.FV().NumPy()[~free], lift.FV().NumPy()[~free]):
        raise ValueError("F1 Dirichlet lift changed")
    order = 2*p+12

    def residual(g):
        r = rhs.CreateVector()
        r.data = -form.mat*g.vec
        return float(np.linalg.norm(r.FV().NumPy()[free]) / np.linalg.norm(rhs.FV().NumPy()[free]))

    def norm(cf):
        return math.sqrt(ng.Integrate(ng.InnerProduct(cf, cf).real, mesh, order=order))

    def impedance(name, sign):
        region = mesh.Boundaries(name)
        e = ng.BoundaryFromVolumeCF(-1j*OMEGA*field[1])
        h = ng.BoundaryFromVolumeCF(ng.curl(field)[2]/MU)
        return (ng.Integrate(-sign*e, mesh, ng.BND, definedon=region, order=order)
                / ng.Integrate(h, mesh, ng.BND, definedon=region, order=order))

    h, j = ng.curl(field)/MU, -1j*OMEGA*SIGMA*field
    exact_j = -1j*OMEGA*SIGMA*exact_a
    power = norm(j)**2/(2*SIGMA)
    power_ref = WIDTH**2*H0**2*Z_REFERENCE.real
    h_error = norm(h-exact_h)/norm(exact_h)
    errors = {"H": h_error, "B": h_error, "J": norm(j-exact_j)/norm(exact_j),
              "Z_back": abs(impedance("back", -1)-Z_REFERENCE)/abs(Z_REFERENCE),
              "Z_front": abs(impedance("front", 1)-Z_REFERENCE)/abs(Z_REFERENCE),
              "power": abs(power-power_ref)/power_ref}
    longest = max(math.dist(tuple(mesh[a].point), tuple(mesh[b].point))
                  for element in mesh.Elements(ng.VOL)
                  for i, a in enumerate(element.vertices) for b in element.vertices[i+1:])
    a_parity = norm(field-direct)/norm(direct)
    h_parity = norm(ng.curl(field)-ng.curl(direct))/norm(ng.curl(direct))
    return {"m": m, "p": p, "hmax_over_a": longest/HALF, "errors": errors, "power_W": power,
            "iterations": iterations, "true_residual": residual(field),
            "direct_true_residual": residual(direct), "parity": {"A": a_parity, "H": h_parity, "J": a_parity}}


def solve_high_order(m, p, settings):
    import ngsolve as ng
    from threadpoolctl import threadpool_limits

    ng.SetNumThreads(1)
    with threadpool_limits(limits=1):
        return solve(m, p, settings, high_order=True)


def run(output_dir, high_order=False):
    import ngsolve as ng
    from threadpoolctl import threadpool_limits

    criterion = json.loads((RECORD / "criterion.json").read_text(encoding="utf-8"))
    con = criterion["convergence"]
    settings = criterion["solver_settings_not_acceptance_criteria"]
    levels = [(m, p) for m in con["m"] for p in con["p"]]
    if high_order:
        # The largest case takes about half of the time: start it first.
        with ProcessPoolExecutor(2, mp_context=multiprocessing.get_context("spawn")) as pool:
            jobs = {level: pool.submit(solve_high_order, *level, settings) for level in reversed(levels)}
            cases = [jobs[level].result() for level in levels]
    else:
        ng.SetNumThreads(1)
        with threadpool_limits(limits=1):
            cases = []
            for m, p in levels:
                cases.append(solve(m, p, settings))
                print(f"F1 m={m} p={p}: residual {cases[-1]['true_residual']:.3e}", flush=True)
    # Run the original adoption arithmetic on today's wheel measurements.
    audit = runpy.run_path(str(RECORD / "entry.py"))["check"]
    with TemporaryDirectory(dir=output_dir) as temp:
        root = Path(temp)
        audit.__globals__.update(ROOT=root, RESULT={"cases": cases})
        audit()
        gates = json.loads((root / "gates.json").read_text(encoding="utf-8"))
    return {"status": "passed" if gates["decision"] == "PASS" else "failed", "levels": cases, **gates}
