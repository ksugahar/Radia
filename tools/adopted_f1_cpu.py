"""Replay the adopted CPU F1 slab with the installed Radia wheel."""
import cmath
import json
import math
from pathlib import Path
import runpy
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parents[1]
RECORD = ROOT / "validation_records/induction_heating/20261024_ams_linear_slab"
MU, SIGMA, DELTA, H0 = 4 * math.pi * 1e-7, 5e6, 1e-3, 1000.0
OMEGA = 2 / (MU * SIGMA * DELTA**2)
HALF, WIDTH, K = 2 * DELTA, DELTA / 4, (1 + 1j) / DELTA
Z_REFERENCE = K / SIGMA * cmath.tanh(K * HALF)


def solve(m, p, settings):
    import numpy as np
    import ngsolve as ng
    from ngsolve.meshes import MakeStructured3DMesh
    from radia import sparsesolv_ngsolve as ssn

    mesh = MakeStructured3DMesh(hexes=False, nx=16*m, ny=m, nz=m, secondorder=False,
                               mapping=lambda x, y, z: (4*DELTA*x-HALF, WIDTH*(y-.5), WIDTH*(z-.5)))
    space = ng.HCurl(mesh, order=p, nograds=(p == 1), complex=True, dirichlet=".*")
    u, v = space.TnT()
    form = ng.BilinearForm(space, symmetric=True)
    form += (ng.InnerProduct(ng.curl(u), ng.curl(v))/MU
             + 1j*OMEGA*SIGMA*ng.InnerProduct(u, v))*ng.dx(bonus_intorder=2*p+2)
    if p > 1:
        pre = ng.Preconditioner(form, "bddc", coarsetype="sparsesolv_ams", coarseflags={"cycles": 4})
    with ng.TaskManager():
        form.Assemble()
    if p == 1:
        auxiliary_space = ng.HCurl(mesh, order=1, nograds=True, dirichlet=".*")
        ur, vr = auxiliary_space.TnT()
        auxiliary = ng.BilinearForm(auxiliary_space, symmetric=True)
        auxiliary += (ng.InnerProduct(ng.curl(ur), ng.curl(vr))/MU
                      + OMEGA*SIGMA*ng.InnerProduct(ur, vr))*ng.dx
        with ng.TaskManager():
            auxiliary.Assemble()
        grad, _ = auxiliary_space.CreateGradient()
        x, y, z = zip(*(tuple(vertex.point) for vertex in mesh.vertices))
        pre = ssn.ComplexHypreBasedAMSPreconditioner(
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
    solver = ssn.GMRESSolver(form.mat, pre, freedofs=space.FreeDofs(),
                             tol=settings["GMRES_tol"], maxiter=settings["maxiter"], restart=settings["restart"])
    direct = ng.GridFunction(space)
    with ng.TaskManager():
        field.vec.data += solver*rhs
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
            "iterations": solver.iterations, "true_residual": residual(field),
            "direct_true_residual": residual(direct), "parity": {"A": a_parity, "H": h_parity, "J": a_parity}}


def run(output_dir):
    import ngsolve as ng
    from threadpoolctl import threadpool_limits

    criterion = json.loads((RECORD / "criterion.json").read_text(encoding="utf-8"))
    con = criterion["convergence"]
    ng.SetNumThreads(1)
    with threadpool_limits(limits=1):
        cases = []
        for m in con["m"]:
            for p in con["p"]:
                cases.append(solve(m, p, criterion["solver_settings_not_acceptance_criteria"]))
                print(f"F1 m={m} p={p}: residual {cases[-1]['true_residual']:.3e}", flush=True)
    # Run the original adoption arithmetic on today's wheel measurements.
    audit = runpy.run_path(str(RECORD / "entry.py"))["check"]
    with TemporaryDirectory(dir=output_dir) as temp:
        root = Path(temp)
        audit.__globals__.update(ROOT=root, RESULT={"cases": cases})
        audit()
        gates = json.loads((root / "gates.json").read_text(encoding="utf-8"))
    return {"status": "passed" if gates["decision"] == "PASS" else "failed", "levels": cases, **gates}
