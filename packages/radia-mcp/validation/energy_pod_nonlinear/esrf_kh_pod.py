"""Run the Example 6 HDiv-MMM snapshot and reduced Newton comparison."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
from time import perf_counter

import ngsolve as ng
import numpy as np
import radia
from netgen.occ import OCCGeometry
from radia.esrf_examples import BuildESRFCoils, BuildESRFCubitHDivIron, GetESRFBHTable
from radia.vim import _nonlinear
from radia.vim._solve import hdiv_demag_solve
from scipy.linalg import solve_triangular

DRIVES = (*np.geomspace(0.5, 32, 9), 48.0)
TRAIN = (0, 2, 4, 6, 8)
HOLDOUT = (3, 5, 7)
STAGES = ("mesh", "reference", "train", "basis", "online", "report")
MU0 = 4e-7 * np.pi


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write_json(path, data):
    temporary = path.with_suffix(".tmp")
    temporary.write_text(json.dumps(data, allow_nan=False, indent=2) + "\n",
                         encoding="utf-8", newline="\n")
    temporary.replace(path)


def checkpoint(path, produce):
    if not path.exists():
        start = perf_counter()
        arrays = produce()
        with path.with_suffix(".tmp").open("wb") as handle:
            np.savez(handle, **arrays, seconds=perf_counter() - start)
        path.with_suffix(".tmp").replace(path)
        print(path.stem, "checkpointed", flush=True)
    with np.load(path) as archive:
        return dict(archive)


def multiply(matrix, coefficients):
    source = matrix.CreateRowVector()
    target = matrix.CreateColVector()
    source.FV().NumPy()[:] = coefficients
    matrix.Mult(source, target)
    return target.FV().NumPy().copy()


class ForwardLaw:
    """Invert the monotone production H(M) interpolant, including its tail."""

    def __init__(self, table):
        (self.inverse, _, self.derivative, _, self.barrier, self.cap,
         self.hcap, _) = _nonlinear._bh_inverse_data(*table.T)
        self.knots = np.r_[self.inverse.x[self.inverse.x < self.cap], self.cap]
        self.fields = self.inverse(self.knots)
        self.nu = float(self.derivative(0.0))
        cubic, quadratic, linear, _ = self.inverse.c
        widths = np.minimum(np.diff(self.inverse.x), np.maximum(0, self.cap-self.inverse.x[:-1]))
        turn = np.divide(-quadratic, 3*cubic, out=np.zeros_like(cubic), where=cubic != 0)
        turn = np.clip(turn, 0, widths)
        slopes = np.asarray([linear, linear + widths*(2*quadratic + 3*cubic*widths),
                             linear + turn*(2*quadratic + 3*cubic*turn)])[:, widths > 0]
        minimum = min(slopes.min(), self.barrier)
        maximum = max(slopes.max(), self.barrier)
        if minimum <= 0 or np.any(np.diff(self.fields) <= 0):
            raise ValueError("Expected a strictly monotone material law")
        self.polarization = (1/minimum + 1/maximum)/2

    def susceptibility(self, field):
        result = self.cap + (field - self.hcap)/self.barrier
        inside = field < self.hcap
        target = field[inside]
        interval = np.searchsorted(self.fields, target, side="right") - 1
        lo, hi = self.knots[interval].copy(), self.knots[interval + 1].copy()
        estimate = np.interp(target, self.fields, self.knots)
        for _ in range(48):
            error = self.inverse(estimate) - target
            active = np.abs(error) > 1e-11*np.maximum(1, target)
            if not np.any(active):
                break
            lo = np.where(active & (error < 0), estimate, lo)
            hi = np.where(active & (error > 0), estimate, hi)
            candidate = estimate - error/self.derivative(estimate)
            estimate = np.where(active, np.where((lo < candidate) & (candidate < hi),
                                                candidate, (lo+hi)/2), estimate)
        else:
            raise RuntimeError("Material law inversion failed")
        result[inside] = estimate
        return np.divide(result, field, out=np.full_like(field, 1/self.nu), where=field > 0)


def energy_basis(linear, samples, metric):
    q = linear / np.sqrt(linear @ metric(linear))
    if samples.size == 0:
        return q[:, None]
    kq = metric(q)
    for _ in range(2):
        samples = samples - np.outer(q, kq @ samples)
    weighted = np.column_stack([metric(x) for x in samples.T])
    norms = np.sqrt(np.maximum(0, np.sum(samples*weighted, axis=0)))
    keep = norms > max(1e-15, norms.max()*1e-13)
    if not np.any(keep):
        return q[:, None]
    samples, weighted = samples[:, keep]/norms[keep], weighted[:, keep]/norms[keep]
    gram = samples.T @ weighted
    values, vectors = np.linalg.eigh((gram + gram.T)/2)
    keep = values > 1e-14*values[-1]
    basis = samples @ (vectors[:, keep][:, ::-1]/np.sqrt(values[keep][::-1]))
    for _ in range(2):
        basis -= np.outer(q, kq @ basis)
    gram = basis.T @ np.column_stack([metric(x) for x in basis.T])
    lower = np.linalg.cholesky((gram + gram.T)/2)
    basis = np.column_stack([q, solve_triangular(lower, basis.T, lower=True).T])
    error = basis.T @ np.column_stack([metric(x) for x in basis.T]) - np.eye(basis.shape[1])
    if np.linalg.norm(error) > 1e-6:
        raise RuntimeError("Energy POD lost orthonormality")
    return basis


class Experiment:
    def __init__(self, mesh, directory):
        self.directory = directory
        self.table = np.asarray(GetESRFBHTable(6))
        self.law = ForwardLaw(self.table)
        coils = BuildESRFCoils(6)
        self.currents = [coil.current for coil in coils]
        source = radia.Compound([segment for coil in coils for segment in coil.ToRadia()])
        self.points = np.array([(x, y, z) for x in (-0.02, 0, 0.02)
                                for y in (-0.008, 0, 0.008) for z in (-0.008, 0.008)])
        self.applied = MU0 * np.asarray(radia.Field(source, "h", self.points))
        self.mesh = mesh
        start = perf_counter()

        # Assemble the expensive coil load once. Passing its HDiv Riesz
        # representative to the production solver preserves the weak load.
        space = ng.HDiv(mesh, order=1)
        u, v = space.TnT()
        mass = ng.BilinearForm(space, symmetric=True)
        mass += u*v*ng.dx
        mass.Assemble()
        rhs = ng.LinearForm(space)
        rhs += radia.FieldCoefficient(source, "h") * v * ng.dx
        rhs.Assemble()
        self.rhs = rhs.vec.FV().NumPy().copy()
        self.source = ng.GridFunction(space)
        self.source.vec.data = mass.mat.Inverse(space.FreeDofs(), inverse="sparsecholesky") * rhs.vec
        relative = np.linalg.norm(multiply(mass.mat, self.source.vec.FV().NumPy())-self.rhs)
        if relative > 1e-10*np.linalg.norm(self.rhs):
            raise RuntimeError("Projected coil source changed the weak load")

        result = hdiv_demag_solve(self.mesh, mu_r=1 + 1/self.law.nu, H_ext=self.source, tol=1e-9,
                                   preconditioner="mass-riesz")
        self.linear = result["gfM"].vec.FV().NumPy().copy()
        cache = result._operator_cache
        self.nonlinear_cache = None
        self.space, self.gram = cache["fes"], cache["charge_gram"]
        self.q = _nonlinear._EnergyMaterialQuadrature(self.space, self.table)
        self.mass = mass
        u, v = self.space.TnT()
        self._set_gram(self.gram)
        self.setup_seconds = perf_counter()-start
        self.load = ng.LinearForm(self.space)
        self.load += self.q.field*v*self.q.measure
        self.polar = ng.GridFunction(self.q.vector_space)
        self.polar_load = ng.LinearForm(self.space)
        self.polar_load += self.polar*v*self.q.measure
        self.secant = ng.BilinearForm(self.space)
        self.secant += self.q.bilinear_integrator(self.q.secant*u*v)
        self.tangent = ng.BilinearForm(self.space)
        self.tangent += self.q.bilinear_integrator((self.q.tangent*u)*v)

    def _set_gram(self, gram):
        self.gram = gram
        weights = np.eye(self.points.size).reshape(self.points.size, len(self.points), 3)
        self.field_rows = MU0*np.asarray(
            gram.configured_field_functional_rows(self.points, weights))

    def demag(self, vector):
        return np.asarray(self.gram.apply_configured_demag(np.ascontiguousarray(vector), True))

    def metric(self, vector):
        return self.demag(vector) + self.law.nu*multiply(self.mass.mat, vector)

    def reaction(self, vector):
        return (self.field_rows @ vector).reshape(self.applied.shape)

    def reference(self, drive):
        solution = hdiv_demag_solve(self.mesh, bh_table=self.table, H_ext=float(drive)*self.source,
                                    preconditioner="mass-riesz", _operator_cache=self.nonlinear_cache)
        if self.nonlinear_cache is None:
            # Radia builds separate linear and nonlinear charge quadrature.
            # Keep the nonlinear reference and reduced model on the same Gram.
            self.nonlinear_cache = solution._operator_cache
            self._set_gram(self.nonlinear_cache["charge_gram"])
        vector = solution["gfM"].vec.FV().NumPy().copy()
        rhs = drive*self.rhs
        self.q.update(vector)
        self.load.Assemble()
        residual = np.linalg.norm(self.demag(vector) + self.load.vec.FV().NumPy() - rhs)
        residual /= np.linalg.norm(rhs)
        if not np.isfinite(residual) or residual > 1e-6:
            raise RuntimeError(f"Full reference residual at drive {drive}: {residual}")
        return dict(m=vector, residual=residual, reaction=self.reaction(vector))

    def samples(self):
        return self.q.samples.vec.FV().NumPy().reshape(3, self.q.npoints).T

    def step(self, variant, vector, state, rhs):
        self.q.update(vector)
        if variant == "kH6":
            field = np.linalg.norm(self.samples(), axis=1)/state
            state = self.law.susceptibility(field)
            if not np.all(np.isfinite(state) & (state > 0)):
                raise RuntimeError("Nonpositive or nonfinite secant susceptibility")
            self.q.secant.vec.FV().NumPy()[:] = 1/state
            self.secant.Assemble()
            matrix, nu, load = self.secant.mat, 1.0, rhs
        else:
            chi = self.law.polarization
            field = (self.samples() - state)/chi
            state = (self.law.susceptibility(np.linalg.norm(field, axis=1))-chi)[:, None]*field
            self.polar.vec.FV().NumPy()[:] = state.T.ravel()
            self.polar_load.Assemble()
            matrix, nu = self.mass.mat, 1/chi
            load = rhs + nu*self.polar_load.vec.FV().NumPy()
        self.gram.configure_mass_matrix_ngsolve(matrix)
        self.gram.configure_geometry_mass_matrix_ngsolve(matrix)
        solution = self.gram.solve_configured_linear_material_mass_riesz(
            nu, np.ascontiguousarray(load), 1e-9, 10000, True, np.ascontiguousarray(vector))
        trial = np.asarray(solution["m"])
        error = self.demag(trial) + nu*multiply(matrix, trial) - load
        relative = np.linalg.norm(error)/np.linalg.norm(load)
        if not np.isfinite(relative) or relative > 1e-6:
            raise RuntimeError(f"{variant} true linear residual: {relative}")
        return dict(m=trial, state=state, residual=relative)

    def train(self, index, variant):
        rhs = DRIVES[index]*self.rhs
        vector = DRIVES[index]*self.linear
        state = np.full(self.q.npoints, 1/self.law.nu)
        if variant == "h6":
            self.q.update(vector)
            # The first polarization load uses H = nu0 M.
            state = (1-self.law.polarization*self.law.nu)*self.samples()
        increments, residuals, timing = [], [], []
        for step in range(1, 7):
            data = checkpoint(self.directory/f"{variant}-{index}-{step}.npz",
                              lambda: self.step(variant, vector, state, rhs))
            increments.append(data["m"]-vector)
            residuals.append(float(data["residual"]))
            timing.append(float(data["seconds"]))
            vector, state = data["m"], data["state"]
        return np.column_stack(increments), residuals, timing

    def reduced_quadrature(self, basis):
        samples = []
        for column in basis.T:
            self.q.m_field.vec.FV().NumPy()[:] = column
            self.q.samples.Interpolate(self.q.m_field)
            samples.append(self.samples().copy())
        sampled = np.stack(samples, axis=-1)
        test = np.arange(1, basis.shape[1]+1, dtype=float)
        test /= np.linalg.norm(basis @ test)
        self.q.update(basis @ test)
        self.load.Assemble()
        self.tangent.Assemble()
        tangent = np.column_stack([multiply(self.tangent.mat, x) for x in basis.T])
        weighted = self.q.weights[:, None]
        direct = sampled.reshape(-1, basis.shape[1])
        weak = direct.T @ (weighted*self.q.secant.vec.FV().NumPy()[:, None] *
                            (sampled @ test)).ravel()
        exact = basis.T @ self.load.vec.FV().NumPy()
        np.testing.assert_allclose(weak, exact, rtol=1e-7,
                                   atol=1e-10*np.linalg.norm(exact))
        material_tensor = self.q.tensor_samples.vec.FV().NumPy().reshape(3, 3, -1)
        product = np.einsum("ijp,pjr->pir", material_tensor, sampled, optimize=True)
        projected = direct.T @ (weighted[..., None]*product).reshape(direct.shape)
        exact_tangent = basis.T @ tangent
        np.testing.assert_allclose(projected, exact_tangent, rtol=1e-7,
                                   atol=1e-10*np.linalg.norm(exact_tangent))
        return sampled

    def reduced(self, basis_samples, demag, reduced_rhs, start):
        norm = np.linalg.norm(reduced_rhs)
        coefficients = start.copy()
        law = self.q.laws[0]
        weights = self.q.weights
        flat_basis = np.ascontiguousarray(basis_samples).reshape(-1, len(start))

        def evaluate(coords):
            magnetization = (flat_basis @ coords).reshape(-1, 3)
            magnitude = np.linalg.norm(magnetization, axis=1)
            material = law.evaluate(magnitude)
            secant, differential, coenergy = material[:, 1], material[:, 2], material[:, 3]
            residual = (demag @ coords +
                        flat_basis.T @ ((weights*secant)[:, None]*magnetization).ravel() -
                        reduced_rhs)
            energy = weights @ coenergy + 0.5*coords @ demag @ coords - coords @ reduced_rhs
            return energy, residual, (magnetization, magnitude, secant, differential)

        energy, residual, material = evaluate(coefficients)
        for iteration in range(61):
            error = np.linalg.norm(residual)/norm
            if np.isfinite(error) and error <= 1e-6:
                return coefficients, float(error), iteration
            if not np.isfinite(error) or iteration == 60:
                break
            magnetization, magnitude, secant, differential = material
            unit = np.divide(magnetization, magnitude[:, None], out=np.zeros_like(magnetization),
                             where=magnitude[:, None] > 0)
            direction = np.einsum("pi,pir->pr", unit, basis_samples)
            local = (secant[:, None, None]*basis_samples +
                     (differential-secant)[:, None, None]*unit[:, :, None]*direction[:, None, :])
            tangent = demag + flat_basis.T @ (weights[:, None, None]*local).reshape(flat_basis.shape)
            try:
                step = np.linalg.solve((tangent+tangent.T)/2, -residual)
            except np.linalg.LinAlgError:
                break
            slope = residual @ step
            for scale in 0.5**np.arange(25):
                trial = coefficients + scale*step
                trial_energy, trial_residual, trial_material = evaluate(trial)
                if (trial_energy <= energy + 1e-4*scale*slope or
                        np.linalg.norm(trial_residual) <= 1e-6*norm):
                    coefficients = trial
                    energy, residual, material = trial_energy, trial_residual, trial_material
                    break
            else:
                break
        return None, float(error) if np.isfinite(error) else None, iteration

    def online(self, basis, index, ref, prepared, weighted, weighted_linear):
        rhs = DRIVES[index]*self.rhs
        demag, field, sampled, weighted_basis = prepared
        magnitude = np.sqrt(ref["m"] @ weighted)
        projection = basis.T @ weighted
        initial = DRIVES[index]*(basis.T @ weighted_linear)
        reference_field = ref["reaction"] + DRIVES[index]*self.applied
        rows = []
        previous = None
        for rank in range(1, basis.shape[1]+1):
            start = perf_counter()
            vectors = basis[:, :rank]
            projected = ref["m"] - vectors @ projection[:rank]
            projected_dual = weighted - weighted_basis[:, :rank] @ projection[:rank]
            row = dict(rank=rank, projection_energy=float(np.sqrt(max(0, projected @
                       projected_dual))/magnitude))
            start_coordinates = initial[:rank] if previous is None else np.r_[previous, 0.0]
            x, residual, iters = self.reduced(sampled[..., :rank], demag[:rank, :rank],
                                              vectors.T @ rhs, start_coordinates)
            if x is None and previous is not None:
                x, residual, extra = self.reduced(sampled[..., :rank], demag[:rank, :rank],
                                                  vectors.T @ rhs, initial[:rank])
                iters += extra
            previous = x
            row.update(residual=residual, iterations=iters, converged=x is not None)
            if x is not None:
                difference = np.linalg.norm(field[..., :rank] @ x - ref["reaction"])
                delta = vectors @ x - ref["m"]
                delta_dual = weighted_basis[:, :rank] @ x - weighted
                row.update(total_field=float(difference/np.linalg.norm(reference_field)),
                           reaction_field=float(difference/np.linalg.norm(ref["reaction"])),
                           M_energy=float(np.sqrt(max(0, delta @ delta_dual))/magnitude))
            row["seconds"] = perf_counter()-start
            rows.append(row)
        return rows


def run(args):
    root = args.scratch
    root.mkdir(parents=True, exist_ok=True)
    mesh_path = root/"iron.vol"
    mesh_inputs = root/"mesh-inputs.json"
    mesh_settings = {"maxh": args.maxh, "ngsolve": ng.__version__}
    if mesh_inputs.exists():
        if json.loads(mesh_inputs.read_text(encoding="utf-8")) != mesh_settings:
            raise RuntimeError("Mesh inputs changed. Use a new scratch directory.")
    else:
        if mesh_path.exists():
            previous = json.loads((root/"inputs.json").read_text(encoding="utf-8"))
            if any(previous[key] != value for key, value in mesh_settings.items()):
                raise RuntimeError("Mesh inputs changed. Use a new scratch directory.")
        write_json(mesh_inputs, mesh_settings)
    if not mesh_path.exists():
        # Remove same-material internal interfaces before the HDiv solve.
        solids = list(BuildESRFCubitHDivIron(6).solids)
        cad = solids[0]
        for solid in solids[1:]:
            cad = cad + solid
        cad.name = "iron"
        for solid in cad.solids:
            solid.name = "iron"
        netmesh = OCCGeometry(cad).GenerateMesh(maxh=args.maxh)
        netmesh.Save(str(mesh_path.with_name("temporary.vol")))
        mesh_path.with_name("temporary.vol").replace(mesh_path)
    mesh = ng.Mesh(str(mesh_path))
    dofs = ng.HDiv(mesh, order=1).ndof
    print(f"Mesh: {mesh.ne} elements, {dofs} DOFs", flush=True)
    if dofs > 215000:
        raise RuntimeError("Mesh exceeds the Example 6 DOF budget")
    if args.stage == "mesh":
        return
    from radia import _radia_pybind

    run_id = dict(native_sha256=digest(Path(_radia_pybind.__file__)), mesh_sha256=digest(mesh_path), maxh=args.maxh, smoke=args.smoke,
                  radia=radia.__version__, ngsolve=ng.__version__,
                  radia_source_sha=args.radia_source_sha, threads=args.threads)
    manifest = root/"inputs.json"
    if manifest.exists() and json.loads(manifest.read_text(encoding="utf-8")) != run_id:
        raise RuntimeError("Checkpoint inputs changed")
    write_json(manifest, run_id)
    experiment = Experiment(mesh, root)
    print(f"Linear setup: {experiment.setup_seconds:.2f} s", flush=True)
    training = (0,) if args.smoke else TRAIN
    levels = (0,) if args.smoke else range(len(DRIVES))
    reference = {i: checkpoint(root/f"reference-{i}.npz",
                               lambda: experiment.reference(DRIVES[i])) for i in levels}
    if args.stage == "reference":
        return
    if experiment.nonlinear_cache is None:
        experiment.reference(DRIVES[0])
    costs = {"a": {"solves": 0, "seconds": 0}, "c": {
        "solves": len(training), "seconds": sum(float(reference[i]["seconds"]) for i in training)}}
    snapshots = {"a": np.empty((dofs, 0)), "c": np.column_stack([reference[i]["m"]
                                                              for i in training])}
    for family in ("kH6", "h6"):
        records = [experiment.train(i, family) for i in training]
        snapshots[family] = np.column_stack([record[0] for record in records])
        costs[family] = dict(solves=6*len(training), seconds=sum(sum(row[2]) for row in records),
                             linear_residuals=[row[1] for row in records])
    if args.stage == "train":
        return
    bases = {}
    for family, matrix in snapshots.items():
        data = checkpoint(root/f"basis-{family}.npz",
                          lambda: {"basis": energy_basis(experiment.linear, matrix, experiment.metric)})
        bases[family] = data["basis"]
        costs[family]["basis_seconds"] = float(data["seconds"])
    if args.stage == "basis":
        return
    pending = [(i, family) for i in levels for family in bases
               if not (root/f"online-{family}-{i}.json").exists()]
    prepared = {}
    for family in sorted({family for _, family in pending}):
        basis = bases[family]
        demag_columns = np.column_stack([experiment.demag(x) for x in basis.T])
        weighted_basis = demag_columns + experiment.law.nu*np.column_stack(
            [multiply(experiment.mass.mat, x) for x in basis.T])
        field = np.stack([experiment.reaction(x) for x in basis.T], axis=-1)
        prepared[family] = (basis.T @ demag_columns, field,
                            experiment.reduced_quadrature(basis), weighted_basis)
    if pending:
        # Native assembly and Gram applications stay on the main thread.
        # Workers use only the prepared quadrature and immutable NumPy arrays.
        weighted_refs = {i: experiment.metric(reference[i]["m"]) for i in {i for i, _ in pending}}
        weighted_linear = experiment.metric(experiment.linear)

        def solve_case(case):
            i, family = case
            path = root/f"online-{family}-{i}.json"
            ranks = experiment.online(bases[family], i, reference[i], prepared[family],
                                      weighted_refs[i], weighted_linear)
            write_json(path, ranks)
            print(path.stem, "checkpointed", flush=True)

        with ThreadPoolExecutor(max_workers=min(4, args.threads)) as pool:
            for _ in pool.map(solve_case, pending):
                pass

    rows = []
    for i in levels:
        for family in bases:
            path = root/f"online-{family}-{i}.json"
            ranks = json.loads(path.read_text(encoding="utf-8"))
            thresholds = {metric: {str(percent): next((r["rank"] for r in ranks
                if r.get(metric, np.inf) <= percent/100), None) for percent in (5, 2, 1)}
                for metric in ("total_field", "reaction_field", "M_energy")}
            rows.append(dict(level=i, family=family, thresholds=thresholds, ranks=ranks))
    if args.stage == "online":
        return
    data = dict(**run_id, elements=mesh.ne, dofs=dofs, nominal_currents_A=experiment.currents,
                observation_points_m=experiment.points.tolist(), drives=list(DRIVES),
                training=list(training), held_out=list(HOLDOUT), extrapolation=9,
                shared_linear_solve_seconds=experiment.setup_seconds, costs=costs,
                references={i: {key: float(reference[i][key]) for key in ("seconds", "residual")}
                            for i in levels}, rows=rows)
    write_json(args.output, data)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=STAGES)
    parser.add_argument("--scratch", type=Path, required=True)
    parser.add_argument("--maxh", type=float, required=True)
    parser.add_argument("--threads", type=int, default=1, choices=range(1, 9))
    parser.add_argument("--radia-source-sha")
    parser.add_argument("--smoke", action="store_true")
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    if args.output is None:
        args.output = (args.scratch/"smoke.json" if args.smoke else
                       Path(__file__).with_name("esrf_kh.json"))
    ng.SetNumThreads(args.threads)
    with ng.TaskManager():
        run(args)


if __name__ == "__main__":
    main()
