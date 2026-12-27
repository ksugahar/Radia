"""Validate the unsampled residual bound on the Example 6 HDiv model."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
from time import perf_counter

import ngsolve as ng
import numpy as np
import radia
from scipy.linalg import solve_triangular
from scipy.optimize import nnls
from scipy.spatial.distance import cdist
from scipy.sparse.linalg import LinearOperator, cg
from scipy.stats import qmc

from esrf_kh_pod import (
    BuildESRFCoils, GetESRFBHTable, _nonlinear, checkpoint, digest,
    energy_basis, write_json,
)
from greedy_bound import ResidualBound, monotonicity_constant
from radia.vim import PrepareHDivMaterialOperator


def scale_parameters(unit):
    return np.column_stack((0.5 * 64 ** unit[:, 0], 0.8 + 0.4 * unit[:, 1]))


def parameters(count, seed):
    return scale_parameters(qmc.LatinHypercube(d=2, seed=seed).random(count))


def vertices(space):
    corners = np.vstack((np.eye(3), np.zeros(3)))
    indices, maps = [], []
    for cell in space.mesh.Elements(ng.VOL):
        indices.append(space.GetDofNrs(cell))
        fe = space.GetFE(cell)
        jacobian = np.asarray(space.mesh.GetTrafo(cell)(0.25, 0.25, 0.25).jacobi)
        reference = np.array([np.asarray(fe.CalcShape(*corner)) for corner in corners])
        maps.append((reference @ jacobian.T) / np.linalg.det(jacobian))
    indices, maps = np.asarray(indices), np.asarray(maps)
    if np.any(indices < 0):
        raise ValueError("Expected unconstrained tetrahedral HDiv coefficients")
    return lambda state: np.einsum("evdc,ed->evc", maps, state[indices]).reshape(-1, 3)


def mass_solver(space):
    trial, test = space.TnT()
    mass = ng.BilinearForm(space, symmetric=True)
    mass += trial * test * ng.dx
    mass.Assemble()
    return sparse_cholesky_solver(space, mass)


def sparse_cholesky_solver(space, form):
    matrix = form.mat
    inverse = matrix.Inverse(space.FreeDofs(), inverse="sparsecholesky")

    def solve(load):
        rhs = matrix.CreateColVector()
        result = matrix.CreateRowVector()
        rhs.FV().NumPy()[:] = load
        result.data = inverse * rhs
        matrix.Mult(result, rhs)
        defect = rhs.FV().NumPy() - load
        error = np.linalg.norm(defect)
        if not np.isfinite(error) or error > 1e-6 * np.linalg.norm(load):
            raise RuntimeError("Sparse Cholesky solve failed the true residual check")
        return result.FV().NumPy().copy()

    return solve


def bayesian_scores(candidates, selected, coordinates):
    """Port BayPOD's fitted GP variance to the two normalized parameters."""
    points = np.column_stack((np.log(candidates[:, 0] / 0.5) / np.log(64),
                              (candidates[:, 1] - 0.8) / 0.4))
    observed = points[selected]
    distances = cdist(observed, observed, metric="sqeuclidean")
    cross_distances = cdist(observed, points, metric="sqeuclidean")
    factors = []
    for length in 2.0 ** np.arange(-6, 2):
        covariance = np.exp(-distances / (2 * length**2))
        covariance.flat[::len(selected) + 1] += 1e-7
        root = np.linalg.cholesky(covariance)
        cross = np.exp(-cross_distances / (2 * length**2))
        cross_whitened = solve_triangular(root, cross, lower=True)
        if np.linalg.norm(root @ cross_whitened - cross) > 1e-6 * np.linalg.norm(cross):
            raise RuntimeError("GP cross-covariance triangular solve failed its residual check")
        factors.append((root, np.maximum(0.0, 1 - np.sum(cross_whitened**2, axis=0))))

    score = np.zeros(len(candidates))
    for coordinate in coordinates:
        centered = coordinate - coordinate.mean()
        if not np.any(centered):
            continue
        best = np.inf
        for root, variance in factors:
            whitened = solve_triangular(root, centered, lower=True)
            if np.linalg.norm(root @ whitened - centered) > 1e-6 * np.linalg.norm(centered):
                raise RuntimeError("GP observation triangular solve failed its residual check")
            amplitude = whitened @ whitened / len(selected)
            likelihood = len(selected) * np.log(amplitude) + 2 * np.log(root.diagonal()).sum()
            if likelihood < best:
                best, posterior = likelihood, amplitude * variance
        score += posterior
    return score


def tangent_snapshots(operator, bound, state, rhs, derivatives):
    """Differentiate the full stationarity equation at an interior solution."""
    sampled = operator.SampleMagnetization(state)
    field, secant, differential, _ = operator.EvaluateMaterial(sampled)
    residual = operator.ApplyDemagnetization(state) + operator.AssembleRuleLoad(field) - rhs
    if (np.linalg.norm(residual) > 1e-6 * np.linalg.norm(rhs)
            or np.linalg.norm(bound.vertex_values(state), axis=1).max() >= (1 - 1e-6) * bound.cap):
        raise RuntimeError("Tangent snapshots require sensitivity of the active saturation constraints")
    magnitude = np.linalg.norm(sampled, axis=1)
    direction = np.divide(sampled, magnitude[:, None], out=np.zeros_like(sampled),
                          where=magnitude[:, None] > 0)

    def apply(vector):
        perturbation = operator.SampleMagnetization(vector)
        radial = np.einsum("ij,ij->i", direction, perturbation)
        material = (secant[:, None] * perturbation +
                    ((differential - secant) * radial)[:, None] * direction)
        return operator.ApplyDemagnetization(vector) + operator.AssembleRuleLoad(material)

    space = operator.Space
    quadrature = operator._quadrature
    quadrature.update(state)
    trial, test = space.TnT()
    material_form = ng.BilinearForm(space, symmetric=True)
    material_form += quadrature.bilinear_integrator((quadrature.tangent * trial) * test)
    material_form.Assemble()
    matrix = material_form.mat
    source = matrix.CreateRowVector()
    target = matrix.CreateColVector()

    def assembled_apply(vector):
        source.FV().NumPy()[:] = vector
        matrix.Mult(source, target)
        return operator.ApplyDemagnetization(vector) + target.FV().NumPy()

    jacobian = LinearOperator(bound.metric.shape, matvec=assembled_apply, dtype=float)
    preconditioner = LinearOperator(bound.metric.shape,
                                    matvec=sparse_cholesky_solver(space, material_form), dtype=float)
    result = []
    for derivative in derivatives:
        tangent, status = cg(jacobian, derivative, M=preconditioner,
                             rtol=1e-8, maxiter=10000)
        error = np.linalg.norm(apply(tangent) - derivative)
        if status or not np.isfinite(error) or error > 1e-6 * np.linalg.norm(derivative):
            raise RuntimeError("Sensitivity solve failed the true residual check")
        result.append(tangent)
    return result


def greedy_candidate(candidates, selected, solve, basis, load, bound, sweep_path, check_time,
                     workers=1):
    """Screen candidates with the mass upper bound before the Riesz solves."""
    start = perf_counter()
    elapsed = 0.0
    screen = np.full(len(candidates), np.nan)
    lower = np.full(len(candidates), -np.inf)
    upper = lower.copy()
    coordinates = np.full((len(candidates), basis.shape[1]), np.nan)
    basis_sha256 = hashlib.sha256(np.ascontiguousarray(basis)).hexdigest()
    warm_start = True
    normalized = np.column_stack((np.log(candidates[:, 0] / 0.5) / np.log(64),
                                  (candidates[:, 1] - 0.8) / 0.4))
    distances = cdist(normalized, normalized, metric="sqeuclidean")
    if sweep_path.exists():
        with np.load(sweep_path) as saved:
            screen, lower, upper = (saved[key] for key in ("screen", "lower", "upper"))
            elapsed = float(saved["seconds"])
            if "basis_sha256" in saved and str(saved["basis_sha256"]) == basis_sha256:
                coordinates = saved["coordinates"]
                warm_start = bool(saved["warm_start"])
            else:
                warm_start = False

    def save():
        with sweep_path.with_suffix(".tmp").open("wb") as handle:
            np.savez(handle, screen=screen, lower=lower, upper=upper, coordinates=coordinates,
                     warm_start=warm_start, basis_sha256=basis_sha256,
                     seconds=elapsed + perf_counter() - start)
        sweep_path.with_suffix(".tmp").replace(sweep_path)

    def solve_at(index):
        if np.isfinite(coordinates[index, 0]):
            return coordinates[index]
        known = np.flatnonzero(np.isfinite(coordinates[:, 0]) & warm_start)
        nearest = known[np.argmin(distances[index, known])] if known.size else None
        initial = coordinates[nearest] if nearest is not None else None
        return solve(candidates[index], initial)

    def residual_at(index):
        coordinates[index] = solve_at(index)
        return bound.residual(basis @ coordinates[index], load(candidates[index]))

    pending = [i for i in range(len(candidates)) if i not in selected and not np.isfinite(screen[i])]
    with ThreadPoolExecutor(max_workers=workers) as pool:
        for start_index in range(0, len(pending), workers):
            check_time()
            batch = pending[start_index:start_index + workers]
            # Reduced assemblies own immutable sampled rules. Full assembly
            # uses mutable NGSolve workspaces and runs after the batch joins.
            coordinates[batch] = list(pool.map(solve_at, batch))
            for i in batch:
                residual, correction = residual_at(i)
                screen[i] = correction + bound.mass_dual_upper(residual) / bound.alpha
            save()

    for i in np.argsort(-np.nan_to_num(screen, nan=-np.inf), kind="stable"):
        if not np.isfinite(screen[i]) or screen[i] < lower.max():
            break
        if np.isfinite(upper[i]):
            continue
        check_time()
        lower[i], upper[i] = bound.riesz_interval(*residual_at(i))
        upper[i] = min(upper[i], screen[i])
        save()
    return int(np.argmax(upper)), elapsed + perf_counter() - start, int(np.isfinite(upper).sum())


def calibrate_predictor(assembly, solve, candidates, element_count, rank):
    """Fit a positive element rule for warm starts of the unsampled solver."""
    normalized = np.column_stack((np.log(candidates[:, 0] / 0.5) / np.log(64),
                                  (candidates[:, 1] - 0.8) / 0.4))
    anchors = np.array([(drive, ratio) for drive in (0.0, 0.5, 1.0)
                        for ratio in (0.0, 1.0)])
    indices = np.unique(np.argmin(cdist(anchors, normalized), axis=1))
    elements = np.arange(element_count)
    blocks = []
    for index in indices:
        _, rows = assembly.EvaluateMaterialByElement(solve(candidates[index]), elements)
        block = rows.T
        scale = np.linalg.norm(block.sum(axis=1))
        if not np.isfinite(scale) or scale == 0:
            raise RuntimeError("Invalid ECSW calibration load")
        blocks.append(block / scale)
    matrix = np.vstack(blocks)
    target = matrix.sum(axis=1)
    active = []
    residual = target.copy()
    for _ in range(min(160, 4 * rank, element_count)):
        scores = matrix.T @ residual
        scores[active] = -np.inf
        choice = int(np.argmax(scores))
        if scores[choice] <= 0:
            break
        active.append(choice)
        try:
            weights, _ = nnls(matrix[:, active], target)
        except RuntimeError:
            break
        residual = target - matrix[:, active] @ weights
        if np.linalg.norm(residual) <= 0.01 * np.linalg.norm(target):
            retained = weights > 0
            return dict(elements=np.asarray(active)[retained], weights=weights[retained])
    return dict(elements=np.empty(0, dtype=int), weights=np.empty(0))


def compare(args, operator, bound, load, linear, holdout, reference, sources, identity,
            check_stage_time):
    """Run the nested baseline and weak-greedy sequences at equal solve budgets."""
    candidates = scale_parameters(qmc.Sobol(d=2, seed=20261221).random_base2(8)[:200])
    baseline_points = parameters(25, 20261222)
    points = np.array([(x, y, z) for x in (-0.02, 0, 0.02)
                       for y in (-0.008, 0, 0.008) for z in (-0.008, 0.008)])
    inner_field, outer_field = [np.asarray(radia.Field(source, "h", points)) for source in sources]
    full_states = [reference(f"holdout-{i}", p) for i, p in enumerate(holdout)]
    field_cache = checkpoint(
        args.scratch / "m3-holdout-fields.npz",
        lambda: dict(fields=np.stack([operator.Field(state, points) for state in full_states])),
    )
    full_fields = field_cache["fields"]
    scales = []
    for index, ((drive, ratio), full, reaction) in enumerate(zip(holdout, full_states, full_fields)):
        applied = drive * (ratio * inner_field + outer_field)
        scale = (np.linalg.norm(applied + reaction), np.linalg.norm(reaction), bound.norm(full))
        if not np.isfinite(scale).all() or min(scale) <= 0:
            raise RuntimeError(f"Invalid error denominator at holdout {index}: {scale}")
        scales.append(scale)
    rng = np.random.default_rng(20261222)
    baseline = rng.permutation(25)

    for method in args.methods:
        selection_points = baseline_points if method == "A" else candidates
        path = args.scratch / f"m3-{method}.json"
        rows = json.loads(path.read_text(encoding="utf-8"))["rows"] if path.exists() else []
        selected = [row["candidate_index"] for row in rows]

        def snapshots_at(index):
            point = selection_points[index]
            prefix = "baseline" if method == "A" else "candidate"
            state = reference(f"{prefix}-{index}", point)
            if method != "D":
                return [state], 0.0
            drive, ratio = point
            rhs = load(point)
            derivatives = (rhs / drive, load((drive, ratio + 1)) - rhs)

            def produce():
                return dict(tangents=tangent_snapshots(operator, bound, state, rhs, derivatives))

            data = checkpoint(args.scratch / f"m3-tangents-{index}.npz", produce)
            return [state, *data["tangents"]], float(data["seconds"])

        snapshots = [vector for i in selected for vector in snapshots_at(i)[0]]

        def coordinates(assembly, p, initial=None):
            rhs = load(p)
            projected = assembly.ProjectLoad(rhs)
            try:
                return assembly.Solve(projected, Initial=initial, Tolerance=1e-6)
            except RuntimeError as error:
                if initial is None:
                    raise
                print(f"Retrying reduced solve from zero after warm-start failure: {error}", flush=True)
                return assembly.Solve(projected, Tolerance=1e-6)

        for step in range(len(rows), args.budget):
            check_stage_time()
            sweep_start = perf_counter()
            riesz_solves = 0
            predictor_elements = 0
            predictor_seconds = 0.0
            resumed_seconds = 0.0
            if method == "A":
                choice = int(baseline[step])
            elif method == "B":
                if step < 2:
                    choice = int(np.argmin(candidates[:, 0]) if step == 0 else
                                 np.argmax(candidates[:, 0]))
                else:
                    matrix = np.column_stack(snapshots)
                    basis = energy_basis(linear, matrix, operator.ApplyEnergyMetric)
                    weighted = np.column_stack([operator.ApplyEnergyMetric(x) for x in snapshots])
                    scale = np.sqrt(np.einsum("ij,ij->j", matrix, weighted))
                    scores = bayesian_scores(candidates, selected, (basis.T @ weighted) / scale)
                    scores[selected] = -np.inf
                    choice = int(np.argmax(scores))
            else:
                sweep_method = "C" if step == 0 else method
                matrix = np.column_stack(snapshots) if snapshots else np.empty((len(linear), 0))
                basis_data = checkpoint(
                    args.scratch / f"m3-{sweep_method}-basis-{step}.npz",
                    lambda: dict(basis=energy_basis(linear, matrix, operator.ApplyEnergyMetric)),
                )
                basis = basis_data["basis"]
                assembly = operator.PrepareReducedAssembly(basis)
                sweep_path = args.scratch / f"m3-{sweep_method}-sweep-{step}.npz"
                predictor = None
                if basis.shape[1] >= 7:
                    rule_path = args.scratch / f"m3-{method}-predictor-{step}.npz"
                    predictor_cached = rule_path.exists()
                    rule = checkpoint(rule_path, lambda: calibrate_predictor(
                        assembly, lambda p: coordinates(assembly, p), candidates,
                        operator.Space.mesh.ne, basis.shape[1]))
                    predictor_elements = len(rule["elements"])
                    predictor_seconds = float(rule["seconds"])
                    if predictor_cached:
                        resumed_seconds += predictor_seconds
                    if predictor_elements:
                        predictor = operator.PrepareReducedAssembly(
                            basis, Elements=rule["elements"], Weights=rule["weights"])

                def solve_candidate(p, initial):
                    if predictor is not None:
                        projected = predictor.ProjectLoad(load(p))
                        try:
                            initial = predictor.Solve(projected, Initial=initial, Tolerance=1e-5)
                        except RuntimeError as error:
                            print(f"Using unsampled initialization after ECSW predictor: {error}", flush=True)
                    return coordinates(assembly, p, initial)

                screening_started = perf_counter()
                choice, seconds, riesz_solves = greedy_candidate(
                    candidates, selected, solve_candidate, basis, load, bound,
                    sweep_path, check_stage_time, workers=args.threads)
                resumed_seconds += max(0.0, seconds - (perf_counter() - screening_started))
            sweep_seconds = perf_counter() - sweep_start + resumed_seconds
            new_snapshots, tangent_seconds = snapshots_at(choice)
            snapshots.extend(new_snapshots)
            selected.append(choice)
            basis = energy_basis(linear, np.column_stack(snapshots), operator.ApplyEnergyMetric)
            assembly = operator.PrepareReducedAssembly(basis)
            metrics = []
            holdout_start = perf_counter()
            projected_field = basis.shape[1] < len(holdout)
            field_basis = (np.stack([operator.Field(state, points) for state in basis.T])
                           if projected_field else None)
            holdout_order = np.argsort(holdout[:, 0], kind="stable")
            holdout_coordinates = {}
            previous = None
            with ThreadPoolExecutor(max_workers=args.threads) as pool:
                for start_index in range(0, len(holdout), args.threads):
                    batch = holdout_order[start_index:start_index + args.threads]
                    results = list(pool.map(lambda i: coordinates(assembly, holdout[i], previous), batch))
                    holdout_coordinates.update(zip(batch, results))
                    previous = results[-1]
            for index in holdout_order:
                p, full, reaction, scale = (values[index] for values in
                                             (holdout, full_states, full_fields, scales))
                coefficients = holdout_coordinates[index]
                state = basis @ coefficients
                if projected_field:
                    field = np.einsum("r,rpc->pc", coefficients, field_basis)
                else:
                    field = operator.Field(state, points)
                if projected_field and index == holdout_order[-1]:
                    direct_field = operator.Field(state, points)
                    if not np.allclose(field, direct_field, rtol=1e-9, atol=1e-9):
                        raise RuntimeError("Projected reaction field disagrees with direct evaluation")
                delta_field = np.linalg.norm(field - reaction)
                metrics.append((delta_field / scale[0], delta_field / scale[1],
                                bound.norm(state - full) / scale[2]))
            maximum = np.max(metrics, axis=0)
            if not np.isfinite(maximum).all():
                raise RuntimeError("Nonfinite holdout error")
            prefix = "baseline" if method == "A" else "candidate"
            with np.load(args.scratch / f"m1-{prefix}-{choice}.npz") as data:
                full_seconds = float(data["seconds"])
            rows.append(dict(candidate_index=choice, point=selection_points[choice].tolist(),
                             full_solves=step + 1, rank=basis.shape[1], full_seconds=full_seconds,
                             sweep_seconds=sweep_seconds, tangent_seconds=tangent_seconds,
                             solver_threads=args.threads,
                             riesz_solves=riesz_solves,
                             predictor_elements=predictor_elements, predictor_seconds=predictor_seconds,
                             field_evaluation="projected" if projected_field else "direct",
                             holdout_initialization="ascending-drive batch continuation",
                             holdout_seconds=perf_counter() - holdout_start,
                             total_field=float(maximum[0]), reaction_field=float(maximum[1]),
                             m_energy=float(maximum[2])))
            write_json(path, dict(identity, method=method, candidates=candidates.tolist(),
                                  baseline=baseline_points.tolist(), rows=rows))
            print(f"{method} solve {step + 1}: selected {choice}, rank {basis.shape[1]}", flush=True)


def run(args):
    stage_start = perf_counter()

    def check_stage_time():
        if perf_counter() - stage_start >= args.stage_seconds:
            raise SystemExit("Stage time budget reached. Resume from scratch checkpoints.")

    space = ng.HDiv(ng.Mesh(str(args.mesh)), order=1)
    print(f"Preparing HDiv operator on {space.mesh.ne} elements, {space.ndof} DOFs", flush=True)
    table = np.asarray(GetESRFBHTable(6))
    inverse, _, derivative, cap, tail, smooth_cap, _, _ = _nonlinear._bh_inverse_data(*table.T)
    nu = float(derivative(0.0))
    alpha = monotonicity_constant(inverse, smooth_cap, tail)
    operator = PrepareHDivMaterialOperator(space, table, Backend="cpu")
    print(f"Prepared operator after {perf_counter() - stage_start:.2f} s, alpha={alpha:.8g}", flush=True)
    bound = ResidualBound(operator, mass_solver(space), nu, alpha, vertices(space), cap)
    coils = BuildESRFCoils(6)
    if len(coils) != 8:
        raise RuntimeError("Expected two symmetric packs of four coils each")
    sources = [
        radia.Compound([segment for coil in pack for segment in coil.ToRadia()])
        for pack in (coils[:4], coils[4:])
    ]
    inner, outer = [operator.AssembleLoad(radia.FieldCoefficient(source, "h"))
                    for source in sources]
    print(f"Assembled two coil loads after {perf_counter() - stage_start:.2f} s", flush=True)

    def load(point):
        drive, ratio = point
        return drive * (ratio * inner + outer)

    train = parameters(8, 20261219)
    holdout = parameters(30, 20261220)
    identity = dict(mesh_sha256=digest(args.mesh), wheel_sha256=digest(args.wheel),
                    radia_sha=args.radia_sha, dofs=space.ndof, alpha=alpha, nu=nu,
                    training=train.tolist(), holdout=holdout.tolist())
    identity_path = args.scratch / "m1-inputs.json"
    if identity_path.exists() and json.loads(identity_path.read_text(encoding="utf-8")) != identity:
        raise RuntimeError("M1 checkpoint inputs changed")
    write_json(identity_path, identity)

    def reference(label, point):
        def produce():
            check_stage_time()
            start = perf_counter()
            state = operator.Solve(load(point), Tolerance=1e-7)
            seconds = perf_counter() - start
            print(f"{label} full solve: {seconds:.2f} s", flush=True)
            return dict(state=state)

        return checkpoint(args.scratch / f"m1-{label}.npz", produce)["state"]

    linear = operator.SolveWithReluctivity(load((1, 1)), nu)
    if args.methods:
        m1_path = args.scratch / "m1-results.json"
        m1 = json.loads(m1_path.read_text(encoding="utf-8"))
        if len(m1["rows"]) != 30 or any(row["bound"] < row["error"] for row in m1["rows"]):
            raise RuntimeError("M1 must complete successfully before comparison")
        compare(args, operator, bound, load, linear, holdout, reference, sources, identity,
                check_stage_time)
        return
    snapshots = np.column_stack([reference(f"train-{i}", p) for i, p in enumerate(train)])
    basis = energy_basis(linear, snapshots, operator.ApplyEnergyMetric)
    if basis.shape[1] < 8:
        raise RuntimeError("M1 basis did not reach rank eight")
    assemblies = {rank: operator.PrepareReducedAssembly(basis[:, :rank]) for rank in (2, 4, 8)}
    result_path = args.scratch / "m1-results.json"
    rows = json.loads(result_path.read_text(encoding="utf-8"))["rows"] if result_path.exists() else []
    if any(row["bound"] < row["error"] for row in rows):
        raise RuntimeError("A previous M1 bound violation requires a decision")
    completed = {(row["index"], row["rank"]) for row in rows}
    for i, point in enumerate(holdout[:10]):
        full = reference(f"holdout-{i}", point)
        rhs = load(point)
        for rank, assembly in assemblies.items():
            if (i, rank) in completed:
                continue
            check_stage_time()
            coefficients = assembly.Solve(assembly.ProjectLoad(rhs), Tolerance=1e-6)
            state = basis[:, :rank] @ coefficients
            error = float(bound.norm(state - full))
            estimate, correction = bound.estimate(state, rhs)
            rows.append(dict(index=i, rank=rank, error=error, bound=estimate,
                             feasibility_correction=correction,
                             effectivity=estimate / error if error else None))
            write_json(result_path, dict(**identity, rows=rows))
            if estimate < error:
                raise RuntimeError(f"Bound violation at holdout {i}, rank {rank}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--scratch", type=Path, required=True)
    parser.add_argument("--mesh", type=Path, required=True)
    parser.add_argument("--wheel", type=Path, required=True)
    parser.add_argument("--radia-sha", required=True)
    parser.add_argument("--methods", nargs="+", choices=("A", "B", "C", "D"))
    parser.add_argument("--budget", type=int, default=25, choices=range(1, 26), metavar="1-25")
    parser.add_argument("--stage-seconds", type=float, default=1500)
    parser.add_argument("--threads", type=int, default=1, choices=range(1, 9))
    args = parser.parse_args()
    ng.SetNumThreads(args.threads)
    with ng.TaskManager():
        run(args)
