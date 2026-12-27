"""Measure element ECSW accuracy on the coarse ESRF Example 6 HDiv model."""
import argparse
from importlib.metadata import version
import json
from pathlib import Path
from time import perf_counter

import netgen
import ngsolve as ng
import numpy as np
import radia
from scipy.optimize import lsq_linear, nnls

from reduced_ecsw import NEWTON_TOL, solve

from esrf_kh_pod import (
    DRIVES, HOLDOUT, TRAIN, Experiment, checkpoint, digest, energy_basis, hdiv_demag_solve,
    run as existing_run, write_json,
)

TOLERANCES = (0.1, 0.03, 0.01, 0.003, 0.001, 0.0001, 1e-6)
FRACTIONS = (0.01, 0.03, 0.1, 0.3)
RANK_THRESHOLD = 0.05
REFERENCE_NEWTON_TOL = 1e-7
EXTRA_TRAINING_DRIVES = (2**(-0.25), 2.0, 2**2.5, 16.0, 24.0)


class ECSWExperiment(Experiment):
    def reference(self, drive):
        solution = hdiv_demag_solve(
            self.mesh, bh_table=self.table, H_ext=float(drive)*self.source,
            preconditioner="mass-riesz", nl_tol=REFERENCE_NEWTON_TOL,
            _operator_cache=self.nonlinear_cache)
        if self.nonlinear_cache is None:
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



def training_matrix(experiment, basis_samples, hosts, training_states):
    q = experiment.q
    blocks = []
    for snapshot in training_states:
        q.m_field.vec.FV().NumPy()[:] = snapshot["m"]
        q.samples.Interpolate(q.m_field)
        magnetization = experiment.samples()
        secant = q.laws[0].evaluate(np.linalg.norm(magnetization, axis=1))[:, 1]
        local = np.einsum("pir,pi,p->pr", basis_samples, magnetization, q.weights*secant)
        elements = np.zeros((experiment.mesh.ne, basis_samples.shape[-1]))
        np.add.at(elements, hosts, local)
        blocks.append(elements.T)
    return np.vstack(blocks)


def sample_sets(matrix):
    """Greedily add the column most correlated with the residual and refit NNLS."""
    target = matrix.sum(axis=1)
    scale = np.linalg.norm(target)
    matrix, target = matrix/scale, target/scale
    budgets = {int(np.ceil(fraction*matrix.shape[1])): fraction for fraction in FRACTIONS}
    pending = list(TOLERANCES)
    active, rows = [], []
    residual = target
    stop_reason = "candidate_budget_exhausted"
    for step in range(1, max(budgets)+1):
        score = matrix.T @ residual
        score[active] = -np.inf
        column = int(np.argmax(score))
        if score[column] <= np.finfo(float).eps:
            stop_reason = "no_positive_correlation"
            break
        active.append(column)
        columns = matrix[:, active]
        refit = "nnls"
        try:
            weights, _ = nnls(columns, target)
        except RuntimeError:
            # Near-dependent columns can stall the NNLS active-set pivots.
            norms = np.linalg.norm(columns, axis=0)
            fit = lsq_linear(columns / norms, target, bounds=(0, np.inf),
                             method="bvls", tol=1e-13, max_iter=1000)
            if not fit.success:
                raise RuntimeError(f"NNLS refit failed at candidate {step}: {fit.message}")
            refit = "bvls"
            weights = fit.x / norms
            print(f"BVLS refit at candidate {step}, optimality={fit.optimality:.3g}", flush=True)
        residual = target - columns @ weights
        error = float(np.linalg.norm(residual))
        reached = []
        while pending and error <= pending[0]:
            reached.append(pending.pop(0))
        if reached or step in budgets:
            keep = weights > 0
            rows.append(dict(elements=np.asarray(active)[keep].tolist(),
                             weights=weights[keep].tolist(), nnls_residual=error,
                             tolerances=reached, budget_fraction=budgets.get(step),
                             selection_steps=step, refit=refit))
        if not pending and error <= 1e-12:
            stop_reason = "roundoff_residual_after_tolerances"
            break
    return rows, pending, stop_reason


def errors(field, applied, reference_norm2, delta_field, delta_norm2):
    field_error = np.linalg.norm(delta_field)
    return dict(total_field=float(field_error/np.linalg.norm(field + applied)),
                reaction_field=float(field_error/np.linalg.norm(field)),
                M_energy=float(np.sqrt(max(0, delta_norm2)/reference_norm2)))


def measure(experiment, references, basis, training_states, rom_drives=None, *, combined=True):
    q = experiment.q
    hosts = np.full(q.npoints, -1, dtype=int)
    for element in experiment.mesh.Elements(ng.VOL):
        indices = np.asarray(q.space.GetDofNrs(element), dtype=int)
        if np.any(indices < 0) or np.any(hosts[indices] != -1):
            raise RuntimeError("Material quadrature points must belong to one element")
        hosts[indices] = element.nr
    if np.any(hosts < 0) or len(np.unique(hosts)) != experiment.mesh.ne:
        raise RuntimeError("Incomplete material quadrature element map")
    samples = experiment.reduced_quadrature(basis)
    demag = basis.T @ np.column_stack([experiment.demag(x) for x in basis.T])
    weighted = np.column_stack([experiment.metric(x) for x in basis.T])
    metric = basis.T @ weighted
    field = experiment.field_rows @ basis
    initial = basis.T @ experiment.metric(experiment.linear)
    load = basis.T @ experiment.rhs
    baselines, states = {}, {}
    for index in HOLDOUT:
        ref = references[index]
        drive = DRIVES[index]
        weighted_ref = experiment.metric(ref["m"])
        previous = None
        for rank in range(1, basis.shape[1]+1):
            sub = slice(rank)
            start = drive*initial[sub] if previous is None else np.r_[previous, 0.]
            x, row = solve(samples[..., sub], q.weights, q.laws[0],
                           demag[sub, sub], drive*load[sub], start)
            previous = x
            if x is not None:
                delta = basis[:, sub] @ x - ref["m"]
                row["vs_fom"] = errors(ref["reaction"].ravel(), drive*experiment.applied.ravel(),
                                       ref["m"] @ weighted_ref,
                                       field[:, sub] @ x - ref["reaction"].ravel(),
                                       delta @ (weighted[:, sub] @ x - weighted_ref))
            baselines[index, rank] = row
            states[index, rank] = (start, x, weighted_ref)
    eligible = [rank for rank in range(1, basis.shape[1]+1)
                if all(max(baselines[i, rank].get("vs_fom", {"failed": np.inf}).values())
                       <= RANK_THRESHOLD for i in HOLDOUT)]
    ranks = [4, 5]
    if basis.shape[1] < max(ranks):
        raise RuntimeError("Family-c basis has fewer than five directions")
    print("Selected ranks", ranks, flush=True)
    sweeps = {}
    names = ("full",) if rom_drives is None else ("rom", "full_plus_rom" if combined else "full")
    for name in names:
        sweeps[name] = []
    for rank in ranks:
        sub = slice(rank)
        full = training_matrix(experiment, samples[..., sub], hosts, training_states)
        matrices = {"full": full}
        if rom_drives is not None:
            lifted = []
            for drive in rom_drives:
                x, row = solve(samples[..., sub], q.weights, q.laws[0], demag[sub, sub],
                               drive*load[sub], drive*initial[sub])
                if x is None:
                    raise RuntimeError(f"Rank {rank}, training drive {drive}: {row['failure']}")
                lifted.append(dict(m=basis[:, sub] @ x))
            reduced = training_matrix(experiment, samples[..., sub], hosts, lifted)
            matrices = {"rom": reduced}
            if combined:
                matrices["full_plus_rom"] = np.vstack((full, reduced))
            else:
                matrices["full"] = full
        for name, matrix in matrices.items():
            sets, unmet, stop_reason = sample_sets(matrix)
            for item in sets:
                factors = np.zeros(experiment.mesh.ne)
                factors[item["elements"]] = item["weights"]
                selected = factors[hosts] > 0
                selected_weights = q.weights[selected]*factors[hosts[selected]]
                selected_samples = samples[selected, :, sub]
                item["sample_count"] = len(item["elements"])
                item["holdouts"] = {}
                for i in HOLDOUT:
                    start, baseline, weighted_ref = states[i, rank]
                    drive = DRIVES[i]
                    x, row = solve(selected_samples, selected_weights, q.laws[0],
                                   demag[sub, sub], drive*load[sub], start)
                    if x is not None:
                        ref = references[i]
                        applied = drive*experiment.applied.ravel()
                        delta = basis[:, sub] @ x - ref["m"]
                        row["vs_fom"] = errors(ref["reaction"].ravel(), applied,
                                               ref["m"] @ weighted_ref,
                                               field[:, sub] @ x - ref["reaction"].ravel(),
                                               delta @ (weighted[:, sub] @ x - weighted_ref))
                        if baseline is not None:
                            delta = x - baseline
                            row["vs_unsampled"] = errors(field[:, sub] @ baseline, applied,
                                                         baseline @ metric[sub, sub] @ baseline,
                                                         field[:, sub] @ delta,
                                                         delta @ metric[sub, sub] @ delta)
                    item["holdouts"][i] = row
            sweeps[name].append(dict(rank=rank, sets=sets, unmet_tolerances=unmet, stop_reason=stop_reason))
    sweep_data = (dict(sweep=sweeps['full']) if rom_drives is None else
                  dict(variants=sweeps))
    return dict(ranks=ranks, joint_threshold_ranks=eligible, **sweep_data, baselines=[
        dict(index=i, rank=rank, **row) for (i, rank), row in baselines.items()])


def add_rom_training(args, experiment, runtime):
    """Extend a historical record using archived inputs and ROM solves only."""
    from radia.vim._vim import build_charge_gram

    record = json.loads(args.rom_training_from.read_text(encoding="utf-8"))
    basis_path = args.scratch / "basis-c.npz"
    if record["runtime"] != runtime or record["basis_sha256"] != digest(basis_path):
        raise RuntimeError("Historical record and archived inputs do not match")
    with np.load(basis_path) as saved:
        basis = saved["basis"]
    def load_snapshot(path):
        with np.load(path) as saved:
            return dict(saved)

    references = {i: load_snapshot(args.scratch / f"reference-{i}.npz")
                  for i in sorted((*TRAIN, *HOLDOUT))}
    _, gram, _ = build_charge_gram(experiment.space, eps=1e-10, nonlinear=True,
                                  _materialize_mass=False)
    experiment._set_gram(gram)
    orthogonality = basis.T @ np.column_stack([experiment.metric(v) for v in basis.T])
    np.testing.assert_allclose(orthogonality, np.eye(basis.shape[1]), atol=1e-6, rtol=0)
    original = [float(DRIVES[i]) for i in TRAIN]
    extra = record["extended_training"]["training_drives"][len(original):]
    full_states = [references[i] for i in TRAIN]
    extra_states = [load_snapshot(args.scratch / f"extended-reference-{drive.hex()}.npz") for drive in extra]
    record["rom_training"] = []
    for drives, snapshots, historical in (
            (original, full_states, record),
            (original + extra, full_states + extra_states, record["extended_training"])):
        measured = measure(experiment, references, basis, snapshots, drives)
        for old, new in zip(historical["baselines"], measured["baselines"], strict=True):
            if (old["index"], old["rank"]) != (new["index"], new["rank"]):
                raise RuntimeError("Historical holdout ordering does not match")
            np.testing.assert_allclose(list(new["vs_fom"].values()),
                                       list(old["vs_fom"].values()), rtol=1e-8, atol=1e-12)
        matches = []
        for name, groups in measured["variants"].items():
            for full, variant in zip(historical["sweep"], groups, strict=True):
                for full_index, item in enumerate(full["sets"]):
                    count = item["sample_count"]
                    index = min(range(len(variant["sets"])), key=lambda i: (
                        abs(variant["sets"][i]["sample_count"] - count),
                        variant["sets"][i]["nnls_residual"], i))
                    matches.append(dict(variant=name, rank=full["rank"],
                                        full_index=full_index, variant_index=index))
        record["rom_training"].append(dict(drives=drives, matched_support=matches, **measured))
    write_json(args.output, record)


def measure_aca(args, experiment, runtime):
    """Vary only the projected demagnetization operator in the online solve."""
    from radia.vim._vim import build_charge_gram
    from esrf_kh_pod import multiply

    history = json.loads(args.aca_from.read_text(encoding="utf-8"))
    basis_path = args.scratch / "basis-c.npz"
    if history["runtime"] != runtime or history["basis_sha256"] != digest(basis_path):
        raise RuntimeError("ACA sweep requires the archived coarse mesh, basis and runtime")
    with np.load(basis_path) as saved:
        basis = saved["basis"][:, :5]
    references = {}
    for index in HOLDOUT:
        with np.load(args.scratch / f"reference-{index}.npz") as saved:
            references[index] = dict(saved)
    samples = experiment.reduced_quadrature(basis)
    q = experiment.q
    hosts = np.full(q.npoints, -1, dtype=int)
    for element in experiment.mesh.Elements(ng.VOL):
        hosts[np.asarray(q.space.GetDofNrs(element), dtype=int)] = element.nr
    if np.any(hosts < 0) or len(np.unique(hosts)) != experiment.mesh.ne:
        raise RuntimeError("Incomplete element map for the archived ECSW weights")
    r_groups = history["rom_training"][1]["variants"]["rom"]
    sampled = {}
    for group, count in zip(r_groups, (34, 43), strict=True):
        rank = group["rank"]
        item = min(group["sets"], key=lambda row: row["nnls_residual"])
        if item["sample_count"] != count:
            raise RuntimeError("Unexpected archived ECSW support")
        factors = np.zeros(experiment.mesh.ne)
        factors[item["elements"]] = item["weights"]
        pick = factors[hosts] > 0
        sampled[rank] = (samples[pick, :, :rank], q.weights[pick]*factors[hosts[pick]])

    mass_columns = experiment.law.nu*np.column_stack(
        [multiply(experiment.mass.mat, column) for column in basis.T])
    mass = basis.T @ mass_columns
    load = basis.T @ experiment.rhs

    def build(eps, backend):
        options = {"exact_dense_memory_mb": 7500} if backend == "exact-dense" else {}
        start = perf_counter()
        mapping, gram, _ = build_charge_gram(
            experiment.space, eps=eps, nonlinear=True, _materialize_mass=False,
            gram_backend=backend, **options)
        ncharge = mapping.shape[0]
        seconds = perf_counter() - start
        timings = build_charge_gram.last_timings
        stats = {} if options else gram.stats()
        memory_mb = (float(timings["exact_dense_gram_memory_mb"]) if options
                     else float(stats["memory_mb"]))
        print(f"ACA {backend} eps={eps:g}: {ncharge} charges, {seconds:.2f} s, "
              f"{memory_mb:.3f} MB", flush=True)
        return gram, dict(backend=backend, eps=None if options else eps,
                          ncharge=ncharge, build_seconds=seconds, memory_mb=memory_mb,
                          stored_over_dense=1.0 if options else
                          memory_mb/float(stats["dense_memory_mb"]))

    def columns(gram):
        return np.column_stack([gram.apply_configured_demag(
            np.ascontiguousarray(column), True) for column in basis.T])

    base_gram, base_row = build(1e-10, "hmat")
    experiment._set_gram(base_gram)
    base_columns = columns(base_gram)
    base_weighted = base_columns + mass_columns
    metric = basis.T @ base_weighted
    np.testing.assert_allclose(metric, np.eye(5), atol=1e-6, rtol=0)
    initial = basis.T @ experiment.metric(experiment.linear)
    field = experiment.field_rows @ basis
    weighted_refs = {i: experiment.metric(ref["m"]) for i, ref in references.items()}
    dense_fits = base_row["ncharge"]**2*8 <= 7_500_000_000
    reference_gram, reference_row = build(1e-12, "exact-dense" if dense_fits else "hmat")
    reference_matrix = basis.T @ columns(reference_gram)
    del reference_gram
    baseline = {}

    def evaluate(matrix, storage, save_baseline=False):
        groups = []
        for rank in (4, 5):
            sub = slice(rank)
            raw = matrix[sub, sub]
            sym = (raw + raw.T)/2
            ref = reference_matrix[sub, sub]
            minimum = float(np.linalg.eigvalsh(sym)[0])
            metric_minimum = float(np.linalg.eigvalsh(sym + mass[sub, sub])[0])
            group = dict(rank=rank, projected_error=float(np.linalg.norm(raw-ref, 2) /
                                                          np.linalg.norm(ref, 2)),
                         symmetry_defect=float(np.linalg.norm(raw-raw.T, 2) /
                                               np.linalg.norm(raw, 2)),
                         demag_min_eigenvalue=minimum, metric_min_eigenvalue=metric_minimum,
                         negative_eigenvalue=min(minimum, metric_minimum) < 0, online={})
            for name, quadrature in (("unsampled", (samples[..., sub], q.weights)),
                                     ("ecsw_r", sampled[rank])):
                rows = {}
                for i, ref_data in references.items():
                    drive = DRIVES[i]
                    x, row = solve(*quadrature, q.laws[0], sym, drive*load[sub], drive*initial[sub])
                    rows[i] = row
                    if save_baseline:
                        baseline[rank, name, i] = x
                    if x is None:
                        continue
                    delta = basis[:, sub] @ x - ref_data["m"]
                    applied = drive*experiment.applied.ravel()
                    row["vs_fom"] = errors(ref_data["reaction"].ravel(), applied,
                                           ref_data["m"] @ weighted_refs[i],
                                           field[:, sub] @ x - ref_data["reaction"].ravel(),
                                           delta @ (base_weighted[:, sub] @ x - weighted_refs[i]))
                    old = baseline[rank, name, i]
                    if old is not None:
                        dx = x - old
                        row["vs_eps_1e_10"] = errors(field[:, sub] @ old, applied,
                                                     old @ metric[sub, sub] @ old,
                                                     field[:, sub] @ dx,
                                                     dx @ metric[sub, sub] @ dx)
                group["online"][name] = rows
            groups.append(group)
        return dict(**storage, ranks=groups)

    runs = [evaluate(basis.T @ base_columns, base_row, save_baseline=True)]
    runs.append(evaluate(reference_matrix, reference_row))
    for eps in (1e-4, 1e-6, 1e-8):
        gram, row = build(eps, "hmat")
        matrix = basis.T @ columns(gram)
        del gram
        runs.append(evaluate(matrix, row))

    # Compare worst changes with the rank-wise worst unsampled FOM error.
    thresholds = {}
    for group in runs[0]["ranks"]:
        rows = group["online"]["unsampled"].values()
        thresholds[group["rank"]] = {
            key: 0.001*max(row["vs_fom"][key] for row in rows)
            for key in ("total_field", "reaction_field", "M_energy")}
    for run in runs:
        run["below_pod_error_budget"] = all(
            row["converged"] and all(row["vs_eps_1e_10"][key] <= limit
                                     for key, limit in thresholds[group["rank"]].items())
            for group in run["ranks"] for rows in group["online"].values()
            for row in rows.values())
    history["aca_tolerance"] = dict(eps_baseline=1e-10, pod_error_fraction=0.001,
                                    budget_by_rank=thresholds, runs=runs)
    write_json(args.output, history)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--scratch", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--threads", type=int, default=6, choices=range(1, 7))
    parser.add_argument("--extended-training", action="store_true")
    parser.add_argument("--rom-training-from", type=Path)
    parser.add_argument("--maxh", type=float, default=0.08)
    parser.add_argument("--refined-from", type=Path,
                        help="append a ten-drive F/R mesh level to a historical record")
    parser.add_argument("--aca-from", type=Path)
    parser.add_argument("--mesh", type=Path, help="Cubit VOL with adjacent mesh-report.json")
    args = parser.parse_args()
    if args.refined_from is not None:
        args.extended_training = True
        if (args.mesh is None and args.maxh >= 0.08) or args.rom_training_from is not None:
            parser.error("--refined-from requires maxh below 0.08 and no --rom-training-from")
    if args.mesh is not None and (args.refined_from is None or args.aca_from is not None):
        parser.error("--mesh requires --refined-from and excludes --aca-from")
    args.scratch.mkdir(parents=True, exist_ok=True)
    args.stage = "mesh"
    ng.SetNumThreads(args.threads)
    with ng.TaskManager():
        mesh_info = {}
        if args.mesh is None:
            existing_run(args)
            mesh_path = args.scratch / "iron.vol"
        else:
            mesh_path = args.mesh
            report = json.loads(mesh_path.with_name("mesh-report.json").read_text(encoding="utf-8"))
            if (report["mesher"] != "Cubit" or not report["vol_check"]["passed"]
                    or report["mesh_sha256"] != digest(mesh_path)):
                raise RuntimeError("Cubit VOL must match a passing mesh report")
            mesh_info = dict(mesher=report["mesher"], size_m=report["size_m"],
                             vol_check=report["vol_check"])
        from radia import _radia_pybind

        runtime = dict(radia=radia.__version__, netgen=netgen.__version__,
                       ngsolve=ng.__version__, threads=args.threads,
                       native_sha256=digest(Path(_radia_pybind.__file__)),
                       mesh_sha256=digest(mesh_path), maxh=args.maxh if not mesh_info else None,
                       **mesh_info,
                       reference_newton_tolerance=REFERENCE_NEWTON_TOL,
                       netgen_distribution=version("netgen-mesher-radia"),
                       ngsolve_distribution=version("ngsolve-radia"))
        manifest = args.scratch / "ecsw-inputs.json"
        if manifest.exists():
            if json.loads(manifest.read_text(encoding="utf-8")) != runtime:
                raise RuntimeError("ECSW checkpoint inputs changed")
        else:
            if any(args.scratch.glob("reference-*.npz")) or (args.scratch / "basis-c.npz").exists():
                raise RuntimeError("ECSW checkpoints require a matching input manifest")
            write_json(manifest, runtime)
        mesh = ng.Mesh(str(mesh_path))
        if mesh_info and (mesh.ne, ng.HDiv(mesh, order=1).ndof) != (report["elements"], report["dofs"]):
            raise RuntimeError("Cubit VOL dimensions differ from the mesh report")
        experiment = ECSWExperiment(mesh, args.scratch)
        print("Linear setup seconds", experiment.setup_seconds, flush=True)
        if args.aca_from is not None:
            measure_aca(args, experiment, runtime)
            return
        if args.rom_training_from is not None:
            add_rom_training(args, experiment, runtime)
            return
        references = {i: checkpoint(args.scratch / f"reference-{i}.npz",
                                    lambda: experiment.reference(DRIVES[i]))
                      for i in sorted((*TRAIN, *HOLDOUT))}
        if experiment.nonlinear_cache is None:
            experiment.reference(DRIVES[0])
        basis = checkpoint(args.scratch / "basis-c.npz", lambda: {
            "basis": energy_basis(experiment.linear,
                                  np.column_stack([references[i]["m"] for i in TRAIN]),
                                  experiment.metric)})["basis"]
        training_drives = [float(DRIVES[i]) for i in TRAIN]
        training_states = [references[i] for i in TRAIN]
        extra_residuals = {}
        if args.extended_training:
            if any(abs(drive / DRIVES[i] - 1) <= 0.01
                   for drive in EXTRA_TRAINING_DRIVES for i in HOLDOUT):
                raise RuntimeError("Extended training drive overlaps a holdout")
            print("Starting added training references", flush=True)
            for drive in EXTRA_TRAINING_DRIVES:
                data = checkpoint(args.scratch / f"extended-reference-{drive.hex()}.npz",
                                  lambda: experiment.reference(drive))
                training_drives.append(drive)
                training_states.append(data)
                extra_residuals[str(drive)] = float(data["residual"])
            print("Added training references complete", flush=True)
        results = measure(experiment, references, basis, training_states,
                          training_drives if args.refined_from else None, combined=False)
        level = dict(schema=1, runtime=runtime, elements=experiment.mesh.ne,
                                    dofs=experiment.space.ndof, training=list(TRAIN),
                                    holdouts=list(HOLDOUT), drives=list(DRIVES),
                                    training_drives=training_drives,
                                    extra_reference_residuals=extra_residuals,
                                    basis_sha256=digest(args.scratch / 'basis-c.npz'),
                                    newton_tolerance=NEWTON_TOL, rank_threshold=RANK_THRESHOLD,
                                    tolerances=TOLERANCES, budget_fractions=FRACTIONS,
                                    reference_residuals={i: float(ref["residual"])
                                                         for i, ref in references.items()},
                                    **results)
        if args.refined_from is None:
            write_json(args.output, level)
        else:
            history = json.loads(args.refined_from.read_text(encoding="utf-8"))
            coarse = history["extended_training"]
            if (coarse["training_drives"] != training_drives or coarse["holdouts"] != list(HOLDOUT)
                    or coarse["ranks"] != results["ranks"]):
                raise RuntimeError("Historical and refined protocols differ")
            if mesh_info:
                history.setdefault("cubit_meshes", {})[str(report["size_m"])] = level
            else:
                history.setdefault("refined_meshes", {})[str(args.maxh)] = level
            write_json(args.output, history)


if __name__ == "__main__":
    main()
