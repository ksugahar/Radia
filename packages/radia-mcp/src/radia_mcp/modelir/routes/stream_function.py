"""Manufacturing geometry for ModelIR stream-function cases."""

import numpy as np


def extract_contours(u, v, potential, level):
    """Return oriented, closed marching-squares contours on a parameter grid."""
    u, v, potential = (np.asarray(value, dtype=float) for value in (u, v, potential))
    if potential.shape != (len(u), len(v)) or min(len(u), len(v)) < 2:
        raise ValueError("Potential must match the two surface parameter axes")
    if not np.isfinite(potential).all() or not np.isfinite(level):
        raise ValueError("Contour data must be finite")
    if not (np.all(np.diff(u) > 0) and np.all(np.diff(v) > 0)):
        raise ValueError("Surface parameter axes must be increasing")

    points, neighbours, directed = {}, {}, set()
    for i in range(len(u) - 1):
        for j in range(len(v) - 1):
            corners = [(i, j), (i + 1, j), (i + 1, j + 1), (i, j + 1)]
            values = [potential[index] for index in corners]
            crossings = []
            for k, start in enumerate(corners):
                end = corners[(k + 1) % 4]
                a, b = values[k], values[(k + 1) % 4]
                if (a > level) == (b > level):
                    continue
                key = tuple(sorted((start, end)))
                fraction = (level - a) / (b - a)
                points[key] = (
                    u[start[0]] + fraction * (u[end[0]] - u[start[0]]),
                    v[start[1]] + fraction * (v[end[1]] - v[start[1]]),
                )
                crossings.append((key, a > level))
            if len(crossings) == 4 and (sum(values) / 4 > level) == (values[0] > level):
                crossings = crossings[1:] + crossings[:1]
            for a, b in zip(crossings[::2], crossings[1::2], strict=True):
                start, end = (a[0], b[0]) if a[1] else (b[0], a[0])
                neighbours.setdefault(start, []).append(end)
                neighbours.setdefault(end, []).append(start)
                directed.add((start, end))

    contours = []
    while neighbours:
        start = next(iter(neighbours))
        if len(neighbours[start]) != 2:
            raise ValueError("A contour reaches the winding-surface boundary")
        successor = next((end for end in neighbours[start] if (start, end) in directed), None)
        if successor is None:
            raise ValueError("Contour orientation is ambiguous")
        path = [start]
        while successor != start:
            candidates = neighbours.pop(successor)
            if len(candidates) != 2:
                raise ValueError("A contour reaches the winding-surface boundary")
            previous = path[-1]
            path.append(successor)
            successor = candidates[1] if candidates[0] == previous else candidates[0]
        del neighbours[start]
        points_in_path = np.asarray([points[index] for index in (*path, start)])
        if len(path) >= 3:
            contours.append(points_in_path)
    return contours


def single_stroke(contours, cut_coordinate, *, period=None):
    """Order oriented loops at a fixed cut and join the open ends with rungs."""
    opened = []
    for contour in contours:
        loop = np.asarray(contour, dtype=float)
        if len(loop) < 4 or not np.allclose(loop[0], loop[-1]):
            raise ValueError("Single stroke requires closed contour loops")
        loop = loop[:-1]
        distance = loop[:, 0] - cut_coordinate
        if period is not None:
            distance = (distance + period / 2) % period - period / 2
        start = int(np.argmin(np.abs(distance)))
        opened.append(np.roll(loop, -start, axis=0))
    if not opened:
        raise ValueError("Single stroke requires at least one contour")
    opened.sort(key=lambda path: path[0, 1])
    return np.concatenate(opened)


def _surface_mapping(spec):
    kind = spec["kind"]
    origin = np.asarray(spec.get("origin", [0, 0, 0]), dtype=float)
    if kind == "plane":
        return lambda uv: origin + np.column_stack((uv, np.zeros(len(uv))))
    if kind == "cylinder":
        radius = float(spec["radius"])
        if not np.isfinite(radius) or radius <= 0:
            raise ValueError("Cylinder radius must be positive")
        return lambda uv: origin + np.column_stack((
            radius * np.cos(uv[:, 0] / radius), radius * np.sin(uv[:, 0] / radius), uv[:, 1]
        ))
    raise ValueError("Expected a plane or cylinder parameter grid")


def _field(paths, current, points, kind):
    import radia

    objects = [radia.FilamentCurrent(path.tolist(), current) for path in paths]
    return np.asarray(radia.Field(radia.Compound(objects), kind, points.tolist()))


def solve_stream_function(problem):
    """Solve a gradient design on a regular surface chart, then wind it."""
    from radia.stream_function import ACATruncatedSingularValueDecomposition, RegularizedTSVD

    from ...streamfunction.coil_design import (
        BendRadius, GainCorrectedMaxError, MU0, PNormSchedule, Resample, ReweightedDesign,
        StrengthBound, TargetCorrection, WindingFailure, WindingGap,
    )

    spec, target = problem.winding_surface, problem.target_field
    u, v = (np.asarray(spec[name], dtype=float) for name in ("u", "v"))
    if min(len(u), len(v)) < 4 or not (np.all(np.diff(u) > 0) and np.all(np.diff(v) > 0)):
        raise ValueError("Expected increasing surface axes with at least four samples")
    mapping = _surface_mapping(spec)
    gap, jmax = problem.conductor_gap, problem.jmax
    if not np.isfinite([gap, jmax]).all() or min(gap, jmax) <= 0:
        raise ValueError("Conductor gap and Jmax must be positive")
    design = np.asarray(target["points"], dtype=float)
    evaluation = np.asarray(problem.evaluation_points, dtype=float)
    if any(points.ndim != 2 or points.shape[1] != 3 or not np.isfinite(points).all()
           for points in (design, evaluation)):
        raise ValueError("Expected finite design and evaluation points")
    if set(map(tuple, design)) & set(map(tuple, evaluation)):
        raise ValueError("Design and evaluation points must be disjoint")
    direction = np.asarray(target["gradient_direction"], dtype=float)
    component = np.asarray(target["field_direction"], dtype=float)
    if not np.isclose(np.linalg.norm(direction), 1) or not np.isclose(np.linalg.norm(component), 1):
        raise ValueError("Gradient and field directions must be unit vectors")
    center = np.asarray(target.get("origin", [0, 0, 0]), dtype=float)
    coordinate = (design - center) @ direction
    gradient = float(target["gradient_strength"])
    desired = gradient * coordinate
    if not np.isfinite(desired).all() or not np.any(desired):
        raise ValueError("Expected a finite nonzero design target")

    grid_shape = (len(u), len(v))
    interior = [(i, j) for i in range(1, len(u) - 1) for j in range(1, len(v) - 1)]
    basis = np.zeros((*grid_shape, len(interior)))
    paths = []
    for column, (i, j) in enumerate(interior):
        basis[i, j, column] = 1
        x0, x1 = (u[i - 1] + u[i]) / 2, (u[i] + u[i + 1]) / 2
        y0, y1 = (v[j - 1] + v[j]) / 2, (v[j] + v[j + 1]) / 2
        paths.append(mapping(np.array([(x0, y0), (x1, y0), (x1, y1), (x0, y1), (x0, y0)])))
    wu, wv = np.gradient(basis, u, v, axis=(0, 1))
    derivatives = np.stack((wu, wv)).reshape(2, -1, len(interior))

    response = np.column_stack([_field([path], 1.0, design, "h") @ component for path in paths])
    base = ACATruncatedSingularValueDecomposition(*response.shape, lambda i, j: response[i, j])
    c, d = base.U * base.S, base.V
    k = target.get("K")
    tolerance = float(target["relative_tolerance"])
    metrics = []

    def regularize(weights):
        metric = sum(operator.T @ (weights[:, None] * operator) for operator in derivatives)
        metrics.append(metric)
        if len(metrics) == 1:
            return RegularizedTSVD.FromMetric(base, metric, NullSpace=None)
        return RegularizedTSVD.FromFactors(c, d, metric, NullSpace=None)

    def density(psi):
        return np.linalg.norm(derivatives @ psi, axis=0)

    def spacing(psi):
        return float(np.ptp(basis @ psi) / density(psi).max())

    optimization = ReweightedDesign(
        regularize, density, desired / MU0, tolerance, np.ones(np.prod(grid_shape)),
        k_mode=k, spacing=spacing, max_steps=int(target.get("reweight_steps", 4)),
    )
    psi = optimization["psi"]
    chosen = optimization["best_step"]

    def bound(potential):
        return StrengthBound(response @ potential, coordinate, np.ptp(basis @ potential),
                             density(potential).max(), gap)

    p2_bound = bound(optimization["history"][0]["psi"])
    reweighted_bound = bound(psi)
    turns = int(np.floor(reweighted_bound["N_gap"]))
    if turns < 1:
        raise ValueError("The conductor gap leaves no feasible turns")
    leads = [np.asarray(lead, dtype=float) for lead in problem.leads]
    gap_leads = [Resample(lead, h=gap / 2, minimum=7) for lead in leads]
    current = min(jmax * gap, density(psi).max() * gap)

    def wind(potential, n_turns):
        grid = basis @ potential
        low, high = grid.min(), grid.max()
        levels = np.linspace(low, high, n_turns + 2)[1:-1]
        contours = [loop for level in levels for loop in extract_contours(u, v, grid, level)]
        if not contours:
            raise WindingFailure("The chosen contour levels produce no closed loops")
        chain = mapping(single_stroke(contours, float(spec.get("cut_coordinate", u[0]))))
        if WindingGap([chain], leads=gap_leads, cap=1000 * gap) < 1000 * gap:
            raise WindingFailure("The connected winding or leads violate the conductor gap")
        if problem.bend_radius is not None and BendRadius(chain) < problem.bend_radius:
            raise WindingFailure("The connected winding violates the bend radius")
        return [mapping(loop) for loop in contours], chain

    def wound_field(winding):
        return _field([winding[1], *leads], current, design, "b") @ component

    for base_turns in range(turns, 0, -1):
        try:
            initial = wind(psi, base_turns)
        except WindingFailure:
            continue
        break
    else:
        raise WindingFailure("No connected winding satisfies the manufacturing constraints")
    history = optimization["history"]
    reg = history[chosen]["reg"]
    alpha = history[chosen]["alpha"]
    corrected = TargetCorrection(
        desired, lambda values, iteration: psi if iteration == 0 else reg.Solve(values / MU0, k, alpha),
        lambda potential: wind(potential, base_turns), wound_field,
        iterations=int(target.get("correction_steps", 2)),
    )
    candidates = []
    for row in corrected:
        if "winding" not in row:
            continue
        candidates.append((base_turns, row))
        for n_turns in range(base_turns + 1, base_turns + 5):
            try:
                winding = wind(row["psi"], n_turns)
            except WindingFailure:
                continue
            candidates.append((n_turns, {**row, "winding": winding}))
    scale = float(coordinate @ coordinate)

    def strength(values):
        return float(values @ coordinate) / scale

    continuous = reweighted_bound["G_bound"] * current
    contour_strength = strength(_field(initial[0], current, design, "b") @ component)
    strengths = [(strength(wound_field(row["winding"])), count, row) for count, row in candidates]
    feasible = [(value, count, row) for value, count, row in strengths if 0 < value <= continuous]
    if not feasible or continuous <= 0:
        raise WindingFailure("No corrected winding is within the continuous-current bound")
    stroke_strength, corrected_turns, best = max(feasible, key=lambda candidate: candidate[0])
    chain = best["winding"][1]
    evaluation_paths = [chain, *leads]
    b_field = _field(evaluation_paths, current, evaluation, "b")
    h_field = _field(evaluation_paths, current, evaluation, "h")
    evaluation_target = gradient * ((evaluation - center) @ direction)
    return {
        "fields": [{"name": "evaluation", "points": evaluation.tolist(),
                    "B": b_field.tolist(), "H": h_field.tolist()}],
        "p2_bound": p2_bound,
        "reweighted_bound": reweighted_bound,
        "strength": {"continuous": continuous, "contouring": contour_strength,
                     "corrected": stroke_strength, "contouring_ratio": contour_strength / continuous,
                     "corrected_ratio": stroke_strength / continuous},
        "evaluation_error": GainCorrectedMaxError(b_field @ component, evaluation_target),
        "current_potential": (basis @ best["psi"]).tolist(),
        "contours": [loop.tolist() for loop in initial[0]],
        "winding": {"name": "winding", "kind": "coil", "domain": "air", "current": current,
                    "geometry": {"kind": "filaments", "paths": [path.tolist() for path in evaluation_paths]}},
        "manufacturing_note": "The cut start is fixed and the mirror image is not searched. Error may be about 1.5 to 2 times the best achievable.",
        "reproducibility": {"regularization": "folded_tikhonov", "alpha": alpha, "K": k,
                            "p_steps": [2.0] + [PNormSchedule(i)[0] for i in range(len(history) - 1)],
                            "metric_S": metrics[chosen].tolist(), "NullSpace": None,
                            "design_points": len(design), "evaluation_points": len(evaluation),
                            "turns_added_by_correction": corrected_turns - base_turns, "conductor_gap": gap, "Jmax": jmax},
    }
