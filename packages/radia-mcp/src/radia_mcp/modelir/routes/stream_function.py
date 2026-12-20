"""Manufacturing geometry for ModelIR stream-function cases."""

import hashlib

import numpy as np

from ...streamfunction.coil_design import WindingFailure


def extract_contours(u, v, potential, level, *, period=None, labels=None):
    """Return oriented, closed marching-squares contours on a parameter grid."""
    u, v, potential = (np.asarray(value, dtype=float) for value in (u, v, potential))
    if potential.shape != (len(u), len(v)) or min(len(u), len(v)) < 2:
        raise ValueError("Potential must match the two surface parameter axes")
    if not np.isfinite(potential).all() or not np.isfinite(level):
        raise ValueError("Contour data must be finite")
    if not (np.all(np.diff(u) > 0) and np.all(np.diff(v) > 0)):
        raise ValueError("Surface parameter axes must be increasing")

    if period is not None:
        if period <= u[-1] - u[0]:
            raise ValueError("Periodic chart samples must exclude the duplicate endpoint")
        u = np.r_[u, u[0] + period]
        potential = np.concatenate((potential, potential[:1]))
        if labels is not None:
            labels = np.concatenate((labels, labels[:1]))
    points, neighbours, directed, lobes = {}, {}, set(), {}
    unique_u = len(u) - (period is not None)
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
                key = tuple(sorted((i % unique_u, j) for i, j in (start, end)))
                if labels is not None:
                    inside = start if (a > level) == (level > 0) else end
                    lobes[key] = int(labels[inside])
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
            raise WindingFailure("A contour reaches the winding-surface boundary")
        successor = next((end for end in neighbours[start] if (start, end) in directed), None)
        if successor is None:
            raise ValueError("Contour orientation is ambiguous")
        path = [start]
        while successor != start:
            candidates = neighbours.pop(successor)
            if len(candidates) != 2:
                raise WindingFailure("A contour reaches the winding-surface boundary")
            previous = path[-1]
            path.append(successor)
            successor = candidates[1] if candidates[0] == previous else candidates[0]
        del neighbours[start]
        points_in_path = np.asarray([points[index] for index in (*path, start)])
        if len(path) >= 3:
            contours.append(points_in_path if labels is None else (lobes[start], points_in_path))
    return contours


def single_stroke(contours, cut_coordinate, *, period=None, gap=0.0):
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
        path = np.roll(loop, -start, axis=0)
        if gap:
            path = np.vstack((path, path[0]))
            if period is not None:
                path[:, 0] = np.unwrap(path[:, 0], period=period)
            length = np.r_[0.0, np.cumsum(np.linalg.norm(np.diff(path, axis=0), axis=1))]
            for trim in np.arange(gap / 2, length[-1] / 2, gap / 8):
                sample = np.r_[trim, length[(length > trim) & (length < length[-1] - trim)],
                               length[-1] - trim]
                cut = np.column_stack([np.interp(sample, length, axis) for axis in path.T])
                difference = cut[-1] - cut[0]
                if period is not None:
                    difference[0] = (difference[0] + period / 2) % period - period / 2
                if np.linalg.norm(difference) >= gap:
                    path = cut
                    break
            else:
                raise WindingFailure("Contour cannot accommodate a gap-wide cut")
        opened.append(path)
    if not opened:
        raise ValueError("Single stroke requires at least one contour")
    opened.sort(key=lambda path: np.linalg.norm(np.diff(path, axis=0), axis=1).sum(), reverse=True)
    return _join_chart_paths(opened, period, gap)


def _lobe_labels(grid, periodic):
    """Label four-connected positive and negative regions of the chart."""
    signs = np.sign(grid)
    labels = np.zeros(grid.shape, dtype=int)
    count = 0
    for start in np.ndindex(grid.shape):
        if not signs[start] or labels[start]:
            continue
        count += 1
        labels[start] = count
        pending = [start]
        while pending:
            i, j = pending.pop()
            for a, b in ((i - 1, j), (i + 1, j), (i, j - 1), (i, j + 1)):
                if periodic:
                    a %= grid.shape[0]
                if (0 <= a < grid.shape[0] and 0 <= b < grid.shape[1]
                        and not labels[a, b] and signs[a, b] == signs[start]):
                    labels[a, b] = count
                    pending.append((a, b))
    return labels


def _axial_contours(u, v, grid, levels):
    """Extract the winding-number-one contours of a theta-invariant potential."""
    rings = []
    values = grid[0]
    for level in levels:
        for j in np.flatnonzero((values[:-1] > level) != (values[1:] > level)):
            fraction = (level - values[j]) / (values[j + 1] - values[j])
            z = v[j] + fraction * (v[j + 1] - v[j])
            axis = u if values[j + 1] > values[j] else u[::-1]
            ring = np.column_stack((np.r_[axis, axis[0]], np.full(len(axis) + 1, z)))
            # Axial lobes wind in opposite directions even when psi has one sign.
            rings.append((int(values[j + 1] > values[j]), ring))
    return rings


def _half_step_levels(grid, turns):
    current = float(np.ptp(grid)) / turns
    if current <= 0:
        raise WindingFailure("The potential has no winding range")
    levels = []
    for sign in (1, -1):
        extent = float(np.max(sign * grid))
        levels.extend(sign * (i + 0.5) * current for i in range(turns)
                      if (i + 0.5) * current < extent)
    return levels, current


def _join_chart_paths(paths, period, gap):
    joined = [paths[0]]
    for path in paths[1:]:
        path = path.copy()
        start = joined[-1][-1]
        if period is not None:
            path[:, 0] += period * round((start[0] - path[0, 0]) / period)
        if gap:
            samples = max(2, int(np.ceil(4 * np.linalg.norm(path[0] - start) / gap)))
            joined.append(np.linspace(start, path[0], samples)[1:-1])
        joined.append(path)
    return np.concatenate(joined)


def _require_turn_count(count, limit, failures):
    if count < limit / 2:
        raise WindingFailure(f"Turn count {count} is below half of N_gap {limit:.9g}: {failures}")


def _max_chart_current(potential, u, v, period=None):
    """Maximum |grad psi| in A/m on the physical contour chart."""
    du, dv = np.gradient(potential, u, v, axis=(0, 1))
    if period is not None:
        wrapped = np.concatenate((potential[-1:], potential, potential[:1]))
        axis = np.r_[u[-1] - period, u, u[0] + period]
        du = np.gradient(wrapped, axis, axis=0)[1:-1]
    return float(np.hypot(du, dv).max())


def _check_chart_spacing(u, v, period, gap):
    steps = np.diff(np.r_[u, u[0] + period]) if period is not None else np.diff(u)
    if max(steps.max(), np.diff(v).max()) > gap / 2 * (1 + 1e-12):
        raise ValueError("Surface grid spacing must be at most half the conductor gap")


def _nested_loops(loops, period):
    def chart(loop):
        result = np.asarray(loop).copy()
        if period is not None:
            result[:, 0] = np.unwrap(result[:, 0], period=period)
        return result

    charts = [chart(loop) for loop in loops]
    areas = [abs(np.sum(a[:-1, 0] * a[1:, 1] - a[1:, 0] * a[:-1, 1])) for a in charts]
    ordered = sorted(zip(areas, charts, strict=True), key=lambda row: row[0], reverse=True)
    for (_, outer), (_, inner) in zip(ordered, ordered[1:]):
        inner = inner.copy()
        if period is not None:
            inner[:, 0] += period * round((outer[:, 0].mean() - inner[:, 0].mean()) / period)
        x, y = inner[:-1].T[:, :, None]
        x0, y0 = outer[:-1].T
        x1, y1 = outer[1:].T
        crossing = (y0 > y) != (y1 > y)
        intersection = x0 + (y - y0) * (x1 - x0) / np.where(y1 != y0, y1 - y0, 1)
        if not np.all(np.count_nonzero(crossing & (x < intersection), axis=1) % 2):
            raise WindingFailure(f"psi has {len(loops)} islands that are not nested")
    return [loop for _, loop in ordered]


def _axial_jog_length(spacing, gap, period):
    """Return the open arc length needed for parallel helical jog clearance."""
    if not np.isfinite(spacing) or spacing <= gap:
        raise WindingFailure(
            f"Axial ring spacing s_min={spacing:.9g} m <= gap={gap:.9g} m; no finite jog length L"
        )
    length = 1.05 * spacing * gap / np.sqrt((spacing - gap) * (spacing + gap))
    if length >= period:
        raise WindingFailure(
            f"Axial ring spacing s_min={spacing:.9g} m requires L={length:.9g} m "
            f"for gap={gap:.9g} m, exceeding usable circumference {period:.9g} m"
        )
    return float(length)


def _chain_axial_rings(tagged, cut, period, mapping, gap):
    ordered = sorted((loop for _, loop in tagged), key=lambda loop: loop[0, 1])
    if len(ordered) < 2:
        raise WindingFailure("Axial jog design requires at least two rings")
    spacing = float(np.diff([loop[0, 1] for loop in ordered]).min())
    length = _axial_jog_length(spacing, gap, period)
    samples = max(2, int(np.ceil(4 * (period - length) / gap)) + 1)
    paths = []
    previous_direction = None
    for loop in ordered:
        direction = np.sign(np.unwrap(loop[:, 0], period=period)[-1] - loop[0, 0])
        if direction == 0:
            raise WindingFailure("An axial contour is not a full ring")
        axis = cut + direction * np.linspace(length / 2, period - length / 2, samples)
        if paths:
            jog_end = paths[-1][-1, 0] + (previous_direction + direction) * length / 2
            axis += period * round((jog_end - axis[0]) / period)
        paths.append(np.column_stack((axis, np.full(samples, loop[0, 1]))))
        previous_direction = direction
    return mapping(_join_chart_paths(paths, None, gap)), {
        "jog_length_m": length, "s_min_m": spacing, "cut_coordinate_m": cut,
    }


def _chain_lobes(tagged, cut, period, mapping, *, gap=0.0):
    lobes = {}
    for label, loop in tagged:
        if label == 0:
            raise WindingFailure("Contour has no signed lobe")
        lobes.setdefault(label, []).append(loop)
    # Preserve the marching-squares orientation in each lobe. The connection
    # runs from the exit of one lobe to the entry of the next.
    return mapping(_join_chart_paths([single_stroke(_nested_loops(loops, period), cut, period=period, gap=gap)
                                      for loops in lobes.values()], period, gap))


def _check_strength(stage, value, limit):
    if not np.isfinite(value) or not np.isfinite(limit) or limit <= 0 or value > limit:
        raise WindingFailure(f"{stage} strength {value:.9g} exceeds or invalidates reweighted bound {limit:.9g}")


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
        BendRadius, GainCorrectedMaxError, MU0, PNormSchedule, Resample, ReweightedDesign, SmoothOpen,
        StrengthBound, TargetCorrection, WindingFailure, WindingGap,
    )

    spec, target = problem.winding_surface, problem.target_field
    u, v = (np.asarray(spec[name], dtype=float) for name in ("u", "v"))
    if min(len(u), len(v)) < 4 or not (np.all(np.diff(u) > 0) and np.all(np.diff(v) > 0)):
        raise ValueError("Expected increasing surface axes with at least four samples")
    mapping = _surface_mapping(spec)
    period = None
    if spec["kind"] == "cylinder":
        circumference = 2 * np.pi * float(spec["radius"])
        if np.isclose(u[-1] - u[0], circumference):
            u = u[:-1]
            period = circumference
        elif spec.get("periodic", False) or np.isclose(u[-1] - u[0] + np.diff(u)[0], circumference):
            period = circumference
    gap, jmax = problem.conductor_gap, problem.jmax
    if not np.isfinite([gap, jmax]).all() or min(gap, jmax) <= 0:
        raise ValueError("Conductor gap and Jmax must be positive")
    fine_u, fine_v = u, v
    stride = int(spec.get("basis_stride", 1))
    if stride < 1:
        raise ValueError("basis_stride must be positive")
    _check_chart_spacing(fine_u, fine_v, period, gap)
    if stride != 1:
        if (len(u) - (period is None)) % stride or (len(v) - 1) % stride:
            raise ValueError("basis_stride must evenly divide the chart intervals")
        u, v = fine_u[::stride], fine_v[::stride]
    design = np.asarray(target["points"], dtype=float)
    evaluation = np.asarray(problem.evaluation_points, dtype=float)
    if any(points.ndim != 2 or points.shape[1] != 3 or not np.isfinite(points).all()
           for points in (design, evaluation)):
        raise ValueError("Expected finite design and evaluation points")
    if set(map(tuple, design)) & set(map(tuple, evaluation)):
        raise ValueError("Design and evaluation points must be disjoint")
    if spec["kind"] == "cylinder":
        local = np.concatenate((design, evaluation)) - np.asarray(spec.get("origin", [0, 0, 0]))
        radial = np.abs(np.linalg.norm(local[:, :2], axis=1) - float(spec["radius"]))
        axial_distance = np.maximum(np.maximum(v[0] - local[:, 2], local[:, 2] - v[-1]), 0)
        closest = float(np.hypot(radial, axial_distance).min())
    else:
        closest = float(np.abs(np.concatenate((design, evaluation))[:, 2] -
                               spec.get("origin", [0, 0, 0])[2]).min())
    if closest < 2 * gap:
        raise ValueError(f"Closest target is {closest:.9g} m from winding surface; require {2 * gap:.9g} m")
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
    axial = bool(spec.get("axisymmetric", False))
    if axial and period is None:
        raise ValueError("Axisymmetric potential requires a full periodic cylinder")
    interior = [(i, j) for i in (range(len(u)) if period is not None else range(1, len(u) - 1)) for j in range(1, len(v) - 1)]
    if axial:
        interior = [(0, j) for j in range(1, len(v) - 1)]
    basis = np.zeros((*grid_shape, len(interior)))
    paths = []
    for column, (i, j) in enumerate(interior):
        if axial:
            basis[:, j, column] = 1
            theta = np.linspace(u[0], u[0] + period, len(fine_u) + 1)
            low, high = (v[j - 1] + v[j]) / 2, (v[j] + v[j + 1]) / 2
            paths.append([
                mapping(np.column_stack((theta, np.full(len(theta), low)))),
                mapping(np.column_stack((theta[::-1], np.full(len(theta), high)))),
            ])
            continue
        basis[i, j, column] = 1
        left = u[i - 1] if i else u[-1] - period
        right = u[i + 1] if i + 1 < len(u) else u[0] + period
        x0, x1 = (left + u[i]) / 2, (u[i] + right) / 2
        y0, y1 = (v[j - 1] + v[j]) / 2, (v[j] + v[j + 1]) / 2
        paths.append([mapping(np.array([(x0, y0), (x1, y0), (x1, y1), (x0, y1), (x0, y0)]))])
    wu, wv = np.gradient(basis, u, v, axis=(0, 1))
    if period is not None:
        extended = np.concatenate((basis[-1:], basis, basis[:1]))
        wu = np.gradient(extended, np.r_[u[-1] - period, u, u[0] + period], axis=0)[1:-1]
    derivatives = np.stack((wu, wv)).reshape(2, -1, len(interior))

    response = np.column_stack([_field(path, 1.0, design, "h") @ component for path in paths])
    base = ACATruncatedSingularValueDecomposition(*response.shape, lambda i, j: response[i, j])
    c, d = base.U * base.S, base.V
    k = target.get("K")
    tolerance = float(target["relative_tolerance"])
    if not np.isfinite(tolerance) or tolerance <= 0:
        raise ValueError("A positive finite relative_tolerance is required")
    metrics = []

    def regularize(weights):
        metric = sum(operator.T @ (weights[:, None] * operator) for operator in derivatives)
        metrics.append({"weights": weights.tolist(),
                        "sha256": hashlib.sha256(metric.astype("<f8").tobytes()).hexdigest()})
        if len(metrics) == 1:
            return RegularizedTSVD.FromMetric(base, metric, NullSpace=None)
        return RegularizedTSVD.FromFactors(c, d, metric, NullSpace=None)

    def contour_grid(potential):
        grid = basis @ potential
        if stride == 1:
            return grid
        along_u = np.stack([np.interp(fine_u, u, row, period=period) for row in grid.T], axis=1)
        return np.stack([np.interp(fine_v, v, row) for row in along_u])

    def max_current(grid):
        return _max_chart_current(grid, fine_u, fine_v, period)

    def density(psi):
        return np.linalg.norm(derivatives @ psi, axis=0)

    def spacing(psi):
        grid = contour_grid(psi)
        return float(np.ptp(grid) / max_current(grid))

    optimization = ReweightedDesign(
        regularize, density, desired / MU0, tolerance, np.ones(np.prod(grid_shape)),
        k_mode=k, spacing=spacing, max_steps=int(target.get("reweight_steps", 4)),
    )
    psi = optimization["psi"]
    chosen = optimization["best_step"]

    def bound(potential):
        grid = contour_grid(potential)
        peak = max_current(grid)
        result = StrengthBound(response @ potential, coordinate, np.ptp(grid), peak, gap)
        result["max_current_density_A_per_m"] = peak
        result["N_gap_levels"] = result["N_gap"]
        result["N_gap"] *= 2 if axial else 1
        return result

    p2_bound = bound(optimization["history"][0]["psi"])
    reweighted_bound = bound(psi)
    level_limit = reweighted_bound["N_gap_levels"]
    turns = int(np.floor(level_limit))
    if turns < 1:
        raise ValueError("The conductor gap leaves no feasible turns")
    leads = []
    for lead in problem.leads:
        coordinates = np.asarray(lead, dtype=float)
        if coordinates.ndim != 2 or len(coordinates) < 2 or coordinates.shape[1] not in (2, 3):
            raise ValueError("A lead needs at least two chart or spatial points")
        if coordinates.shape[1] == 2:
            if period is not None:
                coordinates[:, 0] = np.unwrap(coordinates[:, 0], period=period)
            coordinates = mapping(_join_chart_paths(
                [coordinates[i:i + 1] for i in range(len(coordinates))], period, gap
            ))
        leads.append(coordinates)
    gap_leads = [Resample(lead, h=gap / 2, minimum=7) for lead in leads]

    def wind(potential, n_turns):
        grid = contour_grid(potential)
        peak = max_current(grid)
        if peak > jmax:
            raise WindingFailure(f"Surface current density {peak:.9g} A/m exceeds Jmax {jmax:.9g} A/m")
        levels, current = _half_step_levels(grid, n_turns)
        if current > jmax * gap:
            raise WindingFailure(f'Turn current {current:.9g} A exceeds Jmax times gap {jmax * gap:.9g} A')
        labels = _lobe_labels(grid, period is not None)
        if axial:
            tagged = _axial_contours(fine_u, fine_v, grid, levels)
        else:
            tagged = [item for level in levels
                      for item in extract_contours(fine_u, fine_v, grid, level, period=period, labels=labels)]
        if not tagged:
            raise WindingFailure("The chosen contour levels produce no closed loops")
        cut = float(spec.get("cut_coordinate", u[0]))
        if axial:
            chain, jog = _chain_axial_rings(tagged, cut, period, mapping, gap)
        else:
            chain = _chain_lobes(tagged, cut, period, mapping, gap=gap)
            jog = None
        chain = Resample(chain, h=gap / 4)
        if problem.bend_radius is not None:
            chain = SmoothOpen(chain, radius=problem.bend_radius, h=gap / 4)
            if BendRadius(chain, h=gap / 4) < 1000 * problem.bend_radius:
                raise WindingFailure("The connected winding violates the bend radius")
        if leads:
            ends = (chain[0], chain[-1])
            for lead in leads:
                start, end = lead[0], lead[-1]
                incoming = np.allclose(end, ends[0], atol=gap / 4, rtol=0)
                outgoing = np.allclose(start, ends[1], atol=gap / 4, rtol=0)
                if not (incoming or outgoing):
                    raise WindingFailure("Lead must enter the chain start or leave its end")
        measured_gap = WindingGap([chain], leads=gap_leads, separation=2 * gap, cap=1000 * gap)
        if measured_gap < 1000 * gap:
            raise WindingFailure(f"Connected winding or lead gap {measured_gap:.9g} mm is below {1000 * gap:.9g} mm; jog={jog}")
        return [mapping(loop) for _, loop in tagged], chain, current, len({label for label, _ in tagged}), jog, len(levels)

    def wound_field(winding):
        return _field([winding[1], *leads], winding[2], design, "b") @ component

    failures = {}
    minimum_turns = max(1, int(np.ceil(level_limit / 2)))
    for base_turns in range(turns, minimum_turns - 1, -1):
        try:
            initial = wind(psi, base_turns)
        except WindingFailure as error:
            failures[base_turns] = str(error)
            continue
        break
    else:
        raise WindingFailure(f"No connected winding satisfies the manufacturing constraints at N_gap {reweighted_bound['N_gap']:.9g}: {failures}")
    _require_turn_count(len(initial[0]), reweighted_bound["N_gap"], failures)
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
            except WindingFailure as error:
                failures.setdefault(n_turns, str(error))
                continue
            candidates.append((n_turns, {**row, "winding": winding}))
    scale = float(coordinate @ coordinate)

    def strength(values):
        return float(values @ coordinate) / scale

    limit = reweighted_bound["G_bound"]
    contour_per_amp = strength(_field(initial[0], 1.0, design, "b") @ component)
    _check_strength("Contoured", contour_per_amp, limit)
    uncorrected_per_amp = strength(wound_field(initial)) / initial[2]
    _check_strength("Uncorrected single stroke", uncorrected_per_amp, limit)
    strengths = []
    for count, row in candidates:
        winding = row["winding"]
        value = strength(wound_field(winding)) / winding[2]
        _check_strength("Corrected", value, limit)
        error = GainCorrectedMaxError(wound_field(winding), desired)
        if error <= tolerance:
            strengths.append((value, count, row))
        else:
            failures.setdefault(count, f"Design-point error {error:.9g} exceeds {tolerance:.9g}")
    if not strengths:
        raise WindingFailure(f"No corrected winding meets design-point tolerance {tolerance:.9g}: {failures}")
    stroke_per_amp, corrected_turns, best = max(strengths, key=lambda candidate: candidate[0])
    loops, chain, current, lobe_count, jog, level_count = best["winding"]
    continuous = limit * current
    contour_strength = contour_per_amp * current
    stroke_strength = stroke_per_amp * current
    evaluation_paths = [chain, *leads]
    b_field = _field(evaluation_paths, current, evaluation, "b")
    h_field = _field(evaluation_paths, current, evaluation, "h")
    evaluation_target = gradient * ((evaluation - center) @ direction)
    uncorrected_error = GainCorrectedMaxError(
        _field([initial[1], *leads], initial[2], evaluation, "b") @ component, evaluation_target
    )
    uncorrected_design_error = GainCorrectedMaxError(wound_field(initial), desired)
    return {
        "fields": [{"name": "evaluation", "points": evaluation.tolist(),
                    "B": b_field.tolist(), "H": h_field.tolist()}],
        "p2_bound": p2_bound,
        "reweighted_bound": reweighted_bound,
        "strength": {"continuous": continuous, "contouring": contour_strength,
                     "uncorrected_single_stroke": uncorrected_per_amp * current,
                     "uncorrected_single_stroke_ratio": uncorrected_per_amp / limit,
                     "corrected": stroke_strength, "contouring_ratio": contour_strength / continuous,
                     "corrected_ratio": stroke_strength / continuous},
        "turns_used": len(loops),
        "loop_count": len(loops),
        "lobe_count": lobe_count,
        "axial_jog": jog,
        "N_gap": reweighted_bound["N_gap"],
        "level_count": level_count,
        "loops_per_level": len(loops) / level_count,
        "turn_failures": {str(count * (2 if axial else 1)): reason for count, reason in failures.items() if count > corrected_turns},
        "contoured_evaluation_error": GainCorrectedMaxError(
            _field(initial[0], initial[2], evaluation, "b") @ component, evaluation_target),
        "correction_selected": best["it"] > 0,
        "selected_correction_iteration": best["it"],
        "uncorrected_turn_count": len(initial[0]),
        "uncorrected_design_error": uncorrected_design_error,
        "uncorrected_meets_design_tolerance": uncorrected_design_error <= tolerance,
        "uncorrected_evaluation_error": uncorrected_error,
        "evaluation_error": GainCorrectedMaxError(b_field @ component, evaluation_target),
        "current_potential": (basis @ best["psi"]).tolist(),
        "contours": [loop.tolist() for loop in initial[0]],
        "winding": {"name": "winding", "kind": "coil", "domain": "air", "current": current,
                    "geometry": {"kind": "filaments", "paths": [path.tolist() for path in evaluation_paths]}},
        "manufacturing_note": "The cut start is fixed and the mirror image is not searched. Error may be about 1.5 to 2 times the best achievable.",
        "reproducibility": {"regularization": "folded_tikhonov", "alpha": alpha, "K": k,
                            "p_steps": [2.0] + [PNormSchedule(i)[0] for i in range(len(history) - 1)],
                            "metric_stages": metrics, "metric_selected_stage": chosen,
                            "metric_assembly": "Sum D.T @ diag(weights) @ D for the two chart derivatives; SHA256 of little-endian float64 C-order S.",
                            "NullSpace": None,
                            "design_points": len(design), "evaluation_points": len(evaluation),
                            "turns_added_by_correction": corrected_turns - base_turns, "conductor_gap": gap, "Jmax": jmax},
    }
