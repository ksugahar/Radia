"""Layer by layer overhang of triangulated solids built along +Z (lengths in mm).

Face slopes cannot see a sharp edge that lies flatter than its two faces, or a
point that starts in mid-air. Here each slice is compared with the slice one
step below; material that a bridge carries is left out.
"""

import math

import numpy as np

_CELLS = 500  # grid cells along the longer horizontal side, at most
_CELL = 0.12
_STEP = 5  # cells between the compared slices


def _crossings(tri, x, y):
    """Cells and heights where vertical lines through the cell centres meet the surface."""
    cells, heights = [], []
    d = x[1] - x[0]
    for a, b, c in tri:
        e1, e2 = b - a, c - a
        det = e1[0] * e2[1] - e1[1] * e2[0]
        if abs(det) < 1e-12:
            continue
        lo, hi = np.minimum(np.minimum(a, b), c), np.maximum(np.maximum(a, b), c)
        i0, i1 = math.ceil((lo[0] - x[0]) / d), math.floor((hi[0] - x[0]) / d)
        j0, j1 = math.ceil((lo[1] - y[0]) / d), math.floor((hi[1] - y[0]) / d)
        if i1 < i0 or j1 < j0:
            continue
        px = x[i0:i1 + 1, None] - a[0]
        py = y[None, j0:j1 + 1] - a[1]
        u = (px * e2[1] - py * e2[0]) / det
        w = (e1[0] * py - e1[1] * px) / det
        i, j = np.nonzero((u >= 0) & (w >= 0) & (u + w < 1))
        cells.append((i + i0) * len(y) + j + j0)
        heights.append(a[2] + u[i, j] * e1[2] + w[i, j] * e2[2])
    if not cells:
        return np.empty(0, int), np.empty(0)
    cells, heights = np.concatenate(cells), np.concatenate(heights)
    order = heights.argsort()
    return cells[order], heights[order]


def _bridged(below, cells, reach):
    """Cells with support on both sides along one line, as in the face rule."""
    carried = np.zeros(len(cells), bool)
    for angle in np.radians(np.arange(0, 180, 15)):
        step = np.array([math.cos(angle), math.sin(angle)])
        span = np.zeros(len(cells))
        for sign in (1, -1):
            length = np.full(len(cells), np.inf)
            alive = np.ones(len(cells), bool)
            for k in range(1, reach + 1):
                p = np.rint(cells + sign * k * step).astype(int)
                alive &= ((p >= 0) & (p < below.shape)).all(1)
                q = np.where(alive[:, None], p, 0)
                found = alive & below[q[:, 0], q[:, 1]]
                length[found] = k
                alive &= ~found
                if not alive.any():
                    break
            span += length
        carried |= span <= reach
    return carried


def layer_overhang(solids, bridge: float) -> dict:
    """Largest overhang from vertical, in degrees, that no bridge carries.

    An arch such as the top of a round hole counts as a bridge.
    """
    from scipy import ndimage

    vertices = np.concatenate([t.reshape(-1, 3) for t in solids])
    lo, hi = vertices.min(0), vertices.max(0)
    d = max(_CELL, float((hi - lo)[:2].max()) / _CELLS)
    h = _STEP * d
    # a tiny offset keeps the lines off model edges
    x = np.arange(lo[0] + 0.5 * d + 1.37e-4, hi[0], d)
    y = np.arange(lo[1] + 0.5 * d + 2.11e-4, hi[1], d)
    if len(x) < 2 or len(y) < 2:
        return {"max_deg": 0.0, "step_mm": h, "resolution_mm": d}
    surfaces = [_crossings(t, x, y) for t in solids]
    # half steps, so that a short undercut between two slices is seen
    levels = np.arange(lo[2] + 0.05 * d, hi[2], h / 2)
    parity = [np.zeros(len(x) * len(y), bool) for _ in solids]
    done = [0] * len(solids)
    recent, worst, place, bridged = [], 0.0, None, []
    reach = math.ceil(bridge / d) + 1  # end cells, rounding
    for z in levels:
        layer = np.zeros(len(x) * len(y), bool)
        for s, (cells, heights) in enumerate(surfaces):
            end = int(np.searchsorted(heights, z))
            flips = np.bincount(cells[done[s]:end], minlength=len(layer)) % 2 == 1
            parity[s] ^= flips
            done[s] = end
            layer |= parity[s]
        layer = layer.reshape(len(x), len(y))
        if len(recent) == 2:
            below = recent[0]
            if below.any():
                distance = ndimage.distance_transform_edt(~below, sampling=d)
            else:
                distance = np.where(layer, np.inf, 0.0)
            threshold = max(h * math.tan(math.radians(worst)), d)
            cells = np.argwhere(layer & (distance > threshold + 1e-9))
            if len(cells):
                carried = _bridged(below, cells, reach)
                if carried.any():
                    bridged.append(round(float(z), 2))
                cells = cells[~carried]
            if len(cells):
                values = distance[cells[:, 0], cells[:, 1]]
                k = int(values.argmax())
                # the nearest supported cell centre is up to one cell too far
                worst = math.degrees(math.atan(max(values[k] - d / 2, 0) / h))
                i, j = cells[k]
                place = [round(float(v), 2) for v in (x[i], y[j], z)]
        recent = (recent + [layer])[-2:]
    result = {"max_deg": round(worst, 1), "step_mm": round(h, 3), "resolution_mm": round(d, 3)}
    if place:
        result["at"] = place
    if bridged:
        # overhangs left out of max_deg because a bridge carries them
        result["bridged_z"] = [bridged[0], bridged[-1]]
        result["bridged_layers"] = len(bridged)
    return result
