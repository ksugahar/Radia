"""Integrals of radia.Field over a line segment and over a rectangle."""
import numpy as np

import radia

_LINE_TOLERANCE = 1e-9        # change by the last bisection over the integral of the magnitude
_FORCE_TOLERANCE = 1e-4
_LINE_NODES = 12
_FORCE_NODES = 8
_START_CELLS = 16
_MAX_ROUNDS = 60
_MAX_POINTS = 4000000          # field points in one round
_SINGULAR_ROUND = 16          # by then a jump has lost 2^-8 of its cell's share since half as many rounds


class ForceSurface:
    """Rectangle in the plane z = center[2] with sides size = (x, y) and normal +z."""

    def __init__(self, center, size):
        self.center = np.array(center, float)
        self.size = np.array(size, float)
        if self.center.shape != (3,) or self.size.shape != (2,):
            raise ValueError("ForceSurface requires three center coordinates and two dimensions")
        if not np.all(np.isfinite([*self.center, *self.size])) or np.any(self.size <= 0):
            raise ValueError("ForceSurface requires finite coordinates and positive dimensions")


def _adapt(integrand, low, high, order, tolerance, what):
    """Integrate vector-valued integrand(points) over boxes [low, high], bisecting every direction.

    A box is accepted when its rule and the rules on its halves agree. Jumps of the integrand are
    resolved by bisection. Raises when the requested agreement is not reached, or when a box keeps its
    share of the magnitude while it shrinks, as at a line current.
    """
    line, line_weights = np.polynomial.legendre.leggauss(order)
    line, line_weights = (line + 1) / 2, line_weights / 2
    dimension = low.shape[1]
    nodes = np.stack(np.meshgrid(*[line] * dimension, indexing="ij"), -1).reshape(-1, dimension)
    weights = np.prod(np.stack(np.meshgrid(*[line_weights] * dimension, indexing="ij"), -1), -1).ravel()
    corners = np.stack(np.meshgrid(*[[0., .5]] * dimension, indexing="ij"), -1).reshape(-1, dimension)

    def rule(low, high):
        size = high - low
        points = low[:, None, :] + nodes * size[:, None, :]
        values = integrand(points.reshape(-1, dimension))
        if not np.all(np.isfinite(values)):
            raise RuntimeError(f"radia.{what}: the field is not finite on the path or surface")
        values = values.reshape(len(low), len(nodes), *values.shape[1:])
        measure = np.prod(size, axis=1)
        shape = (-1,) + (1,) * (values.ndim - 2)
        magnitude = np.sqrt(np.sum(values**2, axis=-1))
        return (np.einsum("n,cn...->c...", weights, values) * measure.reshape(shape),
                np.einsum("n,cn...->c...", weights, magnitude) * measure.reshape(shape[:1] + shape[2:]))

    coarse, magnitude = rule(low, high)
    total = np.zeros(coarse.shape[1:])
    accepted_error = np.zeros(magnitude.shape[1:])
    accepted_magnitude = np.zeros(magnitude.shape[1:])
    largest = []
    for _ in range(_MAX_ROUNDS):
        if len(low) * len(corners) * len(nodes) > _MAX_POINTS:
            break
        size = (high - low) / 2
        child_low = (low[:, None, :] + corners * (high - low)[:, None, :]).reshape(-1, dimension)
        child_high = child_low + np.repeat(size, len(corners), axis=0)
        fine, fine_magnitude = rule(child_low, child_high)
        grouped = fine.reshape(len(low), len(corners), *fine.shape[1:])
        grouped_magnitude = fine_magnitude.reshape(len(low), len(corners), *fine_magnitude.shape[1:])
        error = np.sqrt(np.sum((grouped.sum(axis=1) - coarse)**2, axis=-1))
        scale = accepted_magnitude + grouped_magnitude.sum(axis=(0, 1))
        allowed = tolerance * scale - accepted_error
        done = np.all(error <= allowed / (2 * len(low)), axis=tuple(range(1, error.ndim)))
        if np.all(error.sum(axis=0) <= allowed):
            done[:] = True
        total += grouped[done].sum(axis=(0, 1))
        accepted_error += error[done].sum(axis=0)
        accepted_magnitude += grouped_magnitude[done].sum(axis=(0, 1))
        if done.all():
            return total
        keep = np.repeat(~done, len(corners))
        low, high, coarse = child_low[keep], child_high[keep], fine[keep]
        largest.append(np.max(fine_magnitude[keep], axis=0))
        if len(largest) > _SINGULAR_ROUND and np.any(
                largest[-1] > 0.05 * largest[-1 - _SINGULAR_ROUND // 2]):
            break
    raise RuntimeError(
        f"radia.{what} did not converge to a relative change of {tolerance:g}. "
        "The path or surface may touch a line current or an edge where the field is singular")


def _reject_line_current(obj, points, direction, length):
    """Raise when points on the path lie on a line current: the field near them grows as 1/distance."""
    first = np.cross(direction, np.eye(3)[np.argmin(np.abs(direction))])
    first /= np.linalg.norm(first)
    for side in (first, np.cross(direction, first)):
        near, nearer = (np.linalg.norm(np.asarray(radia.Field(
            obj, "h", points + distance * length * side), float).reshape(-1, 3), axis=1)
            for distance in (1e-6, 1e-7))
        if np.any(nearer > 5 * near):
            raise RuntimeError("radia.IntegrateField: the path runs along a line current")


def _refined_near(low, high, centers, reach):
    """Bisect boxes that hold the projection of an element until they are not much larger than its reach."""
    corners = np.stack(np.meshgrid([0., .5], [0., .5], indexing="ij"), -1).reshape(-1, 2)
    for _ in range(20):
        size = high - low
        near = np.zeros(len(low), dtype=bool)
        for part in np.array_split(np.arange(len(centers)), max(1, len(centers) * len(low) // 2000000)):
            inside = np.all((centers[part] >= low[:, None]) & (centers[part] <= high[:, None]), axis=2)
            near |= np.any(inside & (np.max(size, axis=1)[:, None] > 4 * reach[part]), axis=1)
        if not near.any():
            break
        child_low = (low[near][:, None] + corners * size[near][:, None]).reshape(-1, 2)
        child_high = child_low + np.repeat(size[near] / 2, 4, axis=0)
        low, high = np.concatenate((low[~near], child_low)), np.concatenate((high[~near], child_high))
    return low, high


def _centers(source):
    """Centers and sizes of the elements whose native geometry reports them, in world coordinates."""
    from ._object_state import placement

    found = []

    def walk(owner, move):
        own = placement(owner)
        if own is not None:
            move = move @ own
        if isinstance(owner, radia.Compound):
            for member in owner.members:
                walk(member, move)
        elif isinstance(owner, (radia.Hexahedron, radia.Tetrahedron, radia.Prism)):
            # The element center already includes the element's own transformation.
            outer = move if own is None else move @ np.linalg.inv(own)
            found.append((*(outer[:3, :3] @ np.array(owner.center) + outer[:3, 3]), owner.volume**(1 / 3)))
    if isinstance(source, radia.Object):
        walk(source, np.eye(4))
    return np.array(found).reshape(-1, 4)


def _selectors(field):
    components = []
    index = 0
    text = str(field).lower()
    while index < len(text):
        kind = text[index]
        if kind not in "bh":
            raise ValueError("Integral field selector supports b and h with optional x, y or z")
        index += 1
        if index < len(text) and text[index] in "xyz":
            components.append((kind, "xyz".index(text[index])))
            index += 1
        else:
            components.extend((kind, axis) for axis in range(3))
    if not components:
        raise ValueError("Integral field selector must include b or h")
    return components


def IntegrateField(obj, field, p1, p2):
    """Integrate components of B or H along the segment from p1 to p2.

    ``field`` is ``"b"``, ``"h"``, one component such as ``"bz"``, or several in one string such as
    ``"bh"`` or ``"bxhz"``. Returns one float for one component and otherwise a list, in T m for B
    and in A for H. The integral of ``radia.Field`` is refined until bisecting the intervals changes it
    by at most 1e-9 of the integral of the field magnitude. Faces of magnets and iron on the way are
    allowed. The integral through or along a line current is not defined and raises. A
    ``radia.BackgroundField`` that is nonzero only in a small part of the path can be missed: integrate
    over that part.
    """
    components = _selectors(field)
    start, stop = (np.asarray(point, float) for point in (p1, p2))
    if start.shape != (3,) or stop.shape != (3,) or not np.all(np.isfinite([start, stop])):
        raise ValueError("Points must have three finite coordinates")
    length = float(np.linalg.norm(stop - start))
    if length == 0.0:
        integral = {"b": np.zeros(3), "h": np.zeros(3)}
    else:
        direction = (stop - start) / length
        breaks = [np.linspace(0, 1, _START_CELLS + 1)]
        elements = _centers(obj)
        if len(elements):
            along = (elements[:, :3] - start) @ direction
            distance = np.linalg.norm(elements[:, :3] - start - along[:, None] * direction, axis=1)
            reach = np.maximum(distance, elements[:, 3])
            near = np.concatenate([along, along - reach, along + reach]) / length
            breaks.append(np.unique(np.round(near[(near > 0) & (near < 1)] * 1024) / 1024))
        breaks = np.unique(np.concatenate(breaks))[:, None]
        kinds = sorted({kind for kind, _ in components})

        def integrand(position):
            points = start + position * (stop - start)
            return np.stack([np.asarray(radia.Field(obj, kind, points), float).reshape(-1, 3)
                             for kind in kinds], axis=1)
        middle = start + (breaks[:-1] + breaks[1:]) / 2 * (stop - start)
        _reject_line_current(obj, middle, direction, length)
        values = _adapt(integrand, breaks[:-1], breaks[1:], _LINE_NODES, _LINE_TOLERANCE, "IntegrateField") * length
        integral = dict(zip(kinds, values, strict=True))
    result = [float(integral[kind][axis]) for kind, axis in components]
    return result[0] if len(result) == 1 else result


def Force(obj, surface):
    """Integrate the Maxwell stress over a ForceSurface and return the force in newtons.

    F = integral of ((B.n) B - |B|^2 n / 2) / mu0 with n = +z. The result is the force on the material
    on the -z side when the rectangle is large enough to close the surface. The integral of
    ``radia.Field`` is refined until bisecting the cells changes it by at most 1e-4 of the integral
    of the stress magnitude.
    """
    if not isinstance(surface, ForceSurface):
        raise TypeError("Force requires a surface created with ForceSurface")
    low = surface.center[:2] - surface.size / 2
    edges = [np.linspace(0, 1, 5)] * 2
    start = np.stack(np.meshgrid(*[edge[:-1] for edge in edges], indexing="ij"), -1).reshape(-1, 2)

    def stress(position):
        points = np.column_stack((low + position * surface.size,
                                  np.full(len(position), surface.center[2])))
        field = np.asarray(radia.Field(obj, "b", points), float).reshape(-1, 3)
        traction = field[:, 2:] * field / radia.MU0
        traction[:, 2] -= 0.5 * np.sum(field**2, axis=1) / radia.MU0
        return traction
    stop = start + .25
    elements = _centers(obj)
    if len(elements):
        reach = np.maximum(np.abs(elements[:, 2] - surface.center[2]), elements[:, 3])
        start, stop = _refined_near(start, stop, (elements[:, :2] - low) / surface.size,
                                    reach / np.min(surface.size))
    return _adapt(stress, start, stop, _FORCE_NODES, _FORCE_TOLERANCE, "Force") * float(np.prod(surface.size))
