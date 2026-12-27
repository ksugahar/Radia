"""Build exact-Hamiltonian maps from a solved magnet field."""
from dataclasses import dataclass, replace
from math import factorial

import numpy as np


@dataclass(frozen=True)
class FieldLieMapStepDifference:
    """Refined minus nominal map and Cartesian exit state."""

    matrix: np.ndarray
    nonlinear_coefficients: np.ndarray
    exit_position: np.ndarray
    exit_tangent: np.ndarray


@dataclass(frozen=True)
class FieldLieMapResult:
    """Map, path length, sampling stations and derivative diagnostics.

    Uncertainty estimates unexplained sphere data for sampled sources. It
    excludes iron contributions and provides no error bound.
    """

    map: object
    path_length: float
    stations: np.ndarray
    field_taylor: np.ndarray
    residual: np.ndarray
    uncertainty: tuple
    step_difference: FieldLieMapStepDifference | None = None


def _field(obj):
    import radia

    return lambda points: radia.Field(obj, "b", points)


def _track_curve(obj, position, tangent, rigidity, length, max_step):
    from .ffag_topopt import _integrate_cartesian_orbit

    state = np.r_[position, tangent / np.linalg.norm(tangent)]
    result = _integrate_cartesian_orbit(
        _field(obj), state, length, rigidity, dense_output=True,
        max_step=max_step, rtol=1e-11, atol=1e-13)
    if not result.success:
        raise RuntimeError(f"design orbit tracking failed: {result.message}")
    return result.sol


def _check_orbit(orbit, stations, states, tolerance):
    displacement = np.linalg.norm(states[:3].T - orbit.positions, axis=1)
    angular = np.linalg.norm(states[3:].T - orbit.tangents, axis=1)
    if np.any(displacement + stations[-1] * angular > tolerance):
        raise ValueError("supplied orbit departs from the tracked trajectory")


def _fit_points(obj, points, normal, rigidity, tolerance):
    from scipy.optimize import least_squares, minimize_scalar
    from .ffag_topopt import _integrate_cartesian_orbit

    offsets = points - points[0]
    if np.max(np.abs(offsets @ normal)) > tolerance:
        raise ValueError("supplied points must lie in the design plane")
    chord_lengths = np.linalg.norm(np.diff(points, axis=0), axis=1)
    if np.any(chord_lengths == 0):
        raise ValueError("consecutive orbit points must differ")
    max_step = float(np.min(chord_lengths))
    total = float(np.sum(chord_lengths))
    along = offsets[1] / chord_lengths[0]
    across = np.cross(normal, along)
    initial_angle = 0.0
    if len(points) >= 3:
        u, v = offsets[2] @ along, offsets[2] @ across
        numerator = u * chord_lengths[0] - (u*u + v*v)
        initial_angle = np.arctan2(numerator * np.sign(v),
                                   abs(v) * chord_lengths[0]) if v else 0.0
    field = _field(obj)

    def integrate(angle, length, dense_output=False):
        tangent = np.cos(angle) * along + np.sin(angle) * across
        trajectory = _integrate_cartesian_orbit(
            field, np.r_[points[0], tangent], length, rigidity,
            dense_output=dense_output, max_step=max_step,
            rtol=1e-11, atol=1e-13)
        if not trajectory.success:
            raise RuntimeError(f"orbit tracking failed: {trajectory.message}")
        return trajectory

    def residual(parameters):
        angle, length_ratio = parameters
        endpoint = integrate(angle, length_ratio * total).y[:3, -1]
        return (endpoint - points[-1]) / total

    fit = least_squares(residual, (initial_angle, 1.0),
                        bounds=([-np.pi/2, 0.5], [np.pi/2, np.inf]),
                        gtol=1e-13, xtol=1e-13, ftol=1e-13)
    length = fit.x[1] * total
    curve = integrate(fit.x[0], length, dense_output=True).sol
    grid = np.linspace(0, length, max(33, 4 * len(points)))
    samples = curve(grid)[:3].T
    previous = 0.0
    for point in points[1:-1]:
        index = int(np.argmin(np.linalg.norm(samples - point, axis=1)))
        lo = grid[max(index - 1, 0)]
        hi = grid[min(index + 1, len(grid) - 1)]
        nearest = minimize_scalar(
            lambda s: np.linalg.norm(curve(s)[:3] - point),
            bounds=(lo, hi), method="bounded", options={"xatol": 1e-13})
        if nearest.fun > tolerance or nearest.x <= previous:
            raise ValueError("supplied orbit departs from the tracked trajectory")
        previous = nearest.x
    if np.linalg.norm(curve(length)[:3] - points[-1]) > tolerance:
        raise ValueError("supplied orbit departs from the tracked trajectory")
    return length, curve


def _rigidity(value):
    value = float(value)
    if not np.isfinite(value) or value == 0:
        raise ValueError("magnetic_rigidity must be finite and nonzero")
    return value


def DesignOrbit(obj, position, tangent, magnetic_rigidity, length, steps,
                normal=(0, 0, 1)):
    """Track a planar reference orbit in metres with signed rigidity in T m."""
    from .accelerator_magnet_topopt import PlanarDesignOrbit
    from .beam import _positive_integer, _real_finite_array

    rigidity = _rigidity(magnetic_rigidity)
    length = float(length)
    if not np.isfinite(length) or length <= 0:
        raise ValueError("length must be finite and positive")
    steps = _positive_integer(steps, "steps")
    position = _real_finite_array(position, "position")
    tangent = _real_finite_array(tangent, "tangent")
    if position.shape != (3,) or tangent.shape != (3,) or not np.any(tangent):
        raise ValueError("position and nonzero tangent must be 3-vectors")
    stations = np.linspace(0, length, 2 * steps + 1)
    curve = _track_curve(obj, position, tangent, rigidity, length, length / (2 * steps))
    positions, tangents = np.split(curve(stations).T, 2, axis=1)
    return PlanarDesignOrbit(
        positions, tangents, abs(rigidity), normal, stations,
        charge_sign=float(np.sign(rigidity)))


def PeriodicDesignOrbit(obj, magnetic_rigidity, cell_angle_rad,
                        initial_radius_m, *, steps=64):
    """Recover a periodic cell orbit about the positive global z axis."""
    from .beam import _positive_integer
    from .ffag_topopt import RecoverPeriodicPlanarClosedOrbit

    rigidity = _rigidity(magnetic_rigidity)
    return RecoverPeriodicPlanarClosedOrbit(
        _field(obj), magnetic_rigidity=abs(rigidity),
        curvature_sign=float(np.sign(rigidity)), cell_angle_rad=cell_angle_rad,
        initial_radius_m=initial_radius_m,
        n_segments=2 * _positive_integer(steps, "steps"),
        compute_transfer=False).orbit


def _check_break_fields(obj, positions, tangents, widths):
    """Detect a field jump by checking whether the side difference contracts."""
    distance = np.minimum(widths[:-1], widths[1:]) * 1e-4
    offset = (tangents * distance[:, None])[:, None, :]
    ratios = np.array([-1., 1., -.01, .01])[None, :, None]
    probes = positions[:, None, :] + offset * ratios
    samples = np.asarray(_field(obj)(probes.reshape(-1, 3))).reshape(probes.shape)
    outer = np.linalg.norm(samples[:, 1] - samples[:, 0], axis=1)
    inner = np.linalg.norm(samples[:, 3] - samples[:, 2], axis=1)
    roundoff = 1e-9 * np.maximum(1., np.max(np.linalg.norm(samples, axis=2), axis=1))
    if np.any(inner > np.maximum(roundoff, .25 * outer)):
        raise ValueError("magnetic field is discontinuous at a break")


def LieMapFromField(obj, orbit, order=6, radius=None, breaks=(), *,
                    magnetic_rigidity=None, normal=(0, 0, 1),
                    orbit_tolerance=1e-7, reference_beta=1.0,
                    orbit_tolerance_per_m=1e-9, compare_steps=False):
    """Build a Lie map about a planar orbit in the air.

    For an array of points, supply signed magnetic rigidity. Distances along
    the tracked curve give path stations after fitting the entrance tangent.
    Supply PlanarDesignOrbit for explicit curved path stations and tangents.
    Each supplied position must agree with the tracked trajectory within
    orbit_tolerance metres, including the tangent discrepancy scaled by
    path length. Breaks are interior distances in metres in smooth,
    source-free neighborhoods. Shared endpoint jets cannot model hard edges.
    For sampled sources, radius is the derivative sphere radius in metres.

    The orbit check evaluates the field at one point per call, about twelve
    calls per interval of equally spaced stations. An array of points takes several times
    more calls than a PlanarDesignOrbit because its entrance tangent is fitted.
    In a long, strongly unstable field, amplified rounding can exceed
    orbit_tolerance for a correct orbit computed elsewhere. DesignOrbit from
    the same entrance is tracked in the same way and normally passes; compare
    its exit with yours, because the same rounding limits both.

    Set compare_steps=True for differences computed with twice the map steps
    per interval and half the tracking step bound. These differences show
    step sensitivity. The comparison applies no acceptance threshold. A
    small difference does not prove convergence: a field gradient that
    vanishes at the stations of both maps stays unseen.
    """
    from .accelerator_magnet_topopt import PlanarDesignOrbit
    from .beam import _positive_integer, _real_finite_array

    order = _positive_integer(order, "order")
    if order > 6:
        raise ValueError("order must be from 1 to 6")
    orbit_tolerance = float(orbit_tolerance)
    if not np.isfinite(orbit_tolerance) or orbit_tolerance <= 0:
        raise ValueError("orbit_tolerance must be finite and positive")
    if isinstance(orbit, PlanarDesignOrbit):
        if magnetic_rigidity is not None:
            raise ValueError("magnetic_rigidity is already specified by the orbit")
        if orbit.charge_sign is None:
            raise ValueError("PlanarDesignOrbit must specify charge_sign")
        rigidity = orbit.magnetic_rigidity * orbit.charge_sign
        supplied = (orbit.path_length_stations if orbit.path_length_stations is not None
                    else np.r_[0.0, np.cumsum(orbit.segment_lengths)])
        length = float(supplied[-1])
        tracking_step = float(np.max(np.diff(supplied)))
        curve = _track_curve(obj, orbit.positions[0], orbit.tangents[0],
                             rigidity, length, tracking_step)
        _check_orbit(orbit, supplied, curve(supplied), orbit_tolerance)
        normal = orbit.bend_axis
        count = len(supplied)
    else:
        if magnetic_rigidity is None:
            raise ValueError("magnetic_rigidity is required for an array of points")
        rigidity = _rigidity(magnetic_rigidity)
        points = _real_finite_array(orbit, "orbit")
        normal = _real_finite_array(normal, "normal")
        if points.ndim != 2 or points.shape[1] != 3 or len(points) < 2:
            raise ValueError("orbit points must have shape (n, 3), n >= 2")
        if normal.shape != (3,) or not np.any(normal):
            raise ValueError("normal must be a nonzero 3-vector")
        normal = normal / np.linalg.norm(normal)
        length, curve = _fit_points(obj, points, normal, rigidity, orbit_tolerance)
        count = len(points)
        tracking_step = float(np.min(np.linalg.norm(np.diff(points, axis=0), axis=1)))

    interior = _real_finite_array(breaks, "breaks")
    if interior.ndim != 1:
        raise ValueError("breaks must be a one-dimensional sequence")
    edges = np.r_[0.0, interior, length]
    widths = np.diff(edges)
    if np.any(widths <= 0):
        raise ValueError("breaks must be strictly increasing inside the path")
    steps = np.maximum(1, np.rint(widths / length * (count - 1) / 2)).astype(int)
    settings = (obj, edges, widths, normal, rigidity, order, radius,
                reference_beta, orbit_tolerance_per_m)
    result, tracked = _build_map(*settings, steps, curve)
    if not compare_steps:
        return result

    refined_curve = _track_curve(
        obj, tracked.positions[0], tracked.tangents[0], rigidity,
        length, tracking_step / 2)
    refined, refined_orbit = _build_map(*settings, 2 * steps, refined_curve)
    nonlinear = result.map.exponents.sum(axis=1) >= 2
    difference = FieldLieMapStepDifference(
        refined.map.matrix - result.map.matrix,
        (refined.map.coefficients - result.map.coefficients)[:, nonlinear],
        refined_orbit.positions[-1] - tracked.positions[-1],
        refined_orbit.tangents[-1] - tracked.tangents[-1])
    return replace(result, step_difference=difference)


def _build_map(obj, edges, widths, normal, rigidity, order, radius,
               reference_beta, orbit_tolerance_per_m, steps, curve):
    import radia
    from .accelerator_magnet_topopt import PlanarDesignOrbit
    from .beam import LieMap

    ends = np.r_[0, np.cumsum(2 * steps)]
    stations = np.concatenate([
        np.linspace(start, stop, 2 * count, endpoint=False)
        for start, stop, count in zip(edges[:-1], edges[1:], steps, strict=True)
    ] + [edges[-1:]])
    positions, tangents = np.split(curve(stations).T, 2, axis=1)
    tracked = PlanarDesignOrbit(
        positions, tangents, abs(rigidity), normal, stations,
        charge_sign=float(np.sign(rigidity)))
    tangent = tracked.tangents
    if len(edges) > 2:
        indices = ends[1:-1]
        _check_break_fields(obj, tracked.positions[indices], tangent[indices], widths)
    horizontal = np.cross(tracked.bend_axis, tangent)
    horizontal /= np.linalg.norm(horizontal, axis=1)[:, None]
    frames = np.stack((horizontal, np.cross(tangent, horizontal), tangent), axis=1)

    diagnostics = radia.FieldDerivatives(
        obj, "b", tracked.positions, order=order, radius=radius,
        frames=frames)
    taylor = np.zeros((len(stations), 3, order + 1, order + 1))
    for degree, tensor in enumerate(diagnostics["derivatives"]):
        for i in range(degree + 1):
            j = degree - i
            entry = (slice(None), slice(None)) + (0,) * i + (1,) * j
            taylor[:, :, i, j] = tensor[entry] / (factorial(i) * factorial(j))

    result = None
    for left, right, width in zip(ends[:-1], ends[1:], widths, strict=True):
        segment = LieMap(taylor[left:right + 1], width, rigidity, order,
                         reference_beta, orbit_tolerance_per_m)
        result = segment if result is None else segment @ result
    return (FieldLieMapResult(result, float(edges[-1]), stations, taylor,
                             diagnostics["residual"], tuple(diagnostics["uncertainty"])), tracked)
