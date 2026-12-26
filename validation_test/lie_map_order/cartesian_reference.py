"""Independent Cartesian reference for the finite-length magnet benchmark."""
import numpy as np
import radia


def cartesian_reference(obj, orbit, states, steps):
    """Track a batch to the exit plane with fixed-step RK4 and event refinement."""
    up = orbit.bend_axis
    rigidity = orbit.magnetic_rigidity * orbit.charge_sign
    start, end = orbit.positions[[0, -1]]
    entrance, exit_axis = orbit.tangents[[0, -1]]
    x_start = np.cross(up, entrance)
    x_end = np.cross(up, exit_axis)
    length = orbit.path_length_stations[-1]
    h = length / steps
    nodes, weights = np.polynomial.legendre.leggauss(16)

    def field(points):
        return np.asarray(radia.Field(obj, "b", points))

    def ay(origin, horizontal, axis, x, y):
        offsets = x[:, None] * (1 + nodes) / 2
        points = origin + offsets[:, :, None] * horizontal + y[:, None, None] * up
        projected = field(points.reshape(-1, 3)).reshape(points.shape) @ axis
        return x * (projected @ weights) / (2 * rigidity)

    x, px, y, py, zeta, delta = np.asarray(states).T
    momentum = 1 + delta
    ky = py - ay(start, x_start, entrance, x, y)
    kz = np.sqrt(momentum**2 - px**2 - ky**2)
    position = start + x[:, None] * x_start + y[:, None] * up
    direction = (px[:, None] * x_start + ky[:, None] * up
                 + kz[:, None] * entrance) / momentum[:, None]
    path = np.zeros(len(states))
    finished = np.zeros(len(states), dtype=bool)

    def rhs(r, u):
        return u, np.cross(u, field(r)) / (rigidity * momentum[:, None])

    def rk4(r, u, ds):
        ds = ds[:, None]
        a, b = rhs(r, u)
        c, d = rhs(r + ds*a/2, u + ds*b/2)
        e, f = rhs(r + ds*c/2, u + ds*d/2)
        g, k = rhs(r + ds*e, u + ds*f)
        return r + ds*(a + 2*c + 2*e + g)/6, u + ds*(b + 2*d + 2*f + k)/6

    for _ in range(2 * steps):
        ds = np.where(finished, 0., h)
        r, u = rk4(position, direction, ds)
        crossing = (~finished) & (((r - end) @ exit_axis) >= 0.)
        if np.any(crossing):
            correction = np.where(crossing, ((end - r) @ exit_axis) / (u @ exit_axis), 0.)
            for _ in range(3):
                r, u = rk4(r, u, correction)
                ds += correction
                correction = np.where(crossing, ((end - r) @ exit_axis) / (u @ exit_axis), 0.)
            finished |= crossing
        position, direction = r, u
        path += ds
        if np.all(finished):
            break
    else:
        raise RuntimeError("Cartesian reference did not reach the exit plane")

    x = (position - end) @ x_end
    y = (position - end) @ up
    return np.column_stack((
        x, momentum * (direction @ x_end), y,
        momentum * (direction @ up) + ay(end, x_end, exit_axis, x, y),
        zeta + path - length, delta))
