"""Axisymmetric ring example for energy-based POD with surface snapshots."""

try:
    import numpy as np
    from scipy.special import ellipkm1, ellipe
except ImportError:
    np = None

MU = 4e-7 * 3.141592653589793
SIGMA = 5.8e7
HALF_SIDE = 0.001
RADIUS = 0.015


def mutual(radius, other_radius, offset):
    """Neumann integral around two circular filaments."""
    distance_squared = (radius + other_radius)**2 + offset**2
    complement = ((radius - other_radius)**2 + offset**2) / distance_squared
    parameter = 4 * radius * other_radius / distance_squared
    return MU * np.sqrt(radius * other_radius / parameter) * (
        (2 - parameter) * ellipkm1(complement) - 2 * ellipe(parameter)
    )


def rectangular_self(radius, width, height):
    """Local logarithmic approximation to the section-averaged self term."""
    log_distance = (
        np.log(np.hypot(width, height))
        - (height / width)**2 / 12 * np.log1p((width / height)**2)
        - (width / height)**2 / 12 * np.log1p((height / width)**2)
        + 2 * height / (3 * width) * np.arctan(width / height)
        + 2 * width / (3 * height) * np.arctan(height / width)
        - 25 / 12
    )
    return MU * radius * (np.log(8 * radius) - 2 - log_distance)


def omega(ratio):
    return 2 * (ratio / HALF_SIDE)**2 / (MU * SIGMA)


class Ring:
    """Filament cell currents, with an optional reflected opposite-current ring."""

    def __init__(self, n, gap=None):
        if np is None:
            raise ImportError("The conductor example requires NumPy and SciPy.")
        if n < 2:
            raise ValueError("Use at least two cells per side.")
        self.n = n
        edges = -HALF_SIDE * np.cos(np.linspace(0, np.pi, n + 1))
        centers = (edges[1:] + edges[:-1]) / 2
        x, z = np.meshgrid(centers, centers, indexing="ij")
        w, h = np.meshgrid(np.diff(edges), np.diff(edges), indexing="ij")
        self.radius, self.z = RADIUS + x.ravel(), z.ravel()
        r, z, w, h = self.radius, self.z, w.ravel(), h.ravel()
        self.area = w * h
        self.resistance = 2 * np.pi * r / (SIGMA * self.area)
        self.dc = self.area / r
        self.inductance = self._assemble(r, z, w, h)
        if gap is not None:
            # Reflection makes the opposite-current problem a single block L-M.
            separation = 2 * HALF_SIDE + gap
            for start in range(0, len(r), 128):
                block = slice(start, start + 128)
                self.inductance[block] -= mutual(
                    r[block, None], r, z[block, None] + z - separation
                )
        outer = np.zeros((n, n), dtype=bool)
        lengths = np.zeros((n, n))
        outer[[0, -1], :] = True
        outer[:, [0, -1]] = True
        lengths[[0, -1], :] += h.reshape(n, n)[[0, -1], :]
        lengths[:, [0, -1]] += w.reshape(n, n)[:, [0, -1]]
        self.outer = np.flatnonzero(outer.ravel())
        self.lengths = lengths.ravel()[self.outer]

    @staticmethod
    def _assemble(r, z, w, h):
        matrix = np.empty((len(r), len(r)))
        nodes, weights = np.polynomial.legendre.leggauss(4)
        nodes, weights = nodes / 2, weights / 2
        columns = np.arange(len(r))
        for start in range(0, len(r), 128):
            stop = min(start + 128, len(r))
            rows = np.arange(start, stop)
            offset = z[rows, None] - z
            diagonal = rows[:, None] == columns
            # Supply finite offsets for the entries replaced by the self term.
            block = mutual(r[rows, None], r, np.where(diagonal, 1, offset))
            near = ((abs(r[rows, None] - r) < 1.25 * (w[rows, None] + w))
                    & (abs(offset) < 1.25 * (h[rows, None] + h)) & ~diagonal)
            i, j = np.nonzero(near)
            k = rows[i]
            integral = np.zeros(len(i))
            for a, wa in zip(nodes, weights):
                for b, wb in zip(nodes, weights):
                    for c, wc in zip(nodes, weights):
                        for d, wd in zip(nodes, weights):
                            integral += wa * wb * wc * wd * mutual(
                                r[k] + a * w[k], r[j] + c * w[j],
                                offset[i, j] + b * h[k] - d * h[j],
                            )
            block[i, j] = integral
            block[np.arange(len(rows)), rows] = rectangular_self(r[rows], w[rows], h[rows])
            matrix[start:stop] = block
        return (matrix + matrix.T) / 2

    def loads(self, ratio):
        return np.column_stack([
            np.ones_like(self.radius), -1j * omega(ratio) * np.pi * self.radius**2,
        ])

    def full(self, ratio):
        system = 1j * omega(ratio) * self.inductance
        system.flat[::len(self.radius) + 1] += self.resistance
        return np.linalg.solve(system, self.loads(ratio))

    def surface(self, ratio):
        delta = HALF_SIDE / ratio
        resistance = 2 * np.pi * self.radius[self.outer] / (SIGMA * delta * self.lengths)
        matrix = (1 + 1j) * np.diag(resistance)
        matrix += 1j * omega(ratio) * self.inductance[np.ix_(self.outer, self.outer)]
        return np.linalg.solve(matrix, self.loads(ratio)[self.outer]), resistance

    def snapshots(self, training=(3, 5)):
        n = self.n
        x = (self.radius - RADIUS).reshape(n, n, 1)
        z = self.z.reshape(n, n, 1)
        columns = []
        for ratio in training:
            currents, _ = self.surface(ratio)
            trace = np.zeros((n*n, 2), dtype=complex)
            trace[self.outer] = currents / self.lengths[:, None]
            trace = trace.reshape(n, n, 2)
            decay = (1 + 1j) * ratio / HALF_SIDE
            j = decay * (
                trace[:1] * np.exp(-decay * (HALF_SIDE + x))
                + trace[-1:] * np.exp(-decay * (HALF_SIDE - x))
                + trace[:, :1] * np.exp(-decay * (HALF_SIDE + z))
                + trace[:, -1:] * np.exp(-decay * (HALF_SIDE - z))
            )
            cell_currents = self.area[:, None] * j.reshape(n*n, 2)
            columns.extend([cell_currents.real, cell_currents.imag])
        return np.column_stack(columns)

    def polynomials(self):
        x, z = (self.radius - RADIUS) / HALF_SIDE, self.z / HALF_SIDE
        return self.area[:, None] * np.column_stack([np.ones_like(x), x, z, x*x, x*z, z*z])

    def orthogonalize(self, columns):
        scale = np.sqrt(self.resistance)[:, None]
        scaled = scale * columns
        norms = np.linalg.norm(scaled, axis=0)
        weighted = scaled[:, norms > 0] / norms[norms > 0]
        modes, values, _ = np.linalg.svd(weighted, full_matrices=False)
        return modes[:, values > 1e-9 * values[0]] / scale

    def projected_operators(self, basis):
        return basis.T @ (self.resistance[:, None] * basis), basis.T @ self.inductance @ basis

    def reduced(self, ratio, basis):
        resistance, inductance = self.projected_operators(basis)
        return basis @ np.linalg.solve(
            resistance + 1j * omega(ratio) * inductance, basis.T @ self.loads(ratio)
        )

    def pod(self, basis, rank, training=(0.5, 1, 2, 3.5, 5)):
        dc = self.dc / np.linalg.norm(np.sqrt(self.resistance) * self.dc)
        scale = np.sqrt(self.resistance)[:, None]
        snapshots = []
        for ratio in training:
            weighted = scale * self.reduced(ratio, basis)
            weighted /= np.linalg.norm(weighted, axis=0)
            snapshots.extend([weighted.real, weighted.imag])
        states = np.column_stack(snapshots)
        prefix = scale[:, 0] * dc
        states -= prefix[:, None] * (prefix @ states)
        modes, _, _ = np.linalg.svd(states, full_matrices=False)
        return np.column_stack([dc, modes[:, :rank - 1] / scale])

    def observables(self, currents, resistance=None):
        if resistance is None:
            resistance = self.resistance
        impedance = 1 / currents[:, 0].sum()
        loss = resistance @ abs(currents[:, 1])**2
        return np.array([impedance.real, impedance.imag, loss])

    def dc_resistance(self):
        log_ratio = np.log((RADIUS + HALF_SIDE) / (RADIUS - HALF_SIDE))
        return 2 * np.pi / (SIGMA * 2 * HALF_SIDE * log_ratio)
