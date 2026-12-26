"""Energy-based POD of an eddy-current field whose material follows temperature.

One-dimensional example: a steel layer carries flux driven by a surface
current at x = 0, with zero vector potential at the back. The cell heat and
the port resistance come from the same reduced field, so the power identity
R = sum(cell heat) holds for a real basis of full column rank and every
temperature field. Both are per unit area for a unit rms surface current.
This layer is a small stand-in for the billet described in the topic page.
"""

from __future__ import annotations

import numpy as np

MU0 = 4e-7 * np.pi


def material(celsius):
    """Relative permeability (1 from 770 C) and conductivity (S/m), 0 to 1200 C."""
    t = np.asarray(celsius, dtype=float)
    if not np.all((t >= 0) & (t <= 1200)):
        raise ValueError("temperatures must lie between 0 and 1200 C")
    mur = 1 + 99 * np.maximum(0.0, 1 - (t / 770) ** 4)
    rho = 0.25e-6 + 0.85e-6 * np.minimum(t / 800, 1) + 0.1e-6 * np.maximum(t - 800, 0) / 400
    return mur, 1 / rho


class Layer:
    """Linear finite elements for the vector potential, unit surface current (rms)."""

    def __init__(self, thickness=0.01, cells=200, grading=2.5):
        self.x = thickness * np.linspace(0, 1, cells + 1) ** grading
        self.h = np.diff(self.x)
        self.center = (self.x[1:] + self.x[:-1]) / 2
        self.load = np.eye(1, cells)[0]
        gradient = np.zeros((cells, cells))
        gradient[np.arange(cells), np.arange(cells)] = -1
        gradient[np.arange(cells - 1), np.arange(1, cells)] = 1
        self.gradient = gradient
        self.left = np.eye(cells)
        self.right = np.eye(cells, k=1)

    def cell_forms(self, basis):
        """Stiffness and mass of every cell in the given basis, unit material."""
        g, a, b = self.gradient @ basis, self.left @ basis, self.right @ basis
        stiffness = np.einsum("c,ci,cj->cij", 1 / (MU0 * self.h), g, g)
        mass = np.einsum("c,ci,cj->cij", self.h / 3, a, a) + np.einsum("c,ci,cj->cij", self.h / 3, b, b)
        mass += np.einsum("c,ci,cj->cij", self.h / 6, a, b) + np.einsum("c,ci,cj->cij", self.h / 6, b, a)
        return stiffness, mass


def energy_pod(snapshots, metric, modes):
    """Real basis, orthonormal in the metric, from complex snapshots (columns).

    The metric must be symmetric positive definite. Every real and imaginary
    part is normalized, so each one counts equally.
    """
    if isinstance(modes, bool) or not isinstance(modes, (int, np.integer)) or modes < 1:
        raise ValueError("modes must be a positive integer")
    snapshots = np.asarray(snapshots)
    if snapshots.ndim != 2 or not snapshots.size or not np.isfinite(snapshots).all():
        raise ValueError("snapshots must be a nonempty finite matrix")
    parts = np.hstack([snapshots.real, snapshots.imag])
    norm = np.sqrt(np.einsum("ij,ij->j", parts, metric @ parts))
    if not norm.max() > 0:
        raise ValueError("all snapshots are zero")
    parts = parts[:, norm > 1e-12 * norm.max()] / norm[norm > 1e-12 * norm.max()]
    values, vectors = np.linalg.eigh(parts.T @ metric @ parts)
    order = np.argsort(values)[::-1][:modes]
    if order.size < modes or values[order[-1]] <= 1e-12 * values[order[0]]:
        raise ValueError("fewer independent snapshots than requested modes")
    return parts @ vectors[:, order] / np.sqrt(values[order])


def solve(forms, load, celsius, frequency):
    """Coefficients, port resistance and heat per cell; one temperature per cell."""
    stiffness, mass = forms
    mur, sigma = material(celsius)
    omega = 2 * np.pi * frequency
    k = np.tensordot(1 / mur, stiffness, 1)
    m = np.tensordot(sigma, mass, 1)
    a = np.linalg.solve(k + 1j * omega * m, load)
    heat = omega**2 * sigma * np.einsum("i,cij,j->c", a.conj(), mass, a).real
    return a, (1j * omega * load @ a).real, heat


def restore(fields, observe, noise=10.0):
    """Matrix from coarse observations to cell values (ridge regression).

    There is no intercept, so use temperature rises above ambient. ``noise``
    sets the ridge penalty in the units of the observations.
    """
    if not noise > 0:
        raise ValueError("noise must be positive")
    seen = observe @ fields
    return fields @ np.linalg.solve(seen.T @ seen + noise**2 * np.eye(fields.shape[1]), seen.T)


def demo(modes=(4, 8, 12), frequency=1e4):
    """Errors in percent on temperature fields outside the training set."""
    layer = Layer()

    def field(surface, depth):
        return 20 + (surface - 20) * np.exp(-layer.center / depth)

    full = layer.cell_forms(np.eye(layer.h.size))
    train = [field(s, d) for s in np.linspace(20, 1000, 12) for d in (2e-3, 8e-3)]
    snapshots = np.array([solve(full, layer.load, t, frequency)[0] for t in train]).T
    mur, sigma = material(np.mean(train, axis=0))
    metric = np.tensordot(1 / mur, full[0], 1) + 2 * np.pi * frequency * np.tensordot(sigma, full[1], 1)
    rows = []
    for n in modes:
        basis = energy_pod(snapshots, metric, n)
        reduced = layer.cell_forms(basis)
        worst = np.zeros(3)
        for surface in (430.0, 700.0, 790.0, 930.0):
            t = field(surface, 4e-3)
            _, r, p = solve(full, layer.load, t, frequency)
            _, rn, pn = solve(reduced, basis.T @ layer.load, t, frequency)
            worst = np.maximum(worst, [abs(rn / r - 1), abs(pn - p).sum() / p.sum(), abs(pn.sum() / rn - 1)])
        rows.append((n, *(100 * worst)))
    return rows


if __name__ == "__main__":
    for row in demo():
        print("modes %2d: resistance %.3f %%, heat map %.2f %%, power identity %.1e %%" % row)
