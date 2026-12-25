"""Synthetic reduced magnetization solve with a saturating inverse law."""

try:
    import numpy as np
except ImportError:
    np = None


def _require_numpy():
    if np is None:
        raise ImportError("The saturating iron example requires NumPy.")


def _check(chi, ms, **arrays):
    if not (0 < chi < np.inf and 0 < ms < np.inf):
        raise ValueError("chi and ms must be positive and finite.")
    for name, values in arrays.items():
        if not np.all(np.isfinite(values)):
            raise ValueError(f"{name} must be finite.")


def _norm(vector):
    """Euclidean norm whose squares neither overflow nor underflow."""
    largest = np.max(np.abs(vector))
    return 0.0 if largest == 0 else largest * np.linalg.norm(vector / largest)


def _inside(points, ms):
    """Test |M| < ms; large components are refused before they are squared."""
    return bool(np.all(np.abs(points) < ms)
                and np.all(np.linalg.norm(points, axis=-1) < ms))


def _material(points, chi, ms):
    radii = np.linalg.norm(points, axis=-1)
    gap = 1 - radii / ms
    if not np.all(gap > 0):
        raise ValueError("Magnetization must satisfy |M| < Ms.")
    unit = np.divide(points, radii[..., None], out=np.zeros_like(points),
                     where=radii[..., None] > 0)
    return radii, gap, unit, 1 / (chi * gap)


def material(state, chi=2.0, ms=1.0):
    """Return the field, tangent and secant inverse susceptibility at one point."""
    _require_numpy()
    state = np.asarray(state, dtype=float)
    _check(chi, ms, state=state)
    radius, gap, unit, nu = _material(state, chi, ms)
    return nu * state, nu * (np.eye(3) + radius / (ms * gap) * np.outer(unit, unit)), nu


def solve(coupling, weights, basis, load, *, method="plain", start=None,
          chi=2.0, ms=1.0, tolerance=1e-10, max_steps=150):
    """Return reduced coordinates, accepted steps and convergence status.

    basis has shape (points, 3, modes). Methods plain, common and separate
    select Newton or the two step fraction choices for the secant unknown.
    """
    _require_numpy()
    if method not in ("plain", "common", "separate"):
        raise ValueError(f"Unknown iteration method {method!r}.")
    coupling, weights, basis, load = (
        np.asarray(values, dtype=float) for values in (coupling, weights, basis, load))
    state = np.zeros_like(load) if start is None else np.array(start, dtype=float)
    _check(chi, ms, coupling=coupling, weights=weights, basis=basis, load=load, start=state)
    flat_basis = basis.reshape(-1, len(load))

    def evaluate(coordinates):
        points = basis @ coordinates
        radius, gap, unit, nu = _material(points, chi, ms)
        linear = coupling @ coordinates
        magnetic = flat_basis.T @ (weights[:, None] * nu[:, None] * points).ravel()
        residual = linear + magnetic - load
        x = radius / ms
        # Use the first terms of -log(1-x)-x when subtraction loses precision.
        density = np.where(x < 1e-4, x**2 * (0.5 + x * (1/3 + x/4)),
                           -np.log1p(-x) - x)
        energy = coordinates @ (0.5 * linear - load) + ms**2 / chi * (weights @ density)
        scale = max(_norm(load), _norm(linear) + _norm(magnetic))
        return residual, energy, scale, radius, gap, unit, nu

    if not _inside(basis @ state, ms):
        raise ValueError("Initial magnetization must satisfy |M| < Ms.")
    current = evaluate(state)
    secants = current[-1].copy()
    for step in range(max_steps + 1):
        residual, energy, scale, radius, gap, unit, nu = current
        norm = _norm(residual)
        if norm <= tolerance * scale < np.inf:
            return state, step, True
        if step == max_steps:
            break

        weighted_secant = weights * (nu if method == "plain" else secants)
        radial_basis = np.einsum("pi,pij->pj", unit, basis)
        tangent = coupling + flat_basis.T @ (np.repeat(weighted_secant, 3)[:, None] * flat_basis)
        tangent += radial_basis.T @ ((weighted_secant * radius / (ms * gap))[:, None] * radial_basis)
        direction = np.linalg.solve(tangent, -residual)

        # Eliminate the linearized constraint s*chi*(1-|M|/Ms) = 1.
        # Its affine correction leaves the original residual on the right.
        dual_step = nu - secants + secants * (radial_basis @ direction) / (ms * gap)
        decreasing = dual_step < 0
        dual_limit = min(1.0, 0.99 * np.min(
            -secants[decreasing] / dual_step[decreasing], initial=np.inf
        ))
        fraction = dual_limit if method == "common" else 1.0
        for _ in range(60):
            trial = state + fraction * direction
            if _inside(basis @ trial, ms):
                candidate = evaluate(trial)
                if candidate[1] < energy or _norm(candidate[0]) < norm:
                    state, current = trial, candidate
                    dual_fraction = fraction if method == "common" else dual_limit
                    secants += dual_fraction * dual_step
                    break
            fraction *= 0.5
        else:
            return state, step, False
    return state, max_steps, False


def demo():
    """Compare the iterations on smooth synthetic fields at 1,500 points."""
    _require_numpy()
    rng = np.random.default_rng(119)
    positions = np.linspace(-1.0, 1.0, 1500)
    polynomials = np.polynomial.legendre.legvander(positions, 9)
    basis = np.einsum("pk,ij->pikj", polynomials, np.eye(3)).reshape(len(positions), 3, 30)
    weights = np.full(len(positions), 1 / len(positions))
    coupling = 0.02 * np.eye(30)
    load = rng.normal(size=30) / np.repeat(np.arange(1, 11), 3)**2
    print("load    plain    common    separate    max |M|/Ms")
    for amplitude in (0.1, 0.3, 1.0, 3.0, 10.0):
        entries = []
        for method in ("plain", "common", "separate"):
            state, steps, converged = solve(coupling, weights, basis, amplitude * load,
                                            method=method)
            entries.append(str(steps) if converged else f"stall after {steps}")
        radius = np.max(np.linalg.norm(basis @ state, axis=1))
        print(f"{amplitude:4.1f}    {entries[0]:>5}    {entries[1]:>6}    {entries[2]:>8}    {radius:.6f}")


if __name__ == "__main__":
    demo()
