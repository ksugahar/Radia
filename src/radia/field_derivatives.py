"""Spatial derivatives of the magnetic field at points in the air, such as a reference orbit.

Iron with an HDiv magnetization: the kernel 1/r is differentiated, not the field. Near iron is integrated, far iron
comes from the multipole expansion of ``radia.Field``.

Coils, magnets and other sources: B is the gradient of a harmonic function in air, so its values on a small sphere
determine every derivative at the centre. The samples are projected on the gradients of the solid harmonics with a
product Gauss rule. No difference quotient is formed: sample noise enters derivative k only as noise/radius**k.
"""
from __future__ import annotations

from functools import lru_cache
from math import factorial

import numpy as np


def _solid_harmonics(degree: int) -> list[dict]:
    """Real harmonic polynomials of one degree, {(i, j, k): coefficient} in x**i y**j z**k."""
    result = []
    for m in range(degree + 1):
        # z-dependence: sum_k a_k z**(n-m-2k) (x^2+y^2)**k, with the ratio of a_k fixed by the Laplace equation.
        radial = [1.0]
        for k in range(1, (degree - m)//2 + 1):
            power = degree - m - 2*k + 2
            radial.append(-radial[-1]*power*(power - 1)/(4*k*(k + m)))
        for part in range(2 if m else 1):
            polynomial: dict = {}
            for k, a in enumerate(radial):
                for q in range(k + 1):
                    disk = a*factorial(k)/(factorial(q)*factorial(k - q))
                    for t in range(part, m + 1, 2):  # (x + i y)**m, real or imaginary part
                        c = disk*factorial(m)/(factorial(t)*factorial(m - t))*(-1)**(t//2)
                        key = (2*q + m - t, 2*(k - q) + t, degree - m - 2*k)
                        polynomial[key] = polynomial.get(key, 0.0) + c
            result.append(polynomial)
    return result


def _derivative(polynomial: dict, axis: int) -> dict:
    result = {}
    for power, c in polynomial.items():
        if power[axis]:
            lower = list(power)
            lower[axis] -= 1
            result[tuple(lower)] = c*power[axis]
    return result


@lru_cache(maxsize=16)
def _sphere_projection(order: int, degree: int):
    """Unit-sphere nodes, the maps from samples to the derivative tensors, and the map to the fitted samples."""
    cosine, weight = np.polynomial.legendre.leggauss(degree + 1)
    angle = 2*np.pi*np.arange(2*degree + 2)/(2*degree + 2)
    sine = np.sqrt(1 - cosine**2)
    nodes = np.stack([np.outer(sine, np.cos(angle)), np.outer(sine, np.sin(angle)),
                      np.outer(cosine, np.ones(angle.size))], axis=-1).reshape(-1, 3)
    weights = np.repeat(weight/2, angle.size)/angle.size
    powers = nodes[:, :, None]**np.arange(degree + 1)
    tensors = [np.zeros((3,)*(k + 1) + (nodes.shape[0], 3)) for k in range(order + 1)]
    fitted = np.zeros((nodes.shape[0], 3)*2)
    for n in range(1, degree + 2):
        for potential in _solid_harmonics(n):
            gradient = [_derivative(potential, axis) for axis in range(3)]
            values = np.zeros((nodes.shape[0], 3))
            for axis, component in enumerate(gradient):
                for (i, j, k), c in component.items():
                    values[:, axis] += c*powers[:, 0, i]*powers[:, 1, j]*powers[:, 2, k]
            # Gradients of different solid harmonics are orthogonal on the sphere: each coefficient is one projection.
            projection = weights[:, None]*values/np.sum(weights[:, None]*values**2)
            fitted += np.multiply.outer(values, projection)
            if n - 1 <= order:
                tensor = tensors[n - 1]
                for index in np.ndindex(tensor.shape[:n]):
                    component = gradient[index[0]]
                    for axis in index[1:]:
                        component = _derivative(component, axis)
                    tensor[index] += component.get((0, 0, 0), 0.0)*projection
    for array in (nodes, fitted, *tensors):
        array.setflags(write=False)
    return nodes, tuple(tensors), fitted


@lru_cache(maxsize=None)
def _potential_map(degree: int):
    """Map the 2n+1 Taylor coefficients of a harmonic potential with z exponent 0 and 1 to its derivative tensor."""
    rows = {}

    def row(x, y, z):
        if (x, y, z) not in rows:
            if z >= 2:
                rows[x, y, z] = -(row(x + 2, y, z - 2) + row(x, y + 2, z - 2))
            else:
                value = np.zeros(2*degree + 1)
                value[z*(degree + 1) + x] = factorial(x)*factorial(y)
                rows[x, y, z] = value
        return rows[x, y, z]

    tensor = np.zeros((3,)*degree + (2*degree + 1,))
    for index in np.ndindex(tensor.shape[:-1]):
        tensor[index] = row(index.count(0), index.count(1), index.count(2))
    tensor.setflags(write=False)
    return tensor


def _iron_derivatives(result, points, order: int) -> list:
    """Derivatives of H of one HDiv solution, from the differentiated kernel."""
    from radia.vim._field_batch import _materialize_field_evaluator

    evaluator = _materialize_field_evaluator(result)
    if not hasattr(evaluator, "potential_taylor"):
        raise NotImplementedError("FieldDerivatives: this kind of HDiv solution has no differentiated kernel")
    taylor = np.asarray(evaluator.potential_taylor(points, order + 1), dtype=float)
    return [np.tensordot(taylor[:, n*n:(n + 1)**2], _potential_map(n), axes=(1, n))/(-4*np.pi) for n in range(1, order + 2)]


def _split_sources(obj):
    """HDiv solutions, and the remaining Radia objects."""
    from radia.soft_iron import SoftIron

    if isinstance(obj, dict):
        return [obj], []
    if isinstance(obj, SoftIron):
        if obj._dimension == 2 or obj._spatial_solver is not None:
            raise NotImplementedError("FieldDerivatives: this SoftIron model needs iron='sphere'")
        iron, rest = _split_sources(obj._solved_object)
        return iron, rest + list(obj._spatial_magnets)
    from radia.vim import _radsolve

    parts = _radsolve.solved_parts(obj)
    return ([], [obj]) if parts is None else (list(parts[0]), list(parts[1]))


def _rotate(tensor, frames):
    """Refer every axis of the tensors to the frame of their point."""
    for axis in range(1, tensor.ndim):
        tensor = np.moveaxis(np.einsum("nij,nj...->ni...", frames, np.moveaxis(tensor, axis, 1)), 1, axis)
    return tensor


def FieldDerivatives(obj, field_type: str, points, order: int = 2, *, radius: float | None = None, frames=None, degree: int | None = None,
                     maximum_residual: float = 1e-2, iron: str = "kernel") -> dict:
    """Return a field and its derivatives through ``order`` at ``points`` (metres) in the air.

    ``field_type`` is "b" or "h", as in ``radia.Field``.
    ``derivatives[k]`` has shape (n, 3, 3, ..., 3): component first, then k differentiation axes, in T/m**k or A/m/m**k.
    These are the derivatives themselves, not divided by factorials, and every symmetric entry is filled.
    ``frames`` gives one right-handed orthonormal frame per point, shape (n, 3, 3) with the local axes as rows;
    components and axes then refer to it, for example (horizontal, vertical, tangent). The frame is constant around its
    point: derivatives along a curved orbit are not covariant. Without it the global axes are used.

    ``iron="kernel"`` (through order 7) differentiates the kernel of the iron charges; points in or on the iron raise.
    The other sources are sampled on a sphere of ``radius`` around each point, which is required when there are any. The
    sphere must stay outside coils and magnets; half the distance to the nearest one is a good choice. ``degree`` is the
    highest field polynomial that is projected exactly (default ``order + 4``). ``residual`` is the part of the samples,
    relative to the largest, that no source-free polynomial of that degree explains (zero without samples). A residual
    above ``maximum_residual`` raises: the sphere then touches a source or is too large. A small residual does not prove that the
    sphere is free of sources: a weak source inside it can hide behind a strong field. Keep the sphere clear of every source.
    ``uncertainty[k]`` is the scatter of the samples about the projected field, carried into derivative k: one value per
    point in the units of that derivative. It grows as 1/radius**k, so a small sphere spoils the high derivatives first.
    It is not a bound on the error. The field calculation of the sources has an error of its own. The part of it that varies
    smoothly over the sphere looks like a real field: it leaves little or no scatter, passes into the derivatives, and may
    hardly change with ``radius``. Repeating the call with another ``radius`` shows scatter and a degree that is too low, but
    can miss this error; an independent field value shows it. The iron of ``iron="kernel"`` is not sampled and not covered. A
    ``radius`` that the coordinates of ``points`` cannot resolve raises.
    ``iron="sphere"`` samples the iron as well. It serves elements without a differentiated kernel, such as curved
    tetrahedra, and the sphere must then avoid the iron too.
    """
    import radia

    if field_type not in ("b", "h"):
        raise ValueError("field_type must be 'b' or 'h'")
    if not isinstance(order, (int, np.integer)) or isinstance(order, bool) or order < 0:
        raise ValueError("order must be a nonnegative integer")
    degree = order + 4 if degree is None else degree
    if not isinstance(degree, (int, np.integer)) or isinstance(degree, bool) or degree < order:
        raise ValueError("degree must be an integer of at least order")
    if iron not in ("kernel", "sphere"):
        raise ValueError("iron must be 'kernel' or 'sphere'")
    points = np.asarray(points, dtype=float)
    if points.ndim != 2 or points.shape[1] != 3 or not np.all(np.isfinite(points)):
        raise ValueError("points must be a finite array of shape (n, 3)")
    if frames is not None:
        frames = np.asarray(frames, dtype=float)
        if frames.shape != (points.shape[0], 3, 3) or not np.all(np.isfinite(frames)):
            raise ValueError("frames must be a finite array of shape (n, 3, 3)")
        if (np.abs(frames @ frames.transpose(0, 2, 1) - np.eye(3)).max(initial=0.0) > 1e-9
                or np.any(np.linalg.det(frames) < 0)):
            raise ValueError("frames must be right-handed and orthonormal, with the local axes as rows")
    solutions, sampled = _split_sources(obj) if iron == "kernel" else ([], [obj])
    if solutions and order > 7:
        raise ValueError("iron='kernel' offers derivatives through order 7")
    if radius is None:
        if sampled:
            raise ValueError("radius is required: the sources other than iron are sampled on a sphere around each point")
    else:
        radius = float(radius)
        if not np.isfinite(radius) or radius <= 0:
            raise ValueError("radius must be finite and positive")

    derivatives = [np.zeros((points.shape[0],) + (3,)*(k + 1)) for k in range(order + 1)]
    for solution in solutions:
        for total, part in zip(derivatives, _iron_derivatives(solution, points, int(order)), strict=True):
            total += part*(4e-7*np.pi if field_type == "b" else 1.0)
    if frames is not None:
        derivatives = [_rotate(tensor, frames) for tensor in derivatives]
    residual = np.zeros(points.shape[0])
    uncertainty = [np.zeros(points.shape[0]) for _ in range(order + 1)]
    if sampled:
        nodes, tensors, fitted = _sphere_projection(int(order), int(degree))
        offsets = nodes if frames is None else nodes @ frames
        targets = (points[:, None] + radius*offsets).reshape(-1, 3)
        # Rounding of the coordinates moves the sample points; the projection assumes their exact places.
        moved = np.abs((targets.reshape(points.shape[0], len(nodes), 3) - points[:, None])/radius - offsets).max(initial=0.0)
        if moved > 1e-6:
            raise ValueError(f"FieldDerivatives: radius {radius:g} m is too small for the coordinates of points: rounding "
                             f"moves the sample points by {moved:.1g} of the radius")
        samples = sum(np.asarray(radia.Field(source, field_type, targets), dtype=float) for source in sampled)
        samples = samples.reshape(points.shape[0], len(nodes), 3)
        if frames is not None:
            samples = samples @ frames.transpose(0, 2, 1)
        scale = np.linalg.norm(samples, axis=2).max(axis=1, initial=0.0)
        difference = samples - np.tensordot(samples, fitted, axes=((1, 2), (2, 3)))
        residual = np.linalg.norm(difference, axis=2).max(axis=1, initial=0.0)/np.where(scale > 0, scale, 1.0)
        if np.any(~(residual <= maximum_residual)):
            worst = int(np.argmax(np.where(np.isfinite(residual), residual, np.inf)))
            raise ValueError(f"FieldDerivatives: the field on the sphere of radius {radius:g} m around point {worst} is not "
                             f"source-free at degree {degree} (residual {residual[worst]:.3g} > {maximum_residual:g}); "
                             "reduce radius or raise degree")
        # Standard deviation of the samples about the fit, with the fitted coefficients as lost degrees of freedom.
        freedom = difference[0].size - ((degree + 2)**2 - 1) if points.shape[0] else 1
        deviation = np.sqrt(np.sum(difference**2, axis=(1, 2))/freedom)
        deviation = np.maximum(deviation, np.finfo(float).eps*scale)
        for k, tensor in enumerate(tensors):
            uncertainty[k] = deviation*np.sqrt(np.sum(tensor**2, axis=(-2, -1))).max()/radius**k
            derivatives[k] += np.tensordot(samples, tensor, axes=((1, 2), (tensor.ndim - 2, tensor.ndim - 1)))/radius**k
    return dict(derivatives=derivatives, residual=residual, uncertainty=uncertainty, radius=radius, degree=int(degree))
