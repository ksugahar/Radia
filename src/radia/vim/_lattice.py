"""Order-one HEX lattice charge Gram, using the native HEX entry rules."""

from itertools import product
from math import prod

import numpy as np

from . import _vim
from ._lattice_geometry import ClassifyLatticeGeometry

_AXES = ((0, 1, 2), (1, 2), (0, 2), (0, 1))
_CHANNELS = (0, 8, 12, 16, 20)


def _scatter(basis, geometry):
    indices = []
    weights = []
    for row, (kind, host, exponent) in enumerate(
        zip(basis["kind"], basis["host"], np.asarray(basis["expo"]).reshape(-1, 3), strict=True)
    ):
        if kind == 0:
            anchor = geometry.cells[host]
            axes = geometry.cell_axes[host]
            signs = geometry.cell_signs[host]
            family = 0
        elif kind == 1:
            normal, *anchor = geometry.faces[host]
            axes = geometry.face_axes[host]
            signs = geometry.face_signs[host]
            family = int(normal) + 1
        else:
            raise ValueError("Unsupported lattice charge host kind")
        if np.any((exponent < 0) | (exponent > 1)) or np.any(exponent[len(axes):]):
            raise ValueError("Unsupported lattice charge polynomial")
        terms = [(0, 1)]
        for axis, sign, power in zip(axes, signs, exponent[:len(axes)], strict=True):
            if not power:
                continue
            bit = 1 << _AXES[family].index(axis)
            if sign > 0:
                terms = [(mask | bit, weight) for mask, weight in terms]
            else:
                terms.extend([(mask | bit, -weight) for mask, weight in terms])
        for mask, weight in terms:
            indices.append((_CHANNELS[family] + mask, row, *anchor))
            weights.append(weight)
    return indices, weights


def _canonical_geometry(pitch, padded):
    """Place canonical hosts at every wrapped displacement from the origin."""
    width = prod(padded)
    indices = np.indices(padded, dtype=np.int32).reshape(3, -1).T
    half = np.asarray(padded) // 2
    displacements = np.where(indices <= half, indices, indices - padded)
    anchors = -pitch * displacements
    staged_nodes = []
    hosts, kinds, exponents = [], [], []
    for family, axes in enumerate(_AXES):
        dimension = len(axes)
        reference = np.asarray(list(product((0.0, 0.5, 1.0), repeat=dimension)))[:, ::-1]
        geometry = np.zeros((len(reference), 3))
        geometry[:, axes] = pitch * reference
        staged_nodes.append((anchors[:, None, :] + geometry).ravel())
        powers = _vim._mons_hex(1) if family == 0 else [
            (*pair, 0) for pair in _vim._mons_quad(1)
        ]
        start = 0 if family == 0 else (family - 1) * width
        hosts.append(np.repeat(np.arange(start, start + width, dtype=np.int32), len(powers)))
        kinds.append(np.full(width * len(powers), int(family != 0), dtype=np.int32))
        exponents.append(np.tile(np.asarray(powers, dtype=np.int32), (width, 1)).ravel())
    return dict(
        n_el=width, n_bf=3 * width, cell_nodes=staged_nodes[0],
        face_nodes=np.concatenate(staged_nodes[1:]), host=np.concatenate(hosts),
        kind=np.concatenate(kinds), expo=np.concatenate(exponents),
    )


def _prepare_lattice(fes, byte_limit, *, configured=False):
    mesh = fes.mesh
    if (
        mesh.dim != 3 or fes.globalorder != 1 or mesh.GetCurveOrder() > 1
        or mesh.deformation is not None
        or any(len(element.vertices) != 8 for element in mesh.Elements())
    ):
        raise ValueError("Lattice charge Gram requires straight order-one HEX HDiv")
    basis = _vim._charge_basis_hex(fes, materialize_mass=not configured)
    lattice = ClassifyLatticeGeometry(
        basis["cell_nodes"], basis["face_nodes"], order=1, curved=False,
    )
    logical = tuple(side + 1 for side in lattice.shape)
    padded = tuple(2 * side - 1 for side in logical)
    width = prod(padded)
    if width * 20 >= 2**31:
        raise ValueError("Lattice generator exceeds the native charge index range")
    # Reserve the FFT buffers and bound temporary canonical host staging before generating.
    frequencies = padded[0] * padded[1] * (padded[2] // 2 + 1)
    if 250 * 16 * frequencies + 4096 * width > byte_limit:
        raise MemoryError("Lattice charge Gram exceeds its setup byte budget")
    indices, weights = _scatter(basis, lattice)
    outside, inside = _vim._hex_gram_rule_counts(fes, None, None)
    rule = dict(
        glout_n=outside, glin_n=inside, glnear_n=_vim._HEX_GLNEAR_P1_N,
        glin_self_n=_vim._HEX_GLIN_SELF_P1_N, glpair_n=_vim._HEX_GLPAIR_N,
        glpair_affine_n=_vim._HEX_GLPAIR_N,
    )
    return basis, lattice, logical, padded, indices, weights, rule


def _build_lattice_charge_gram(fes, byte_limit, *, configured=False):
    basis, lattice, logical, padded, indices, weights, rule = _prepare_lattice(
        fes, byte_limit, configured=configured,
    )
    width = prod(padded)
    binding = getattr(_vim._rp, "_LatticeChargeGram", None)
    if binding is None:
        raise RuntimeError("CPU lattice charge Gram requires a oneMKL-enabled Radia build")
    reference = None

    def generate(a, b, shape):
        nonlocal reference
        if reference is None:
            reference = _vim._new_hex_gram(_canonical_geometry(lattice.pitch, shape), **rule)
        family_a = int(np.searchsorted(_CHANNELS, a, side="right")) - 1
        family_b = int(np.searchsorted(_CHANNELS, b, side="right")) - 1
        first_a, first_b = _CHANNELS[family_a], _CHANNELS[family_b]
        stride = _CHANNELS[family_b + 1] - first_b
        target = first_a * width + a - first_a
        source = first_b * width + b - first_b
        values = np.empty(width)
        reference._FillLatticeKernel(target, source, stride, values)
        return values

    operator = binding(logical, basis["B"].shape[0], indices, weights, byte_limit, generate)
    if configured:
        geometry = _vim._new_hex_gram(basis, **rule)
        result = _vim._configure_cpp_operator(
            basis["B"], geometry, basis["M_mass"], basis["M_mass_ngsolve"],
        )
        geometry._configure_lattice_fft(operator)
        return result
    return basis["B"], operator, basis["M_mass"]
