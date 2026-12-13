"""CPU projection through the public HDiv state action."""

from time import perf_counter

import ngsolve as ng
import numpy as np


def _project(operator, basis, *, material_mass=None):
    """Contract in blocks without exporting the operator or its applied basis."""
    if (not isinstance(basis, np.ndarray) or basis.dtype != np.float64
            or basis.ndim != 2 or basis.shape[0] != operator.ndof
            or basis.shape[1] == 0 or not np.isfinite(basis).all()):
        raise ValueError("Expected a finite float64 basis of shape (ndof, rank)")
    rank = basis.shape[1]
    started = perf_counter()
    projected = np.empty((rank, rank))
    source = operator.mat.CreateRowVector()
    target = operator.mat.CreateColVector()
    if material_mass is not None:
        mass_target = target.CreateVector()
    for column in range(rank):
        source.FV().NumPy()[:] = basis[:, column]
        operator.mat.Mult(source, target)
        if material_mass is not None:
            material_mass.Mult(source, mass_target)
            target.data += mass_target
        projected[:, column] = basis.T @ target.FV().NumPy()
    if not np.isfinite(projected).all():
        raise RuntimeError("Nonfinite projected HDiv operator")
    return projected, {"elapsed_seconds": perf_counter() - started,
                       "basis_bytes": basis.nbytes, "result_bytes": projected.nbytes,
                       "host_to_device_bytes": 0, "device_to_host_bytes": 0}


def _assemble_initial_material_mass(space, initial_reluctivity, rule_space):
    trial, test = space.TnT()
    mass = ng.BilinearForm(space, symmetric=True)
    from ._nonlinear import _rule_integrator

    mass += _rule_integrator(initial_reluctivity * (trial * test), rule_space)
    mass.Assemble()
    return mass.mat
