"""Run one secant step, a rank-two reduced solve and two full solves on a small cube.

Checks that esrf_kh_pod.py still runs with the installed Radia and NGSolve.
It does not repeat the recorded Example 6 study.
"""
import json

import esrf_kh_pod as module
import ngsolve as ng
import numpy as np
from netgen.occ import Box, OCCGeometry, Pnt


def main():
    mesh = ng.Mesh(OCCGeometry(Box(Pnt(0, 0, 0), Pnt(0.02, 0.02, 0.02))).GenerateMesh(maxh=0.03))
    example = module.Experiment.__new__(module.Experiment)
    table = np.asarray(module.GetESRFBHTable(6))
    example.law = module.ForwardLaw(table)
    source = ng.CoefficientFunction((0, 0, 2000))
    result = module.hdiv_demag_solve(mesh, mu_r=1 + 1/example.law.nu, H_ext=source,
                                    preconditioner="mass-riesz", tol=1e-9)
    example.space = result._operator_cache["fes"]
    example.gram = result._operator_cache["charge_gram"]
    example.q = module._nonlinear._EnergyMaterialQuadrature(example.space, table)
    u, v = example.space.TnT()
    example.mass = ng.BilinearForm(example.space)
    example.mass += u*v*ng.dx
    example.mass.Assemble()
    example.secant = ng.BilinearForm(example.space)
    example.secant += example.q.bilinear_integrator(example.q.secant*u*v)
    rhs = ng.LinearForm(example.space)
    rhs += source*v*ng.dx
    rhs.Assemble()

    example.load = ng.LinearForm(example.space)
    example.load += example.q.field*v*example.q.measure
    example.tangent = ng.BilinearForm(example.space)
    example.tangent += example.q.bilinear_integrator((example.q.tangent*u)*v)

    linear = result["gfM"].vec.FV().NumPy().copy()

    row = example.step("kH6", linear, np.full(example.q.npoints, 1/example.law.nu),
                       rhs.vec.FV().NumPy())
    assert row["residual"] <= 1e-6
    assert np.all(row["state"] > 0)
    basis = module.energy_basis(linear, (row["m"]-linear)[:, None], example.metric)
    assert basis.shape[1] == 2
    weighted = np.column_stack([example.metric(column) for column in basis.T])
    np.testing.assert_allclose(basis.T @ weighted, np.eye(2), atol=1e-6)

    samples = example.reduced_quadrature(basis)
    demag = basis.T @ np.column_stack([example.demag(column) for column in basis.T])
    coordinates, residual, _ = example.reduced(samples, demag, basis.T @ rhs.vec.FV().NumPy(),
                                                basis.T @ example.metric(linear))
    assert coordinates is not None
    assert residual <= 1e-6

    example.mesh = mesh
    example.source = source
    example.table = table
    example.rhs = rhs.vec.FV().NumPy().copy()
    example.nonlinear_cache = None
    example.points = np.array([[0.03, 0.01, 0.01]])
    example.applied = np.zeros((1, 3))
    first = example.reference(1.0)
    cache = example.nonlinear_cache
    assert cache["nonlinear"]
    second = example.reference(0.8)
    assert example.nonlinear_cache is cache
    assert max(first["residual"], second["residual"]) <= 1e-6

    print(json.dumps(dict(secant_residual=row["residual"], reduced_residual=residual,
                          full_residuals=[first["residual"], second["residual"]])))


if __name__ == "__main__":
    main()
