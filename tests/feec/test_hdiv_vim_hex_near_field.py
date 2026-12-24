"""Field of mapped HEX hosts at probes near and inside the iron.

Guards: the bisection of a host towards a near probe, outside and inside, and its refusal on the surface.
Assumes: a box whose lattice is bent by 1e-8 takes the mapped route; the unbent box has an exact field.
"""

import numpy as np
import pytest

pytest.importorskip("ngsolve")

import ngsolve as ng  # noqa: E402
from ngsolve.meshes import MakeStructured3DMesh  # noqa: E402

import radia  # noqa: E402
from radia.vim._coupled import field_from_solution  # noqa: E402


def _solve(bend, order):
    mesh = MakeStructured3DMesh(hexes=True, nx=2, ny=2, nz=1,
                                mapping=lambda x, y, z: (x, y, 0.6 * z + bend * x * x * y * (z - 0.3)))
    return radia.Solve(mesh, order=order, mu_r=50.0, H_ext=ng.CF((3e4, 1e4, 1e5)), tol=1e-11, gram_eps=1e-11)


@pytest.mark.parametrize("order", [1, 2])
def test_near_field_matches_the_exact_field(order):
    exact, mapped = _solve(0.0, order), _solve(1e-8, order)
    probes = np.array([[x, y, 0.6 + d] for x, y in ((0.31, 0.42), (0.77, 0.13)) for d in (0.03, 1e-3, 1e-5, -1e-5, -1e-3, -0.1)]
                      + [[1.001, 0.4, 0.2]])
    reference = np.asarray(field_from_solution(exact, probes, algorithm="direct"))
    value = np.asarray(field_from_solution(mapped, probes, algorithm="direct"))
    error = np.linalg.norm(value - reference, axis=1) / np.linalg.norm(reference, axis=1)
    assert error.max() < 1e-5, error   # the field criterion


def test_a_probe_on_the_surface_raises():
    with pytest.raises(RuntimeError, match="surface of a HEX host"):
        field_from_solution(_solve(1e-3, 1), np.array([[0.31, 0.0, 0.2]]), algorithm="direct")
