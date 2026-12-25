"""Field of mapped HEX hosts at probes near and inside the iron.

Guards: the bisection of a host towards a near probe, outside and inside, its refusal on the surface of the iron, and values on
faces, edges and nodes shared by elements.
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
    result = _solve(1e-3, 1)
    # At the middle of a face the rules agree by symmetry although the field jumps there.
    for probe in ([0.31, 0.0, 0.2], [0.0, 0.25, 0.3]):
        with pytest.raises(RuntimeError, match="surface of a source host"):
            field_from_solution(result, np.array([probe]), algorithm="direct")


@pytest.mark.parametrize("order", [1, 2])
def test_the_field_on_shared_faces_edges_and_nodes_is_continuous(order):
    """Guards: roundoff puts a probe on a shared face just outside both elements; it raised there. Assumes: no charge on shared
    faces of a conforming solution, so H of the volume and surface charges is continuous across them."""
    def bend(x, y, z):
        return x + 0.13 * y * z, y + 0.13 * x * z, z + 0.13 * x * y

    mesh = MakeStructured3DMesh(hexes=True, nx=2, ny=2, nz=2, mapping=bend)
    result = radia.Solve(mesh, order=order, mu_r=50.0, H_ext=ng.CF((3e4, 1e4, 1e5)), tol=1e-10)
    lattice = np.array([[0.5, 0.31, 0.42], [0.5, 0.77, 0.13], [0.23, 0.5, 0.71], [0.62, 0.19, 0.5], [0.5, 0.5, 0.27], [0.83, 0.5, 0.5],
                        [0.5, 0.5, 0.5]])
    offset = 1e-5 * np.array([1.0, 1.1, 0.9])
    fields = [np.asarray(field_from_solution(result, np.array([bend(*point) for point in lattice + shift]), algorithm="direct"))
              for shift in (0.0 * offset, offset, -offset)]
    error = np.linalg.norm(fields[0] - 0.5 * (fields[1] + fields[2]), axis=1) / np.linalg.norm(fields[0], axis=1)
    assert error.max() < 1e-4, error
