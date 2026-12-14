"""HACApK admissibility for curved tetrahedral charge supports."""

from collections import defaultdict

import numpy as np
import pytest

ng = pytest.importorskip("ngsolve")


def test_curved_touching_host_blocks_match_uncompressed_gram():
    """Guards: curved host supports keep touching blocks within ACA tolerance.
    Assumes: the same curved charge kernel and quadrature in both evaluations.
    """
    from netgen.occ import OCCGeometry, Pnt, Sphere

    from radia.vim import _vim, ChargeGram

    mesh = ng.Mesh(OCCGeometry(Sphere(Pnt(0, 0, 0), 1)).GenerateMesh(maxh=1.2))
    mesh.Curve(2)
    space = ng.HDiv(mesh, order=2)
    eps = 1.0e-7
    with ng.TaskManager():
        basis = _vim._charge_basis_curved(space, 6, materialize_mass=False)
        _, gram, _ = ChargeGram(space, eps=eps, curve_gauss=3)
        cells = np.asarray(basis["cell_vertices"]).reshape(-1, 4)
        faces = np.asarray(basis["face_vertices"]).reshape(-1, 3)
        charges = defaultdict(list)
        for index, (kind, host) in enumerate(zip(basis["kind"], basis["host"])):
            charges[int(kind), int(host)].append(index)
        vertex_hosts = defaultdict(set)
        for kind, host in charges:
            for vertex in (faces if kind else cells)[host]:
                vertex_hosts[int(vertex)].add((kind, host))

        vector = np.zeros(len(basis["host"]))
        worst = (0.0, None)
        for source, columns in charges.items():
            kind, host = source
            neighbors = set().union(
                *(vertex_hosts[int(vertex)] for vertex in (faces if kind else cells)[host])
            )
            neighboring_charges = [row for key in neighbors for row in charges[key]]
            neighbor_rows = {row: i for i, row in enumerate(neighboring_charges)}
            approximated = np.empty((len(neighboring_charges), len(columns)))
            for position, column in enumerate(columns):
                vector[column] = 1.0
                approximated[:, position] = gram.matvec(vector)[neighboring_charges]
                vector[column] = 0.0
            for target in neighbors:
                rows = charges[target]
                expected = np.array([
                    [0.5 * (gram.entry(row, col) + gram.entry(col, row)) for col in columns]
                    for row in rows
                ])
                actual = approximated[[neighbor_rows[row] for row in rows]]
                relative_error = np.linalg.norm(actual - expected) / np.linalg.norm(expected)
                if relative_error > worst[0]:
                    worst = (relative_error, (source, target))
        assert worst[0] <= eps, (worst, eps)