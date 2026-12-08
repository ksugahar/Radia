# SPDX-License-Identifier: LGPL-2.1-only
"""Recover domain ownership for mesh faces referenced directly by a sideset."""

from collections import defaultdict

import numpy as np


_CELL_FACES = {
    4: ((0, 1, 2), (0, 1, 3), (1, 2, 3), (2, 0, 3)),
    5: ((0, 1, 2, 3), (0, 1, 4), (1, 2, 4), (2, 3, 4), (3, 0, 4)),
    6: ((0, 1, 2), (3, 4, 5), (0, 1, 4, 3), (1, 2, 5, 4), (2, 0, 3, 5)),
    8: ((0, 1, 2, 3), (4, 5, 6, 7), (0, 1, 5, 4), (1, 2, 6, 5),
        (2, 3, 7, 6), (3, 0, 4, 7)),
}


def mesh_sideset_faces(cubit, groups, cad_faces, cells):
    """Group directly labelled facets by sideset and adjacent volume domains."""
    selected = {}
    for group in groups:
        for kind, getter in (("tri", cubit.get_sideset_tris), ("face", cubit.get_sideset_quads)):
            for element in getter(group):
                face = tuple(cubit.get_connectivity(kind, element))
                key = tuple(sorted(face))
                if key in cad_faces:
                    continue
                if len(face) not in (3, 4) or len(set(face)) != len(face):
                    raise ValueError(f"Invalid direct facet {element} on Cubit sideset {group}")
                selected.setdefault(key, (group, face))
    if not selected:
        return
    adjacent = defaultdict(set)
    for domain, nodes in cells:
        for local in _CELL_FACES[len(nodes)]:
            key = tuple(sorted(nodes[index] for index in local))
            if key in selected:
                adjacent[key].add(domain)
    grouped = defaultdict(list)
    for key, (group, face) in selected.items():
        domains = sorted(adjacent[key])
        if not 1 <= len(domains) <= 2:
            raise ValueError(f"Cubit sideset {group} has invalid adjacent domains on facet {face}")
        grouped[group, domains[0], domains[1] if len(domains) == 2 else 0].append(face)
    for (group, inside, outside), faces in sorted(grouped.items()):
        yield group, inside, outside, faces


def facet_area(coordinates):
    """Integrate the same bilinear surface map used by the mesh exporter."""
    p0, p1, p2, *last = np.asarray(coordinates)
    if not last:
        return float(np.linalg.norm(np.cross(p1-p0, p2-p0))) / 2
    p3, = last
    points, weights = np.polynomial.legendre.leggauss(8)
    points = (points+1)/2
    weights = weights/2
    area = 0.
    for u, wu in zip(points, weights):
        for v, wv in zip(points, weights):
            du = (1-v)*(p1-p0) + v*(p2-p3)
            dv = (1-u)*(p3-p0) + u*(p2-p1)
            area += wu*wv*np.linalg.norm(np.cross(du, dv))
    return float(area)
