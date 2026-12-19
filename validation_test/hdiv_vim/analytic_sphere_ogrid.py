"""Conforming core-and-six-shell-block hexahedra for the sphere study."""

from itertools import product
from math import sqrt

import ngsolve as ng
from netgen.meshing import Element2D, Element3D, FaceDescriptor, Mesh, MeshPoint, Pnt

INNER = 0.5
CORNERS = (
    (0, 0, 0), (0, 0, 1), (0, 1, 1), (0, 1, 0),
    (1, 0, 0), (1, 0, 1), (1, 1, 1), (1, 1, 0),
)


def sphere_position(point):
    """Interpolate radially from the core surface to the unit sphere."""
    radius = max(map(abs, point))
    if radius <= INNER:
        return point
    t = (radius - INNER) / (1 - INNER)
    ray = [x / radius for x in point]
    target_radius = INNER * (1 - t) + t / sqrt(sum(x*x for x in ray))
    return tuple(target_radius * x for x in ray)


def ogrid(n, geometry_order):
    mesh = Mesh(dim=3)
    mesh.Add(FaceDescriptor(surfnr=1, domin=1, bc=1))
    mesh.SetBCName(0, "sphere")
    vertices = {}

    def vertex(point):
        key = tuple(round(x, 14) for x in point)
        if key not in vertices:
            vertices[key] = mesh.Add(MeshPoint(Pnt(*key)))
        return vertices[key]

    def add_block(position, skin=False):
        for i, j, k in product(range(n), repeat=3):
            corners = [
                vertex(position((i + a) / n, (j + b) / n, (k + c) / n))
                for a, b, c in CORNERS
            ]
            mesh.Add(Element3D(1, corners))
            if skin and i == n - 1:
                mesh.Add(Element2D(1, [corners[q] for q in (4, 7, 6, 5)]))

    add_block(lambda u, v, w: tuple(INNER * (2*x - 1) for x in (u, v, w)))
    for axis, sign in product(range(3), (-1, 1)):
        def shell(u, v, w):
            radius = INNER + (1 - INNER) * u
            point = [0.] * 3
            point[axis] = sign * radius
            point[(axis + 1) % 3] = sign * radius * (2*v - 1)
            point[(axis + 2) % 3] = radius * (2*w - 1)
            return point

        add_block(shell, skin=True)
    with ng.TaskManager():
        mesh.Compress()
    if geometry_order == 2:
        mesh.SecondOrder()
    for point in mesh.Points():
        mapped = sphere_position(point.p)
        for axis, value in enumerate(mapped):
            point[axis] = value
    result = ng.Mesh(mesh)
    if geometry_order == 2:
        result.Curve(2)
    return result
