"""Regenerate the synthetic classic polyhedron field reference at 40 digits."""

import json
from pathlib import Path

import mpmath as mp
import numpy as np

BOX = .005 * np.array([
    [-1, -1, -1], [1, -1, -1], [1, 1, -1], [-1, 1, -1],
    [-1, -1, 1], [1, -1, 1], [1, 1, 1], [-1, 1, 1],
])
MAGNET = [200000, -400000, 850000]
OCTAHEDRON = .005*np.array([[1, 0, 0], [-1, 0, 0], [0, 1, 0], [0, -1, 0], [0, 0, 1], [0, 0, -1]])
CASES = {
    "Octahedron": (OCTAHEDRON, [(i, j, k) for i in (0, 1) for j in (2, 3) for k in (4, 5)]),
    "Tetrahedron": (BOX[[0, 1, 3, 4]], [(0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3)]),
    "PrismPair": (BOX, [(0, 3, 2, 1), (4, 5, 6, 7), (0, 1, 5, 4),
                        (1, 2, 6, 5), (2, 3, 7, 6), (3, 0, 4, 7)]),
    "Pyramid": (BOX[:5], [(0, 3, 2, 1), (0, 1, 4), (1, 2, 4), (2, 3, 4), (3, 0, 4)]),
}


def dot(a, b):
    return mp.fdot(a, b)


def cross(a, b):
    return mp.matrix([a[(i+1) % 3]*b[(i+2) % 3]-a[(i+2) % 3]*b[(i+1) % 3]
                      for i in range(3)])


def triangle_integral(a, b, c, n, point):
    """Integrate the Coulomb kernel via the solid angle and edge potentials."""
    r = [point-v for v in (a, b, c)]
    lengths = [mp.norm(v) for v in r]
    denominator = mp.fprod(lengths) + sum(
        lengths[i]*dot(r[(i+1) % 3], r[(i+2) % 3]) for i in range(3)
    )
    total = 2*mp.atan2(dot(r[0], cross(r[1], r[2])), denominator)*n
    for i in range(3):
        j = (i+1) % 3
        edge = r[i]-r[j]
        length = mp.norm(edge)
        total += cross(edge/length, n)*2*mp.atanh(length/(lengths[i]+lengths[j]))
    return total


def observations(vertices):
    center = vertices.mean(axis=0)
    radius = max(np.linalg.norm(vertices-center, axis=1))
    rays = np.array([[.72, .51, .47], [-.89, .29, .35], [.03, .01, -1.], [-.44, -.82, .29]])
    rays /= np.linalg.norm(rays, axis=1)[:, None]
    return np.vstack([
        .005*np.array([[1.3, .1, -.2], [1.3, 1.4, -.23], [1.3, 1.4, 1.5]]),
        *(center+ratio*radius*rays for ratio in (32., 32.01, 64., 1000.)),
    ])


def reference(vertices, faces, points):
    vertices = [mp.matrix(list(v)) for v in vertices]
    center = sum(vertices, mp.zeros(3, 1))/len(vertices)
    triangles = []
    for i, *face in faces:
        a = vertices[i]
        for j, k in zip(face, face[1:]):
            b, c = vertices[j], vertices[k]
            area = cross(b-a, c-a)
            if dot(area, a-center) < 0:
                b, c, area = c, b, -area
            triangles.append((a, b, c, area/mp.norm(area)))
    volume = sum(dot(a-center, cross(b-a, c-a))/6 for a, b, c, _ in triangles)
    rows = []
    for p in points:
        point = mp.matrix(list(p))
        field = sum((dot(MAGNET, n)*triangle_integral(a, b, c, n, point)
                     for a, b, c, n in triangles), mp.zeros(3, 1))/(4*mp.pi)
        scale = mp.norm(MAGNET)*volume/(4*mp.pi*mp.norm(point-center)**3)
        rows.append(dict(point=p.tolist(), field=list(map(float, field)), scale=float(scale)))
    return rows


def main():
    with mp.workdps(40):
        results = {
            name: dict(vertices=vertices.tolist(), faces=faces, rows=reference(vertices, faces, observations(vertices)))
            for name, (vertices, faces) in CASES.items()
        }
    output = Path(__file__).resolve().parents[2]/"tests"/"classic_polyhedron_reference.json"
    output.write_text(json.dumps(results, indent=2)+"\n", encoding="utf-8", newline="\n")


if __name__ == "__main__":
    main()
