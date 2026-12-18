"""Independent affine simplex field reference using signed radial fans."""
from functools import lru_cache
import itertools
import json
import sys
from pathlib import Path

import mpmath as mp


def dot(a, b):
    return mp.fdot(a, b)


def cross(a, b):
    return mp.matrix([a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2],
                      a[0]*b[1]-a[1]*b[0]])


def triangle(vertices, r, slope, *, field=True):
    """Integrate the original kernels after analytically integrating radius."""
    normal = cross(vertices[1]-vertices[0], vertices[2]-vertices[0])
    normal /= mp.norm(normal)
    height = dot(r-vertices[0], normal)
    projection = r-height*normal
    base = 1+dot(slope, projection)
    total = mp.matrix(5, 1)
    for a, b in zip(vertices, vertices[1:]+vertices[:1]):
        a, b = a-projection, b-projection
        edge = b-a
        jac = dot(cross(a, b), normal)
        if not jac:
            continue
        center = -dot(a, edge)/dot(edge, edge)
        width = mp.sqrt(height**2+dot(a+center*edge, a+center*edge))/mp.norm(edge)
        breaks = sorted({mp.mpf(0), mp.mpf(1)} | {
            center + sign*width*10**i for sign in (-1, 1) for i in range(16)
            if 0 < center + sign*width*10**i < 1
        })

        @lru_cache(maxsize=None)
        def integrand(t):
            direction = a+t*edge
            q = mp.norm(direction)
            rise = dot(slope, direction)
            h = abs(height)
            radius = mp.sqrt(h*h+q*q)
            arc = mp.asinh(q/h)
            p1 = 1/(radius+h)
            p2 = (q*radius-h*h*arc)/(2*q**3)
            values = [mp.mpf(0)]*3
            if field:
                i1 = p1/(h*radius)
                i2 = (arc-q/radius)/q**3
                i3 = (radius+h*h/radius-2*h)/q**4
                values = [height*normal[k]*(base*i1+rise*i2)
                          - direction[k]*(base*i2+rise*i3) for k in range(3)]
            return values+[base*p1+rise*p2,p1]

        components = [3,4] if any(slope) else [3]
        if field:
            components = [0,1,2]+components
        for k in components:
            total[k] += jac*mp.quad(lambda t: integrand(t)[k], breaks)
    if not any(slope):
        total[4] = total[3]
    return total


def tetrahedron(vertices, r, slope):
    field = mp.matrix(3, 1)
    potential = mp.mpf(0)
    for face in itertools.combinations(range(4), 3):
        panel = [vertices[i] for i in face]
        normal = cross(panel[1]-panel[0], panel[2]-panel[0])
        normal /= mp.norm(normal)
        if dot(normal, vertices[6-sum(face)]-panel[0]) > 0:
            normal = -normal
        integrals = triangle(panel, r, slope, field=False)
        field += normal*integrals[3]
        potential += dot(normal, panel[0]-r)*integrals[4]/2
    return field-slope*potential


def main():
    """Write the checked-in data with mpmath installed."""
    mp.mp.dps = 55
    vertices = [mp.matrix(v) for v in ((0,0,0),(1,0,0),(0,1,0),(0,0,1))]
    slopes = [(0.,0.,0.), (.5,-.25,.125)]
    points = [(.4,-1.e-8,-1.e-8), (0.500000000001,0.500000000001,1.e-12),
              (1.-1.e-12,1.e-12,1.e-12), (-1.e-12,-1.e-12,-1.e-12)]
    rows = []
    for kind, gradient, observation in itertools.product(("tri","tet"), slopes, points):
        slope, r = mp.matrix(gradient), mp.matrix(observation)
        field = (triangle(vertices[:3],r,slope)[:3] if kind == "tri"
                 else list(tetrahedron(vertices,r,slope)))
        rows.append({"kind": kind, "gradient": gradient, "observation": observation,
                     "field": list(map(str,field))})
    import numpy as np

    coordinates = np.array([[-.31, -.49, .17], [.82, .44, .83], [-.4, .72, .06]])
    side = coordinates[1] - coordinates[0]
    normal = np.cross(side, coordinates[2] - coordinates[0])
    normal /= np.linalg.norm(normal)
    outward = np.cross(side, normal)
    outward /= np.linalg.norm(outward)
    panel = [mp.matrix(list(vertex)) for vertex in coordinates]
    gradient = slopes[1]
    for exponent, anchor, sign in itertools.product(
        (8, 10, 12), (coordinates[0] + .4 * side, coordinates[1]), (-1, 1)
    ):
        point = anchor + 10.**-exponent * (normal + sign * outward)
        field = triangle(panel, mp.matrix(list(point)), mp.matrix(gradient))[:3]
        rows.append({"kind": "tri", "gradient": gradient, "observation": point.tolist(),
                     "vertices": coordinates.tolist(), "field": list(map(str, field))})
    path = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).with_suffix(".json")
    path.write_text(json.dumps(rows,indent=2)+"\n",encoding="utf-8",newline="\n")


if __name__ == "__main__":
    main()
