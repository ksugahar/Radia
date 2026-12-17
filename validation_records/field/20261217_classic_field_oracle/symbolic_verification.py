"""Generate binary64 fixture from 40-digit Gauss窶鏑egendre surface integrals."""
from pathlib import Path
import json

import mpmath as mp
from entry import CASES, CURRENT, MAGNET, POLYHEDRA, stencil

mp.mp.dps = 40


def rule(order):
    nodes, weights = mp.gauss_quadrature(order, "legendre")
    return list(zip(nodes, weights))


def field(half, density, point, magnetic, quadrature):
    half = [mp.mpf(float(x)) for x in half]
    pos = [mp.mpf(float(x)) for x in point]
    result = [mp.mpf(0) for _ in range(3)]
    for axis in range(3):
        u, v = (axis+1)%3, (axis+2)%3
        for sign in (-1, 1):
            along = pos[axis] - sign*half[axis]
            for a, wa in quadrature:
                ru = pos[u] - half[u]*a
                for b, wb in quadrature:
                    rv = pos[v] - half[v]*b
                    radius = mp.sqrt(along**2 + ru**2 + rv**2)
                    weight = sign*wa*wb*half[u]*half[v]
                    if magnetic:
                        factor = weight*density[axis]/radius**3
                        result[axis] += factor*along
                        result[u] += factor*ru
                        result[v] += factor*rv
                    else:
                        result[u] += weight*density[v]/radius
                        result[v] -= weight*density[u]/radius
    return [value/(4*mp.pi) for value in result]


def poly_field(name, point, quadrature):
    vertices, faces, _ = POLYHEDRA[name]
    vertices = [mp.matrix([mp.mpf(float(x)) for x in vertex]) for vertex in vertices]
    center = sum(vertices, mp.zeros(3, 1))/len(vertices)
    observer = mp.matrix([mp.mpf(float(x)) for x in point])
    result = mp.zeros(3, 1)
    for i, *face in faces:
        a = vertices[i]
        for j, k in zip(face, face[1:]):
            u, v = vertices[j]-a, vertices[k]-a
            normal = mp.matrix([u[(l+1)%3]*v[(l+2)%3]-u[(l+2)%3]*v[(l+1)%3] for l in range(3)])
            if mp.fdot(normal, a-center) < 0:
                normal = -normal
            charge = mp.fdot(MAGNET, normal)/4
            for x, wx in quadrature:
                t = (x+1)/2
                for y, wy in quadrature:
                    displacement = observer-a-t*u-(1-t)*(y+1)/2*v
                    result += displacement*(charge*wx*wy*(1-t)/mp.norm(displacement)**3)
    return list(result/(4*mp.pi))


def main():
    rules = {n: rule(n) for n in (20, 32, 64, 80)}
    output = {}
    for name, half in CASES.items():
        output[name] = {}
        magnetic = name not in {"current", "bar"}
        for level, points in stencil(name).items():
            low, high = (64, 80) if level == "near" else (20, 32)
            values, deltas = [], []
            for point in points:
                args = (half, MAGNET if magnetic else CURRENT, point, magnetic)
                a, b = (poly_field(name, point, rules[n]) if name in POLYHEDRA
                        else field(*args, rules[n]) for n in (low, high))
                values.append([float(x) for x in b])
                deltas.append(float(mp.sqrt(mp.fsum((x-y)**2 for x,y in zip(a,b)))))
            output[name][level] = {"field": values, "delta": deltas}
    Path("reference.json").write_text(json.dumps(output, indent=2)+"\n", encoding="utf-8", newline="\n")


if __name__ == "__main__":
    main()
