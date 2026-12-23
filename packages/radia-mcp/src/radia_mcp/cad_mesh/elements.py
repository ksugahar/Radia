"""Element table: corner count, edges in middle-node order, outward faces, and exact integrals over element faces.

One rule orders the middle nodes of every type: edges are sorted by their larger corner number, then by the smaller.
Quadrilaterals list their corners around the face; a prism is triangle 0 1 2 below 3 4 5, a hexahedron 0 1 2 3 below
4 5 6 7, a pyramid base 0 1 2 3 with apex 4.  Volume elements are positive: face 0's normal points out, away from the top.
"""
try:
    import numpy as np
except ModuleNotFoundError as exc:
    raise ImportError("Install radia-mcp[cad-mesh] for this CAD mesh operation") from exc

_EDGES = {"line": [(0, 1)], "tri": [(0, 1), (0, 2), (1, 2)], "quad": [(0, 1), (1, 2), (0, 3), (2, 3)],
          "tet": [(0, 1), (0, 2), (1, 2), (0, 3), (1, 3), (2, 3)],
          "pyramid": [(0, 1), (1, 2), (0, 3), (2, 3), (0, 4), (1, 4), (2, 4), (3, 4)],
          "prism": [(0, 1), (0, 2), (1, 2), (0, 3), (1, 4), (3, 4), (2, 5), (3, 5), (4, 5)],
          "hex": [(0, 1), (1, 2), (0, 3), (2, 3), (0, 4), (1, 5), (4, 5), (2, 6), (5, 6), (3, 7), (4, 7), (6, 7)]}
_FACES = {"tet": [(0, 2, 1), (0, 1, 3), (1, 2, 3), (0, 3, 2)],
          "pyramid": [(0, 3, 2, 1), (0, 1, 4), (1, 2, 4), (2, 3, 4), (3, 0, 4)],
          "prism": [(0, 2, 1), (3, 4, 5), (0, 1, 4, 3), (1, 2, 5, 4), (2, 0, 3, 5)],
          "hex": [(0, 3, 2, 1), (4, 5, 6, 7), (0, 1, 5, 4), (1, 2, 6, 5), (2, 3, 7, 6), (3, 0, 4, 7)]}
_CORNERS = {"line": 2, "tri": 3, "quad": 4, "tet": 4, "pyramid": 5, "prism": 6, "hex": 8}
DIM = {"line": 1, "tri": 2, "quad": 2, "tet": 3, "pyramid": 3, "prism": 3, "hex": 3}
#: name -> (shape, corners, nodes); e.g. "tet10" -> ("tet", 4, 10)
TYPES = {f"{s}{c + k * len(_EDGES[s])}": (s, c, c + k * len(_EDGES[s])) for s, c in _CORNERS.items() for k in (0, 1)}
#: zero-thickness joints between two faces: all nodes of one side, then the opposite nodes in the same order
INTERFACES = {"interface6": "tri3", "interface12": "tri6", "interface8": "quad4", "interface16": "quad8"}


def edges(kind):
    return _EDGES[TYPES[kind][0]]


def face_nodes(kind):
    """[(surface type, local nodes)] of a volume element, outward, middle nodes in the table's order"""
    shape, corners, nodes = TYPES[kind]
    middle = {frozenset(e): corners + i for i, e in enumerate(_EDGES[shape])}
    out = []
    for f in _FACES[shape]:
        flat = "tri" if len(f) == 3 else "quad"
        extra = [middle[frozenset((f[a], f[b]))] for a, b in _EDGES[flat]] if nodes > corners else []
        out.append((f"{flat}{len(f) + len(extra)}", list(f) + extra))
    return out


def _gauss(n):
    x, w = np.polynomial.legendre.leggauss(n)
    return (x + 1) / 2, w / 2


def _rule(flat, n):
    x, w = _gauss(n)
    u, v = (a.ravel() for a in np.meshgrid(x, x, indexing="ij"))
    q = np.outer(w, w).ravel()
    return (u, v * (1 - u), q * (1 - u)) if flat == "tri" else (u, v, q)


def _shape_derivatives(kind, u, v):
    """N, dN/du, dN/dv at reference points of the unit triangle or unit square"""
    zero, one = np.zeros_like(u), np.ones_like(u)
    if kind.startswith("tri"):
        L = [(1 - u - v, -one, -one), (u, one, zero), (v, zero, one)]
        if kind == "tri3":
            rows = L
        else:
            rows = [(a * (2 * a - 1), (4 * a - 1) * au, (4 * a - 1) * av) for a, au, av in L]
            for i, j in _EDGES["tri"]:
                (a, au, av), (b, bu, bv) = L[i], L[j]
                rows.append((4 * a * b, 4 * (au * b + a * bu), 4 * (av * b + a * bv)))
    else:
        s, t = 2 * u - 1, 2 * v - 1
        P = [(-1, -1), (1, -1), (1, 1), (-1, 1)]
        if kind == "quad4":
            rows = [((1 + a * s) * (1 + b * t) / 4, a * (1 + b * t) / 2, b * (1 + a * s) / 2) for a, b in P]
        else:
            rows = [((1 + a * s) * (1 + b * t) * (a * s + b * t - 1) / 4,
                     a * (1 + b * t) * (2 * a * s + b * t) / 2, b * (1 + a * s) * (a * s + 2 * b * t) / 2) for a, b in P]
            for i, j in _EDGES["quad"]:
                a, b = (P[i][0] + P[j][0]) / 2, (P[i][1] + P[j][1]) / 2
                rows.append(((1 - s * s) * (1 + b * t) / 2, -2 * s * (1 + b * t), b * (1 - s * s)) if a == 0
                            else ((1 + a * s) * (1 - t * t) / 2, a * (1 - t * t), -2 * t * (1 + a * s)))
    return [np.array(q) for q in zip(*rows)]


def integrate(kind, X):
    """Surface elements X (n, nodes, 3) as they are curved: area, flux of position / 3 (its closed sum is a volume), centroid x area"""
    flat = "tri" if kind.startswith("tri") else "quad"
    u, v, w = _rule(flat, 3 if kind in ("tri3", "quad4") else 6)
    N, Du, Dv = _shape_derivatives(kind, u, v)
    p, a, b = (np.einsum("kq,nkd->nqd", M, X) for M in (N, Du, Dv))
    n = np.cross(a, b)
    s = np.linalg.norm(n, axis=2)
    return s @ w, np.einsum("nqd,nqd,q->n", p, n, w) / 3, np.einsum("nqd,nq,q->nd", p, s, w)


def triangles(kind, X, n=6):
    """surface elements as plain triangles (m, 3, 3); curved ones are cut into n x n pieces, quadrilaterals always"""
    if kind == "tri3":
        return X
    if kind == "tri6":  # most faces of a second-order mesh are flat
        mid = (X[:, [a for a, _ in _EDGES["tri"]]] + X[:, [b for _, b in _EDGES["tri"]]]) / 2
        bent = (abs(X[:, 3:] - mid) > 1e-9 * np.ptp(X, axis=1).max(1)[:, None, None]).any((1, 2))
        if not bent.all():
            return np.concatenate([X[~bent, :3], triangles(kind, X[bent], n)]) if bent.any() else X[:, :3]
    flat = "tri" if kind.startswith("tri") else "quad"
    g = np.arange(n + 1) / n
    u, v = (a.ravel() for a in np.meshgrid(g, g, indexing="ij"))
    if flat == "tri":
        keep = u + v < 1 + 1e-9
    else:
        keep = np.ones(len(u), bool)
    number = np.full(len(u), -1)
    number[keep] = np.arange(keep.sum())
    at = lambda i, j: number[i * (n + 1) + j]
    T = [(at(i, j), at(i + 1, j), at(i, j + 1)) for i in range(n) for j in range(n) if flat == "quad" or i + j < n]
    T += [(at(i + 1, j), at(i + 1, j + 1), at(i, j + 1)) for i in range(n) for j in range(n) if flat == "quad" or i + j < n - 1]
    p = np.einsum("kq,nkd->nqd", _shape_derivatives(kind, u[keep], v[keep])[0], X)
    return p[:, np.array(T)].reshape(-1, 3, 3)


_GRID = {"tet": [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1)], "prism": [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 0, 1), (0, 1, 1)],
         "hex": [(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0), (0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1)]}
_POWERS = {"tet10": [(a, b, c) for a in range(3) for b in range(3 - a) for c in range(3 - a - b)],
           "prism15": [(a, b, c) for a in range(3) for b in range(3 - a) for c in range(3) if c < 2 or a + b < 2],
           "hex20": [(a, b, c) for a in range(3) for b in range(3) for c in range(3) if (a, b, c).count(2) < 2]}


def least_jacobian(kind, X):
    """the least determinant of the map from the reference element, at the nodes and the middle, for curved volume elements
    X (n, nodes, 3): not above 0 where an element is overturned.  None for the kinds that this table does not have"""
    if kind not in _POWERS:
        return None
    R = np.array(_GRID[TYPES[kind][0]], float)
    R = np.vstack([R, [(R[a] + R[b]) / 2 for a, b in edges(kind)]])
    E, Q = np.array(_POWERS[kind]), np.vstack([R, R.mean(0)])
    power = lambda x, e: np.where(e >= 0, x[:, None] ** np.maximum(e, 0), 0.0)
    fit = np.linalg.inv(np.prod([power(R[:, d], E[:, d]) for d in range(3)], axis=0))
    slope = [E[:, d] * np.prod([power(Q[:, k], E[:, k] - (k == d)) for k in range(3)], axis=0) @ fit for d in range(3)]
    return np.linalg.det(np.einsum("dqn,mnc->mqdc", np.array(slope), X)).min(1)
