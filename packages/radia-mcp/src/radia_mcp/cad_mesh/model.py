"""One model = one folder: model.json (names, recipe, links), mesh.npz (numbers) and any shape files.

A name is the only identity shared by CAD, mesh and solver.  Numbers of CAD or mesh faces hold only inside the file whose
sha256 stands next to them.  Nothing is repaired silently: a folder that does not hold together raises ModelError.
"""
import hashlib
import json
import os
import re
import shutil
import stat
import time
import uuid
import warnings
import zipfile

from ._optional import optional

np = optional("numpy")

from . import elements as el

FORMAT = "cad-mesh/1.0.0"
UNITS = {"m": 1.0, "cm": 1e-2, "mm": 1e-3, "um": 1e-6, "inch": 0.0254}
ORIGINS = ("person", "recipe", "auto")
GROUPS = {"regions": 3, "faces": 2, "edges": 1, "nodes": 0}


class ModelError(ValueError):
    """The folder does not describe one consistent model."""


def number(v):
    """a real number of Python or numpy; not True or a text"""
    return isinstance(v, (int, float, np.integer, np.floating)) and not isinstance(v, bool)


def need(condition, message):
    if not condition:
        raise ModelError(message)


def usable(name, what):
    """Names go into journals, STEP, USD and solver files.  Letters of any language are fine; characters that such a file reads as
    the end of a text, a comment, a new command or an expression are not."""
    need(isinstance(name, str) and name and name == name.strip() and name.isprintable() and not set(name) & set("\"'\\{}#;"),
         f"{what}: {name!r} is not a usable name (no quotes, backslash, braces, #, ; or line breaks; of the spaces only the ordinary space, and not at the ends)")


def file_name(name):
    """a plain file name that means the same file on every system"""
    need(isinstance(name, str) and name.isprintable() and name and name == name.rstrip(" .") and not set(name) & set('<>:"/\\|?*')
         and not re.fullmatch(r"(con|prn|aux|nul|com\d|lpt\d)(\..*)?", name, re.I) and name.casefold() not in ("model.json", "mesh.npz"),
         f"{name!r} is not a usable file name: shape files stay in the folder, under a plain name of their own")


def sha256(path):
    with open(path, "rb") as f:
        return hashlib.sha256(f.read()).hexdigest()


class Mesh:
    """Numbers of mesh.npz.  Points keep the source's own unit and digits; coincident nodes are never merged."""

    def __init__(self, arrays, unit, dimension=3):
        need(unit in UNITS, f"unknown length unit {unit!r}")
        need(dimension in (2, 3), "dimension must be 2 or 3")
        need("points" in arrays and all(isinstance(v, np.ndarray) and v.dtype.kind in "fiu" for v in arrays.values()), "a mesh needs points, and tables of numbers")
        self.arrays, self.unit, self.dimension = dict(arrays), unit, dimension
        self.points = self.arrays["points"]
        self.metres = self.points * UNITS[unit]
        self._sides = self._hull = self._free = self._measures = self._rows = None
        self.sides = {}
        self._check()

    def blocks(self, dim):
        """[(type, connectivity, numbers)] of one dimension; numbers are shared across the types"""
        tag = {self.dimension: "region", self.dimension - 1: "face" if self.dimension == 3 else "edge", 1: "edge"}[dim]
        return [(k, self.arrays[k], self.arrays[f"{k}_{tag}"]) for k in el.TYPES if k in self.arrays and el.DIM[el.TYPES[k][0]] == dim]

    def numbers(self, group):
        if group == "nodes":
            return set(range(len(self.points)))
        dim = {"regions": self.dimension, "faces": 2, "edges": 1}[group]
        if group == "faces" and self.dimension == 2:
            return set()
        return {int(i) for _, _, ids in self.blocks(dim) for i in np.unique(ids)}

    def _check(self):
        P, seen = self.points, {"points"}
        need(P.ndim == 2 and P.shape[1] == 3 and P.dtype.kind == "f" and np.isfinite(P).all(), "points must be finite (n, 3) numbers")
        for kind in [k for k in self.arrays if k in el.TYPES]:
            dim = el.DIM[el.TYPES[kind][0]]
            need(dim <= self.dimension, f"{kind} does not fit a {self.dimension}-D model")
            tag = f"{kind}_{'region' if dim == self.dimension else {2: 'face', 1: 'edge'}[dim]}"
            need(tag in self.arrays, f"{tag} is missing")
            c, ids = self.arrays[kind], self.arrays[tag]
            need(c.ndim == 2 and c.shape[1] == el.TYPES[kind][2] and c.dtype.kind in "iu" and ids.shape == (len(c),) and ids.dtype.kind in "iu", f"{kind}: wrong table shape or type")
            need(len(c) == 0 or (c.min() >= 0 and c.max() < len(P)), f"{kind}: node number out of range")
            s = np.sort(c, axis=1)
            need(not (s[:, 1:] == s[:, :-1]).any(), f"{kind}: an element uses one node twice")
            self._middle(kind, c)
            need(tag != f"{kind}_region" or not len(ids) or ids.min() > 0, "region numbers start at 1; 0 means that nothing is there")
            seen |= {kind, tag}
        for kind in [k for k in self.arrays if k in el.INTERFACES]:
            c, half = self.arrays[kind], el.TYPES[el.INTERFACES[kind]][2]
            need(c.ndim == 2 and c.shape[1] == 2 * half and c.dtype.kind in "iu" and (len(c) == 0 or (c.min() >= 0 and c.max() < len(P))), f"{kind}: bad table")
            size = np.ptp(P, axis=0).max()
            need(not len(c) or np.linalg.norm(P[c[:, :half]] - P[c[:, half:]], axis=2).max() <= 1e-6 * size, f"{kind}: opposite nodes are not at one place")
            self._middle(el.INTERFACES[kind], c[:, :half])
            seen.add(kind)
            if f"{kind}_interface" in self.arrays:
                need(self.arrays[f"{kind}_interface"].shape == (len(c),), f"{kind}_interface: wrong length")
                seen.add(f"{kind}_interface")
        if "periodic_pairs" in self.arrays:
            q, l = self.arrays["periodic_pairs"], self.arrays.get("periodic_entry")
            need(q.ndim == 2 and q.shape[1] == 2 and q.dtype.kind in "iu" and l is not None and l.shape == (len(q),) and (len(q) == 0 or (q.min() >= 0 and q.max() < len(P))), "periodic_pairs needs (n, 2) nodes and periodic_entry")
            seen |= {"periodic_pairs", "periodic_entry"}
        need(set(self.arrays) == seen, f"unknown tables {sorted(set(self.arrays) - seen)}")
        for kind, c, _ in self.blocks(self.dimension) if self.dimension == 3 else []:
            v = sum(el.integrate(f, P[c[:, n]] - P[c[:, :1]])[1] for f, n in el.face_nodes(kind))
            bad = np.flatnonzero(~(v > 0))
            need(not len(bad), f"{kind}: element {bad[0] if len(bad) else ''} has no positive volume")
        if self.dimension == 2:
            N = [np.cross(P[c[:, 1]] - P[c[:, 0]], P[c[:, 2]] - P[c[:, 0]]) for _, c, _ in self.blocks(2) if len(c)]
            N = np.vstack(N) if N else np.zeros((0, 3))
            need(not len(N) or (N @ N[0] > 0).all(), "2-D elements must all go around the same way")
        if self.dimension == 3 and any(len(c) for _, c, _ in self.blocks(3)):
            self._topology()

    def _middle(self, kind, c):
        """refuse a wrong order of the middle nodes: no exchange or rotation among them may fit better.  Curved edges pass."""
        _, corners, nodes = el.TYPES[kind]
        if nodes == corners or not len(c):
            return
        E, P = np.array(el.edges(kind)), self.points
        if len(E) < 2:
            return
        mid = (P[c[:, E[:, 0]]] + P[c[:, E[:, 1]]]) / 2
        d = ((P[c[:, corners:]][:, :, None] - mid[:, None]) ** 2).sum(3)
        own = np.einsum("nii->ni", d)
        suspect = np.flatnonzero((d.argmin(2) != np.arange(len(E))).any(1))
        # the order is best exactly when no cycle of exchanges lowers the sum of squared distances
        gain = d[suspect] - own[suspect][:, :, None]
        for k in range(len(E)):
            gain = np.minimum(gain, gain[:, :, k, None] + gain[:, None, k])
        size = np.ptp(P[c[suspect]], axis=1).max(1) if len(suspect) else np.zeros(0)
        wrong = suspect[np.einsum("nii->ni", gain).min(1) < -1e-9 * size ** 2] if len(suspect) else suspect
        need(not len(wrong), f"{kind}: the middle nodes of {len(wrong)} of {len(c)} elements (first {wrong[0] if len(wrong) else ''}) fit better when exchanged; "
             "check the node order, or very curved elements")

    def _topology(self):
        """each volume face is used once, or twice from opposite sides; each surface element is one such face, and knows both sides"""
        rows = list(self._element_faces())
        key = np.vstack([_key(f, n) for f, n, _ in rows])
        turn, reg = np.concatenate([_turn(f, n) for f, n, _ in rows]), np.concatenate([r for *_, r in rows])
        size = np.concatenate([np.full(len(n), n.shape[1]) for _, n, _ in rows])
        nodes = np.full((len(key), max(n.shape[1] for _, n, _ in rows)), -1, np.int64)
        at = 0
        for _, n, _ in rows:
            nodes[at:at + len(n), :n.shape[1]] = np.sort(n, axis=1)
            at += len(n)
        keys, inv = np.unique(_view(key), return_inverse=True)
        inv = inv.ravel()
        side = np.zeros((2, len(keys)), np.int64)  # region behind (its outward turn is +1) and in front, in the sorted-corner sense
        sample = np.zeros(len(keys), np.int64)
        sample[inv] = np.arange(len(inv))
        for k, sign in enumerate((1, -1)):
            pick = turn == sign
            need(np.bincount(inv[pick], minlength=len(keys)).max(initial=0) <= 1, "two volume elements lie on the same side of one face: doubled or overlapping elements")
            side[k, inv[pick]] = reg[pick]
        need((nodes == nodes[sample[inv]]).all(), "neighbouring elements do not share the middle nodes of their common face")
        used, self.sides = np.zeros(len(keys), int), {}
        for kind, c, ids in self.blocks(2):
            if not len(c):
                continue
            k = _view(_key(kind, c))
            i = np.minimum(np.searchsorted(keys, k), len(keys) - 1)
            lost = np.flatnonzero(keys[i] != k)
            need(not len(lost), f"face {int(ids[lost[0]]) if len(lost) else ''}: a {kind} is not a face of any volume element")
            s, n = sample[i], np.sort(c, axis=1)
            need((size[s] == c.shape[1]).all() and (nodes[s][:, :c.shape[1]] == n).all(), f"{kind}: middle nodes are not those of the volume element")
            mine = _turn(kind, c)
            np.add.at(used, i, 1)
            self.sides[kind] = np.where((mine == 1)[:, None], side[:, i].T, side[::-1, i].T)
        need(used.max(initial=0) <= 1, "a surface element is there twice")
        free = np.flatnonzero((side == 0).any(0))
        self._free = keys[free], used[free] == 1, side[:, free].max(0)

    def skin(self):
        """face numbers on the outside of the whole mesh; sheets that touch with separate nodes are not outside, matching or not"""
        need(self._free is not None, "the mesh has no volume elements")
        keys, has_face, region = self._free
        parts = []
        for kind, c, ids in self.blocks(2):
            k = _view(_key(kind, c))
            i = np.minimum(np.searchsorted(keys, k), len(keys) - 1)
            on = keys[i] == k
            parts += [(int(f), i[ids == f], on[ids == f]) for f in np.unique(ids)]
        K = keys.view(np.int64).reshape(-1, 4)
        tri = K[:, 0] < 0
        T = np.where(tri[:, None], K[:, [1, 2, 3, 3]], K)
        inner, partly, unclear = _touching(self.metres[T], tri, region, 1e-6 * np.ptp(self.metres, axis=0).max())
        need(not unclear, f"regions {sorted(unclear)[:4]} lie against each other on a round face with nodes that do not match; the mesh cannot tell "
             "whether they touch: let them share nodes, or name the outer faces one by one")
        need(not partly.any(), f"elements of regions {np.unique(region[partly]).tolist()} are covered only in part by a touching body; whether they are outside is unclear")
        missing = int((~has_face & ~inner).sum())
        need(not missing, f"{missing} outer element faces have no surface element")
        out, mixed = set(), set()
        for f, i, on in parts:
            on = on & ~inner[i]
            (out if on.all() else mixed if on.any() else set()).add(f)
        need(not mixed, f"only part of mesh face {sorted(mixed)} is outside")
        return out

    # --- geometry of the mesh itself ---
    def _element_faces(self):
        """every outward face of every volume element: (padded sorted corners, type, nodes, region)"""
        for kind, c, reg in self.blocks(3):
            for flat, n in el.face_nodes(kind):
                yield flat, c[:, n], reg

    def hull(self):
        """{region: [(surface type, outward nodes)]} of the region boundaries, joints and outer surface included"""
        if self._hull is None:
            rows = list(self._element_faces())
            need(rows, "the mesh has no volume elements")
            reg = np.concatenate([r for *_, r in rows])
            key = np.vstack([_key(f, n) for f, n, _ in rows])
            _, inv = np.unique(np.c_[key, reg], axis=0, return_inverse=True)
            alone = np.bincount(inv.ravel())[inv.ravel()] == 1
            out, at = {int(r): [] for r in np.unique(reg)}, 0
            for flat, n, r in rows:
                keep = alone[at:at + len(n)]
                at += len(n)
                for q in np.unique(r[keep]):
                    out[int(q)].append((flat, n[keep & (r == q)]))
            self._hull = out
        return self._hull

    def region_volumes(self):
        """m3, with curved elements as they are"""
        return {r: float(sum(el.integrate(f, self.metres[n])[1].sum() for f, n in parts)) for r, parts in self.hull().items()}

    def face_measures(self):
        """{face number: (area m2, centroid m)}"""
        if self._measures is None:
            area, moment = {}, {}
            for kind, c, ids in self.blocks(2):
                a, _, m = el.integrate(kind, self.metres[c])
                for i in np.unique(ids):
                    area[int(i)] = area.get(int(i), 0.0) + a[ids == i].sum()
                    moment[int(i)] = moment.get(int(i), 0.0) + m[ids == i].sum(0)
            self._measures = {i: (float(a), moment[i] / a) for i, a in area.items()}
        return dict(self._measures)

    def face_elements(self, i):
        """[(type, element rows)] of mesh face i"""
        if self._rows is None:
            self._rows = {}
            for kind, _, ids in self.blocks(2):
                order = np.argsort(ids, kind="stable")
                numbers, first = np.unique(ids[order], return_index=True)
                for n, rows in zip(numbers.tolist(), np.split(order, first[1:])):
                    self._rows.setdefault(n, []).append((kind, rows))
        return self._rows.get(i, [])

    def face_corners(self):
        """{face number: corner nodes}"""
        return {i: np.unique(np.concatenate([self.arrays[k][rows][:, :el.TYPES[k][1]].ravel() for k, rows in self.face_elements(i)])) for i in sorted(self.numbers("faces"))}

    def face_sides(self):
        """{face number: set of (region behind, region in front)}; the face's own normal points to the front, 0 = nothing there"""
        need(self._free is not None, "the mesh has no volume elements")
        if self._sides is None:
            self._sides = {}
            for kind, c, ids in self.blocks(2):
                for i in np.unique(ids):
                    self._sides.setdefault(int(i), set()).update(map(tuple, np.unique(self.sides[kind][ids == i], axis=0).tolist()))
        return self._sides

    def overturned(self):
        """{kind: (count, first)} of second-order volume elements that a middle node turns inside out somewhere.  Their volume is
        positive, so they are not refused, but a solver may refuse them or be wrong there.  pyramid13 is not looked at"""
        out = {}
        for kind, c, _ in self.blocks(3) if self.dimension == 3 else []:
            size = np.ptp(self.points, axis=0).max()
            least = el.least_jacobian(kind, self.points[c] / size) if len(c) else None
            bad = np.flatnonzero(least <= 0) if least is not None else []
            if len(bad):
                out[kind] = len(bad), int(bad[0])
        return out

    def coincident_nodes(self):
        return len(self.points) - len(np.unique(self.points, axis=0))

    def region_at(self, point_m):
        """region that holds a point, by the solid angle of each region's boundary; a point on a boundary is refused"""
        need(self.dimension == 3, "a point can mark a region only in 3-D")
        p, found, near = np.asarray(point_m, float), [], np.inf
        size = np.ptp(self.metres, axis=0).max()
        for r, parts in self.hull().items():
            turn = 0.0
            for flat, n in parts:
                T = el.triangles(flat, self.metres[n])
                near = min(near, _distance(T, p))
                a, b, c = (T[:, k] - p for k in range(3))
                la, lb, lc = (np.linalg.norm(x, axis=1) for x in (a, b, c))
                turn += 2 * np.arctan2(np.einsum("nd,nd->n", a, np.cross(b, c)), la * lb * lc + np.einsum("nd,nd->n", a, b) * lc
                                       + np.einsum("nd,nd->n", b, c) * la + np.einsum("nd,nd->n", c, a) * lb).sum()
            if abs(abs(turn) - 4 * np.pi) < 0.1:
                found.append(r)
        text = np.round(p, 9).tolist()
        need(near > 1e-6 * size, f"the point {text} lies on a region boundary")
        need(len(found) == 1, f"the point {text} is in {len(found)} regions, not one")
        return found[0]


def _distance(T, p):
    """distance from a point to the nearest of the triangles T (n, 3, 3)"""
    best = np.inf
    n = np.cross(T[:, 1] - T[:, 0], T[:, 2] - T[:, 0])
    n /= np.maximum(np.linalg.norm(n, axis=1), 1e-300)[:, None]
    h = np.einsum("nd,nd->n", p - T[:, 0], n)
    q, inside = p - h[:, None] * n, np.ones(len(T), bool)
    for k in range(3):
        a, b = T[:, k], T[:, (k + 1) % 3]
        inside &= np.einsum("nd,nd->n", np.cross(b - a, q - a), n) >= 0
        t = np.clip(np.einsum("nd,nd->n", p - a, b - a) / np.maximum(((b - a) ** 2).sum(1), 1e-300), 0, 1)
        best = min(best, np.linalg.norm(p - a - t[:, None] * (b - a), axis=1).min())
    return min(best, abs(h[inside]).min()) if inside.any() else best


def _view(k):
    return np.ascontiguousarray(k).view([("", k.dtype)] * 4).ravel()


def _touching(X, tri, region, tol):
    """for flat facets X (n, 4, 3; triangles repeat the last corner) on the free side of a mesh: lies wholly against others;
    lies partly against others; pairs of regions so close on a round face that chords hide whether they touch"""
    n = len(X)
    N = np.cross(X[:, 2] - X[:, 0], X[:, 3] - X[:, 1])
    N[tri] = np.cross(X[tri, 1] - X[tri, 0], X[tri, 2] - X[tri, 0])
    N /= np.maximum(np.linalg.norm(N, axis=1), 1e-300)[:, None]
    u, v = (q.ravel() for q in np.meshgrid(*[(np.arange(4) + .5) / 4] * 2))
    S = np.einsum("sk,nkd->nsd", np.stack([(1 - u) * (1 - v), u * (1 - v), u * v, (1 - u) * v], 1), X)
    lean, sag = _bend(X, N, tri)
    pad = tol + sag
    lo, hi = X.min(1) - pad[:, None], X.max(1) + pad[:, None]
    covered, touched, unclear = np.zeros((n, 16), bool), np.zeros(n, bool), []
    order = np.argsort(lo[:, 0])
    left, widest = lo[order, 0], (hi - lo)[:, 0].max(initial=0)
    for s in range(0, n, 256):
        p = order[s:s + 256]
        a, b = np.searchsorted(left, lo[p, 0].min() - widest), np.searchsorted(left, hi[p, 0].max(), "right")
        j = order[a:b]
        k, m = np.nonzero((lo[p][:, None] <= hi[None, j]).all(2) & (hi[p][:, None] >= lo[None, j]).all(2))
        k, m = p[k], j[m]
        turn, off = abs(np.einsum("nd,nd->n", N[k], N[m])), abs(np.einsum("nsd,nd->ns", S[k] - X[m, :1], N[m]))
        flat = (turn > 1 - 1e-6) & (off <= tol).all(1)
        close = ~flat & (region[k] != region[m]) & (sag[k] + sag[m] > 0) & (turn >= np.cos((lean[k] + lean[m]) / 2 + 1e-6)) & (off <= tol + sag[k, None] + sag[m, None]).any(1)
        keep = (k != m) & (flat | close)
        k, m, flat, off = k[keep], m[keep], flat[keep], off[keep]
        if not len(k):
            continue
        side = np.stack([np.einsum("nsd,nd->ns", np.cross((X[m, (e + 1) % 4] - X[m, e])[:, None], S[k] - X[m, e][:, None]), N[m]) for e in range(4)], 2)
        back = np.einsum("nsd,nd->ns", np.cross((X[m, 0] - X[m, 2])[:, None], S[k] - X[m, 2][:, None]), N[m])
        side[tri[m], :, 2:] = back[tri[m]][:, :, None]
        inside = (side > 0).all(2) | (side < 0).all(2)  # the corners run either way round
        np.logical_or.at(covered, k[flat], inside[flat])
        some = flat & inside.any(1)
        touched[k[some]] = touched[m[some]] = True
        near = ~flat & (inside & (off <= tol + sag[k, None] + sag[m, None])).any(1)
        unclear += zip(k[near].tolist(), m[near].tolist())
    inner = covered.all(1)
    return inner, touched & ~inner, {tuple(sorted((int(region[a]), int(region[b])))) for a, b in unclear if not inner[a] and not inner[b]}


def _bend(X, N, tri):
    """per facet: the largest turn to a neighbour over an edge (radians; more than 50 degrees is a real edge), and the chord height it explains"""
    n = len(X)
    pairs = [(0, 1), (1, 2), (2, 3), (3, 0)]
    P = np.round(X.reshape(-1, 3) / max(np.ptp(X, axis=(0, 1)).max(), 1e-300), 9)
    c = np.unique(P, axis=0, return_inverse=True)[1].reshape(n, 4)
    e = np.sort(np.concatenate([c[:, q] for q in pairs]), axis=1)
    f = np.tile(np.arange(n), 4)
    real = e[:, 0] != e[:, 1]
    e, f = e[real], f[real]
    way = np.lexsort(e.T)
    e, f = e[way], f[way]
    lean = np.zeros(n)
    for step in (1, 2, 3):  # an edge of touching bodies has up to four facets
        same = np.flatnonzero((e[step:] == e[:-step]).all(1))
        a, b = f[same], f[same + step]
        turn = np.arccos(np.clip(abs(np.einsum("nd,nd->n", N[a], N[b])), 0, 1))
        turn[(turn > np.radians(50)) | (turn < 1e-5)] = 0
        np.maximum.at(lean, a, turn)
        np.maximum.at(lean, b, turn)
    long = np.max([np.linalg.norm(X[:, a] - X[:, b], axis=1) for a, b in pairs], axis=0)
    return lean, long / 2 * np.tan(lean / 4)


def _key(kind, n):
    """the same for both ways around one face; a quadrilateral with crossed sides gets another key"""
    c = 3 if kind.startswith("tri") else 4
    q = n[:, :c].astype(np.int64)
    if c == 3:
        return np.c_[np.full(len(q), -1, np.int64), np.sort(q, axis=1)]
    row, k = np.arange(len(q)), q.argmin(1)
    a, b = q[row, (k + 1) % 4], q[row, (k - 1) % 4]
    return np.c_[q[row, k], np.minimum(a, b), q[row, (k + 2) % 4], np.maximum(a, b)]


def _turn(kind, n):
    """+1 or -1: the corners run up or down through their sorted order"""
    c = 3 if kind.startswith("tri") else 4
    q = n[:, :c]
    k = q.argmin(1)
    row = np.arange(len(q))
    return np.where(q[row, (k + 1) % c] < q[row, (k - 1) % c], 1, -1)


# --- the folder ---
def save(folder, model, mesh=None, shapes=(), overwrite=False):
    """Write a folder and read it back.  shapes: [(source file, name in the folder, length unit)].
    The new folder is written and loaded beside the old one, and then takes its place as a whole: a model that is refused, or a
    folder that is in use, leaves the old one as it was. Files that are not part of the old model move along. A file written under
    the same name must match its contents exactly. If an earlier saving was cut off, overwrite=True first takes the old folder back."""
    folder = os.path.abspath(folder)
    if os.path.lexists(folder):
        _check_tree(folder)
        need(os.path.isdir(folder), f"{folder} is not a model folder")
    need(mesh is not None or not model.get("mesh"), "this model has a mesh: pass it too, or set its mesh to None")
    need(overwrite or not os.path.exists(os.path.join(folder, "model.json")), f"{folder} already holds a model")
    spare = _cut_off(folder)
    if spare:
        need(overwrite and len(spare) == 1, f"saving {folder} was cut off, and the old model is in {spare}; rename the right one to {os.path.basename(folder)}" +
             (", or save with overwrite=True" if len(spare) == 1 else ""))
        recovery = os.path.join(os.path.dirname(folder), spare[0])
        _check_tree(recovery)
        _rename(recovery, folder)
    os.makedirs(os.path.dirname(folder), exist_ok=True)
    draft = f"{folder}.new-{uuid.uuid4().hex[:12]}"
    os.mkdir(draft)  # not tempfile: its folders are private, and the files would keep that
    try:
        out = {"recipe": None, "mesh_request": None, **{g: {} for g in GROUPS}, "interfaces": {}, "periodic": [], "coils": {}, **model, "format": FORMAT, "mesh": None}
        given = {name for _, name, _ in shapes}
        out["shapes"] = [s for s in model.get("shapes", []) if s["file"] not in given]
        for s in out["shapes"]:
            file_name(s["file"])
            need(os.path.isfile(os.path.join(folder, s["file"])), f"{s['file']} is not in {folder}; give it in shapes")
            shutil.copyfile(os.path.join(folder, s["file"]), os.path.join(draft, s["file"]))
        for source, name, unit in shapes:
            file_name(name)
            need(os.path.isfile(source), f"{source}: no such file")
            shutil.copyfile(source, os.path.join(draft, name))
            out["shapes"].append({"file": name, "kind": name.rsplit(".", 1)[-1].lower(), "unit": unit, "sha256": sha256(os.path.join(draft, name))})
        if mesh is not None:
            np.savez_compressed(os.path.join(draft, "mesh.npz"), **mesh.arrays)
            out["mesh"] = {"unit": mesh.unit, "dimension": mesh.dimension, "sha256": sha256(os.path.join(draft, "mesh.npz"))}
        with open(os.path.join(draft, "model.json"), "w", encoding="utf-8", newline="\n") as f:
            try:
                text = json.dumps(out, ensure_ascii=False, indent=1, allow_nan=False, default=_plain)
            except (TypeError, ValueError) as e:
                raise ModelError(f"the model cannot be written: {e}") from e
            f.write(text + "\n")
        done = load(draft)
        snapshot = _bring_along(folder, draft)
        _exchange(draft, folder, snapshot)
        return done
    finally:
        _remove(draft)


def _is_link(info):
    return stat.S_ISLNK(info.st_mode) or bool(
        getattr(info, "st_file_attributes", 0) & stat.FILE_ATTRIBUTE_REPARSE_POINT
    )


def _check_tree(path):
    info = os.lstat(path)
    need(not _is_link(info), f"{path} is a symbolic link or reparse point; move it away before saving")
    if stat.S_ISDIR(info.st_mode):
        for name in os.listdir(path):
            _check_tree(os.path.join(path, name))


def _owned_files(folder):
    recognized = False
    foreign_format = None
    try:
        with open(os.path.join(folder, "model.json"), encoding="utf-8") as f:
            old = json.load(f, object_pairs_hook=_once)
        recognized = old["format"] == FORMAT
        if not recognized:
            foreign_format = repr(old["format"])
            return None, recognized, foreign_format
        rows = old["shapes"]
        need(isinstance(rows, list), "invalid shape rows")
        entries = {}
        for row in rows:
            name = row["file"]
            file_name(name)
            need(name.casefold() not in entries, "duplicate shape name")
            need(row["unit"] in UNITS and row["kind"] == name.rsplit(".", 1)[-1].lower(), "invalid shape row")
            entries[name.casefold()] = (name, row["sha256"])
        mesh = old["mesh"]
        if mesh is not None:
            need(mesh["unit"] in UNITS and mesh["dimension"] in (1, 2, 3), "invalid mesh row")
            entries["mesh.npz"] = ("mesh.npz", mesh["sha256"])
        need(all(re.fullmatch(r"[0-9a-f]{64}", digest) for _, digest in entries.values()), "invalid hash")
        return entries, recognized, foreign_format
    except (OSError, ValueError, KeyError, TypeError):
        return None, recognized, foreign_format


def _snapshot(folder):
    files = {}

    def visit(path, relative):
        info = os.lstat(path)
        need(not _is_link(info), f"{path} is a symbolic link or reparse point; move it away before saving")
        if stat.S_ISDIR(info.st_mode):
            files[relative] = None
            for name in os.listdir(path):
                visit(os.path.join(path, name), os.path.join(relative, name))
        else:
            files[relative] = sha256(path)

    visit(folder, "")
    return files


def _bring_along(folder, draft):
    """Copy files that the old manifest and hashes do not establish as owned."""
    if not os.path.isdir(folder):
        return {}
    snapshot = _snapshot(folder)
    owned, recognized, foreign_format = _owned_files(folder)
    entries = owned or {}
    written = {name.casefold(): name for name in os.listdir(draft)}
    clashes, rest = [], []
    for name in os.listdir(folder):
        key = name.casefold()
        a, b = os.path.join(folder, name), os.path.join(draft, name)
        if key == "model.json" and recognized and os.path.isfile(a):
            continue
        if key in entries and name == entries[key][0] and os.path.isfile(a) and snapshot.get(name) == entries[key][1]:
            continue
        if (written.get(key) == name and snapshot.get(name) is not None
                and os.path.isfile(b) and sha256(b) == snapshot[name]):
            continue
        why = "changed since it was saved" if key in entries else "is not part of the model there (not named in a valid old manifest)"
        if foreign_format is not None:
            why += f" (model.json uses another format: {foreign_format})"
        elif owned is None and os.path.isfile(os.path.join(folder, "model.json")):
            why += " (model.json is damaged)"
        if key in written:
            clashes.append(f"{name} {why}")
        else:
            rest.append((a, b))
    need(not clashes, f"{', '.join(clashes)} in {folder} would be lost: move it away, or use another name")
    for a, b in rest:
        shutil.copytree(a, b) if os.path.isdir(a) else shutil.copy2(a, b)
        name = os.path.basename(a)
        for relative, digest in snapshot.items():
            if relative == name or relative.startswith(name + os.sep):
                copied = os.path.join(draft, relative)
                same = os.path.isdir(copied) if digest is None else os.path.isfile(copied) and sha256(copied) == digest
                need(same, f"{relative} changed during save")
    return snapshot


def _remove(folder):
    """a whole folder of ours, read-only files too"""
    def retry(func, path, error):
        info = os.lstat(path)
        if (isinstance(error[1], PermissionError) and func in (os.unlink, os.rmdir)
                and not _is_link(info) and (stat.S_ISDIR(info.st_mode) or info.st_nlink == 1)):
            os.chmod(path, stat.S_IRWXU)
            func(path)
        else:
            raise error[1]

    try:
        if os.path.lexists(folder):
            shutil.rmtree(folder, onerror=retry)
    except OSError:
        warnings.warn(f"{folder} is an old copy that could not be deleted", stacklevel=3)


def _cut_off(folder):
    """names of old folders beside one that is not there: saving moved the old one away and was stopped"""
    folder = os.path.abspath(folder)
    beside = os.path.dirname(folder)
    if os.path.exists(folder) or not os.path.isdir(beside):
        return []
    basename = os.path.normcase(os.path.basename(folder))
    ours = re.compile(r"\.old-[0-9a-f]{12}\Z")  # as _exchange names them
    candidates = []
    for name in os.listdir(beside):
        backup = ours.search(name)
        if backup and os.path.normcase(name[:backup.start()]) == basename:
            path = os.path.join(beside, name)
            info = os.lstat(path)
            if stat.S_ISDIR(info.st_mode) and not _is_link(info):
                manifest = os.path.join(path, "model.json")
                if os.path.lexists(manifest):
                    info = os.lstat(manifest)
                    if stat.S_ISREG(info.st_mode) and not _is_link(info) and _owned_files(path)[0] is not None:
                        candidates.append(name)
    return sorted(candidates)


def _exchange(draft, folder, snapshot):
    old = f"{folder}.old-{uuid.uuid4().hex[:12]}"
    moved = False
    need(not os.path.lexists(old), f"{old} already exists")
    try:
        if os.path.isdir(folder):
            _rename(folder, old)
            moved = True
            current = _snapshot(old)
            for name in sorted(snapshot.keys() | current.keys()):
                need(name in snapshot and name in current and snapshot[name] == current[name],
                     f"{name or folder} changed during save")
        _rename(draft, folder)
    except BaseException as e:
        if moved and not os.path.lexists(folder):
            os.replace(old, folder)
        if isinstance(e, OSError):
            raise ModelError(f"{folder} is in use, perhaps open in another program; nothing was changed ({e})") from e
        raise
    if moved:
        _remove(old)


def _rename(a, b):
    for wait in (0.1, 0.2, 0.4, 0.8, None):  # virus scanners hold new files for a moment
        try:
            return os.replace(a, b)
        except PermissionError:
            if wait is None:
                raise
            time.sleep(wait)


def _plain(v):
    if isinstance(v, np.generic):
        return v.item()
    raise TypeError(f"{type(v).__name__} is not a number, text, list or table")


def _no_nan(text):
    raise ModelError(f"model.json holds {text}")


def _json_finite_float(text):
    v = float(text)
    need(np.isfinite(v), f"model.json holds {text}")
    return v


def _once(pairs):
    out = dict(pairs)
    need(len(out) == len(pairs), f"model.json says {sorted({k for k, _ in pairs if sum(k == q for q, _ in pairs) > 1})} twice")
    return out


def load(folder):
    """(model, Mesh or None) after the file checks; names are looked up again by check.check()"""
    try:
        return _load(os.fspath(folder))
    except ModelError:
        raise
    except (OSError, ValueError, KeyError, TypeError, AttributeError, IndexError, OverflowError, RecursionError, EOFError, zipfile.BadZipFile) as e:
        raise ModelError(f"{folder} is damaged: {type(e).__name__}: {e}") from e


def _numbers(v, n, what):
    need(isinstance(v, list) and len(v) == n and all(type(x) in (int, float) for x in v), f"{what} needs {n} numbers")



_JSON_FIELDS = {
    "root": frozenset("format recipe mesh mesh_request regions faces edges nodes interfaces coils shapes periodic".split()),
    "recipe": frozenset({"plan", "values"}),
    "mesh": frozenset({"sha256", "unit", "dimension"}),
    "shape": frozenset({"file", "unit", "sha256", "kind"}),
    "regions": frozenset({"origin", "mesh", "find", "point", "point_m", "feature", "copy", "cad_volume_m3", "mesh_volume_m3"}),
    "faces": frozenset({"origin", "mesh", "find"}),
    "edges": frozenset({"origin", "mesh"}),
    "nodes": frozenset({"origin", "mesh"}),
    "interfaces": frozenset({"origin", "mesh"}),
    "mesh_request": frozenset({"size_m", "faces", "regions", "order"}),
    "periodic": frozenset({"from", "to", "shift_m", "axis", "angle_deg", "axis_point_m"}),
}


_COUNT = lambda v: type(v) is int and v >= 0
_INDICES = lambda v: isinstance(v, list) and len(v) > 0 and all(_COUNT(i) for i in v)
_TEXT = lambda v: isinstance(v, str)
# (group, kind of selector): {key: test of its value}; "by" and, for a face, "region" may always stand beside them
_FIND = {
    ("regions", "shape"): {"shape": _TEXT, "bodies": _INDICES},
    ("faces", "shape"): {"shape": _TEXT, "faces": _INDICES},
    ("faces", "outer"): {},
    ("faces", "recipe outer"): {"outer": lambda v: v is True},
    ("faces", "recipe plane"): {"plane": lambda v: v in ("Top", "Front", "Right"), "offset": lambda v: type(v) in (int, float, str)},
    ("faces", "recipe feature"): {"feature": _TEXT, "side": lambda v: v in ("start", "end", "side"), "shape": _COUNT, "edge": _COUNT, "copy": _COUNT,
                                  "all": lambda v: isinstance(v, bool)},
}


def _find_fields(name, group, find):
    """a key that the chosen selector would not read is refused, like an unknown one"""
    need(isinstance(find, dict) and find.get("by") in ("recipe", "shape", "outer"), f"{name}: find by recipe, shape or outer")
    kind = find["by"]
    if kind == "recipe":
        kind = next((f"recipe {k}" for k in ("outer", "plane", "feature") if k in find), None)
        need(kind, f"{name}: a recipe selector needs outer, plane or feature")
    keys = _FIND[group, kind]
    extra = find.keys() - keys.keys() - ({"by", "region"} if group == "faces" else {"by"})
    need(not extra, f"{name}: find by {kind} has no {sorted(extra)}")
    lost = {"shape": {"shape", *keys}, "recipe feature": {"feature", "side"}}.get(kind, set()) - find.keys()
    need(not lost, f"{name}: find by {kind} needs {sorted(lost)}")
    wrong = sorted(k for k, test in keys.items() if k in find and not test(find[k]))
    need(not wrong, f"{name}: find has a wrong value for {wrong}")


def _json_fields(row, kind):
    need(isinstance(row, dict), f"{kind} must be an object")
    extra = row.keys() - _JSON_FIELDS[kind]
    need(not extra, f"{kind}: unknown keys {sorted(extra)}")


def _load(folder):
    from ._coils import check_rows
    path = os.path.join(folder, "model.json")
    if not os.path.isfile(path):
        spare = _cut_off(folder)
        raise ModelError(f"{folder} holds no model.json" + (f"; saving was cut off, and the old model is in {spare}" if spare else ""))
    with open(path, encoding="utf-8") as f:
        m = json.load(f, parse_constant=_no_nan, parse_float=_json_finite_float, object_pairs_hook=_once)
    need(isinstance(m, dict) and m.get("format") == FORMAT, f"format {m.get('format') if isinstance(m, dict) else None!r} is not {FORMAT}")
    _json_fields(m, "root")
    tables = {**{g: dict for g in GROUPS}, "interfaces": dict, "coils": dict, "shapes": list, "periodic": list}
    lost = {"recipe", "mesh", "mesh_request", *tables} - set(m)
    need(not lost, f"model.json has no {sorted(lost)}")
    for k, kind in tables.items():
        need(isinstance(m[k], kind) and all(isinstance(r, dict) for r in (m[k].values() if kind is dict else m[k])), f"{k} must be a {'table of names' if kind is dict else 'list'}")
    need(m["recipe"] is None or isinstance(m["recipe"], dict) and isinstance(m["recipe"].get("plan"), dict), "recipe needs its plan")
    if m["recipe"] is not None:
        _json_fields(m["recipe"], "recipe")
    for s in m["shapes"]:
        _json_fields(s, "shape")
        file_name(s["file"])
        need(s["unit"] in UNITS, f"unknown length unit {s['unit']!r}")
        need("kind" not in s or s["kind"] == s["file"].rsplit(".", 1)[-1].lower(), f"{s['file']}: kind {s.get('kind')!r} is not its suffix")
        need(os.path.isfile(os.path.join(folder, s["file"])) and sha256(os.path.join(folder, s["file"])) == s["sha256"], f"{s['file']} is missing or was changed")
    need(len({s["file"].casefold() for s in m["shapes"]}) == len(m["shapes"]), "two shape files have one name")
    mesh = None
    if m["mesh"] is not None:
        _json_fields(m["mesh"], "mesh")
        path = os.path.join(folder, "mesh.npz")
        need(os.path.isfile(path), "mesh.npz is missing")
        need(sha256(path) == m["mesh"]["sha256"], "mesh.npz was changed")
        with np.load(path, allow_pickle=False) as z:
            mesh = Mesh({k: z[k] for k in z.files}, m["mesh"]["unit"], m["mesh"]["dimension"])
    for group in (*GROUPS, "interfaces"):
        for name, row in m[group].items():
            _json_fields(row, group)
            usable(name, group)
            need(row.get("mesh") is None or isinstance(row["mesh"], list) and all(type(i) is int for i in row["mesh"]), f"{name}: mesh is a list of numbers")
    for group in GROUPS:
        known = mesh.numbers(group) if mesh else None
        for name, row in m[group].items():
            need(row.get("origin") in ORIGINS, f"{name}: origin must be one of {ORIGINS}")
            if mesh:
                need(row.get("mesh"), f"{name}: no {group} in the mesh")
                need(len(set(row["mesh"])) == len(row["mesh"]) and set(row["mesh"]) <= known, f"{name}: a number is not in the mesh")
            for k in ("cad_volume_m3", "mesh_volume_m3") if group == "regions" else ():
                need(row.get(k) is None or (type(row[k]) in (int, float) and row[k] > 0), f"{name}: {k} must be positive")
    if mesh and mesh.dimension == 2:
        need(not m["faces"] and not m["periodic"] and not any(r.get("find") or "point" in r or "point_m" in r or r.get("cad_volume_m3") or r.get("mesh_volume_m3") for r in m["regions"].values()),
             "a 2-D model holds regions, edges and nodes by number only")
    for name, row in m["regions"].items():
        need((row.get("find") or {}).get("by") in (None, "shape"), f"{name}: a region is found by shape or by a point")
        need("point" not in row or m["recipe"], f"{name}: its point needs a recipe")
        need("point" not in row or isinstance(row["point"], list) and len(row["point"]) == 3 and all(type(v) in (int, float, str) for v in row["point"]), f"{name}: a point has three coordinates")
        if "feature" in row or "copy" in row:
            need("point" in row and _TEXT(row.get("feature")) and _COUNT(row.get("copy")), f"{name}: feature and copy (an integer from 0) go together, with a point")
        if "point_m" in row:
            _numbers(row["point_m"], 3, f"{name}: point_m")
    joints = {int(i) for k in el.INTERFACES if mesh and f"{k}_interface" in mesh.arrays for i in mesh.arrays[f"{k}_interface"]}
    for name, row in m["interfaces"].items():
        need(row.get("origin") in ORIGINS and row.get("mesh") and set(row["mesh"]) <= joints, f"interface {name}: needs an origin and numbers of the mesh")
    if mesh and "periodic_entry" in mesh.arrays:
        need(set(mesh.arrays["periodic_entry"].tolist()) <= set(range(len(m["periodic"]))), "periodic_entry: no such periodic entry")
    files = {s["file"] for s in m["shapes"]}
    for group, name, row in [(g, n, r) for g in ("regions", "faces") for n, r in m[g].items()]:
        find = row.get("find")
        if find is None:
            continue
        _find_fields(name, group, find)
        need("region" not in find or find["region"] in m["regions"], f"{name}: unknown region {find.get('region')!r}")
        need(find["by"] != "recipe" or m["recipe"], f"{name}: there is no recipe")
        need(find["by"] != "shape" or find.get("shape") in files, f"{name}: unknown shape file")
    check_rows(m["coils"], m["regions"], bool(m["recipe"]))
    need(all(r["origin"] in ORIGINS for r in m["coils"].values()), f"coils: origin must be one of {ORIGINS}")
    q = m["mesh_request"]
    if q is not None:
        _json_fields(q, "mesh_request")
        need(type(q.get("order", 1)) is int and q.get("order", 1) in (1, 2), "mesh_request: order must be 1 or 2")
        need(all(x in m[g] for g in ("faces", "regions") for x in q.get(g, {})), "mesh_request: unknown key or name")
        need(all(type(v) in (int, float) and v > 0 for v in [q.get("size_m", 1), *q.get("faces", {}).values(), *q.get("regions", {}).values()]), "mesh_request: sizes are positive metres")
    for q in m["periodic"]:
        _json_fields(q, "periodic")
        need(q["from"] in m["faces"] and q["to"] in m["faces"], "periodic: unknown face name")
        need(q["from"] != q["to"], "periodic: from and to are the same face")
        keys = set(q) - {"from", "to"}
        need(keys == {"shift_m"} or {"axis", "angle_deg"} <= keys <= {"axis", "angle_deg", "axis_point_m"}, "periodic: give shift_m, or axis and angle_deg (and axis_point_m)")
        for k in keys - {"angle_deg"}:
            _numbers(q[k], 3, f"periodic: {k}")
        need(any(q["shift_m"] if "shift_m" in q else q["axis"]) and ("angle_deg" not in q or type(q["angle_deg"]) in (int, float)), "periodic: the motion is no motion")
    return m, mesh


def unnamed(m, mesh, group):
    """numbers without any name: "everything else", for default conditions"""
    return sorted(mesh.numbers(group) - {i for r in m[group].values() for i in r["mesh"]})
