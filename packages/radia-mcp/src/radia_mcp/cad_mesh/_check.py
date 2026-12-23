"""Find every name again from the model's own contents, and compare volumes.  The verdicts on shape and names stay apart."""
import os
from collections import namedtuple

try:

    import numpy as np

except ModuleNotFoundError as exc:

    raise ImportError("Install radia-mcp[cad-mesh] for this CAD mesh operation") from exc

from . import elements as el
from . import shapes as shp
from ._coils import Coil
from .model import GROUPS, ModelError, _key, load, need
from .recipe import Recipe, RecipeError

Problem = namedtuple("Problem", "part name text key", defaults=(None,))  # key: (group, name) in model.json
CURVED = 0.03      # a flat-sided mesh cuts corners off curved faces
EXACT = 1e-6


class Report:
    def __init__(self):
        self.problems, self.notes, self.numbers = [], [], {}

    def bad(self, part, name, text, key=None):
        p = Problem(part, name, text, key)
        if p not in self.problems:
            self.problems.append(p)

    @property
    def ok(self):
        return not self.problems

    def verdict(self, part):
        return not [p for p in self.problems if p.part == part]

    def __str__(self):
        head = f"shape {'ok' if self.verdict('shape') else 'NOT ok'}, names {'ok' if self.verdict('names') else 'NOT ok'}"
        return "\n".join([head] + [f"  {p.part}: {p.name}: {p.text}" for p in self.problems] + [f"  note: {n}" for n in self.notes])


# --- recipe -> mesh ---
def _facets(mesh):
    """per surface element: corner points in mm (n, c, 3), normals, face numbers"""
    for kind, c, ids in mesh.blocks(2):
        X = mesh.metres[c[:, :el.TYPES[kind][1]]] * 1e3
        n = np.cross(X[:, 1] - X[:, 0], X[:, 2] - X[:, 0]) if X.shape[1] == 3 else np.cross(X[:, 2] - X[:, 0], X[:, 3] - X[:, 1])
        yield X, n / np.linalg.norm(n, axis=1)[:, None], ids


def _ambiguous(find, owners, what):
    """a feature selector without region or "all" must not reach over several bodies.  owners: the bodies, or the mesh regions on
    the material side, of the faces that match"""
    if "feature" in find and "region" not in find and not find.get("all"):
        need(len(owners) <= 1, f"the faces belong to different {what}; give region, or all: true")


def mesh_faces(mesh, recipe, find, facets=None):
    """mesh face numbers a recipe selector means; a face that matches only in part is an error, never a guess"""
    recipe.check_selector(find)
    need("region" not in find or "_region" in find, "a region is found by its name: use name_mesh")
    if find.get("outer"):
        return _outer(mesh, find)
    sides, facets, inside = mesh.face_sides(), facets or list(_facets(mesh)), list(find.get("_region", []))
    total, right, wrong, foreign = {}, {}, {}, {}  # face -> facets; (copy, face) -> [facets, regions behind them, regions in front], by the way they lie
    for (kind, _, _), (X, N, ids) in zip(mesh.blocks(2), facets):
        for i, k in zip(*np.unique(ids, return_counts=True)):
            total[int(i)] = total.get(int(i), 0) + int(k)
        for q, m in enumerate(recipe.match_facets(find, X, N)):
            m = np.flatnonzero(m)
            if not len(m):
                continue
            pair = mesh.sides[kind][m]
            if "feature" in find:
                behind = recipe.material_behind(find, X[m], N[m])[q] > 0
                own, other = np.where(behind, *pair.T), np.where(behind, *pair.T[::-1])
                good = np.isin(own, inside) if "_region" in find else own != 0
                alien = np.zeros(len(m), bool)
                if "_region" not in find and good.any():  # air is a region too: the recipe tells on which side the feature's own body is
                    k = np.flatnonzero(good)
                    told, two = recipe.has_material({**find, "copy": find.get("copy", q)}, X[m][k], N[m][k] * np.where(behind[k], -1, 1)[:, None])[0], other[k] != 0
                    need(not (two & (told < 0)).any(), f"mesh face {sorted(set(ids[m][k][two & (told < 0)].tolist()))} lies between two regions; give region")
                    gone = two & (told == 0)  # nothing is left there, or the chords of a coarse mesh reach across a hole beside a thin rim
                    need(not gone.any(), f"mesh face {sorted(set(ids[m][k][gone].tolist()))} lies where {find['feature']} left no material: it faces the other way, is another feature's, or bounds a rim that is thin for so coarse a mesh; give region")
                    alien[k] = told == 2
                    good &= ~alien
            else:
                alien = np.zeros(len(m), bool)
                own, other, good = *pair.T, np.isin(pair, inside).any(1) if "_region" in find else np.ones(len(m), bool)
            for to, pick in ((right, good), (foreign, alien), (wrong, ~good & ~alien)):
                for i in np.unique(ids[m][pick]):
                    f = pick & (ids[m] == i)
                    row = to.setdefault((q, int(i)), [0, set(), set()])
                    row[0] += int(f.sum())
                    row[1] |= set(own[f].tolist())
                    row[2] |= set(other[f].tolist())
    for k in list(foreign):  # a later ADD joined that body to the feature's own: one region now
        own = set().union(*(r[1] for (q, _), r in right.items() if q == k[0]))
        if foreign[k][1] <= own:
            n, behind, front = foreign.pop(k)
            row = right.setdefault(k, [0, set(), set()])
            row[0] += n
            row[1] |= behind
            row[2] |= front
    need(find.get("all") or not foreign, f"mesh face {sorted({i for _, i in foreign})} {_NEW}")
    whole = {k: r for k, r in right.items() if r[0] == total[k[1]]}
    hit = {i for _, i in whole}
    if "feature" in find:
        for q in {q for q, _ in whole}:
            _ambiguous(find, set().union(*(r[1] for k, r in whole.items() if k[0] == q)), "regions")
        if hit and find.get("all") and "_region" not in find:  # sheets of bodies that touch the feature's own
            have = set().union(*(r[1] for r in whole.values()))
            hit |= {i for (_, i), r in wrong.items() if r[0] == total[i] and not r[2] & have}
            hit |= {i for (_, i), r in foreign.items() if r[0] == total[i] and not r[1] & have}
    part = {i for (_, i), r in right.items() if r[0] < total[i]} - hit
    need(not part, f"only part of mesh face {sorted(part)} is meant")
    need(hit, "no mesh face is there" + (_OTHER if (wrong or foreign) and "feature" in find else ""))
    return sorted(hit)


_NEW = "belongs to another body, which a later feature made; give region, or all: true"
_OTHER = " that this feature made: what lies there faces the other way, or belongs to another region; name it by the feature that made it"


def _outer(mesh, find):
    """faces of the skin, of one region if the selector has it"""
    skin = mesh.skin()
    if "_region" not in find:
        return sorted(skin)
    sides, inside = mesh.face_sides(), set(find["_region"])
    hit = {i for i in skin if any(inside & set(s) for s in sides[i])}
    part = {i for i in hit if not all(inside & set(s) for s in sides[i])}
    need(not part, f"only part of mesh face {sorted(part)} belongs to that region")
    need(hit, "that region is nowhere outside")
    return sorted(hit)


def name_mesh(mesh, recipe, regions, faces):
    """Fill in the mesh numbers.  regions: {name: {"point": [x, y, z]}}, faces: {name: selector, "region" optional}; returns model parts"""
    R = {n: {"origin": "person", **r, "mesh": [mesh.region_at(recipe.point_mm(r) * 1e-3)]} for n, r in regions.items()}
    taken = [r["mesh"][0] for r in R.values()]
    need(len(set(taken)) == len(taken), "two region points lie in one mesh region")
    facets, F = list(_facets(mesh)), {}
    for n, s in faces.items():
        try:
            need(isinstance(s, dict) and "_region" not in s, "unknown selector")
            need("region" not in s or s["region"] in R, f"unknown region {s.get('region')!r}")
            f = {**s, **({"_region": R[s["region"]]["mesh"]} if "region" in s else {})}
            F[n] = {"origin": "person", "find": {"by": "recipe", **s}, "mesh": mesh_faces(mesh, recipe, f, facets)}
        except (ModelError, RecipeError) as e:
            raise ModelError(f"{n}: {e}") from None
    return {"regions": R, "faces": F}


# --- mesh <-> shape file ---
def link(mesh, shape, tolerance_m=None, curved=CURVED):
    """{mesh face: {CAD face: area (m2) of the elements lying on it}}, by the corner nodes.

    Many to many: bodies may overlap, and a mesher may join smooth neighbours into one mesh face.  Where touching bodies
    keep separate nodes, two sheets lie on one place: a CAD face covered twice keeps only the sheets of its own body.
    """
    size = np.ptp(mesh.metres, axis=0).max()
    tol = 1e-5 * size if tolerance_m is None else tolerance_m
    area, links = {i: a for i, (a, _) in mesh.face_measures().items()}, {}
    for i, n in mesh.face_corners().items():
        X = mesh.metres[n]
        ends = X[np.unique([X.argmin(0), X.argmax(0)])]  # six nodes tell that most faces are far away
        on = [f for f in shape.faces if f.distance(ends, tol) <= tol and f.distance(X, tol) <= tol]
        if len(on) > 1:
            on = _nearest(on, np.vstack([_centres(mesh, k, mesh.arrays[k][e]) for k, e in mesh.face_elements(i)]), size, tol)
        links[i] = {f.number: area[i] for f in on} or _split(mesh, shape, i, size, tol)
    twice = [j for j, rel in uncovered(mesh, shape, links, curved) if rel > 0]
    for j in twice:
        for i, h in links.items():
            if j in h and _inner(mesh, shape, i, j, tol) == 0:
                del h[j]
    return links


def _inner(mesh, shape, i, j, tol):
    """the region on the material side of CAD face j where mesh face i lies on it; 0 = nothing"""
    f = shape.faces[j]
    for kind, rows in mesh.face_elements(i):
        for e in rows:
            corners = mesh.metres[mesh.arrays[kind][e, :el.TYPES[kind][1]]]
            if f.distance(corners, tol) <= tol:
                n = np.cross(corners[1] - corners[0], corners[2] - corners[0])
                behind, front = mesh.sides[kind][e]
                return int(behind if n @ f.outward(corners.mean(0, keepdims=True))[0] > 0 else front)
    return 0


def _centres(mesh, kind, c):
    return mesh.metres[c[:, :el.TYPES[kind][1]]].mean(1)


def _nearest(faces, centres, size, tol):
    """All corners of a coarse end cap also lie on the rim of its cylinder; the element centres tell which one is meant."""
    d = [f.distance(centres, size) for f in faces]
    return [f for f, x in zip(faces, d) if x <= min(d) + tol]


def _closest(faces, on, centres, size, tol):
    """on (faces, elements): where the corners lie on several faces, only the one nearest to the middle is meant"""
    many = np.flatnonzero(on.sum(0) > 1)
    if len(many):
        d = np.full((len(faces), len(many)), np.inf)
        for f, row, q in zip(faces, d, on[:, many]):
            if q.any():
                row[q] = f.each(centres[many[q]], size)
        on = on.copy()
        on[:, many] &= d <= d.min(0) + tol
    return on


def _split(mesh, shape, i, size, tol):
    """a mesh face over several CAD faces: every element must lie on one of them, otherwise the face counts as lost"""
    out = {}
    for kind, rows in mesh.face_elements(i):
        c = mesh.arrays[kind][rows]
        corners = c[:, :el.TYPES[kind][1]]
        nodes, inv = np.unique(corners, return_inverse=True)
        inv, area, centre = inv.reshape(corners.shape), el.integrate(kind, mesh.metres[c])[0], _centres(mesh, kind, c)
        on = np.array([np.isfinite(f.each(mesh.metres[nodes], tol)) for f in shape.faces])[:, inv].all(2)
        if not on.any(0).all():
            return {}
        on = _closest(shape.faces, on, centre, size, tol)
        for f, q in zip(shape.faces, on):
            if q.any():
                out[f.number] = out.get(f.number, 0.0) + float(area[q].sum())
    return out


def uncovered(mesh, shape, links, curved=CURVED):
    """[(CAD face, relative area error)] where the mesh on it does not add up to it"""
    out = []
    for f in shape.faces:
        rel = sum(h.get(f.number, 0.0) for h in links.values()) / f.area_m2 - 1
        if abs(rel) > (EXACT if f.straight else curved):
            out.append((f.number, rel))
    return out


def owners(mesh, shape, links, tolerance_m=None):
    """({region: body}, regions that fill their body).  The faces that hold the region from inside decide; faces of other bodies
    that cut into it, or that only the mesh has, say nothing about it."""
    tol = 1e-5 * np.ptp(mesh.metres, axis=0).max() if tolerance_m is None else tolerance_m
    inner = {(i, j): _inner(mesh, shape, i, j, tol) for i, h in links.items() for j in h}
    sides, out, whole = mesh.face_sides(), {}, set()
    for r in mesh.numbers("regions"):
        bound = [i for i, s in sides.items() if any(r in q for q in s) and not all(q == (r, r) for q in s)]
        held = [b for i in bound for b in [{shape.faces[j].body for j in links[i] if inner[i, j] == r}] if b]
        both = set.intersection(*held) if held else set()
        if both:
            out[r] = min(both, key=shape.volumes_m3.get)
            if len(held) == len(bound):
                whole.add(r)
    return out, whole


def _fills(mesh, shape, body, whole, curved):
    """[(region, relative volume error)] of regions that should fill their body and do not"""
    straight, volume = {}, mesh.region_volumes()
    for f in shape.faces:
        straight[f.body] = straight.get(f.body, True) and f.straight
    rel = {r: volume[r] / shape.volumes_m3[body[r]] - 1 for r in whole}
    return [(r, x) for r, x in rel.items() if not abs(x) <= (EXACT if straight[body[r]] else curved)]


def name_mesh_by_shape(mesh, shape, file, regions, faces, others=None, tolerance_m=None, curved=CURVED):
    """Fill in the mesh numbers without a recipe.  regions: {name: body}, faces: {name: [CAD faces]} of the shape stored as file;
    others: {name: {"point_m": [x, y, z]}} for regions that only the mesh has, such as air.  Returns model parts."""
    links = link(mesh, shape, tolerance_m, curved)
    (body, whole), area = owners(mesh, shape, links, tolerance_m), {i: a for i, (a, _) in mesh.face_measures().items()}
    wrong = _fills(mesh, shape, body, whole, curved)
    need(not wrong, f"mesh region and body differ in volume: {wrong}")
    R, F = {}, {}
    for n, j in regions.items():
        hit = sorted(i for i, b in body.items() if b == j)
        need(hit, f"{n}: no mesh region fills that body")
        R[n] = {"origin": "person", "cad_volume_m3": shape.volumes_m3[j] if len(hit) == 1 and hit[0] in whole else None, "find": {"by": "shape", "shape": file, "bodies": [j]}, "mesh": hit}
    for n, r in (others or {}).items():
        R[n] = {"origin": "person", **r, "mesh": [mesh.region_at(np.array(r["point_m"], float))]}
    used = [i for r in R.values() for i in r["mesh"]]
    need(len(set(used)) == len(used), "two region names mean one mesh region")
    for n, ids in faces.items():
        hit = sorted(i for i, h in links.items() if set(h) & set(ids))
        need(hit, f"{n}: no mesh face lies there")
        need(all(sum(a for j, a in links[i].items() if j in ids) > area[i] * (1 - 1e-9) for i in hit), f"{n}: a mesh face reaches beyond the named CAD faces")
        for q, r in F.items():
            need(set(r["mesh"]).isdisjoint(hit) or not set(r["find"]["faces"]).isdisjoint(ids), f"{q} and {n} are different CAD faces and would get one mesh face: they lie closer than {tolerance_m or 1e-5 * np.ptp(mesh.metres, axis=0).max():.3g} m; give a smaller tolerance_m")
        F[n] = {"origin": "person", "find": {"by": "shape", "shape": file, "faces": sorted(ids)}, "mesh": hit}
    return {"regions": R, "faces": F}


# --- recipe -> shape file ---
def name_shape(shape, recipe, regions, faces, mesh_only=()):
    """({region name: body}, {face name: [CAD faces]}) of a shape made from the recipe.  Regions that only the mesh has, such as
    air, are listed in mesh_only; they and their faces, and the outer faces, are left out."""
    R = {}
    for n, r in regions.items():
        if n not in mesh_only:
            R[n] = shape.body_at(recipe.point_mm(r) * 1e-3)
            need(R[n] is not None, f"{n}: its point is in no body (list it in mesh_only if only the mesh has it)")
    need(len(set(R.values())) == len(R), "two region points lie in one body")
    F = {}
    for n, s in faces.items():
        need("region" not in s or s["region"] in regions, f"{n}: unknown region {s.get('region')!r}")
        if not s.get("outer") and s.get("region") not in mesh_only:
            F[n] = shape_faces(shape, recipe, s, R.get(s.get("region")))
    return R, F


def shape_faces(shape, recipe, find, body=None):
    """CAD face numbers a recipe selector means; body: only faces of that body.  As strict as mesh_faces"""
    recipe.check_selector(find)
    right, wrong, foreign, part = {}, {}, {}, set()  # copy -> faces, by the way they lie
    for f in shape.faces:
        if body is not None and f.body != body:
            continue
        E = f.edge_points() * 1e3
        P, N = f.samples() if recipe.near(find, E) else (None, None)
        ok = recipe.match_face(find, P * 1e3, N) if P is not None else []
        if any(ok):
            ways = recipe.ways(find, P * 1e3, N) if "feature" in find else [1] * len(ok)
            for q in np.flatnonzero(ok):
                to = right if ways[q] > 0 else wrong
                if to is right and "feature" in find and body is None:  # the last sample lies well inside the face
                    if recipe.has_material({**find, "copy": find.get("copy", int(q))}, np.repeat(P[-1:, None] * 1e3, 2, 1), -N[-1:])[0][0] == 2:
                        to = foreign
                to.setdefault(int(q), []).append(f)
        elif any(recipe.overlaps(find, f, E)):
            part.add(f.number)
    need(not part, f"only part of CAD face {sorted(part)} is meant")
    for q, F in foreign.items():  # a later ADD joined that body to the feature's own: one body now
        have = {f.body for f in right.get(q, [])}
        loose = [f for f in F if f.body not in have]
        need(not loose or find.get("all"), f"CAD face {sorted(f.number for f in loose)} {_NEW}")
        if q in right:
            right[q] += [f for f in F if f.body in have]
        wrong.setdefault(q, []).extend(loose)
    for F in right.values():
        _ambiguous(find, {f.body for f in F}, "bodies")
    hit = {f.number for F in right.values() for f in F}
    if hit and find.get("all"):  # sheets of bodies that touch the feature's own
        have = {f.body for F in right.values() for f in F}
        hit |= {f.number for F in wrong.values() for f in F if f.body not in have}
    need(hit, "no face is there" + (_OTHER if wrong else " (a face that only the mesh has needs its region)"))
    return sorted(hit)


# --- periodic faces ---
def move(q, points_m):
    if "shift_m" in q:
        return points_m + np.array(q["shift_m"], float)
    a = np.array(q["axis"], float) / np.linalg.norm(q["axis"])
    t, o = np.radians(q["angle_deg"]), np.array(q.get("axis_point_m", [0, 0, 0]), float)
    p = points_m - o
    return o + p * np.cos(t) + np.cross(a, p) * np.sin(t) + np.outer(p @ a, a) * (1 - np.cos(t))


def periodic_pairs(m, mesh, k):
    """node pairs (from, to) of periodic entry k: stored ones are checked, otherwise found by position"""
    q, tol = m["periodic"][k], 1e-6 * np.ptp(mesh.metres, axis=0).max()
    need(set(m["faces"][q["from"]]["mesh"]).isdisjoint(m["faces"][q["to"]]["mesh"]), "a mesh face belongs to both sides")
    nodes = [np.unique(np.concatenate([c[np.isin(ids, m["faces"][q[e]]["mesh"])].ravel() for _, c, ids in mesh.blocks(2)])) for e in ("from", "to")]
    if "periodic_pairs" in mesh.arrays and (mesh.arrays["periodic_entry"] == k).any():
        P = mesh.arrays["periodic_pairs"][mesh.arrays["periodic_entry"] == k]
        need(len(np.unique(P[:, 0])) == len(np.unique(P[:, 1])) == len(P), "a node is paired twice")
        need(set(P[:, 0]) == set(nodes[0]) and set(P[:, 1]) == set(nodes[1]), "the pairs do not cover the two faces")
        need(np.linalg.norm(move(q, mesh.metres[P[:, 0]]) - mesh.metres[P[:, 1]], axis=1).max() <= tol, "a pair does not follow the motion")
        return _same_elements(m, mesh, q, P)
    A, B = nodes
    need(len(A) == len(B), "the two faces have different node counts")
    target, out, order = move(q, mesh.metres[A]), [], np.argsort(mesh.metres[B][:, 0])
    x = mesh.metres[B][order]
    for a, p in zip(A, target):
        lo, hi = np.searchsorted(x[:, 0], [p[0] - tol, p[0] + tol])
        near = np.flatnonzero(np.linalg.norm(x[lo:hi] - p, axis=1) <= tol)
        need(len(near) == 1, "coincident nodes: store the pairs" if len(near) else "a node has no partner")
        out.append((int(a), int(B[order[lo + near[0]]])))
    need(len({b for _, b in out}) == len(out), "a node is paired twice")
    return _same_elements(m, mesh, q, np.array(out))


def _same_elements(m, mesh, q, pairs):
    """nodes that fit are not enough: edge elements need the same triangles, not the other diagonal"""
    to = np.arange(len(mesh.points))
    to[pairs[:, 0]] = pairs[:, 1]
    for kind, c, ids in mesh.blocks(2):
        a, b = (_key(kind, n) for n in (to[c[np.isin(ids, m["faces"][q["from"]]["mesh"])]], c[np.isin(ids, m["faces"][q["to"]]["mesh"])]))
        need(len(a) == len(b) and set(map(tuple, a.tolist())) == set(map(tuple, b.tolist())), "the nodes fit, but the elements between them do not (other diagonals)")
    return pairs


# --- everything ---
def check(folder, plan_module=None, curved=CURVED, tolerance_m=None, used=()):
    """Report on one folder.  Damaged files raise ModelError; a model that contradicts itself is reported.
    used: names that conditions refer to; an automatic name outside it only gives a note when it no longer fits."""
    m, mesh = load(folder)
    rep = Report()
    recipe = None
    if m["recipe"]:
        if plan_module is None:
            from radia_mcp.build123d import plan as plan_module
        try:
            recipe = Recipe(plan_module, m["recipe"]["plan"], m["recipe"].get("values"))
        except RecipeError as e:
            raise ModelError(str(e)) from e
    finds = {n: {**r["find"], **({"_region": m["regions"][r["find"]["region"]]["mesh"]} if mesh and "region" in r["find"] else {})}
             for n, r in m["faces"].items() if r.get("find")}
    clean = lambda f: {k: v for k, v in f.items() if k != "_region"}
    ungrounded = {n for g in (*GROUPS, "interfaces") for n, r in m[g].items() if not r.get("find") and not (g == "regions" and ("point" in r or "point_m" in r))}
    grounded = {(g, n) for g in ("regions", "faces") for n in m[g] if n not in ungrounded}
    looked = set(grounded) if mesh else set()  # names that were compared with something
    for n, f in finds.items():
        if recipe and f["by"] == "recipe":
            _try(rep, n, lambda: recipe.check_selector(clean(f)), ("faces", n))
    for n, r in m["regions"].items():
        if recipe and "point" in r:
            _try(rep, n, lambda: recipe.point_mm(r), ("regions", n))

    coils = {n: c for n, row in m["coils"].items() if (c := _try(rep, n, lambda: Coil(n, row, recipe), ("coils", n)))}
    seen = set()

    if mesh:
        volume = mesh.region_volumes() if mesh.dimension == 3 else {}
        for kind, (count, first) in mesh.overturned().items():
            rep.notes.append(f"{count} of {len(mesh.arrays[kind])} {kind} elements are overturned near a node (first: {first}); a finer or first-order mesh avoids that")
        rep.numbers["mesh_volume_m3"] = volume
        _rounded(rep, mesh, facets_ := list(_facets(mesh)) if recipe else None, m, recipe, finds)
        rep.numbers["coincident_nodes"] = mesh.coincident_nodes()
        for n, r in m["regions"].items():
            if r.get("mesh_volume_m3") is not None:
                rel = sum(volume[i] for i in r["mesh"]) / r["mesh_volume_m3"] - 1
                if not abs(rel) <= EXACT:
                    rep.bad("shape", n, f"mesh volume is not the recorded one ({rel:+.2g})")
            if r.get("cad_volume_m3"):
                rel = sum(volume[i] for i in r["mesh"]) / r["cad_volume_m3"] - 1
                rep.numbers.setdefault("mesh_over_cad", {})[n] = rel
                if not abs(rel) <= curved:
                    rep.bad("shape", n, f"mesh and CAD volume differ by {rel:+.2g}")
            if "point_m" in r:
                _try(rep, n, lambda: need([mesh.region_at(np.array(r["point_m"], float))] == r["mesh"], "its point lies in another region"), ("regions", n))
            if recipe and "point" in r:
                _try(rep, n, lambda: need([mesh.region_at(recipe.point_mm(r) * 1e-3)] == r["mesh"], "its point lies in another region"), ("regions", n))
        _one_each(rep, {n: set(m["regions"][c.region]["mesh"]) for n, c in coils.items() if c.region}, "the mesh")
        for n, c in coils.items():
            if c.region and mesh.dimension == 3:
                ids = m["regions"][c.region]["mesh"]
                _try(rep, n, lambda: c.compare_mesh(mesh.metres, _boundary(mesh, ids, c.tolerance()), sum(volume[i] for i in ids), curved, tolerance_m), ("coils", n))
                seen.add(n)
        facets = facets_
        for n, f in finds.items():
            if f["by"] == "outer":
                _try(rep, n, lambda: _same(_outer(mesh, f), m["faces"][n]["mesh"], "the mesh boundary"), ("faces", n))
            if f["by"] == "recipe":
                _try(rep, n, lambda: _same(mesh_faces(mesh, recipe, f, facets), m["faces"][n]["mesh"], "the recipe"), ("faces", n))
        for k, q in enumerate(m["periodic"]):
            _try(rep, f"{q['from']} -> {q['to']}", lambda: rep.numbers.setdefault("periodic", []).append(len(periodic_pairs(m, mesh, k))))
        for g in ("regions", "faces"):
            left = mesh.numbers(g) - {i for r in m[g].values() for i in r["mesh"]}
            if left:
                rep.notes.append(f"{g} without a name: {sorted(left)}")

    for s in m["shapes"]:
        try:
            shape = shp.read(os.path.join(folder, s["file"]), s["unit"])
        except shp.ShapeError as e:
            rep.notes.append(f"{s['file']}: not checked, {e}")
            for g in ("regions", "faces"):
                for n, r in m[g].items():
                    if (r.get("find") or {}).get("shape") == s["file"]:
                        rep.bad("names", n, f"could not be checked, {e}", (g, n))
            continue
        _known(rep, m, shape, s["file"])
        looked |= {(g, n) for g, n in grounded if (m[g][n].get("find") or {}).get("shape") == s["file"]}
        if not mesh:
            _bodies_named(rep, m, recipe, shape, s["file"], looked)
        filled = {}
        for n, c in coils.items():
            bodies = _try(rep, f"{n} in {s['file']}", lambda: _bodies_of(m, recipe, shape, s["file"], c.region), ("coils", n)) if c.region else None
            if bodies:
                filled[n] = bodies
                _try(rep, f"{n} in {s['file']}", lambda: _apart(shape, sorted(bodies), c), ("coils", n))
                F = [f for f in shape.faces if f.body in bodies]
                _try(rep, f"{n} in {s['file']}", lambda: c.compare_faces(F, sum(shape.volumes_m3[b] for b in bodies), EXACT, tolerance_m), ("coils", n))
                seen.add(n)
        _one_each(rep, filled, s["file"])
        links = None
        if recipe:
            links = _recipe_on_shape(rep, m, recipe, shape, s["file"], finds, clean, looked, mesh, curved, tolerance_m)
        if mesh and any((r.get("find") or {}).get("shape") == s["file"] for g in ("regions", "faces") for r in m[g].values()):
            _shape_on_mesh(rep, m, mesh, shape, s["file"], curved, tolerance_m, links)
        elif mesh and links is None:
            rep.notes.append(f"{s['file']}: no name refers to it, so it was not laid over the mesh")
    rep.notes += [f"{n}: not compared with any mesh or shape" for g, n in sorted(grounded - looked) if not any(p.key == (g, n) for p in rep.problems)]
    rep.notes += [f"coil {n}: not compared with any body" for n in coils if n not in seen]
    auto = {(g, n) for g in ("regions", "faces") for n, r in m[g].items() if r["origin"] == "auto" and n not in used}
    rep.notes += [f"automatic name {p.name}: {p.text}" for p in rep.problems if p.part == "names" and p.key in auto]
    rep.problems = [p for p in rep.problems if not (p.part == "names" and p.key in auto)]
    for n in sorted(ungrounded):
        rep.notes.append(f"{n}: only a number, nothing to find it by")
    return rep


def _boundary(mesh, ids, tol):
    """corner nodes of the facets on the outside of these regions; nodes nearer than tol count as one.  Facets cancel only against
    a neighbour on the other side, so elements that lie on each other are seen"""
    try:
        from scipy.sparse import coo_matrix
    except ModuleNotFoundError as exc:
        raise ImportError("Install radia-mcp[cad-mesh] for this CAD mesh operation") from exc
    try:
        from scipy.sparse.csgraph import connected_components
    except ModuleNotFoundError as exc:
        raise ImportError("Install radia-mcp[cad-mesh] for this CAD mesh operation") from exc
    try:
        from scipy.spatial import cKDTree
    except ModuleNotFoundError as exc:
        raise ImportError("Install radia-mcp[cad-mesh] for this CAD mesh operation") from exc

    rows = {}
    for kind, c, i in mesh.blocks(3):
        for flat, n in el.face_nodes(kind):
            q = c[np.isin(i, ids)][:, n[: el.TYPES[flat][1]]]
            rows.setdefault(q.shape[1], []).append(q)
    rows = [np.vstack(q) for q in rows.values()]
    used, at = np.unique(np.concatenate([q.ravel() for q in rows]), return_inverse=True)
    near = cKDTree(mesh.metres[used]).query_pairs(tol, output_type="ndarray")
    place = connected_components(coo_matrix((np.ones(len(near)), near.T), shape=(len(used),) * 2), directed=False)[1][at]
    for q in rows:
        p, place = place[: q.size].reshape(q.shape), place[q.size :]
        turned = np.take_along_axis(p, (np.arange(q.shape[1]) + p.argmin(axis=1)[:, None]) % q.shape[1], axis=1)
        _, first, group = np.unique(np.sort(p, axis=1), axis=0, return_index=True, return_inverse=True)
        net = abs(np.bincount(group.ravel(), np.where(turned[:, 1] < turned[:, -1], 1, -1)))
        if (net > 1).any():
            raise ModelError(f"elements lie on each other: the facet at {np.round(mesh.metres[q[first[net > 1][0]]].mean(axis=0) * 1e3, 4).tolist()} mm is there twice")
        yield q[first[net == 1]]


def _one_each(rep, filled, where):
    """filled: coil -> numbers of its bodies or mesh regions"""
    of = {}
    for n, numbers in filled.items():
        for i in numbers:
            if i in of:
                rep.bad("names", n, f"{where}: number {i} holds one coil, not both {of[i]} and {n}", ("coils", n))
                break
            of[i] = n


def _apart(shape, bodies, coil):
    for k, i in enumerate(bodies):
        for j in bodies[:k]:
            v = shape.overlap_m3(j, i)
            need(v <= EXACT * coil.volume_m3, f"coil {coil.name}: bodies {j} and {i} overlap by {v * 1e9:.3g} mm3")


def _bodies_of(m, recipe, shape, file, region):
    r = m["regions"][region]
    f = r.get("find") or {}
    if f.get("shape"):
        return set(f.get("bodies") or []) & set(shape.volumes_m3) if f["shape"] == file else None
    p = recipe.point_mm(r) * 1e-3 if recipe and "point" in r else np.array(r["point_m"], float) if "point_m" in r else None
    b = shape.body_at(p) if p is not None else None
    return None if b is None else {b}


def _bodies_named(rep, m, recipe, shape, file, looked):
    """without a mesh: a region is a body, and a body is one region"""
    of = {}
    for n in m["regions"]:
        try:
            bodies = _bodies_of(m, recipe, shape, file, n)
        except (RecipeError, shp.ShapeError) as e:
            rep.notes.append(f"{n}: not looked up in {file}, {e}")
            continue
        r = m["regions"][n]
        if bodies is None and ("point" in r or "point_m" in r):
            rep.notes.append(f"{n}: its point is in no body of {file}")
        if bodies and ("point" in r or "point_m" in r):
            looked.add(("regions", n))
        for i in bodies or ():
            if i in of:
                rep.bad("names", n, f"{file}: body {i} is one region, not both {of[i]} and {n}", ("regions", n))
            of.setdefault(i, n)


def _known(rep, m, shape, file):
    for g, key, have in (("regions", "bodies", set(shape.volumes_m3)), ("faces", "faces", {f.number for f in shape.faces})):
        for n, r in m[g].items():
            f = r.get("find") or {}
            if f.get("shape") == file and not (f.get(key) and set(f[key]) <= have):
                rep.bad("names", n, f"{file} has no {key} {sorted(set(f.get(key) or []) - have)}", (g, n))


def _rounded(rep, mesh, facets, m, recipe, finds):
    """second order: middle nodes that a mesher left off the exact face"""
    if not recipe or mesh.dimension != 3:
        return
    for kind, c, ids in mesh.blocks(2):
        corners = el.TYPES[kind][1]
        if c.shape[1] == corners:
            continue
        for n, f in finds.items():
            pick = np.isin(ids, m["faces"][n]["mesh"])
            if f["by"] != "recipe" or f.get("outer") or not pick.any():
                continue
            nodes = np.unique(c[pick][:, corners:])
            P = mesh.metres[nodes] * 1e3
            off = int((~recipe.on_surface(f, P)).sum())
            if off:
                rep.notes.append(f"{n}: {off} of {len(nodes)} middle nodes are off the exact face")


def _try(rep, name, fn, key=None):
    try:
        return fn()
    except (ModelError, RecipeError, shp.ShapeError) as e:
        rep.bad("names", name, str(e), key)


def _same(found, stored, who):
    need(sorted(found) == sorted(stored), f"{who} gives {sorted(found)}, the model says {sorted(stored)}")


def _beside(mesh, shape, links, ids, faces, curved, tolerance_m=None):
    """the mesh faces of a name against its CAD faces: they must lie on each other, none may be left over on either side, and
    outlines, holes and areas agree"""
    face, meant = {f.number: f for f in shape.faces}, set(faces)
    away = [i for i in ids if not set(links.get(i, ())) & meant]
    need(not away, f"mesh face {away} lies on none of the CAD faces {sorted(meant)} that the recipe gives")
    for j in faces:
        there = {i for i, h in links.items() if j in h}
        need(there, f"no mesh face lies on CAD face {j}, which the recipe gives")
        need(there <= set(ids), f"mesh face {sorted(there - set(ids))} on CAD face {j}, which the recipe gives, is missing from the name")
        _fits(mesh, shape, links, face[j], curved, tolerance_m)


def _fits(mesh, shape, links, f, curved, tolerance_m=None):
    """Is the mesh on CAD face f the whole face and nothing else?  Its outlines must run along those of the face, one round each
    hole; the area may differ only by what chords cut off curved edges, and on a round face by what flat elements cut off"""
    tol = 1e-5 * np.ptp(mesh.metres, axis=0).max() if tolerance_m is None else tolerance_m
    area, X, N = _lying(mesh, shape, links, f, tol)
    off, slack, rings = abs(area - f.area_m2), 0.0, f.rings()
    if rings is not None:
        slack = _along(f, rings, *_open(X, N, tol), tol)
    if f.kind != "plane" or rings is None and not f.straight:
        for x, n in zip(X, N):
            size = np.linalg.norm(n, axis=1)
            turn = abs((np.stack([f.outward(x[:, k]) for k in range(x.shape[1])], 1) * n[:, None]).sum(2)).min(1) / np.maximum(size, 1e-300)
            slack += (size / 2 * (1 / np.maximum(turn, 0.1) - 1)).sum()
        slack = curved * f.area_m2 + 1.5 * slack
    need(off <= EXACT * f.area_m2 + slack, f"CAD face {f.number} has {f.area_m2 * 1e6:.6g} mm2, the mesh on it differs by {off * 1e6:.2g} mm2 (curved edges and faces explain {slack * 1e6:.2g})")


def _lying(mesh, shape, links, f, tol):
    """(area, [corner points], [normals, twice the area long, the way the face looks]) of the elements on CAD face f"""
    total, X, N, size = 0.0, [], [], np.ptp(mesh.metres, axis=0).max()
    whole = {i: a for i, (a, _) in mesh.face_measures().items()}
    for i in sorted(i for i, h in links.items() if f.number in h):
        for kind, rows in mesh.face_elements(i):
            q = mesh.arrays[kind][rows]
            if links[i][f.number] < whole[i] * (1 - 1e-12):  # a mesh face over several CAD faces
                some = [shape.faces[j] for j in links[i]]
                corners = q[:, : el.TYPES[kind][1]]
                on = np.array([np.isfinite(g.each(mesh.metres[corners].reshape(-1, 3), tol)).reshape(corners.shape).all(1) for g in some])
                q = q[_closest(some, on, _centres(mesh, kind, q), size, tol)[[g is f for g in some]][0]]
            x = mesh.metres[q[:, : el.TYPES[kind][1]]]
            n = np.cross(x[:, 1] - x[:, 0], x[:, 2] - x[:, 0]) if x.shape[1] == 3 else np.cross(x[:, 2] - x[:, 0], x[:, 3] - x[:, 1])
            total += float(el.integrate(kind, mesh.metres[q])[0].sum())
            turned = (f.outward(x.mean(1)) * n).sum(1) < 0
            x[turned], n[turned] = x[turned][:, ::-1], -n[turned]
            X.append(x)
            N.append(n)
    return total, X, N


def _open(X, N, tol):
    """(A, B, node numbers of A, of B): the element edges that no neighbour shares, nodes at one place counted once"""
    if not X:
        return np.zeros((0, 3)), np.zeros((0, 3)), np.zeros(0, int), np.zeros(0, int)
    try:
        from scipy.sparse import coo_matrix
    except ModuleNotFoundError as exc:
        raise ImportError("Install radia-mcp[cad-mesh] for this CAD mesh operation") from exc
    try:
        from scipy.sparse.csgraph import connected_components
    except ModuleNotFoundError as exc:
        raise ImportError("Install radia-mcp[cad-mesh] for this CAD mesh operation") from exc
    try:
        from scipy.spatial import cKDTree
    except ModuleNotFoundError as exc:
        raise ImportError("Install radia-mcp[cad-mesh] for this CAD mesh operation") from exc

    A, B = np.vstack([x.reshape(-1, 3) for x in X]), np.vstack([np.roll(x, -1, 1).reshape(-1, 3) for x in X])
    P, at = np.unique(np.vstack([A, B]), axis=0, return_inverse=True)
    near = cKDTree(P).query_pairs(1e-3 * tol, output_type="ndarray")
    if len(near):
        at = connected_components(coo_matrix((np.ones(len(near)), near.T), shape=(len(P),) * 2), directed=False)[1][at.ravel()]
    a, b = at.ravel().reshape(2, -1)
    _, group, count = np.unique(np.c_[np.minimum(a, b), np.maximum(a, b)], axis=0, return_inverse=True, return_counts=True)
    free = (count[group.ravel()] % 2 == 1) & (a != b)
    return A[free], B[free], a[free], b[free]


def _along(f, rings, A, B, a, b, tol):
    """Every open edge of the mesh runs along an outline of the CAD face, and every outline has some.  Returns the area (m2)
    between the outlines and the chords"""
    try:
        from scipy.sparse import coo_matrix
    except ModuleNotFoundError as exc:
        raise ImportError("Install radia-mcp[cad-mesh] for this CAD mesh operation") from exc
    try:
        from scipy.sparse.csgraph import connected_components
    except ModuleNotFoundError as exc:
        raise ImportError("Install radia-mcp[cad-mesh] for this CAD mesh operation") from exc

    edges = [(k, e) for k, r in enumerate(rings) for e in r]
    if not len(A) or not edges:
        need(not edges, f"CAD face {f.number}: the mesh on it has no outline")
        return 0.0
    M, long = (A + B) / 2, np.linalg.norm(B - A, axis=1)
    P, at = np.unique(np.r_[a, b], return_index=True)
    X = np.vstack([A, B])[at]
    row = np.searchsorted(P, np.c_[a, b])
    ring = np.array([k for k, _ in edges])
    on = np.array([e.distance(X, tol) <= tol for _, e in edges])  # edges x nodes
    both = on[:, row].all(2)
    mid = np.full(both.shape, np.inf)  # how far the middle of the chord is from the CAD edge
    for (_, e), q, d in zip(edges, both, mid):
        if q.any():
            d[q] = e.distance(M[q])
    best, slack, of = mid.argmin(0), 0.0, np.full(len(M), -1)
    for k, (_, e) in enumerate(edges):
        q = both[k] & (best == k)
        if q.any():
            slack += float(e.cut(A[q], B[q]).sum())
            of[q] = ring[k]
    for k in range(len(rings)):  # past a corner of the CAD between two smooth edges
        r = ring == k
        q = np.flatnonzero((of < 0) & on[r][:, row].any(0).all(1))
        if len(q):
            d = np.min([e.distance(M[q]) for e in rings[k]], axis=0)
            q, d = q[d < 0.3 * long[q]], d[d < 0.3 * long[q]]
            of[q], slack = k, slack + float((long[q] * d).sum())
    away = np.flatnonzero(of < 0)
    if len(away):  # two sheets of the mesh may meet inside the face with nodes that do not match: that encloses nothing
        group = connected_components(coo_matrix((np.ones(len(away)), row[away].T), shape=(len(P),) * 2), directed=False)[1][row[away, 0]]
        for g in np.unique(group):
            q = away[group == g]
            o, run = A[q[0]], long[q].sum()
            size = np.linalg.norm(np.cross(A[q] - o, B[q] - o).sum(0)) / 2
            need(size <= max(tol * run, 0 if f.kind == "plane" else 0.01 * run**2), f"the mesh on CAD face {f.number} has a hole or an edge near {np.round(M[q[0]] * 1e3, 4).tolist()} mm that the CAD face does not have")
    lost = [k for k in range(len(rings)) if not (of == k).any()]
    need(not lost, f"CAD face {f.number} has a hole or an outline near {np.round(rings[lost[0]][0].a * 1e3, 4).tolist() if lost else ''} mm that the mesh on it does not have")
    return slack


def _recipe_on_shape(rep, m, recipe, shape, file, finds, clean, looked, mesh, curved, tolerance_m):
    """returns the links to the mesh when the shape was laid over it"""
    bodies, links = {}, None
    for n, f in finds.items():
        if f["by"] == "recipe" and not f.get("outer"):
            body, r = None, m["regions"].get(f.get("region"))
            if r and "point" in r:
                body = shape.body_at(recipe.point_mm(r) * 1e-3)
                if body is None:
                    rep.notes.append(f"{n}: {f['region']} is not in {file}")
                    continue
            looked.add(("faces", n))
            hit = _try(rep, f"{n} in {file}", lambda: shape_faces(shape, recipe, clean(f), body), ("faces", n))
            if hit and mesh and mesh.dimension == 3:
                links = link(mesh, shape, tolerance_m, curved) if links is None else links
                _try(rep, f"{n} in {file}", lambda: _beside(mesh, shape, links, m["faces"][n]["mesh"], hit, curved, tolerance_m), ("faces", n))
            if hit and "region" in f:
                bodies.setdefault(f["region"], []).append({shape.faces[i].body for i in hit})
    for n, r in m["regions"].items():
        want = r.get("cad_volume_m3")
        if not want:
            continue
        some = set.intersection(*bodies[n]) if n in bodies else set(shape.volumes_m3)
        rel = min((abs(shape.volumes_m3[b] / want - 1) for b in some), default=np.inf)
        rep.numbers.setdefault("cad_volume", {})[n] = rel
        if not rel <= EXACT:
            rep.bad("shape", n, f"{file}: the body's volume is off by {rel:.2g}")
    return links


def _shape_on_mesh(rep, m, mesh, shape, file, curved, tolerance_m, links=None):
    links = link(mesh, shape, tolerance_m, curved) if links is None else links
    free = {i for r in m["regions"].values() if (r.get("find") or {}).get("shape") != file for i in r["mesh"]} | {0}  # only in the mesh
    lost = [i for i, h in links.items() if not h and any(set(q) - free for q in mesh.face_sides()[i])]
    if lost:
        rep.bad("shape", file, f"mesh faces {lost} lie on no CAD face")
    differ = dict(uncovered(mesh, shape, links, curved))
    for i, rel in differ.items():
        rep.bad("shape", file, f"CAD face {i} and the mesh on it differ in area by {rel:+.2g}")
    for f in shape.faces:
        if f.number not in differ and mesh.dimension == 3:
            try:
                _fits(mesh, shape, links, f, curved, tolerance_m)
            except ModelError as e:
                rep.bad("shape", file, str(e))
    body, whole = owners(mesh, shape, links, tolerance_m)
    for r, rel in _fills(mesh, shape, body, whole, curved):
        rep.bad("shape", file, f"mesh region {r} and body {body[r]} differ in volume by {rel:+.2g}")
    for n, r in m["regions"].items():
        f = r.get("find") or {}
        if f.get("shape") == file:
            _try(rep, n, lambda: _same({body.get(i, -1) for i in r["mesh"]}, f.get("bodies") or [], "the shape"), ("regions", n))
    area = {i: a for i, (a, _) in mesh.face_measures().items()}
    for n, r in m["faces"].items():
        f = r.get("find") or {}
        if f.get("shape") == file and f.get("faces"):
            hit = [i for i, h in links.items() if set(h) & set(f["faces"])]
            wide = [i for i in hit if sum(a for j, a in links[i].items() if j in f["faces"]) < area[i] * (1 - 1e-9)]
            _try(rep, n, lambda: need(not wide, f"mesh face {wide} reaches beyond the named CAD faces; mesh them apart"), ("faces", n))
            _try(rep, n, lambda: _same(hit, r["mesh"], "the shape"), ("faces", n))
    rep.numbers.setdefault("cad_faces_with_several_mesh_faces", {})[file] = sum(sum(j.number in h for h in links.values()) > 1 for j in shape.faces)
