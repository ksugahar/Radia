"""Meshes of Gmsh, Netgen and Cubit as Mesh: same element table, face and region numbers of the source, unit as given."""
try:
    import numpy as np
except ModuleNotFoundError as exc:
    raise ImportError("Install radia-mcp[cad-mesh] for this CAD mesh operation") from exc

from . import elements as el
from .model import Mesh, need

# middle-node edges of each source; the target order is elements.edges()
_EXODUS = {"line3": [(0, 1)], "tri6": [(0, 1), (1, 2), (2, 0)], "quad8": [(0, 1), (1, 2), (2, 3), (3, 0)],
           "tet10": [(0, 1), (1, 2), (2, 0), (0, 3), (1, 3), (2, 3)],
           "pyramid13": [(0, 1), (1, 2), (2, 3), (3, 0), (0, 4), (1, 4), (2, 4), (3, 4)],
           "prism15": [(0, 1), (1, 2), (2, 0), (0, 3), (1, 4), (2, 5), (3, 4), (4, 5), (5, 3)],
           "hex20": [(0, 1), (1, 2), (2, 3), (3, 0), (0, 4), (1, 5), (2, 6), (3, 7), (4, 5), (5, 6), (6, 7), (7, 4)]}
_NETGEN = {"tri6": [(1, 2), (0, 2), (0, 1)], "tet10": [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]}
_MIRROR = {"tet": [0, 2, 1, 3], "pyramid": [0, 3, 2, 1, 4], "prism": [0, 2, 1, 3, 5, 4], "hex": [0, 3, 2, 1, 4, 7, 6, 5]}


def _order(kind, source_edges):
    corners = el.TYPES[kind][1]
    if el.TYPES[kind][2] == corners:
        return list(range(corners))
    at = {frozenset(e): corners + i for i, e in enumerate(source_edges)}
    return list(range(corners)) + [at[frozenset(e)] for e in el.edges(kind)]


def pack(points, unit, tables, dimension=3):
    """tables: [(kind, connectivity, numbers, middle-node edges or None)]; numbers name the region, face or edge of each element"""
    P, out = np.asarray(points, float), {}
    need(P.ndim == 2 and len(P) and any(len(c) for _, c, _, _ in tables), "the mesh is empty")
    for kind, c, ids, source in tables:
        shape, corners, nodes = el.TYPES[kind]
        c = np.asarray(c, np.int64).reshape(-1, nodes)[:, _order(kind, source)]
        if el.DIM[shape] == 3 and len(c):
            first = f"{shape}{corners}"  # orientation by the corners; a curved element may still be overturned near one node: Mesh.overturned()
            v = sum(el.integrate(f, P[c[:, n]] - P[c[:, :1]])[1] for f, n in el.face_nodes(first))
            need((v > 0).all() or (v < 0).all(), f"{kind}: {min((v > 0).sum(), (v <= 0).sum())} of {len(v)} elements are flat or turned the other way than the rest")
            if v[0] < 0:  # the source counts the corners the other way round
                m = _MIRROR[shape]
                c = c[:, m + (_order(kind, [(m[a], m[b]) for a, b in el.edges(kind)])[corners:] if nodes > corners else [])]
        d = el.DIM[shape]
        tag = "region" if d == dimension else {2: "face", 1: "edge"}[d]
        old = out.get(kind)
        ids = np.asarray(ids, np.int64)
        out[kind] = c if old is None else np.vstack([old, c])
        out[f"{kind}_{tag}"] = ids if old is None else np.concatenate([out[f"{kind}_{tag}"], ids])
    used = np.unique(np.concatenate([out[k].ravel() for k in out if k in el.TYPES]))
    new = np.full(len(P), -1, np.int64)
    new[used] = np.arange(len(used))
    return Mesh({"points": P[used], **{k: new[v] if k in el.TYPES else v for k, v in out.items()}}, unit, dimension)


def from_gmsh(gmsh, unit="mm", dimension=3):
    """the current Gmsh model; numbers are its entity tags"""
    tags, x, _ = gmsh.model.mesh.getNodes()
    need(len(tags), "the mesh is empty")
    at = np.zeros(int(tags.max()) + 1, np.int64)
    at[tags.astype(np.int64)] = np.arange(len(tags))
    names, tables = {"Line": "line", "Triangle": "tri", "Quadrilateral": "quad", "Tetrahedron": "tet", "Pyramid": "pyramid", "Prism": "prism", "Hexahedron": "hex"}, []
    for d in range(dimension - 1, dimension + 1):
        for _, tag in gmsh.model.getEntities(d):
            for etype, nodes in zip(*gmsh.model.mesh.getElements(d, tag)[::2]):
                name, _, _, n, local, corners = gmsh.model.mesh.getElementProperties(etype)
                kind = names.get(name.split()[0], "?") + str(n)
                need(kind in el.TYPES, f"Gmsh element {name!r} is not supported")
                xi = np.array(local).reshape(n, -1)  # each middle node lies halfway between two corners of the reference element
                source = [next((a, b) for a in range(corners) for b in range(a) if np.allclose(xi[a] + xi[b], 2 * q) and (a, b)[::-1] in _pairs(kind)) for q in xi[corners:]]
                c = at[nodes.astype(np.int64)].reshape(-1, n)
                tables.append((kind, c, np.full(len(c), tag), source))
    return pack(x.reshape(-1, 3), unit, tables, dimension)


def _pairs(kind):
    return {tuple(sorted(e)) for e in el.edges(kind)}


def from_netgen(mesh, unit="mm"):
    """a netgen.meshing.Mesh; numbers are its face descriptor and domain numbers.  Use SecondOrder(), not Curve()."""
    need(mesh.GetCurveOrder() <= 1, "the shape of a mesh with Curve() is not in its points; use SecondOrder()")
    tables = {}
    for elements, names in ((mesh.Elements2D(), {3: "tri3", 6: "tri6", 4: "quad4"}), (mesh.Elements3D(), {4: "tet4", 10: "tet10", 5: "pyramid5", 6: "prism6", 8: "hex8"})):
        for e in elements:
            v = [q.nr - 1 for q in e.points]
            need(len(v) in names, f"Netgen element with {len(v)} nodes is not supported")
            row = tables.setdefault(names[len(v)], ([], []))
            row[0].append(v)
            row[1].append(e.index)
    return pack([p.p for p in mesh.Points()], unit, [(k, c, i, _NETGEN.get(k)) for k, (c, i) in tables.items()])


def from_cubit(cubit, unit="mm"):
    """the open Cubit model; numbers are its surface and volume ids.
    Second order: "set node constraint on" before meshing, or Cubit may leave middle nodes off curved faces."""
    names = {2: {3: "tri3", 6: "tri6", 4: "quad4", 8: "quad8"}, "tet": {4: "tet4", 10: "tet10"}, "pyramid": {5: "pyramid5", 13: "pyramid13"},
             "wedge": {6: "prism6", 15: "prism15"}, "hex": {8: "hex8", 20: "hex20"}}
    tables, at, points = {}, {}, []

    def add(group, kind, element, number):
        nodes = cubit.get_expanded_connectivity(kind, element)
        need(len(nodes) in names[group], f"Cubit {kind} with {len(nodes)} nodes is not supported")
        for n in nodes:
            if n not in at:
                at[n] = len(points)
                points.append(cubit.get_nodal_coordinates(n))
        row = tables.setdefault(names[group][len(nodes)], ([], []))
        row[0].append([at[n] for n in nodes])
        row[1].append(number)

    for s in cubit.get_entities("surface"):
        for kind, some in (("tri", cubit.get_surface_tris(s)), ("quad", cubit.get_surface_quads(s))):
            for e in some:
                add(2, kind, e, s)
    for v in cubit.get_entities("volume"):
        for kind, some in (("tet", cubit.get_volume_tets(v)), ("pyramid", cubit.get_volume_pyramids(v)), ("wedge", cubit.get_volume_wedges(v)), ("hex", cubit.get_volume_hexes(v))):
            for e in some:
                add(kind, kind, e, v)
    return pack(points, unit, [(k, c, i, _EXODUS.get(k)) for k, (c, i) in tables.items()])


def to_modelir(m, mesh):
    """keyword arguments for radia_mcp.modelir.Mesh (first order, metres); an element belongs to one region name only"""
    need(all(el.TYPES[k][2] == el.TYPES[k][1] for k in mesh.arrays if k in el.TYPES), "ModelIR holds first-order elements only")
    need(not any(k in mesh.arrays for k in el.INTERFACES), "ModelIR has no interface elements")
    long, of = {"tri": "triangle", "quad": "quadrilateral", "tet": "tetrahedron", "prism": "prism", "hex": "hexahedron"}, {}
    for name, r in m["regions"].items():
        for i in r["mesh"]:
            need(i not in of, f"mesh region {i} has two names: {of.get(i)}, {name}")
            of[i] = name
    left = mesh.numbers("regions") - set(of)
    need(not left, f"mesh regions {sorted(left)} have no name")
    blocks = []
    for kind, c, ids in mesh.blocks(mesh.dimension):
        need(el.TYPES[kind][0] in long, f"ModelIR has no {kind}")
        for name in m["regions"]:
            pick = np.isin(ids, m["regions"][name]["mesh"])
            if pick.any():
                blocks.append({"topology": long[el.TYPES[kind][0]], "region": name, "connectivity": c[pick].tolist()})
    side = "faces" if mesh.dimension == 3 else "edges"
    facets = {n: [q for _, c, ids in mesh.blocks(mesh.dimension - 1) for q in c[np.isin(ids, r["mesh"])].tolist()] for n, r in m[side].items()}
    return {"element_order": 1, "points": mesh.metres.tolist(), "cell_blocks": blocks, "boundary_facets": facets}
