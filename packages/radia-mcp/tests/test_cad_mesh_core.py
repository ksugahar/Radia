"""Tests that need only numpy and radia-mcp's plan.py; the STEP part runs when build123d is installed."""
import pytest
import json
from math import pi

from radia_mcp import cad_mesh as cm
np = pytest.importorskip("numpy")
pytest.importorskip("scipy")
from radia_mcp.cad_mesh import elements as el
from radia_mcp.cad_mesh.meshes import pack
from radia_mcp.build123d import plan

HEX = [[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0], [0, 0, 1], [1, 0, 1], [1, 1, 1], [0, 1, 1]]
CORNERS = {"tet": [[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]], "pyramid": HEX[:4] + [[0, 0, 1]],
           "prism": [[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1], [1, 0, 1], [0, 1, 1]], "hex": HEX}
VOLUME = {"tet": 1 / 6, "pyramid": 1 / 3, "prism": 1 / 2, "hex": 1}
SOLIDS = [k for k, (s, *_) in el.TYPES.items() if el.DIM[s] == 3]


def element(kind):
    shape, corners, nodes = el.TYPES[kind]
    P = np.array(CORNERS[shape], float)
    return np.vstack([P] + [(P[a] + P[b]) / 2 for a, b in el.edges(kind)]) if nodes > corners else P


@pytest.mark.parametrize("kind", SOLIDS)
def test_volume_and_mirrored_source(kind):
    P = element(kind)
    c = np.arange(len(P))[None]
    mesh = pack(P, "mm", [(kind, c, [7], el.edges(kind))])
    assert mesh.region_volumes()[7] == pytest.approx(VOLUME[el.TYPES[kind][0]] * 1e-9, rel=1e-12)
    # a source that counts the corners the other way round gives the same element
    Q = P * [1, 1, -1]
    assert pack(Q, "mm", [(kind, c, [7], el.edges(kind))]).region_volumes()[7] == pytest.approx(mesh.region_volumes()[7], rel=1e-12)


@pytest.mark.parametrize("kind", [k for k in SOLIDS if el.TYPES[k][2] > el.TYPES[k][1]])
def test_wrong_middle_node_order_is_refused(kind):
    P, corners = element(kind), el.TYPES[kind][1]
    c = np.arange(len(P))
    c[[corners, corners + 1]] = c[[corners + 1, corners]]
    with pytest.raises(cm.ModelError, match="exchanged"):
        cm.Mesh({"points": P, kind: c[None], f"{kind}_region": np.array([1])}, "m")


def test_curved_faces_are_integrated():
    # one octant of the unit sphere as a tet10 with its middle nodes on the sphere
    P = element("tet10")
    for i, (a, b) in enumerate(el.edges("tet10")):
        if 0 not in (a, b):
            P[4 + i] /= np.linalg.norm(P[4 + i])
    v = cm.Mesh({"points": P, "tet10": np.arange(10)[None], "tet10_region": np.array([1])}, "m").region_volumes()[1]
    # independent value: the Jacobian of the quadratic map integrated over the reference tetrahedron
    x, w = np.polynomial.legendre.leggauss(6)
    x, w, total = (x + 1) / 2, w / 2, 0.0
    for r, wr in zip(x, w):
        for s, ws in zip(x, w):
            for t, wt in zip(x, w):
                L = np.array([0, r, s * (1 - r), t * (1 - r) * (1 - s)])
                L[0] = 1 - L.sum()
                dL = np.array([[-1, -1, -1], [1, 0, 0], [0, 1, 0], [0, 0, 1]])
                dN = np.vstack([[(4 * L[i] - 1) * dL[i] for i in range(4)], [4 * (L[a] * dL[b] + L[b] * dL[a]) for a, b in el.edges("tet10")]])
                total += np.linalg.det(P.T @ dN) * wr * ws * wt * (1 - r) ** 2 * (1 - s)
    assert v == pytest.approx(total, rel=1e-12) and 1 / 6 < v < pi / 6


# --- a block with a pocket-free block on top: 2 x 1 x 1 hexahedra, sizes in mm ---
PLAN = {"variables": {"a": 10, "b": 20, "h": 5}, "features": [
    {"type": "sketch", "id": "s", "plane": "Top", "shapes": [{"kind": "rectangle", "center": ["#a/2", "#b/2"], "size": ["#a", "#b"]}]},
    {"type": "extrude", "id": "low", "sketch": "s", "operation": "NEW", "depth": "#h"},
    {"type": "sketch", "id": "t", "plane": {"plane": "Top", "offset": "#h"}, "shapes": [{"kind": "rectangle", "center": ["#a/2", "#b/2"], "size": ["#a", "#b"]}]},
    {"type": "extrude", "id": "high", "sketch": "t", "operation": "NEW", "depth": "#h"}]}
REGIONS = {"low": {"point": ["#a/2", "#b/2", "#h/2"]}, "high": {"point": ["#a/2", "#b/2", "#h*1.5"]}}
FACES = {"middle": {"feature": "low", "side": "end", "region": "low"}, "top": {"feature": "high", "side": "end"}, "left": {"plane": "Right"},
         "right": {"plane": "Right", "offset": "#a"}, "skin": {"outer": True}}


def blocks(a=10, b=20, h=5, split_nodes=False):
    P = np.array([[x * a, y * b, z * h] for z in range(3) for x, y in ((0, 0), (1, 0), (1, 1), (0, 1))], float)
    cells = np.array([range(8), range(4, 12)])
    if split_nodes:
        P = np.vstack([P, P[4:8]])
        cells[1, :4] = range(12, 16)
    low, high = cells
    quads, ids = [], []
    for r, c in enumerate(cells):
        for k, (_, n) in enumerate(el.face_nodes("hex8")):
            if r == 1 and k == 0 and not split_nodes:
                continue
            quads.append(c[n])
            ids.append(10 * (r + 1) + k)
    return {"points": P, "hex8": cells, "hex8_region": np.array([1, 2]), "quad4": np.array(quads), "quad4_face": np.array(ids)}


def model(values=None, **kw):
    mesh = cm.Mesh(blocks(**kw), "mm")
    return mesh, {"recipe": {"plan": PLAN, "values": values or {}}, **cm.name_mesh(mesh, cm.Recipe(plan, PLAN, values), REGIONS, FACES)}


def test_names_from_recipe_and_round_trip(tmp_path):
    mesh, m = model()
    assert m["regions"]["high"]["mesh"] == [2]
    assert {n: len(r["mesh"]) for n, r in m["faces"].items()} == {"middle": 1, "top": 1, "left": 2, "right": 2, "skin": 10}
    m["periodic"] = [{"from": "left", "to": "right", "shift_m": [0.01, 0, 0]}]
    m["mesh_request"] = {"size_m": 0.01, "faces": {"top": 0.002}}
    m["regions"]["low"]["cad_volume_m3"] = 1e-6
    cm.save(tmp_path / "x", m, mesh)
    _, back = cm.load(tmp_path / "x")
    assert all(np.array_equal(back.arrays[k], v) for k, v in mesh.arrays.items())
    r = cm.check(str(tmp_path / "x"), plan)
    assert r.ok, str(r)
    assert r.numbers["periodic"] == [6]
    ir = cm.to_modelir(m, mesh)
    assert [b["region"] for b in ir["cell_blocks"]] == ["low", "high"] and len(ir["boundary_facets"]["skin"]) == 10


def test_both_sides_of_a_face_are_known():
    mesh, m = model()
    assert mesh.face_sides()[m["faces"]["middle"]["mesh"][0]] == {(1, 2)}
    mesh, m = model(split_nodes=True)
    assert mesh.coincident_nodes() == 4
    both = cm.name_mesh(mesh, cm.Recipe(plan, PLAN), REGIONS, {"m": {"feature": "low", "side": "end", "all": True}})["faces"]["m"]["mesh"]
    assert [mesh.face_sides()[i] for i in both] == [{(1, 0)}, {(2, 0)}]
    assert len(m["faces"]["skin"]["mesh"]) == 10  # the touching sheets are not outside


@pytest.mark.parametrize("damage, text", [
    (lambda m: m["recipe"]["values"].update(h=6), "no mesh face is there"),
    (lambda m: m["faces"]["top"].update(mesh=[10]), "the recipe gives"),
    (lambda m: m["regions"]["low"].update(mesh=[2]), "another region"),
    (lambda m: m["regions"]["low"].update(cad_volume_m3=1.2e-6), "volume differ"),
    (lambda m: m.update(periodic=[{"from": "left", "to": "right", "shift_m": [0.011, 0, 0]}]), "no partner")])
def test_contradictions_are_reported(tmp_path, damage, text):
    mesh, m = model()
    damage(m)
    cm.save(tmp_path / "x", m, mesh)
    r = cm.check(str(tmp_path / "x"), plan)
    assert not r.ok and text in str(r)


@pytest.mark.parametrize("damage, text", [
    (lambda m: m["faces"]["top"].update(mesh=[99]), "not in the mesh"),
    (lambda m: m["faces"]["top"].update(origin="me"), "origin"),
    (lambda m: m["faces"].update({" x": {"origin": "person", "mesh": [10]}}), "usable name"),
    (lambda m: m.update(recipe=None), "recipe"),
    (lambda m: m.update(mesh_request={"faces": {"nobody": 1}}), "mesh_request"),
    (lambda m: m.update(periodic=[{"from": "left", "to": "nobody"}]), "unknown face name")])
def test_broken_models_are_refused(tmp_path, damage, text):
    mesh, m = model()
    damage(m)
    with pytest.raises(cm.ModelError, match=text):
        cm.save(tmp_path / "x", m, mesh)


def test_changed_files_are_refused(tmp_path):
    mesh, m = model()
    cm.save(tmp_path / "x", m, mesh)
    np.savez_compressed(tmp_path / "x" / "mesh.npz", **{**mesh.arrays, "points": mesh.points * 1.0001})
    with pytest.raises(cm.ModelError, match="mesh.npz was changed"):
        cm.load(tmp_path / "x")
    with pytest.raises(cm.ModelError, match="already holds"):
        cm.save(tmp_path / "x", m, mesh)
    text = json.loads((tmp_path / "x" / "model.json").read_text(encoding="utf-8"))
    (tmp_path / "x" / "model.json").write_text(json.dumps({**text, "format": "other"}), encoding="utf-8")
    with pytest.raises(cm.ModelError, match="format"):
        cm.load(tmp_path / "x")


@pytest.mark.parametrize("change, text", [
    (lambda a: a["hex8"].__setitem__((0, 0), 99), "out of range"),
    (lambda a: a["hex8"].__setitem__((0, 0), 1), "one node twice"),
    (lambda a: a.update(hex8=a["hex8"][:, [4, 5, 6, 7, 0, 1, 2, 3]]), "no positive volume"),
    (lambda a: a.pop("quad4_face"), "missing"),
    (lambda a: a.update(extra=np.zeros(1)), "unknown tables"),
    (lambda a: a["points"].__setitem__((0, 0), np.nan), "finite")])
def test_bad_tables_are_refused(change, text):
    a = blocks()
    change(a)
    with pytest.raises(cm.ModelError, match=text):
        cm.Mesh(a, "mm")


@pytest.mark.parametrize("selector", [
    {"feature": "nobody", "side": "end"}, {"feature": "low", "side": "top"}, {"feature": "low"}, {"plane": "Up"},
    {"feature": "low", "side": "side", "edge": 0}, {"feature": "low", "side": "side", "shape": 0, "edge": 9}, {"feature": "low", "side": "end", "copy": 1}])
def test_bad_selectors_are_refused(selector):
    with pytest.raises(cm.RecipeError):
        cm.Recipe(plan, PLAN).check_selector(selector)


def test_one_edge_and_one_copy():
    P = {"variables": {}, "features": [*PLAN["features"][:2], {"type": "linear_pattern", "id": "p", "features": ["low"], "direction": "X", "spacing": 30, "count": 3}]}
    r = cm.Recipe(plan, {"variables": PLAN["variables"], "features": P["features"]})
    x = lambda q: np.array([[[q, 0, 0], [q, 20, 0], [q, 20, 5.0]]])
    n = np.array([[1.0, 0, 0]])
    s = {"feature": "low", "side": "side", "shape": 0, "edge": 1}  # the edge at x = a
    assert [m[0] for m in r.match_facets(s, x(10), n)] == [True, False, False]
    assert [m[0] for m in r.match_facets(s, x(70), n)] == [False, False, True]
    assert [m[0] for m in r.match_facets({**s, "copy": 2}, x(70), n)] == [True]
    assert not any(m[0] for m in r.match_facets(s, x(0), n))


# --- Invalid inputs ---
def sketch(plane, *shapes):
    return {"type": "sketch", "id": "s", "plane": plane, "shapes": list(shapes)}


def extruded(*shapes, depth=5):
    return {"variables": {}, "features": [sketch("Top", *shapes), {"type": "extrude", "id": "e", "sketch": "s", "operation": "NEW", "depth": depth}]}


def test_partition_inside_a_body_is_not_a_side():
    r = cm.Recipe(plan, extruded({"kind": "rectangle", "center": [5, 10], "size": [10, 20]}))
    q = np.array([[[0, 10, 0], [10, 10, 0], [10, 10, 5], [0, 10, 5.0]], [[0, 20, 0], [10, 20, 0], [10, 20, 5], [0, 20, 5.0]]])
    assert r.match_facets({"feature": "e", "side": "side"}, q, np.array([[0, 1.0, 0]] * 2))[0].tolist() == [False, True]


def test_chord_is_not_its_arc():
    r = cm.Recipe(plan, extruded({"kind": "path", "points": [[10, 0], [-10, 0]], "arcs": [{"edge": 0, "center": [0, 0]}]}))
    chord = np.array([[[-10, 0, 0], [10, 0, 0], [10, 0, 5], [-10, 0, 5.0]]])
    c = 10 / np.sqrt(2)
    arc = np.array([[[10, 0, 0], [c, c, 0], [c, c, 5], [10, 0, 5.0]]])
    n = np.array([[np.cos(np.pi / 8), np.sin(np.pi / 8), 0]])
    pick = lambda edge, X, N: bool(r.match_facets({"feature": "e", "side": "side", "shape": 0, "edge": edge}, X, N)[0][0])
    assert (pick(0, chord, np.array([[0, -1.0, 0]])), pick(1, chord, np.array([[0, -1.0, 0]]))) == (False, True)
    assert (pick(0, arc, n), pick(1, arc, n)) == (True, False)


def test_middle_nodes_turned_by_one_edge():
    for kind, turn in (("quad8", [1, 3, 0, 2]), ("hex20", [1, 3, 0, 2, 5, 8, 7, 10, 9, 4, 11, 6])):
        shape, corners, nodes = el.TYPES[kind]
        P = np.array(HEX[:corners], float)
        P = np.vstack([P] + [(P[a] + P[b]) / 2 for a, b in el.edges(kind)])
        c = np.concatenate([np.arange(corners), corners + np.array(turn)])[None]
        with pytest.raises(cm.ModelError, match="exchanged"):
            cm.Mesh({"points": P, kind: c, f"{kind}_{'region' if shape == 'hex' else 'face'}": np.array([1])}, "m")


def doubled(a):
    a.update(hex8=np.vstack([a["hex8"], a["hex8"][:1]]), hex8_region=np.array([1, 2, 2]))


@pytest.mark.parametrize("change, text", [
    (doubled, "doubled"),
    (lambda a: a.update(quad4=np.vstack([a["quad4"], a["quad4"][:1]]), quad4_face=np.append(a["quad4_face"], a["quad4_face"][0])), "there twice"),
    (lambda a: a["quad4"].__setitem__(0, a["quad4"][0][[0, 2, 1, 3]]), "not a face of any"),
    (lambda a: a.update(hex8_region=np.array([1, 0])), "start at 1"),
    (lambda a: a.update(interface8=np.array([[0, 1, 2, 3, 4, 5, 6, 7]])), "not at one place")])
def test_bad_topology_is_refused(change, text):
    a = blocks()
    change(a)
    with pytest.raises(cm.ModelError, match=text):
        cm.Mesh(a, "mm")


def test_point_between_a_curved_face_and_its_chord():
    P = element("tet10")
    for i, (a, b) in enumerate(el.edges("tet10")):
        if 0 not in (a, b):
            P[4 + i] /= np.linalg.norm(P[4 + i])
    mesh = cm.Mesh({"points": P, "tet10": np.arange(10)[None], "tet10_region": np.array([1])}, "m")
    assert mesh.region_at([0.48, 0.48, 0.48]) == 1  # beyond the plane through the corners, below the curved face
    with pytest.raises(cm.ModelError, match="0 regions"):
        mesh.region_at([0.55, 0.55, 0.55])


def test_missing_outer_element_is_noticed():
    a = blocks()
    a["quad4"], a["quad4_face"] = a["quad4"][1:], a["quad4_face"][1:]
    with pytest.raises(cm.ModelError, match="1 outer element faces"):
        cm.Mesh(a, "mm").skin()


def test_points_on_a_boundary_mark_nothing():
    mesh = cm.Mesh(blocks(), "mm")
    assert mesh.region_at([0.005, 0.01, 0.0049]) == 1
    for x, y in ((5, 10), (2, 3), (0, 0)):
        with pytest.raises(cm.ModelError, match="boundary"):
            mesh.region_at([x * 1e-3, y * 1e-3, 5e-3])


@pytest.mark.parametrize("damage, text", [
    (lambda m: m["regions"]["low"].update(find={"by": "recipe", "feature": "low"}), "found by shape or by a point"),
    (lambda m: (m.update(recipe=None), m.update(faces={})), "needs a recipe"),
    (lambda m: m.update(interfaces={"gap": {"mesh": [99], "origin": "person"}}), "interface gap")])
def test_statements_nobody_could_check_are_refused(tmp_path, damage, text):
    mesh, m = model()
    damage(m)
    with pytest.raises(cm.ModelError, match=text):
        cm.save(tmp_path / "x", m, mesh)


def test_refused_model_leaves_the_old_one(tmp_path):
    mesh, m = model()
    cm.save(tmp_path / "x", m, mesh)
    with pytest.raises(cm.ModelError):
        cm.save(tmp_path / "x", {**m, "faces": {"top": {"origin": "person", "mesh": [99]}}}, mesh, overwrite=True)
    assert cm.check(str(tmp_path / "x"), plan).ok and [p.name for p in tmp_path.iterdir()] == ["x"]
    text = (tmp_path / "x" / "model.json").read_text(encoding="utf-8")
    (tmp_path / "x" / "model.json").write_text(text.replace('"values": {}', '"values": {"h": NaN}'), encoding="utf-8")
    with pytest.raises(cm.ModelError, match="NaN"):
        cm.load(tmp_path / "x")


def test_automatic_names_only_give_a_note_unless_used(tmp_path):
    mesh, m = model()
    m["faces"]["top"].update(origin="auto", mesh=[10])
    cm.save(tmp_path / "x", m, mesh)
    r = cm.check(str(tmp_path / "x"), plan)
    assert r.ok and "automatic name top" in str(r)
    assert not cm.check(str(tmp_path / "x"), plan, used=["top"]).ok


def test_two_dimensions(tmp_path):
    a = {"points": np.array(HEX[:4], float), "tri3": np.array([[0, 1, 2], [0, 2, 3]]), "tri3_region": np.array([1, 2]), "line2": np.array([[0, 1]]), "line2_edge": np.array([5])}
    m = {"regions": {"a": {"origin": "person", "mesh": [1]}}, "edges": {"e": {"origin": "person", "mesh": [5]}}, "nodes": {"n": {"origin": "person", "mesh": [0, 3]}}}
    mesh = cm.Mesh(a, "mm", 2)
    cm.save(tmp_path / "x", m, mesh)
    assert cm.check(str(tmp_path / "x")).ok
    m["regions"]["a"]["point_m"] = [0, 0, 0]
    with pytest.raises(cm.ModelError, match="2-D"):
        cm.save(tmp_path / "y", m, mesh)


# --- STEP ---
@pytest.fixture(scope="module")
def step(tmp_path_factory):
    b = pytest.importorskip("build123d")
    folder = tmp_path_factory.mktemp("step")

    def write(name, solids):
        b.export_step(b.Compound(children=list(solids)), str(folder / f"{name}.step"))
        return str(folder / f"{name}.step")
    return b, write


def test_step_and_mesh_agree(tmp_path, step):
    b, write = step
    file = write("two", plan.build(PLAN)[0])
    mesh, m = model()
    for n in ("low", "high"):
        m["regions"][n]["cad_volume_m3"] = 1e-6
    cm.save(tmp_path / "x", m, mesh, [(file, "shape.step", "mm")])
    r = cm.check(str(tmp_path / "x"), plan)
    assert r.ok, str(r)
    # the same names found from the shape alone, without the recipe
    shape = cm.read(file)
    links = cm.link(mesh, shape)
    top = [j for i in m["faces"]["top"]["mesh"] for j in links[i]]
    assert len(top) == 1
    m["recipe"], m["regions"], m["faces"] = None, {}, {"top": {"origin": "person", "mesh": m["faces"]["top"]["mesh"], "find": {"by": "shape", "shape": "shape.step", "faces": top}}}
    cm.save(tmp_path / "y", m, mesh, [(file, "shape.step", "mm")])
    assert cm.check(str(tmp_path / "y")).ok
    m["faces"]["top"]["mesh"] = [10]
    cm.save(tmp_path / "z", m, mesh, [(file, "shape.step", "mm")])
    assert "the shape gives" in str(cm.check(str(tmp_path / "z")))


def test_touching_bodies_with_separate_nodes(step):
    _, write = step
    mesh, m = model(split_nodes=True)
    shape = cm.read(write("touch", plan.build(PLAN)[0]))
    links = cm.link(mesh, shape)
    assert all(len(h) == 1 for h in links.values())
    both = cm.mesh_faces(mesh, cm.Recipe(plan, PLAN), {"feature": "low", "side": "end", "all": True})
    a, b = (next(iter(links[i])) for i in both)
    assert shape.faces[a].body != shape.faces[b].body


def test_names_after_an_edit(step):
    b, write = step
    old = cm.read(write("old", [b.Pos(5, 5, 2.5) * b.Box(10, 10, 5)]))
    face = lambda s, z: [f.number for f in s.faces if abs(f.native.center().Z - z) < 1e-6 and abs(f.native.normal_at().Z) > 0.9]
    named = {"top": face(old, 5), "bottom": face(old, 0)}
    same, _ = cm.inherit(old, named, cm.read(write("same", [b.Pos(5, 5, 2.5) * b.Box(10, 10, 5)])))
    assert {r["status"] for r in same.values()} == {cm.KEPT}
    hole = b.Pos(5, 5, 2.5) * b.Box(10, 10, 5) - b.Pos(5, 5, 2.5) * b.Cylinder(2, 5)
    r, new = cm.inherit(old, named, cm.read(write("hole", [hole])))
    assert {q["status"] for q in r.values()} == {cm.CHANGED} and len(new) == 5  # four old sides without a name, and the hole
    r, _ = cm.inherit(old, named, cm.read(write("higher", [b.Pos(5, 5, 3) * b.Box(10, 10, 6)])))
    assert r["bottom"]["status"] == cm.KEPT and r["top"]["status"] == cm.ASK and len(r["top"]["candidates"]) == 1
    r, _ = cm.inherit(old, named, cm.read(write("moved", [b.Pos(6, 5, 2.5) * b.Box(10, 10, 5)])))
    assert {q["status"] for q in r.values()} == {cm.ASK} and "moved" in r["top"]["why"]


def test_sliding_and_touching_bodies(step):
    b, write = step
    box = lambda x, z=0: b.Pos(x + 5, 5, z + 2.5) * b.Box(10, 10, 5)
    fixed = b.Pos(50, 50, 0) * b.Box(4, 4, 4)
    at = lambda s, x: [f.number for f in s.faces if abs(f.native.center().X - x) < 1e-6 and abs(f.native.normal_at().X) > 0.9]
    old = cm.read(write("o", [box(0), fixed]))
    r, _ = cm.inherit(old, {"right": at(old, 10)}, cm.read(write("n", [box(10), fixed])))
    assert r["right"]["status"] == cm.ASK  # what stands there now is the left face
    pair = cm.read(write("pair", [box(0), box(0, 5)]))
    top = [f.number for f in pair.faces if f.body == 0 and abs(f.native.center().Z - 5) < 1e-6]
    r, _ = cm.inherit(pair, {"low_top": top}, pair)
    assert r["low_top"] == {"status": cm.KEPT, "faces": top, "candidates": [], "why": ""}
    row = cm.read(write("row", [box(0), box(20), box(40)]))
    r, _ = cm.inherit(row, {"middle": at(row, 20)}, cm.read(write("row2", [box(20), box(40), box(60)])))
    assert r["middle"]["status"] == cm.ASK and "moved" in r["middle"]["why"]


def test_small_lost_part_of_a_name(step):
    b, write = step
    plate, pad = b.Box(100, 100, 5), b.Pos(0, 0, 2.6) * b.Box(0.3, 0.3, 0.2)
    old = cm.read(write("pad", [plate + pad]))
    top = [f.number for f in old.faces if f.native.normal_at().Z > 0.9]
    assert len(top) == 2
    r, _ = cm.inherit(old, {"top": top}, cm.read(write("nopad", [plate])))
    assert r["top"]["status"] == cm.ASK


def test_revolved_edge_is_not_the_end_disc(step):
    _, write = step
    p = {"variables": {}, "features": [sketch("Front", {"kind": "rectangle", "center": [5, 2], "size": [10, 4]}), {"type": "revolve", "id": "r", "sketch": "s", "operation": "NEW", "axis": "Z"}]}
    s = cm.read(write("rev", plan.build(p)[0]))
    kinds = lambda e: [s.faces[i].kind for i in cm.shape_faces(s, cm.Recipe(plan, p), {"feature": "r", "side": "side", "shape": 0, "edge": e})]
    assert (kinds(1), kinds(0), kinds(2)) == (["cylinder"], ["plane"], ["plane"])


def test_coplanar_faces_of_two_bodies_need_a_region(step):
    b, write = step
    p = extruded({"kind": "rectangle", "center": [0, 0], "size": [20, 20]})
    s = cm.read(write("pin", [b.Pos(0, 0, 2.5) * b.Box(20, 20, 5) - b.Cylinder(3, 20), b.Pos(0, 0, 2.5) * b.Cylinder(2, 5)]))
    r, end = cm.Recipe(plan, p), {"feature": "e", "side": "end"}
    with pytest.raises(cm.ModelError, match="different bodies"):
        cm.shape_faces(s, r, end)
    assert len(cm.shape_faces(s, r, {**end, "all": True})) == 2
    R, F = cm.name_shape(s, r, {"plate": {"point": [8, 8, 2]}, "pin": {"point": [0, 0, 2]}}, {"top": {**end, "region": "plate"}})
    assert [s.faces[i].body for i in F["top"]] == [R["plate"]] and len(F["top"]) == 1
    for points in ({"a": [8, 8, 9]}, {"a": [8, 8, 2], "b": [-8, 8, 2]}):
        with pytest.raises(cm.ModelError):
            cm.name_shape(s, r, {n: {"point": q} for n, q in points.items()}, {})


def test_cavity_is_not_the_solid_around_it(step):
    b, write = step
    s = cm.read(write("cavity", [b.Pos(1.5, 1.5, 1.5) * b.Box(3, 3, 3) - b.Pos(1.5, 1.5, 1.5) * b.Box(1, 1, 1)]))
    at = lambda i, j, k: 16 * k + 4 * j + i
    P = np.array([[i, j, k] for k in range(4) for j in range(4) for i in range(4)], float)
    cells, reg, quads, ids = [], [], [], []
    for k in range(3):
        for j in range(3):
            for i in range(3):
                c = np.array([at(i + HEX[q][0], j + HEX[q][1], k + HEX[q][2]) for q in range(8)])
                hole = (i, j, k) == (1, 1, 1)
                cells.append(c)
                reg.append(2 if hole else 1)
                for f, (_, n) in enumerate(el.face_nodes("hex8")):
                    X = P[c[n]]
                    if hole or any((X[:, d] == e).all() for d in range(3) for e in (0, 3)):
                        quads.append(c[n])
                        ids.append(10 * hole + f)
    mesh = cm.Mesh({"points": P, "hex8": np.array(cells), "hex8_region": np.array(reg), "quad4": np.array(quads), "quad4_face": np.array(ids)}, "mm")
    m = cm.name_mesh_by_shape(mesh, s, "s.step", {"steel": 0}, {}, {"void": {"point_m": [0.0015] * 3}})
    assert m["regions"]["steel"]["mesh"] == [1] and m["regions"]["void"]["mesh"] == [2]


def test_shape_statements_without_a_mesh(tmp_path, step):
    b, write = step
    file = write("one", [b.Box(1, 1, 1)])
    cm.save(tmp_path / "x", {"faces": {"f": {"origin": "person", "find": {"by": "shape", "shape": "a.step", "faces": [99]}}}}, None, [(file, "a.step", "mm")])
    assert "has no faces [99]" in str(cm.check(str(tmp_path / "x")))
    (tmp_path / "junk.sat").write_text("junk", encoding="utf-8")
    cm.save(tmp_path / "y", {"faces": {"f": {"origin": "person", "find": {"by": "shape", "shape": "a.sat", "faces": [0]}}}}, None, [(str(tmp_path / "junk.sat"), "a.sat", "mm")])
    assert not cm.check(str(tmp_path / "y")).ok


# --- Shape agreement and mesh naming ---
def ring(n, r0=50.0, r1=51.0, h=5.0, turn=2 * np.pi):
    """thin ring or arc of n hexahedra; faces 1 bottom, 2 top, 3 inside, 4 outside, 5 and 6 the cuts of an arc"""
    full = turn > 6.28
    m = n if full else n + 1
    a = np.arange(m) * turn / n
    P = np.array([[r * np.cos(q), r * np.sin(q), z] for z in (0, h) for r in (r0, r1) for q in a])
    at = lambda z, r, i: z * 2 * m + r * m + i % m
    cells = np.array([[at(z, r, i + d) for z in (0, 1) for r, d in ((0, 0), (1, 0), (1, 1), (0, 1))] for i in range(n)])
    quads, ids = [], []
    for i, c in enumerate(cells):
        for k, (_, f) in enumerate(el.face_nodes("hex8")):
            number = (1, 2, 5, 4, 6, 3)[k]
            if number < 5 or (not full and ((number == 5 and i == 0) or (number == 6 and i == n - 1))):
                quads.append(c[f])
                ids.append(number)
    return cm.Mesh({"points": P, "hex8": cells, "hex8_region": np.ones(n, int), "quad4": np.array(quads), "quad4_face": np.array(ids)}, "mm")


@pytest.mark.parametrize("n", [12, 32])
def test_ends_of_a_thin_ring(n):
    mesh = ring(n)
    r = cm.Recipe(plan, {"variables": {}, "features": [sketch("Front", {"kind": "rectangle", "center": [50.5, 2.5], "size": [1, 5]}), {"type": "revolve", "id": "r", "sketch": "s", "operation": "NEW", "axis": "Z"}]})
    find = lambda **k: cm.mesh_faces(mesh, r, {"feature": "r", "side": "side", **k})
    assert find() == [1, 2, 3, 4]
    assert [find(shape=0, edge=e) for e in range(4)] == [[1], [4], [2], [3]]


@pytest.mark.parametrize("n", [4, 8])
def test_ends_of_an_arc_magnet(n):
    mesh = ring(n, turn=np.pi / 2)
    arc = {"kind": "path", "points": [[50, 0], [51, 0], [0, 51], [0, 50]], "arcs": [{"edge": 1, "center": [0, 0]}, {"edge": 3, "center": [0, 0], "clockwise": True}]}
    r = cm.Recipe(plan, extruded(arc))
    assert [cm.mesh_faces(mesh, r, {"feature": "e", "side": s}) for s in ("start", "end", "side")] == [[1], [2], [3, 4, 5, 6]]


def test_flat_disc_is_not_a_blunt_cone():
    tip = {"kind": "polygon", "points": [[0, 0], [3, 1.8], [3, 6], [0, 6]]}
    r = cm.Recipe(plan, {"variables": {}, "features": [sketch("Front", tip), {"type": "revolve", "id": "r", "sketch": "s", "operation": "NEW", "axis": "Z"}]})
    a = np.radians([0, 60, 120])
    rim = np.c_[3 * np.cos(a), 3 * np.sin(a), np.full(3, 1.8)]
    cone = np.array([[0, 0, 0], rim[0], rim[1]])
    n = np.cross(cone[1], cone[2])
    s = {"feature": "r", "side": "side", "shape": 0, "edge": 0}
    assert r.match_facets(s, np.array([rim, cone]), np.array([[0, 0, 1.0], n / np.linalg.norm(n)]))[0].tolist() == [False, True]


def grid(x, y, z, region):
    """hexahedra on a grid; a surface element wherever the region changes, numbered by the pair of regions and the direction"""
    at = lambda i, j, k: (k * len(y) + j) * len(x) + i
    P = np.array([[a, b, c] for c in z for b in y for a in x], float)
    size = (len(x) - 1, len(y) - 1, len(z) - 1)
    of = lambda i, j, k: region(i, j, k) if all(0 <= q < s for q, s in zip((i, j, k), size)) else 0
    step = [(0, 0, -1), (0, 0, 1), (0, -1, 0), (1, 0, 0), (0, 1, 0), (-1, 0, 0)]
    cells, reg, quads, ids = [], [], [], []
    for k in range(size[2]):
        for j in range(size[1]):
            for i in range(size[0]):
                c, r = np.array([at(i + a, j + b, k + d) for a, b, d in HEX]), of(i, j, k)
                cells.append(c)
                reg.append(r)
                for f, (_, n) in enumerate(el.face_nodes("hex8")):
                    q = of(*np.add((i, j, k), step[f]))
                    if r > q:
                        quads.append(c[n])
                        ids.append(100 * r + 10 * q + f)
    return cm.Mesh({"points": P, "hex8": np.array(cells), "hex8_region": np.array(reg), "quad4": np.array(quads), "quad4_face": np.array(ids)}, "mm")


def test_neighbour_in_air_needs_a_region():
    # a plate (region 2) with a separate pin (3) in it, both 5 mm high, in air (1)
    mesh = grid([-20, -10, -2, 2, 10, 20], [-20, -10, -2, 2, 10, 20], [-5, 0, 5, 10], lambda i, j, k: 1 if k != 1 or i in (0, 4) or j in (0, 4) else 3 if i == j == 2 else 2)
    r, end = cm.Recipe(plan, extruded({"kind": "rectangle", "center": [0, 0], "size": [20, 20]})), {"feature": "e", "side": "end"}
    with pytest.raises(cm.ModelError, match="different regions"):
        cm.mesh_faces(mesh, r, end)
    m = cm.name_mesh(mesh, r, {"plate": {"point": [8, 8, 2]}, "pin": {"point": [0, 0, 2]}}, {"top": {**end, "region": "plate"}})
    assert m["faces"]["top"]["mesh"] == [211]


@pytest.mark.parametrize("gap", [0, 1e-7])
def test_touching_sheets_that_do_not_match(gap):
    a = grid([0, 10], [0, 20], [0, 5], lambda i, j, k: 1).arrays
    b = grid([0, 5, 10], [0, 20], [5 + gap, 10], lambda i, j, k: 2).arrays
    mesh = cm.Mesh({k: np.concatenate([a[k], b[k] + (len(a["points"]) if k in el.TYPES else 0)]) for k in a}, "mm")
    assert mesh.skin() == {100, 102, 103, 104, 105, 201, 202, 203, 204, 205}


def test_partly_covered_face_is_not_guessed():
    a = grid([0, 10, 20], [0, 20], [0, 5], lambda i, j, k: 1).arrays
    b = grid([0, 10], [0, 20], [5, 10], lambda i, j, k: 2).arrays
    mesh = cm.Mesh({k: np.concatenate([a[k], b[k] + (len(a["points"]) if k in el.TYPES else 0)]) for k in a}, "mm")
    with pytest.raises(cm.ModelError, match=r"only part of mesh face \[101\]"):
        mesh.skin()


def test_saving_a_loaded_model_keeps_its_mesh_in_view(tmp_path):
    mesh, m = model()
    cm.save(tmp_path / "x", m, mesh)
    back, _ = cm.load(tmp_path / "x")
    with pytest.raises(cm.ModelError, match="pass it too"):
        cm.save(tmp_path / "x", back, overwrite=True)


def test_automatic_face_does_not_hide_a_region(tmp_path):
    mesh, m = model()
    m["regions"]["low"]["mesh"] = [2]
    m["faces"]["low"] = {"origin": "auto", "mesh": [10]}
    cm.save(tmp_path / "x", m, mesh)
    assert not cm.check(str(tmp_path / "x"), plan).ok


def test_surface_only_and_mixed_2d():
    a = blocks()
    mesh = cm.Mesh({k: a[k] for k in ("points", "quad4", "quad4_face")}, "mm")
    with pytest.raises(cm.ModelError, match="no volume elements"):
        mesh.face_sides()
    with pytest.raises(cm.ModelError, match="same way"):
        cm.Mesh({"points": np.array(HEX[:4], float), "tri3": np.array([[0, 1, 2], [0, 3, 2]]), "tri3_region": np.array([1, 1])}, "mm", 2)


def test_difficult_faces_elsewhere_do_not_matter(step):
    b, write = step
    p = extruded({"kind": "rectangle", "center": [0, 0], "size": [20, 20]})
    coat = b.Cylinder(50.01, 5) - b.Cylinder(50, 5)
    cone = b.Pos(100, 0, 0) * b.Cone(5, 0, 8)
    s = cm.read(write("hard", [b.Pos(0, 0, 2.5) * b.Box(20, 20, 5), coat, cone]))
    assert len(cm.shape_faces(s, cm.Recipe(plan, p), {"feature": "e", "side": "end"})) == 1
    for f in s.faces:
        P, N = f.samples()
        assert np.isfinite(N).all() and f.distance(P, 1e-7) <= 1e-7


def test_bodies_in_air(step):
    b, write = step
    s = cm.read(write("block", [b.Pos(5, 10, 2.5) * b.Box(10, 20, 5)]))
    # the body is meshed as two regions, 2 and 3, inside air 1
    mesh = grid([-10, 0, 5, 10, 20], [-10, 0, 20, 30], [-5, 0, 5, 10], lambda i, j, k: 1 if k != 1 or j != 1 or i in (0, 3) else 1 + i)
    m = cm.name_mesh_by_shape(mesh, s, "s.step", {"steel": 0}, {}, {"air": {"point_m": [-0.005, 0, 0.001]}})
    assert m["regions"]["steel"]["mesh"] == [2, 3] and m["regions"]["air"]["mesh"] == [1]


def test_bodies_that_moved_as_one(step):
    b, write = step
    at = lambda *xs: [b.Pos(x, 0, 0) * b.Box(10, 10, 5) for x in xs]
    old = cm.read(write("three", at(0, 20, 40)))
    r = cm.inherit_bodies(old, {"mid": old.body_at([0.02, 0, 0])}, cm.read(write("three2", at(20, 40, 60))))
    assert r["mid"]["status"] == cm.ASK


# --- Contact and curved surfaces ---
def merged(*meshes):
    out, shift = {}, 0
    for a in meshes:
        for k, v in a.items():
            out[k] = np.concatenate([out[k], v + shift * (k in el.TYPES)]) if k in out else v
        shift += len(a["points"])
    return cm.Mesh(out, "mm")


def tube(n, r0, r1, region, first, h=5.0):
    a = dict(ring(n, r0, r1, h).arrays)
    a["hex8_region"], a["quad4_face"] = a["hex8_region"] * region, a["quad4_face"] + first
    return a


def test_small_body_on_a_large_facet():
    mesh = merged(grid([0, 10], [0, 10], [0, 5], lambda i, j, k: 1).arrays, grid([4, 6], [4, 6], [5, 7], lambda i, j, k: 2).arrays)
    with pytest.raises(cm.ModelError, match="only in part"):
        mesh.skin()


def test_round_contact():
    same = merged(tube(16, 2, 5, 1, 0), tube(16, 5, 9, 2, 10))
    assert same.skin() == {1, 2, 3, 11, 12, 14}
    with pytest.raises(cm.ModelError, match="do not match"):
        merged(tube(16, 2, 5, 1, 0), tube(24, 5, 9, 2, 10)).skin()
    apart = merged(tube(16, 2, 5, 1, 0), tube(24, 6, 9, 2, 10))  # a real gap, wider than the chords
    assert apart.skin() == {1, 2, 3, 4, 11, 12, 13, 14}


@pytest.mark.parametrize("m, turned", [(8, 0), (6, 30), (8, 22.5), (12, 15)])
def test_torus_with_a_row_square_to_its_axis(m, turned):
    n = 16
    a, b = np.arange(n) * 2 * np.pi / n, np.arange(m) * 2 * np.pi / m + np.radians(turned)
    P = np.array([[(10 + 2 * np.cos(q)) * np.cos(p), (10 + 2 * np.cos(q)) * np.sin(p), 2 * np.sin(q)] for p in a for q in b])
    X = np.array([P[[i * m + j, (i + 1) % n * m + j, (i + 1) % n * m + (j + 1) % m, i * m + (j + 1) % m]] for i in range(n) for j in range(m)])
    N = np.cross(X[:, 2] - X[:, 0], X[:, 3] - X[:, 1])
    r = cm.Recipe(plan, {"variables": {}, "features": [sketch("Front", {"kind": "circle", "center": [10, 0], "diameter": 4}), {"type": "revolve", "id": "r", "sketch": "s", "operation": "NEW", "axis": "Z"}]})
    N /= np.linalg.norm(N, axis=1)[:, None]
    assert r.match_facets({"feature": "r", "side": "side"}, X, N)[0].all()
    assert (r.material_behind({"feature": "r", "side": "side"}, X, N)[0] == 1).all()


def test_neighbour_on_one_side_is_not_ambiguous():
    g = [-20, 0, 10, 30]
    mesh = grid(g, g, [-10, 0, 5, 15], lambda i, j, k: 2 if i == j == k == 1 else 3 if (i, j, k) == (2, 1, 1) else 1)
    r = cm.Recipe(plan, extruded({"kind": "rectangle", "center": [5, 5], "size": [10, 10]}))
    assert len(cm.mesh_faces(mesh, r, {"feature": "e", "side": "side"})) == 4
    cut = {"variables": {}, "features": [sketch("Top", {"kind": "rectangle", "center": [5, 5], "size": [40, 40]}), {"type": "extrude", "id": "big", "sketch": "s", "operation": "NEW", "depth": 5},
                                         {**sketch("Top", {"kind": "rectangle", "center": [5, 5], "size": [10, 10]}), "id": "t"}, {"type": "extrude", "id": "c", "sketch": "t", "operation": "REMOVE", "depth": 5}]}
    with pytest.raises(cm.ModelError, match="different regions"):  # the walls of the cut belong to the air and to the magnet
        cm.mesh_faces(mesh, cm.Recipe(plan, cut), {"feature": "c", "side": "side"})


@pytest.mark.parametrize("n", [6, 8, 12])
def test_ring_end_does_not_reach_into_its_bore(n):
    a = np.arange(n) * 2 * np.pi / n
    rim = np.c_[5 * np.cos(a), 5 * np.sin(a), np.zeros(n)]
    fan = np.array([rim[[0, j, j + 1]] for j in range(1, n - 1)])
    r = cm.Recipe(plan, {"variables": {}, "features": [sketch("Front", {"kind": "rectangle", "center": [7, 2.5], "size": [4, 5]}), {"type": "revolve", "id": "r", "sketch": "s", "operation": "NEW", "axis": "Z"}]})
    assert not r.match_facets({"feature": "r", "side": "side"}, fan, np.tile([0, 0, 1.0], (len(fan), 1)))[0].any()
    assert cm.mesh_faces(ring(n, 5, 9), r, {"feature": "r", "side": "side"}) == [1, 2, 3, 4]


def test_surface_only_mesh_is_reported_not_crashed(tmp_path):
    a = blocks()
    mesh = cm.Mesh({k: a[k] for k in ("points", "quad4", "quad4_face")}, "mm")
    with pytest.raises(cm.ModelError, match="no volume elements"):
        mesh.hull()


# --- hand-over ---
def test_usd_names_and_shape(tmp_path, step):
    b, write = step
    pxr = pytest.importorskip("pxr")
    s = cm.read(write("u", [b.Pos(0, 0, 2.5) * b.Box(20, 20, 5) - b.Cylinder(3, 20), b.Pos(0, 0, 2.5) * b.Cylinder(2, 5)]))
    bodies = {"plate": s.body_at([.008, .008, .002]), "pin": s.body_at([0, 0, .002])}
    bore = [f.number for f in s.faces if f.body == bodies["plate"] and f.kind == "cylinder"]
    path = cm.write_usd(s, bodies, {"bore": bore}, str(tmp_path / "u.usda"))
    from pxr import Usd, UsdGeom
    st = Usd.Stage.Open(path)
    g = UsdGeom.Mesh(st.GetPrimAtPath("/World/plate/plate"))
    X = np.array(g.GetPointsAttr().Get(), float)[np.array(g.GetFaceVertexIndicesAttr().Get()).reshape(-1, 3)]
    assert abs(np.einsum("ij,ij->", X[:, 0], np.cross(X[:, 1], X[:, 2])) / 6 / s.volumes_m3[bodies["plate"]] - 1) < 5e-3
    assert [q.GetPrim().GetName() for q in UsdGeom.Subset.GetAllGeomSubsets(g)] == ["unnamed", "bore"]
    with pytest.raises(cm.ModelError, match="another name"):
        cm.write_usd(s, bodies, {"bore": bore, "again": bore}, str(tmp_path / "v.usda"))
    with pytest.raises(cm.ModelError, match="no named body"):
        cm.write_usd(s, {"pin": bodies["pin"]}, {"bore": bore}, str(tmp_path / "w.usda"))


def test_step_keeps_the_names_of_equal_parts(tmp_path, step):
    b, write = step
    one = b.Box(1, 1, 1)
    s = cm.read(write("pair", [one, b.Pos(3, 0, 0) * one]))
    path = cm.write_step(s, {"left": s.body_at([0, 0, 0]), "right": s.body_at([.003, 0, 0])}, tmp_path / "n.step")
    assert {q.label: round(q.center().X) for q in b.import_step(str(path)).children} == {"left": 0, "right": 3}
