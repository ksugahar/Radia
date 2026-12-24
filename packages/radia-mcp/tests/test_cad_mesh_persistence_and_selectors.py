"""Saving, selecting by feature, names after an edit, the Cubit journal, damaged input."""
import pytest
import copy
import json
import os

from radia_mcp import cad_mesh as cm
import radia_mcp.cad_mesh.cubit as cc
np = pytest.importorskip("numpy")
pytest.importorskip("scipy")
from radia_mcp.cad_mesh import elements as el
from radia_mcp.cad_mesh.meshes import pack
from radia_mcp.build123d import plan
from test_cad_mesh_core import FACES, HEX, PLAN, REGIONS, blocks, grid, model, sketch, step  # noqa: F401


# --- saving ---
@pytest.fixture
def saved(tmp_path):
    (tmp_path / "s.txt").write_text("one", encoding="utf-8")
    mesh, m = model()
    cm.save(tmp_path / "x", m, mesh, [(str(tmp_path / "s.txt"), "s.txt", "mm")])
    (tmp_path / "x" / "remarks.md").write_text("mine", encoding="utf-8")
    (tmp_path / "s.txt").write_text("two", encoding="utf-8")
    mesh, m = model(values={"a": 12}, a=12)
    return tmp_path, lambda: cm.save(tmp_path / "x", m, mesh, [(str(tmp_path / "s.txt"), "s.txt", "mm")], overwrite=True)


def whole(folder, width, text):
    m, mesh = cm.load(folder / "x")
    assert m["recipe"]["values"].get("a", 10) == width == mesh.points[:, 0].max()
    assert (folder / "x" / "s.txt").read_text(encoding="utf-8") == text and (folder / "x" / "remarks.md").read_text(encoding="utf-8") == "mine"
    assert sorted(p.name for p in folder.iterdir()) == ["s.txt", "x"]


def test_overwriting_replaces_the_whole_model(saved):
    folder, again = saved
    again()
    whole(folder, 12, "two")


@pytest.mark.skipif(os.name != "nt", reason="other systems replace open files")
def test_open_file_leaves_the_old_model(saved):
    folder, again = saved
    with open(folder / "x" / "s.txt", "rb"):
        with pytest.raises(cm.ModelError, match="in use"):
            again()
    whole(folder, 10, "one")


@pytest.mark.parametrize("stop", [1, 2])
def test_interrupted_saving_leaves_the_old_model(saved, monkeypatch, stop):
    folder, again = saved
    real, calls = os.replace, []

    def replace(a, b):
        calls.append(a)
        if len(calls) == stop:
            raise KeyboardInterrupt
        real(a, b)
    monkeypatch.setattr(os, "replace", replace)
    with pytest.raises(KeyboardInterrupt):
        again()
    whole(folder, 10, "one")


BAD_NAMES = ['a"b', "it's", "a\nb", "a\rb", "a\tb", "a\0b", "{a}", "a#b", "a;b", "a\\", ""]


@pytest.mark.parametrize("name", BAD_NAMES)
@pytest.mark.parametrize("group", ["regions", "faces"])
def test_names_that_other_programs_read_as_commands(tmp_path, name, group):
    mesh, m = model()
    m[group][name] = m[group].pop("high" if group == "regions" else "top")
    with pytest.raises(cm.ModelError, match="usable name"):
        cm.save(tmp_path / "x", m, mesh)


@pytest.mark.parametrize("name", ["..", "", ".", "NUL", "nul.step", "a.step:b.step", "x.step ", "x.step.", "Model.JSON", "MESH.npz", "a\nb.step", "a?.step"])
def test_bad_shape_file_names(tmp_path, name):
    (tmp_path / "s.txt").write_text("one", encoding="utf-8")
    mesh, m = model()
    with pytest.raises(cm.ModelError, match="file name"):
        cm.save(tmp_path / "x", m, mesh, [(str(tmp_path / "s.txt"), name, "mm")])
    assert not (tmp_path / "x").exists()


# --- the Cubit journal ---
class Fake:
    def __init__(self):
        self.ran = []

    def get_error_count(self): return 0
    def cmd(self, text): return self.ran.append(text) or True
    def get_version(self): return "x"
    def get_volume_volume(self, v): return 1.0
    def get_entities(self, kind): return [1, 2]


@pytest.fixture
def journal(monkeypatch):
    monkeypatch.setattr(cc, "CubitBuilder", lambda *a: type("B", (), {"run": lambda self: [1, 2]})())
    monkeypatch.setattr(cc, "from_cubit", lambda c: cm.Mesh(blocks(), "mm"))

    def write(region="low", face="top", size=2, sizes=None, **k):
        c = Fake()
        try:
            return cm.cubit_journal(c, plan, PLAN, {region: REGIONS["low"]}, {face: {"feature": "high", "side": "end"}}, size, sizes, **k)[0]
        except Exception:
            assert not c.ran  # nothing was sent to Cubit, not even "reset"
            raise
    return write


def test_journal_takes_names_and_numbers_only(journal):
    assert 'block 1 name "鉄心"' in journal("鉄心") and "surface 21 size 0.5" in journal(sizes={"top": 0.5})
    for name in BAD_NAMES:
        for k in ("region", "face"):
            with pytest.raises(cm.ModelError, match="usable name"):
                journal(**{k: name})
    for k in ({"size": "2\ndelete volume all"}, {"size": "2"}, {"size": 0}, {"size": float("nan")}, {"size": True}, {"sizes": {"top": "1\nexit"}}, {"sizes": {"nobody": 1}},
              {"trial": "4\nexit"}, {"air": (["brick x 100"], [0, 0, "0\nexit"])}):
        with pytest.raises(cm.ModelError):
            journal(**k)


# --- selecting by feature ---
def L_part():
    """a step whose low half has a pocket from below: its ceiling lies level with the end of low, the other way round"""
    rect = lambda c, s: {"kind": "rectangle", "center": c, "size": s}
    ex = lambda i, s, op: {"type": "extrude", "id": i, "sketch": s, "operation": op, "depth": 5}
    return {"variables": {}, "features": [
        sketch("Top", rect([0, 0], [20, 20])), ex("low", "s", "NEW"),
        {**sketch({"plane": "Top", "offset": 5}, rect([5, 0], [10, 20])), "id": "t"}, ex("high", "t", "ADD"),
        {**sketch("Top", rect([5, 0], [4, 4])), "id": "u"}, ex("pocket", "u", "REMOVE")]}


def L_mesh(air):
    x, y, z = [-10, 0, 3, 7, 10], [-10, -2, 2, 10], [0, 5, 10]
    if air:
        x, y, z = [-20, *x, 20], [-20, *y, 20], [-5, *z, 15]

    def region(i, j, k):
        i, j, k = (i - 1, j - 1, k - 1) if air else (i, j, k)
        inside = 0 <= i < 4 and 0 <= j < 3 and 0 <= k < 2
        return 1 if inside and (k == 0 or i > 0) and not (k == 0 and i == 2 and j == 1) else 2
    a = grid(x, y, z, region).arrays
    if air:
        return cm.Mesh(a, "mm")
    # without the air: drop region 2 and the faces that only it had
    keep = a["hex8_region"] == 1
    used = {tuple(sorted(c[n])) for c in a["hex8"][keep] for _, n in el.face_nodes("hex8")}
    f = np.array([tuple(sorted(q)) in used for q in a["quad4"]])
    return cm.Mesh({**a, "hex8": a["hex8"][keep], "hex8_region": a["hex8_region"][keep], "quad4": a["quad4"][f], "quad4_face": np.arange(1, f.sum() + 1)}, "mm")


@pytest.mark.parametrize("air", [False, True])
def test_face_the_other_way_round_is_not_meant(air):
    a = L_mesh(air).arrays
    mesh = cm.Mesh({**a, "quad4_face": np.arange(1, len(a["quad4"]) + 1)}, "mm")  # every element is a face
    r, at, iron = cm.Recipe(plan, L_part()), mesh.face_measures(), {"iron": {"point": [-5, 0, 2]}}
    pick = lambda **s: cm.name_mesh(mesh, r, iron, {"f": {**s, "region": "iron"}})["faces"]["f"]["mesh"]
    end = pick(feature="low", side="end")
    assert sum(at[i][0] for i in end) == pytest.approx(200e-6) and all(at[i][1][0] < 0 for i in end)
    ceiling = pick(feature="pocket", side="end")
    assert sum(at[i][0] for i in ceiling) == pytest.approx(16e-6)
    if not air:
        assert cm.mesh_faces(mesh, r, {"feature": "low", "side": "end"}) == end == cm.mesh_faces(mesh, r, {"feature": "low", "side": "end", "all": True})


def test_shape_faces_as_strict_as_mesh_faces(step, tmp_path):
    b, write = step
    file = write("L", plan.build(L_part())[0])
    s, r = cm.read(file), cm.Recipe(plan, L_part())
    end = cm.shape_faces(s, r, {"feature": "low", "side": "end"})
    assert [round(s.faces[i].native.center().X) for i in end] == [-5]
    assert [round(s.faces[i].native.center().X) for i in cm.shape_faces(s, r, {"feature": "pocket", "side": "end"})] == [5]
    assert len(cm.shape_faces(s, r, {"feature": "pocket", "side": "side"})) == 4
    for q in ({"feature": "low", "side": "side"}, {"feature": "high", "side": "side"}, {"feature": "low", "side": "side", "shape": 0, "edge": 0}):
        with pytest.raises(cm.ModelError, match="only part of CAD face"):
            cm.shape_faces(s, r, q)
    assert len(cm.shape_faces(s, r, {"feature": "low", "side": "side", "shape": 0, "edge": 3})) == 1  # the wall at x = -10 is whole
    cm.save(tmp_path / "x", {"recipe": {"plan": L_part(), "values": {}}, "regions": {"iron": {"origin": "person", "point": [-5, 0, 2]}},
                             "faces": {"walls": {"origin": "person", "find": {"by": "recipe", "feature": "low", "side": "side", "region": "iron"}}}}, None, [(file, "a.step", "mm")])
    assert "only part of CAD face" in str(cm.check(tmp_path / "x", plan))


@pytest.mark.parametrize("small", [(9.9, 9.9, 0.1), (0, 0, 0.05), (0, 9.99, 3)])
def test_small_overlap_of_a_cad_face_is_seen(step, small):
    """the end of a thin pin or corner post that a plate has swallowed in part"""
    _, write = step
    x, y, w = small
    p = {"variables": {}, "features": [sketch("Top", {"kind": "rectangle", "center": [0, 0], "size": [20, 20]}), {"type": "extrude", "id": "e", "sketch": "s", "operation": "NEW", "depth": 5},
         {**sketch({"plane": "Top", "offset": -3}, {"kind": "rectangle", "center": [x, y], "size": [w, w]}), "id": "t"}, {"type": "extrude", "id": "pin", "sketch": "t", "operation": "ADD", "depth": 8}]}
    s = cm.read(write("pinned", plan.build(p)[0]))
    with pytest.raises(cm.ModelError, match="only part of CAD face"):
        cm.shape_faces(s, cm.Recipe(plan, p), {"feature": "pin", "side": "end"})


def test_part_of_a_round_face(step):
    _, write = step
    ring = lambda i, sk, z, h, op: [{**sketch("Front", {"kind": "rectangle", "center": [10, z], "size": [6, h]}), "id": sk}, {"type": "revolve", "id": i, "sketch": sk, "operation": op, "axis": "Z"}]
    p = {"variables": {}, "features": ring("low", "a", 0, 4, "NEW") + ring("high", "c", 3, 2, "ADD")}
    s, r = cm.read(write("rings", plan.build(p)[0])), cm.Recipe(plan, p)
    with pytest.raises(cm.ModelError, match="only part of CAD face"):
        cm.shape_faces(s, r, {"feature": "low", "side": "side", "shape": 0, "edge": 1})
    assert len(cm.shape_faces(s, r, {"feature": "low", "side": "side", "shape": 0, "edge": 0})) == 1


def test_outer_faces_of_one_region(tmp_path):
    mesh, m = model()
    r = cm.Recipe(plan, PLAN)
    m["faces"]["o"] = cm.name_mesh(mesh, r, REGIONS, {"o": {"outer": True, "region": "low"}})["faces"]["o"]
    assert m["faces"]["o"]["mesh"] == [10, 12, 13, 14, 15]
    cm.save(tmp_path / "x", m, mesh)
    assert cm.check(tmp_path / "x", plan).ok
    m["faces"]["o"]["mesh"] = m["faces"]["skin"]["mesh"]
    cm.save(tmp_path / "x", m, mesh, overwrite=True)
    assert not cm.check(tmp_path / "x", plan).ok
    for s in ({"outer": True, "region": "nobody"}, {"plane": "Top", "region": "nobody"}, {"plane": "Top", "_region": [1]}):
        with pytest.raises(cm.ModelError):
            cm.name_mesh(mesh, r, REGIONS, {"o": s})


@pytest.mark.parametrize("selector", [{"feature": "low", "side": "side", "shape": 0, "edge": 1.5}, {"feature": "low", "side": "side", "shape": 0, "edge": "1"}, {"feature": "low", "side": "end", "all": "false"},
                                      {"plane": ["Top"]}, None, {"feature": "low", "side": "end", "_copy": 1}, {"feature": ["low"], "side": "end"}, {"plane": "Right", "offset": "#a/0"}, {"plane": "Right", "offset": "#zz"}])
def test_selectors_of_a_wrong_type(selector):
    mesh, _ = model()
    with pytest.raises(cm.RecipeError):
        cm.mesh_faces(mesh, cm.Recipe(plan, PLAN), selector)


# --- names after an edit ---
def at(s, axis, v, sign=1, body=None):
    return [f.number for f in s.faces if f.kind == "plane" and abs(getattr(f.native.center(), axis) - v) < 1e-6 and getattr(f.native.normal_at(), axis) * sign > .9 and body in (None, f.body)]


def test_body_does_not_give_its_name_to_a_crumb(step):
    b, write = step
    big, crumb = cm.read(write("big", [b.Box(10, 10, 5)])), cm.read(write("crumb", [b.Box(1, 1, 1)]))
    assert cm.inherit_bodies(big, {"yoke": 0}, crumb)["yoke"]["status"] == cm.ASK
    assert cm.inherit_bodies(crumb, {"pin": 0}, big)["pin"]["status"] == cm.ASK
    trimmed = cm.read(write("trimmed", [b.Box(10, 10, 5) - b.Box(3, 3, 9)]))
    assert cm.inherit_bodies(big, {"yoke": 0}, trimmed)["yoke"]["status"] == cm.CHANGED


def test_row_moved_by_one_pitch_and_edited(step):
    b, write = step
    box = lambda x: b.Pos(x, 0, 0) * b.Box(10, 10, 5)
    old = cm.read(write("r1", [box(0), box(20), box(40)]))
    new = cm.read(write("r2", [box(20), box(40) - b.Pos(40, 0, 0) * b.Cylinder(1, 20), box(60)]))
    names = {"side": at(old, "X", 25), "top": at(old, "Z", 2.5, 1, old.body_at([.02, 0, 0]))}
    r, _ = cm.inherit(old, names, new)
    assert {q["status"] for q in r.values()} == {cm.ASK} and r["side"]["candidates"] == at(new, "X", 45)
    r = cm.inherit_bodies(old, {f"b{i}": i for i in range(3)}, new)
    assert {q["status"] for q in r.values()} == {cm.ASK}
    r, _ = cm.inherit(old, names, cm.read(write("r3", [box(0), box(20), box(40) - b.Pos(40, 0, 0) * b.Cylinder(1, 20)])))
    assert {q["status"] for q in r.values()} == {cm.KEPT}  # nothing moved


def test_block_turned_in_place(step):
    b, write = step
    block = b.Box(10, 10, 5) - b.Pos(0, 0, 2.5) * b.Box(6, 2, 2)
    old, new = cm.read(write("t1", [block])), cm.read(write("t2", [b.Rot(0, 0, 90) * block]))
    r, _ = cm.inherit(old, {"right": at(old, "X", 5), "front": at(old, "Y", -5, -1)}, new)
    assert {q["status"] for q in r.values()} == {cm.ASK} and "turned" in r["right"]["why"]


def plate(b, *holes):
    p = b.Pos(50, 5, 2.5) * b.Box(100, 10, 5)
    for x in holes:
        p -= b.Pos(x, 5, 2.5) * b.Cylinder(2, 20)
    return [p]


def test_one_moved_hole_is_not_a_moved_model(step):
    b, write = step
    old, new = cm.read(write("h1", plate(b, 20))), cm.read(write("h2", plate(b, 30)))
    hole = [f.number for f in old.faces if f.kind == "cylinder"]
    r, free = cm.inherit(old, {"left": at(old, "X", 0, -1), "top": at(old, "Z", 5), "hole": hole}, new)
    assert [r[n]["status"] for n in ("left", "top", "hole")] == [cm.KEPT, cm.CHANGED, cm.ASK] and len(free) == 5
    assert [new.faces[i].kind for i in r["hole"]["candidates"]] == ["cylinder"]
    assert cm.inherit_bodies(old, {"plate": 0}, new)["plate"]["status"] == cm.CHANGED


def test_row_of_holes_moved_by_one_pitch(step):
    b, write = step
    old, new = cm.read(write("p1", plate(b, 10, 30, 50))), cm.read(write("p2", plate(b, 30, 50, 70)))
    hole = lambda s, x: [f.number for f in s.faces if f.kind == "cylinder" and abs(f.native.axis_of_rotation.position.X - x) < 1e-4]
    r, _ = cm.inherit(old, {"bolt": hole(old, 30), "left": at(old, "X", 0, -1)}, new)
    assert r["bolt"]["status"] == cm.ASK and hole(new, 50)[0] in r["bolt"]["candidates"] and r["left"]["status"] == cm.KEPT
    # holes at 20, 40, 60 and then 40, 60, 80: that is also the whole plate turned by half a turn, so even its ends are asked for
    old, new = cm.read(write("p3", plate(b, 20, 40, 60))), cm.read(write("p4", plate(b, 40, 60, 80)))
    assert cm.inherit(old, {"left": at(old, "X", 0, -1)}, new)[0]["left"]["status"] == cm.ASK


def test_numbers_that_do_not_exist(step):
    b, write = step
    one, high = cm.read(write("n1", [b.Box(10, 10, 5)])), cm.read(write("n2", [b.Box(10, 10, 6)]))
    for ids in ([], [-1], [99]):
        with pytest.raises(cm.ModelError):
            cm.inherit(one, {"x": ids}, one)
    with pytest.raises(cm.ModelError):
        cm.inherit_bodies(one, {"x": -1}, one)
    r, _ = cm.inherit(one, {"top": at(one, "Z", 2.5), "right": at(one, "X", 5)}, high)
    assert r["top"]["status"] == cm.ASK
    for answer in ([99], [-1], r["right"]["faces"], []):
        with pytest.raises(cm.ModelError):
            cm.settle(r, {"top": answer})
    with pytest.raises(cm.ModelError, match="decide"):
        cm.settle(r)
    assert cm.settle(r, {"top": r["top"]["candidates"]})["top"] == at(high, "Z", 3)
    bodies = cm.inherit_bodies(one, {"x": 0}, cm.read(write("n3", [b.Pos(50, 0, 0) * b.Box(3, 3, 3)])))
    with pytest.raises(cm.ModelError):
        cm.settle(bodies, {"x": 7})


# --- what check() says about things it did not look at ---
def test_nothing_unchecked_passes_silently(tmp_path, step):
    _, write = step
    file = write("two4", plan.build(PLAN)[0])
    person = lambda **k: {"origin": "person", **k}

    def look(recipe=True, mesh=None, shape=True, **m):
        cm.save(tmp_path / "x", {"recipe": {"plan": PLAN, "values": {}} if recipe else None, **m}, mesh, [(file, "a.step", "mm")] if shape else [], overwrite=True)
        return cm.check(tmp_path / "x", plan)
    assert "steel: its point is in no body" in str(look(regions={"steel": person(point=[500, 500, 500])}))
    assert not look(regions={"a": person(point=[5, 5, 1]), "b": person(point=[5, 6, 1])}).ok
    body = person(find={"by": "shape", "shape": "a.step", "bodies": [0]})
    assert not look(recipe=False, regions={"a": body, "b": body}).ok
    assert not look(shape=False, faces={"f": person(find={"by": "recipe", "feature": "nobody", "side": "end"})}).ok
    r = look(shape=False, faces={"f": person(find={"by": "recipe", "feature": "low", "side": "end"})})
    assert r.ok and "f: not compared" in str(r)
    mesh, m = model()
    a = {**mesh.arrays, "line2": np.array([[0, 1]]), "line2_edge": np.array([7])}
    r = look(mesh=cm.Mesh(a, "mm"), shape=False, **{k: v for k, v in m.items() if k != "recipe"}, edges={"rim": person(mesh=[7])}, nodes={"probe": person(mesh=[3])})
    assert r.ok and "rim: only a number" in str(r) and "probe: only a number" in str(r)


def test_periodic_faces_need_the_same_triangles(tmp_path):
    P, tri, ids = np.vstack([np.array(HEX, float), [[.5, .5, .5]]]), [], []
    for k, (_, (a, b, c, e)) in enumerate(el.face_nodes("hex8")):
        tri += [(a, b, c), (a, c, e)]
        ids += [k + 1] * 2
    side = {k: next(i for i, (_, n) in enumerate(el.face_nodes("hex8")) if (P[list(n), 0] == k).all()) for k in (0, 1)}
    move = {i: int(np.flatnonzero((P == P[i] + [1, 0, 0]).all(1))[0]) for i in range(8) if P[i, 0] == 0}
    n = list(el.face_nodes("hex8")[side[1]][1])
    same = {frozenset(move[i] for i in t) for t in tri[2 * side[0]:2 * side[0] + 2]}
    options = ([(n[0], n[1], n[2]), (n[0], n[2], n[3])], [(n[1], n[2], n[3]), (n[1], n[3], n[0])])
    for halves in options:
        T = list(tri)
        T[2 * side[1]:2 * side[1] + 2] = halves
        mesh = pack(P, "m", [("tet4", [(x[0], x[2], x[1], 8) for x in T], [1] * 12, None), ("tri3", T, ids, None)])
        m = {"faces": {n: {"origin": "person", "mesh": [side[k] + 1]} for k, n in enumerate(("from", "to"))}, "periodic": [{"from": "from", "to": "to", "shift_m": [1, 0, 0]}]}
        cm.save(tmp_path / "x", m, mesh, overwrite=True)
        r = cm.check(tmp_path / "x")
        fits = {frozenset(t) for t in halves} == same
        assert r.ok == fits and ("elements" in str(r)) == (not fits)


def change(path, *value):
    def fn(m):
        for k in path[:-1]:
            m = m[k]
        m.pop(path[-1]) if not value else m.__setitem__(path[-1], value[0])
    return fn


@pytest.mark.parametrize("damage", [
    change(["shapes"]), change(["faces"]), change(["faces", "top"], [1]), change(["mesh", "unit"]), change(["faces", "top", "mesh"], 5), change(["regions", "low", "mesh"], [True]),
    change(["faces", "top", "find", "by"]), change(["faces", "middle", "find", "region"], "nobody"), change(["faces", "left", "find", "_region"], [1]), change(["recipe", "plan"]),
    change(["regions", "low", "point"], [5, 10]), change(["regions", "low", "point_m"], [5, 10]), change(["regions", "low", "cad_volume_m3"], float("inf")),
    change(["periodic"], [{"from": "left", "to": "right"}]), change(["periodic"], [{"from": "left", "to": "right", "axis": [0, 0, 0], "angle_deg": 10}]),
    change(["periodic"], [{"from": "left", "to": "left", "shift_m": [0, 0, 0]}]), change(["shapes"], [{"file": "..", "unit": "mm", "kind": "", "sha256": ""}]),
    change(["recipe", "plan", "variables", "a"], "10/0"), change(["recipe", "values"], {"a": "x"}), change(["recipe", "plan", "variables", "a"], 1e300)])
def test_damaged_model_json(tmp_path, damage):
    mesh, m = model()
    cm.save(tmp_path / "x", m, mesh)
    file = tmp_path / "x" / "model.json"
    m = json.loads(file.read_text(encoding="utf-8"))
    damage(m)
    file.write_text(json.dumps(m).replace("Infinity", "1e999"), encoding="utf-8")
    with pytest.raises(cm.ModelError):
        cm.check(tmp_path / "x", plan)


def test_damaged_files(tmp_path):
    mesh, m = model()
    with pytest.raises(cm.ModelError):
        cm.load(tmp_path / "nowhere")
    with pytest.raises(cm.ModelError):
        cm.save(tmp_path / "x", m, mesh, [(str(tmp_path / "none.step"), "a.step", "mm")])
    cm.save(tmp_path / "x", m, mesh)
    file = tmp_path / "x" / "model.json"
    text = file.read_text(encoding="utf-8")
    for bad in (text[:200], "[]", "", text.replace('"top": {', '"top": {"origin": "person", "mesh": [10]}, "top": {', 1)):
        file.write_text(bad, encoding="utf-8")
        with pytest.raises(cm.ModelError):
            cm.load(tmp_path / "x")
    for junk in (b"junk", None):
        (tmp_path / "x" / "mesh.npz").write_bytes(junk) if junk else (tmp_path / "x" / "mesh.npz").unlink()
        back = json.loads(text)
        back["mesh"]["sha256"] = cm.sha256(tmp_path / "x" / "mesh.npz") if junk else "0"
        file.write_text(json.dumps(back), encoding="utf-8")
        with pytest.raises(cm.ModelError):
            cm.load(tmp_path / "x")
    a = blocks()
    a.pop("points")
    with pytest.raises(cm.ModelError):
        cm.Mesh(a, "mm")
    with pytest.raises(cm.ModelError):
        cm.Mesh({**blocks(), "periodic_pairs": np.array([[0.0, 1.0]]), "periodic_entry": np.array([0])}, "mm")
    with pytest.raises(cm.ShapeError):
        cm.read(tmp_path / "none.step")


# --- hand-over ---
def test_step_names_in_any_language(tmp_path, step):
    b, write = step
    s = cm.read(write("j", [b.Box(1, 1, 1), b.Pos(3, 0, 0) * b.Box(1, 1, 1)]))
    path = cm.write_step(s, {"鉄心": s.body_at([0, 0, 0]), "Kühlung": s.body_at([.003, 0, 0])}, tmp_path / "n.step", "模型")
    assert (tmp_path / "n.step").read_bytes().isascii()
    back = b.import_step(str(path))
    assert back.label == "模型" and {q.label: round(q.center().X) for q in back.children} == {"鉄心": 0, "Kühlung": 3}
    for bodies in ({"a\nb": 0}, {'a"b': 0}, {"": 0}, {"a": -1}, {"a": 9}):
        with pytest.raises(cm.ModelError):
            cm.write_step(s, bodies, tmp_path / "m.step")


def test_usd_refuses_what_it_cannot_say(tmp_path, step):
    b, write = step
    s = cm.read(write("k", [b.Box(1, 1, 1)]))
    for k in ({"bodies": {"Looks": 0}}, {"bodies": {"a": 9}}, {"bodies": {"a": -1}}, *({"bodies": {"a": 0}, "density": {"a": d}} for d in (float("nan"), -5, 0, "5"))):
        with pytest.raises(cm.ModelError):
            cm.write_usd(s, k["bodies"], {}, str(tmp_path / "k.usda"), density=k.get("density"))


def test_two_names_do_not_get_one_face_of_a_thin_coat(step):
    b, write = step
    s = cm.read(write("coat", [b.Pos(500, 500, 2.5) * b.Box(1000, 1000, 5), b.Pos(500, 500, 5.004) * b.Box(1000, 1000, .008)]))
    mesh = grid([0, 500, 1000], [0, 500, 1000], [0, 5, 5.008], lambda i, j, k: k + 1)
    with pytest.raises(cm.ModelError, match="one mesh face"):
        cm.name_mesh_by_shape(mesh, s, "s.step", {}, {"top": at(s, "Z", 5.008), "joint": at(s, "Z", 5, 1, 0)})


def test_surfaces_without_a_border(step):
    _, write = step
    turned = lambda sh, **k: {"variables": {}, "features": [sketch("Front", sh), {"type": "revolve", "id": "r", "sketch": "s", "operation": "NEW", **k}]}
    torus, cone = turned({"kind": "circle", "center": [12, 0], "diameter": 6}, axis="Z"), turned({"kind": "polygon", "points": [[0, 0], [8, 0], [3, 10], [0, 10]]}, axis_edge=3)
    s = cm.read(write("torus", plan.build(torus)[0]))
    assert cm.shape_faces(s, cm.Recipe(plan, torus), {"feature": "r", "side": "side"}) == [0]
    s = cm.read(write("cone", plan.build(cone)[0]))
    with pytest.raises(cm.ModelError, match="no face"):  # the edge on the axis makes no face
        cm.shape_faces(s, cm.Recipe(plan, cone), {"feature": "r", "side": "side", "shape": 0, "edge": 3})


def test_rotor_turned_by_one_pole_and_edited(step):
    """eight equal magnets round a core: after a turn by one pole every magnet stands where its neighbour was"""
    b, write = step
    core = b.Cylinder(30, 10) - b.Cylinder(8, 20)
    magnet = lambda k: b.Rot(0, 0, 45 * k) * (b.Pos(33, 0, 0) * b.Box(4, 12, 10))
    old = cm.read(write("rotor", [core] + [magnet(k) for k in range(5)]))
    marks = [i for i in range(6) if i != old.body_at([.02, 0, 0])]
    turned = [core] + [magnet(k + 1) for k in range(5)]
    turned[2] = turned[2] - b.Rot(0, 0, 90) * b.Pos(33, 0, 0) * b.Cylinder(1, 30)
    r = cm.inherit_bodies(old, {f"m{i}": i for i in marks}, cm.read(write("rotor2", turned)))
    assert {q["status"] for q in r.values()} == {cm.ASK}
    drilled = [core] + [magnet(k) - b.Rot(0, 0, 45 * k) * b.Pos(33, 0, 0) * b.Cylinder(1, 30) if k == 2 else magnet(k) for k in range(5)]
    r = cm.inherit_bodies(old, {f"m{i}": i for i in marks}, cm.read(write("rotor3", drilled)))
    assert sorted(q["status"] for q in r.values()) == [cm.CHANGED] + [cm.KEPT] * 4


def test_empty_mesh_is_refused():
    with pytest.raises(cm.ModelError):
        pack([], "mm", [])


def test_rounding_beside_a_wall_is_no_part_of_it(step):
    _, write = step
    block = {"variables": {}, "features": [sketch("Top", {"kind": "rectangle", "center": [0, 0], "size": [20, 20]}), {"type": "extrude", "id": "e", "sketch": "s", "operation": "NEW", "depth": 8},
                                           {"type": "fillet", "id": "f", "of": "e", "radius": 2, "parallel_to": "Z"}]}
    drum = {"variables": {}, "features": [sketch("Top", {"kind": "circle", "center": [0, 0], "diameter": 20}), {"type": "extrude", "id": "e", "sketch": "s", "operation": "NEW", "depth": 8},
                                          {"type": "fillet", "id": "f", "of": "e", "radius": 2}]}
    for name, p, n, kind in (("rounded", block, 4, "plane"), ("drum", drum, 1, "cylinder")):
        s = cm.read(write(name, plan.build(p)[0]))
        hit = cm.shape_faces(s, cm.Recipe(plan, p), {"feature": "e", "side": "side"})
        assert len(hit) == n and {s.faces[i].kind for i in hit} == {kind}
        assert len(cm.shape_faces(s, cm.Recipe(plan, p), {"feature": "e", "side": "end"})) == 1


@pytest.mark.parametrize("angle", [60, 180])
def test_part_of_a_round_wall(step, angle):
    """a boss that covers part of a round wall's height, and only some of its turn"""
    _, write = step
    a = np.radians(angle / 2)
    x, y = float(10 * np.cos(a)), float(10 * np.sin(a))
    p = {"variables": {}, "features": [sketch("Top", {"kind": "circle", "center": [0, 0], "diameter": 20}), {"type": "extrude", "id": "low", "sketch": "s", "operation": "NEW", "depth": 5},
         {**sketch({"plane": "Top", "offset": 5}, {"kind": "path", "points": [[x, -y], [x, y]], "arcs": [{"edge": 0, "center": [0, 0]}]}), "id": "t"}, {"type": "extrude", "id": "high", "sketch": "t", "operation": "ADD", "depth": 5}]}
    s = cm.read(write(f"wall{angle}", plan.build(p)[0]))
    for f, k in (("low", {}), ("high", {"shape": 0, "edge": 0})):
        with pytest.raises(cm.ModelError, match="only part of CAD face"):
            cm.shape_faces(s, cm.Recipe(plan, p), {"feature": f, "side": "side", **k})


def test_empty_gmsh_model_is_refused():
    """An empty Gmsh-shaped model interface."""
    from types import SimpleNamespace as N
    nothing = np.zeros(0)
    gmsh = N(model=N(getEntities=lambda d: [], mesh=N(getNodes=lambda: (nothing.astype(np.uint64), nothing, nothing))))
    with pytest.raises(cm.ModelError, match="empty"):
        cm.from_gmsh(gmsh)


@pytest.mark.parametrize("damage", ["edited", "incomplete", "other_row"])
def test_overwrite_preserves_unverified_shape(saved, damage):
    folder, again = saved
    shape = folder / "x" / "s.txt"
    manifest = folder / "x" / "model.json"
    if damage == "edited":
        shape.write_text("edited by user", encoding="utf-8")
    else:
        record = json.loads(manifest.read_text(encoding="utf-8"))
        if damage == "incomplete":
            del record["shapes"][0]["unit"]
        else:
            record["shapes"].append({"file": "other.step"})
        manifest.write_text(json.dumps(record), encoding="utf-8")
    before = shape.read_bytes()
    with pytest.raises(cm.ModelError, match="s.txt.*(changed|not named)"):
        again()
    assert shape.read_bytes() == before



def test_overwrite_refuses_case_only_collision_with_unowned_file(saved):
    folder, _ = saved
    old = folder / "x"
    (old / "unowned.txt").write_text("keep", encoding="utf-8")
    mesh, record = model()
    with pytest.raises(cm.ModelError, match="unowned.txt.*not named"):
        cm.save(old, record, mesh, [(folder / "s.txt", "UNOWNED.TXT", "mm")], overwrite=True)
    assert (old / "unowned.txt").read_text(encoding="utf-8") == "keep"


def test_overwrite_keeps_folder_named_like_model_file(saved):
    folder, again = saved
    shape = folder / "x" / "s.txt"
    shape.unlink()
    shape.mkdir()
    note = shape / "note.txt"
    note.write_text("keep", encoding="utf-8")
    with pytest.raises(cm.ModelError, match="s.txt"):
        again()
    assert note.read_text(encoding="utf-8") == "keep"


def test_overwrite_does_not_recover_unrelated_lookalike(tmp_path):
    backup = tmp_path / "x.old-123456abcdef"
    backup.mkdir()
    payload = backup / "model.json"
    payload.write_text('{"unrelated": true}', encoding="utf-8")
    cm.save(tmp_path / "x", {}, overwrite=True)
    assert payload.read_text(encoding="utf-8") == '{"unrelated": true}'
    assert cm.load(tmp_path / "x")[0]["shapes"] == []


@pytest.mark.skipif(os.name != "nt", reason="Windows junction coverage")
def test_overwrite_refuses_nested_junction(saved):
    import _winapi

    folder, again = saved
    outside = folder / "outside"
    outside.mkdir()
    note = outside / "notes.txt"
    note.write_text("keep", encoding="utf-8")
    junction = folder / "x" / "nested" / "junction"
    junction.parent.mkdir()
    _winapi.CreateJunction(str(outside), str(junction))
    with pytest.raises(cm.ModelError, match="junction.*reparse point"):
        again()
    assert junction.is_dir()
    assert note.read_text(encoding="utf-8") == "keep"


def test_overwrite_preserves_an_unrecognized_model_json(tmp_path):
    folder = tmp_path / "x"
    folder.mkdir()
    payload = folder / "model.json"
    payload.write_text('{"unrelated": true}', encoding="utf-8")
    with pytest.raises(cm.ModelError, match="model.json.*not named"):
        cm.save(folder, {}, overwrite=True)
    assert payload.read_text(encoding="utf-8") == '{"unrelated": true}'


def test_overwrite_reuses_edited_shape(saved):
    folder, _ = saved
    target = folder / "x"
    shape = target / "s.txt"
    shape.write_bytes(b"edited by user")
    cm.save(target, {}, shapes=[(shape, shape.name, "mm")], overwrite=True)
    assert shape.read_bytes() == b"edited by user"
    assert cm.load(target)[0]["shapes"][0]["file"] == shape.name


def test_overwrite_reports_foreign_format(tmp_path):
    (tmp_path / "model.json").write_bytes(b'{"format": "another-format-v1"}')
    with pytest.raises(cm.ModelError, match="model.json.*another format.*another-format-v1"):
        cm.save(tmp_path, {}, overwrite=True)
