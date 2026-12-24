"""Air in the mesh, long names in STEP, a user's own files, overturned elements, mirrored parts."""
import pytest
import copy
import os
import stat

from radia_mcp import cad_mesh as cm
import radia_mcp.cad_mesh.cubit as cc
np = pytest.importorskip("numpy")
pytest.importorskip("scipy")
from radia_mcp.cad_mesh import elements as el
from radia_mcp.cad_mesh.meshes import pack
from radia_mcp.build123d import plan
from test_cad_mesh_core import HEX, PLAN, REGIONS, blocks, grid, model, sketch, step  # noqa: F401
from test_cad_mesh_persistence_and_selectors import Fake, L_mesh, L_part

rect = lambda c, s: {"kind": "rectangle", "center": c, "size": s}
circle = lambda c, d: {"kind": "circle", "center": c, "diameter": d}
ex = lambda i, s, op, depth=5: {"type": "extrude", "id": i, "sketch": s, "operation": op, "depth": depth}
sk = lambda i, plane, *shapes: {**sketch(plane, *shapes), "id": i}


# --- selecting by feature, with air in the mesh ---
def covered(extra=()):
    """low lies wholly under high; a pocket from below ends level with the end of low"""
    return {"variables": {}, "features": [sk("s", "Top", rect([0, 0], [20, 20])), ex("low", "s", "NEW"), sk("t", {"plane": "Top", "offset": 5}, rect([0, 0], [20, 20])), ex("high", "t", "ADD"),
                                          sk("u", "Top", rect([0, 0], [4, 4])), ex("pocket", "u", "REMOVE"), *extra]}


def covered_mesh(air, plug=False):
    g, z = [-10, -2, 2, 10], [0, 5, 10]
    if air:
        g, z = [-20, *g, 20], [-5, *z, 15]
    k0 = int(air)

    def region(i, j, k):
        i, j, k = i - k0, j - k0, k - k0
        if not (0 <= i < 3 and 0 <= j < 3 and 0 <= k < 2):
            return 1
        return 2 if (i, j, k) != (1, 1, 0) else 3 if plug else 1
    a = grid(g, g, z, region).arrays
    if not air:
        keep = a["hex8_region"] != 1
        used = {tuple(sorted(c[n])) for c in a["hex8"][keep] for _, n in el.face_nodes("hex8")}
        f = np.array([tuple(sorted(q)) in used for q in a["quad4"]])
        a = {**a, "hex8": a["hex8"][keep], "hex8_region": a["hex8_region"][keep], "quad4": a["quad4"][f]}
    return cm.Mesh({**a, "quad4_face": np.arange(1, len(a["quad4"]) + 1)}, "mm")


SELECTORS = [{"feature": "low", "side": "start"}, {"feature": "low", "side": "side"}, {"feature": "high", "side": "end"}, {"feature": "high", "side": "side"},
             {"feature": "pocket", "side": "end"}, {"feature": "pocket", "side": "side"}]


@pytest.mark.parametrize("air", [False, True])
@pytest.mark.parametrize("more", [{}, {"all": True}, {"region": "iron"}])
def test_the_other_side_alone_is_never_a_name(air, more):
    mesh, r = covered_mesh(air), cm.Recipe(plan, covered())
    with pytest.raises(cm.ModelError, match="faces the other way|no mesh face"):
        cm.name_mesh(mesh, r, {"iron": {"point": [-5, 0, 2]}}, {"f": {"feature": "low", "side": "end", **more}})


@pytest.mark.parametrize("find", SELECTORS)
@pytest.mark.parametrize("part,make", [(covered, covered_mesh), (L_part, lambda air: cm.Mesh({**L_mesh(air).arrays, "quad4_face": np.arange(1, len(L_mesh(air).arrays["quad4"]) + 1)}, "mm"))])
def test_air_does_not_change_what_a_feature_means(part, make, find):
    r, got = cm.Recipe(plan, part()), []
    for air in (False, True):
        for more in ({}, {"region": "iron"}, {"all": True}):
            mesh = make(air)
            at = mesh.face_measures()
            ids = cm.name_mesh(mesh, r, {"iron": {"point": [-5, 0, 2]}}, {"f": {**find, **more}})["faces"]["f"]["mesh"]
            got.append(sorted(tuple(np.round(at[i][1] * 1e3, 3)) for i in ids))
    assert got[0] and all(g == got[0] for g in got)


def test_a_plug_that_fills_the_pocket_does_not_take_its_name(step):
    b, write = step
    p = covered([ex("plug", "u", "NEW")])
    r, s = cm.Recipe(plan, p), cm.read(write("p", plan.build(p)[0]))
    for find in (lambda f, **k: cm.mesh_faces(covered_mesh(False, plug=True), r, {"feature": f, **k}), lambda f, **k: cm.mesh_faces(covered_mesh(True, plug=True), r, {"feature": f, **k}),
                 lambda f, **k: cm.shape_faces(s, r, {"feature": f, **k})):
        with pytest.raises(cm.ModelError, match="another body"):
            find("low", side="end")
        with pytest.raises(cm.ModelError, match="that this feature made"):
            find("low", side="end", all=True)
        assert len(find("pocket", side="end")) == len(find("plug", side="end")) == 1
        with pytest.raises(cm.ModelError, match="another body"):
            find("low", side="start")  # the plate and the plug
        assert len(find("low", side="start", all=True)) in (2, 9) and len(find("plug", side="start")) == 1


def test_round_walls_of_copies_in_air():
    """chords: the middle of a facet of a hole lies in the hole, that of a pin in the pin"""
    p = {"variables": {}, "features": [sk("s", "Top", rect([0, 0], [40, 20])), ex("plate", "s", "NEW"), sk("h", "Top", circle([-10, 0], 6)), ex("hole", "h", "REMOVE", "through"),
                                       {"type": "linear_pattern", "id": "p", "features": ["hole"], "direction": "X", "spacing": 20, "count": 2}]}
    r = cm.Recipe(plan, p)
    t = np.radians(np.arange(8) * 45)
    for x in (-10, 10):
        ring = np.c_[x + 3 * np.cos(t), 3 * np.sin(t)]
        P = np.array([[*q, z] for z in (0, 5) for q in ring])
        quads = np.array([[i, (i + 1) % 8, (i + 1) % 8 + 8, i + 8] for i in range(8)])
        X = P[quads]
        N = np.cross(X[:, 1] - X[:, 0], X[:, 3] - X[:, 0])
        N /= np.linalg.norm(N, axis=1)[:, None]
        s, copy_ = {"feature": "hole", "side": "side"}, int(x > 0)
        assert r.match_facets(s, X, N)[copy_].all()
        for sign in (1, -1):
            way = r.material_behind(s, X, sign * N)[copy_]
            assert (way == -sign).all()  # the plate is outside the ring
            assert (r.has_material(s, X, (N * sign) * -way[:, None])[copy_] == 1).all()


def test_all_needs_a_face_of_its_own_in_the_shape_too(step):
    b, write = step
    s, r = cm.read(write("c", plan.build(covered())[0])), cm.Recipe(plan, covered())
    for more in ({}, {"all": True}):
        with pytest.raises(cm.ModelError, match="no face is there"):
            cm.shape_faces(s, r, {"feature": "low", "side": "end", **more})


# --- the Cubit journal ---
@pytest.fixture
def journal(monkeypatch):
    monkeypatch.setattr(cc, "CubitBuilder", lambda *a: type("B", (), {"run": lambda self: [1, 2]})())
    monkeypatch.setattr(cc, "from_cubit", lambda c: cm.Mesh(blocks(), "mm"))
    return lambda size=2, **k: cm.cubit_journal(Fake(), plan, PLAN, {"low": REGIONS["low"]}, {"top": {"feature": "high", "side": "end"}}, size, **k)[0]


def test_journal_with_air(journal):
    text = journal(air=(["brick x 100 y 90 z 80"], (1, 2.5, np.int64(3))), sizes={"top": 0.5})
    assert "brick x 100 y 90 z 80\nmove volume 2 location 1 2.5 3\nsubtract volume 1 2 from volume 2 keep_tool\nimprint all\n" in text
    assert "surface 21 size 0.5" in text and text.count('name "low"') == 1


def test_journal_takes_numpy_numbers(journal):
    assert journal(size=np.int64(2), sizes={"top": np.float32(.5)}, trial=np.float64(4)) == journal(size=2, sizes={"top": .5})
    for bad in (np.float64("nan"), np.int64(0), np.bool_(True)):
        with pytest.raises(cm.ModelError):
            journal(size=bad)


# --- STEP ---
LONG = ["鉄" * n for n in range(1, 70)] + ["a" * n for n in range(1, 90)] + ["ステータコア_上側ティース", "固定子鉄心 U相コイル 上側 1番", "coil α1 β2 γ3 δ4 ε5 ζ6 η7", "𠮷野" * 9, "50% Co (a/b)" * 8, "x" * 300]


def test_long_names_in_step(tmp_path, step):
    b, write = step
    s = cm.read(write("m", [b.Pos(3 * i, 0, 0) * b.Box(1, 1, 1) for i in range(len(LONG))]))
    path = cm.write_step(s, {n: s.body_at([3e-3 * i, 0, 0]) for i, n in enumerate(LONG)}, tmp_path / "鉄心.step", "回転子鉄心と固定子鉄心の全体の模型です")
    assert path.read_bytes().isascii() and os.listdir(tmp_path).count("鉄心.step") == 1 and not [n for n in os.listdir(tmp_path) if ".new-" in n]
    back = b.import_step(str(path))
    assert {q.label: round(q.center().X / 3) for q in back.children} == {n.replace("/", "_"): i for i, n in enumerate(LONG)}


def test_step_that_reads_back_otherwise_is_not_left(tmp_path, step, monkeypatch):
    b, write = step
    s = cm.read(write("m", [b.Box(1, 1, 1)]))
    monkeypatch.setattr("radia_mcp.cad_mesh.step_out._coded", lambda n: "other")
    (tmp_path / "out.step").write_text("before", encoding="utf-8")
    with pytest.raises(cm.ModelError, match="did not take the names"):
        cm.write_step(s, {"a": 0}, tmp_path / "out.step")
    assert (tmp_path / "out.step").read_text(encoding="utf-8") == "before"


# --- saving over a user's own files ---
@pytest.fixture
def saved(tmp_path):
    (tmp_path / "s.txt").write_text("one", encoding="utf-8")
    mesh, m = model()
    save = lambda name="s.txt", mesh=mesh, m=m, over=True: cm.save(tmp_path / "x", copy.deepcopy(m), mesh, [(str(tmp_path / "s.txt"), name, "mm")], overwrite=over)
    save()
    return tmp_path, save, m


def beside(folder):
    return sorted(p.name for p in folder.iterdir() if ".old-" in p.name or ".new-" in p.name)


@pytest.mark.parametrize("name", ["notes.txt", "Notes.TXT"])
def test_a_shape_does_not_replace_a_users_file(saved, name):
    folder, save, _ = saved
    (folder / "x" / "notes.txt").write_text("mine", encoding="utf-8")
    if name != "notes.txt" and not (folder / "x" / name).exists():
        pytest.skip("this system tells the two names apart")
    with pytest.raises(cm.ModelError, match="notes.txt.*not part of the model"):
        save(name)
    assert (folder / "x" / "notes.txt").read_text(encoding="utf-8") == "mine" and cm.load(folder / "x") and not beside(folder)


def test_a_folder_of_that_name_is_kept_too(saved):
    folder, save, _ = saved
    (folder / "x" / "a.step").mkdir()
    (folder / "x" / "a.step" / "in").write_text("mine", encoding="utf-8")
    with pytest.raises(cm.ModelError, match="not part of the model"):
        save("a.step")
    assert (folder / "x" / "a.step" / "in").exists()


def test_a_mesh_that_no_model_owns(tmp_path):
    mesh, m = model()
    (tmp_path / "x").mkdir()
    (tmp_path / "x" / "mesh.npz").write_text("mine", encoding="utf-8")
    with pytest.raises(cm.ModelError, match="mesh.npz.*not part of the model"):
        cm.save(tmp_path / "x", m, mesh)
    cm.save(tmp_path / "x", {"recipe": m["recipe"]}, None)
    assert (tmp_path / "x" / "mesh.npz").read_text(encoding="utf-8") == "mine" and cm.load(tmp_path / "x")[1] is None


def test_files_of_the_old_model_go_with_it(saved):
    folder, save, m = saved
    cm.save(folder / "x", {**m, "mesh": None, "regions": {}, "faces": {}, "periodic": []}, None, overwrite=True)
    assert sorted(os.listdir(folder / "x")) == ["model.json"]


def test_read_only_files_leave_nothing_behind(saved):
    folder, save, _ = saved
    (folder / "x" / "sub").mkdir()
    for f in ("sub/obj", "s.txt", "model.json"):
        if not (folder / "x" / f).exists():
            (folder / "x" / f).write_text("mine", encoding="utf-8")
        os.chmod(folder / "x" / f, stat.S_IREAD)
    save()
    assert not beside(folder) and (folder / "x" / "sub" / "obj").read_text(encoding="utf-8") == "mine" and not os.access(folder / "x" / "sub" / "obj", os.W_OK)
    os.chmod(folder / "x" / "sub" / "obj", stat.S_IWRITE)


def test_a_saving_that_was_cut_off_is_not_forgotten(saved):
    folder, save, _ = saved
    (folder / "x" / "notes.txt").write_text("mine", encoding="utf-8")
    os.replace(folder / "x", folder / "x.old-0123456789ab")
    with pytest.raises(cm.ModelError, match="x.old-0123456789ab"):
        save(over=False)
    assert beside(folder) == ["x.old-0123456789ab"]
    with pytest.raises(cm.ModelError, match="x.old-0123456789ab"):
        cm.load(folder / "x")
    save(over=True)  # takes the old folder back first, and what lay in it
    assert (folder / "x" / "notes.txt").read_text(encoding="utf-8") == "mine" and not beside(folder)


# --- overturned second-order elements ---
def second_order(kind):
    shape, corners, _ = el.TYPES[kind]
    X = {"tet": [[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]], "prism": [[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1], [1, 0, 1], [0, 1, 1]], "hex": HEX,
         "pyramid": [[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0], [.5, .5, 1]]}[shape]
    X = np.array(X, float)
    return np.vstack([X, [(X[a] + X[b]) / 2 for a, b in el.edges(kind)]])


@pytest.mark.parametrize("kind", ["tet10", "prism15", "hex20"])
def test_overturned_elements_are_counted(kind, tmp_path):
    X = second_order(kind)
    corners, n = el.TYPES[kind][1:]
    good = el.least_jacobian(kind, X[None])[0]
    assert good > 0
    turn = np.linalg.qr(np.random.default_rng(1).normal(size=(3, 3)))[0]
    turn *= np.linalg.det(turn)
    assert el.least_jacobian(kind, X[None] @ turn.T * 2)[0] == pytest.approx(8 * good)
    bad = X.copy()
    k = corners + el.edges(kind).index((0, 1))
    bad[k] = X[0] + .15 * (X[1] - X[0])  # a middle node nearer than a quarter turns the corner over
    P = np.vstack([X, bad + [3, 0, 0], X + [6, 0, 0]])
    mesh = pack(P, "mm", [(kind, np.arange(3 * n).reshape(3, n), [1, 1, 1], el.edges(kind))])
    assert mesh.overturned() == {kind: (1, 1)}
    cm.save(tmp_path / "x", {"regions": {"a": {"origin": "person", "mesh": [1]}}}, mesh)
    assert any("1 of 3" in q and "overturned" in q and "first: 1" in q for q in cm.check(tmp_path / "x", plan).notes)


def test_good_meshes_have_no_such_note():
    assert cm.Mesh(blocks(), "mm").overturned() == {}
    X = second_order("pyramid13")
    assert pack(X, "mm", [("pyramid13", [range(13)], [1], el.edges("pyramid13"))]).overturned() == {}


# --- mirrored parts ---
def test_a_mirrored_part_is_asked_about(step):
    b, write = step
    L = b.Box(20, 10, 5) + b.Pos(-7.5, -2.5, 5) * b.Box(5, 5, 5)
    old = cm.read(write("l", [L]))
    x = {round(f.native.center().X, 3): f.number for f in old.faces if f.kind == "plane" and abs(f.native.normal_at().X) > .9}
    for about in (b.Plane.YZ, b.Plane.XZ, b.Plane.XY):
        got, _ = cm.inherit(old, {"left": [x[-10]], "right": [x[10]]}, cm.read(write("m", [b.mirror(L, about=about)])))
        assert {r["status"] for r in got.values()} == {"ask"} and all("mirrored" in r["why"] for r in got.values())
    got, _ = cm.inherit(old, {"left": [x[-10]]}, cm.read(write("n", [b.Rot(0, 0, 90) * L])))
    assert "turned by 90" in got["left"]["why"]


def test_a_symmetric_part_mirrored_is_the_same_part(step):
    b, write = step
    old = cm.read(write("l", [b.Box(20, 10, 5)]))
    got, _ = cm.inherit(old, {"left": [0]}, cm.read(write("m", [b.mirror(b.Box(20, 10, 5), about=b.Plane.YZ)])))
    assert got["left"]["status"] == "kept"


# --- names ---
@pytest.mark.parametrize("name", ["コイル\u30001", "x\u00a0y"])
def test_other_spaces_are_named_as_the_reason(tmp_path, name):
    mesh, m = model()
    m["faces"][name] = m["faces"].pop("top")
    with pytest.raises(cm.ModelError, match="ordinary space"):
        cm.save(tmp_path / "x", m, mesh)


def test_netgen_names_are_checked():
    with pytest.raises(cm.ModelError, match="usable name"):
        cm.name_netgen(None, {"regions": {'a"b': {"mesh": [1]}}, "faces": {}})


def test_usd_names_and_densities(tmp_path, step):
    b, write = step
    pxr = pytest.importorskip("pxr")
    from pxr import Sdf, Usd
    s = cm.read(write("k", [b.Box(1, 1, 1)]))
    for n in ("鉄心", "Kühlung", "_a1", "コイル１", "𠮷野", "1a", "a b", "a-b", "φ10", "Ω", "・a", "上ヶ丘ー１"):
        if Sdf.Path.IsValidIdentifier(n):
            path = cm.write_usd(s, {n: 0}, {}, str(tmp_path / "k.usda"), density={n: np.int64(7800)})
            assert Usd.Stage.Open(path).GetPrimAtPath(f"/World/{n}/{n}")
        else:
            with pytest.raises(cm.ModelError, match="USD"):
                cm.write_usd(s, {n: 0}, {}, str(tmp_path / "k.usda"))


def test_step_rejects_colliding_reader_names(tmp_path):
    with pytest.raises(cm.ModelError, match="collide"):
        cm.write_step(None, {"a/b": 0, "a_b": 1}, tmp_path / "out.step")
    assert not list(tmp_path.iterdir())


@pytest.mark.skipif(os.path.normcase("A") != "a", reason="requires case-normalizing paths")
def test_interrupted_save_recovers_case_variant(tmp_path):
    """Guards: Save recognizes a backup of the same destination under normcase."""
    folder = tmp_path / "Recover"
    cm.save(folder, {})
    (folder / "notes.txt").write_bytes(b"keep")
    folder.rename(tmp_path / "Recover.old-0123456789ab")
    cm.save(tmp_path / "recover", {}, overwrite=True)
    assert (folder / "notes.txt").read_bytes() == b"keep"


@pytest.mark.parametrize("existing", [True, False])
def test_save_restores_old_folder_when_a_file_changes(tmp_path, monkeypatch, existing):
    """Guards: Save detects late additions and edits before replacing a model."""
    from importlib import import_module
    model_module = import_module("radia_mcp.cad_mesh.model")
    folder = tmp_path / "model"
    cm.save(folder, {})
    note = folder / "notes.txt"
    if existing:
        note.write_bytes(b"old")
    rename = model_module._rename

    def add_note(source, destination):
        if os.fspath(source) == str(folder):
            note.write_bytes(b"new")
        return rename(source, destination)

    monkeypatch.setattr(model_module, "_rename", add_note)
    with pytest.raises(cm.ModelError, match="notes.txt"):
        cm.save(folder, {}, overwrite=True)
    assert note.read_bytes() == b"new"
    assert list(tmp_path.iterdir()) == [folder]


def test_step_root_label_can_match_a_body(tmp_path, step):
    """Guards: STEP names are unique among siblings."""
    b, write = step
    shape = cm.read(write("two", [b.Box(1, 2, 3), b.Pos(5, 0, 0) * b.Box(2, 3, 4)]))
    path = cm.write_step(shape, {"model": shape.body_at([0, 0, 0]),
                                 "other": shape.body_at([0.005, 0, 0])}, tmp_path / "out.step")
    back = b.import_step(str(path))
    assert back.label == "model"
    assert {body.label: round(body.volume) for body in back.children} == {"model": 6, "other": 24}
