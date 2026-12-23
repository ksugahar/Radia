"""Faces must not drop out of a name without a word, and a user's own backup is not ours to touch."""
import pytest
import os

from radia_mcp import cad_mesh as cm
np = pytest.importorskip("numpy")
pytest.importorskip("scipy")
from radia_mcp.cad_mesh import elements as el
from radia_mcp.build123d import plan
from test_cad_mesh_core import grid, model, sketch, step  # noqa: F401
from test_cad_mesh_regions_and_exports import beside, saved  # noqa: F401


def circle(x, d):
    return {"kind": "circle", "center": [x, 0], "diameter": d}


def block(i, s, depth, op="NEW"):
    return {"type": "extrude", "id": i, "sketch": s, "operation": op, "depth": depth}


def on(i, z, *shapes):
    return {**sketch({"plane": "Top", "offset": z} if z else "Top", *shapes), "id": i}


# one feature makes a disc and a square; the disc loses all but a rim of 0.2 mm
RIM = {"variables": {}, "features": [on("s", 0, circle(-10, 8), {"kind": "rectangle", "center": [10, 0], "size": [8, 8]}), block("t", "s", 5),
                                     on("g", 0, circle(-10, 7.6)), block("bore", "g", "through", "REMOVE")]}


def rim_mesh(n, air=True):
    """the ends and walls of both bodies; air all round them, with only the faces that matter"""
    P, cells, reg, quads, ids, sides = [], [], [], [], [], []

    def hexa(corners, region, faces):
        k = len(P)
        P.extend(corners)
        cells.append(np.arange(k, k + 8)); reg.append(region)
        for (_, q), f in zip(el.face_nodes("hex8"), faces):
            if f:
                quads.append(cells[-1][q]); ids.append(f); sides.append((region, 3 if air else 0))
    a = np.arange(n + 1) * 2 * np.pi / n
    ring = lambda r, t, z: (-10 + r * np.cos(t), r * np.sin(t), z)
    for t, u in zip(a, a[1:]):
        hexa([ring(r, w, z) for z in (0, 5) for r, w in ((3.8, t), (4, t), (4, u), (3.8, u))], 1, (1, 2, 0, 3, 0, 4))
    hexa([(x, y, z) for z in (0, 5) for x, y in ((6, -4), (14, -4), (14, 4), (6, 4))], 2, (5, 6, 7, 8, 9, 10))
    if air:  # far away: only its number is needed
        hexa([(x, y, z) for z in (50, 60) for x, y in ((0, 0), (9, 0), (9, 9), (0, 9))], 3, (0,) * 6)
    mesh = cm.Mesh({"points": np.array(P, float), "hex8": np.array(cells), "hex8_region": np.array(reg), "quad4": np.array(quads), "quad4_face": np.array(ids)}, "mm")
    for kind in mesh.sides:
        mesh.sides[kind] = np.array(sides)
    return mesh


REGIONS = {"rim": {"point": [-6.1, 0.0, 2]}, "bar": {"point": [10, 0, 2]}}


@pytest.mark.parametrize("n", [8, 12])
def test_a_thin_rim_is_not_left_out_in_silence(n):
    r, mesh = cm.Recipe(plan, RIM), rim_mesh(n)
    with pytest.raises(cm.ModelError, match="region"):
        cm.mesh_faces(mesh, r, {"feature": "t", "side": "end", "all": True})
    assert cm.mesh_faces(mesh, r, {"feature": "t", "side": "end", "region": "rim", "_region": [1]}) == [2]
    assert cm.mesh_faces(mesh, r, {"feature": "t", "side": "end", "region": "bar", "_region": [2]}) == [6]


def test_a_finer_mesh_needs_no_region():
    assert cm.mesh_faces(rim_mesh(40), cm.Recipe(plan, RIM), {"feature": "t", "side": "end", "all": True}) == [2, 6]


@pytest.mark.parametrize("n", [8, 12, 40])
def test_a_name_is_laid_beside_the_shape(tmp_path, step, n):
    b, write = step
    file, mesh = write(f"rim{n}", plan.build(RIM)[0]), rim_mesh(n, air=False)
    find = {"feature": "t", "side": "end", "all": True}
    m = {"recipe": {"plan": RIM}, "regions": {}, "faces": {"ends": {"origin": "person", "find": {"by": "recipe", **find}, "mesh": [2, 6]}}}
    m["faces"]["walls"] = {"origin": "person", "find": {"by": "recipe", "feature": "t", "side": "side", "all": True}, "mesh": [3, 7, 8, 9, 10]}
    cm.save(tmp_path / "x", m, mesh, [(file, "a.step", "mm")])
    rep = cm.check(tmp_path / "x", plan, curved=0.1)
    assert rep.ok, str(rep)
    m["faces"]["ends"]["mesh"] = [6]
    cm.save(tmp_path / "x", m, mesh, [(file, "a.step", "mm")], overwrite=True)
    rep = cm.check(tmp_path / "x", plan, curved=0.1)
    assert any("CAD face" in p.text and "[2]" in p.text for p in rep.problems), str(rep)


def test_a_cad_face_without_any_mesh_face_is_seen(tmp_path, step):
    """the mesh lacks the rim altogether: names and mesh agree with each other, not with the shape"""
    b, write = step
    mesh = rim_mesh(12, air=False)
    keep = ~np.isin(mesh.arrays["quad4_face"], [2])
    mesh = cm.Mesh({**mesh.arrays, "quad4": mesh.arrays["quad4"][keep], "quad4_face": mesh.arrays["quad4_face"][keep]}, "mm")
    m = {"recipe": {"plan": RIM}, "faces": {"ends": {"origin": "person", "find": {"by": "recipe", "feature": "t", "side": "end", "all": True}, "mesh": [6]}}}
    cm.save(tmp_path / "x", m, mesh, [(write("gone", plan.build(RIM)[0]), "a.step", "mm")])
    rep = cm.check(tmp_path / "x", plan)
    assert any("CAD face" in p.text and "no mesh face" in p.text for p in rep.problems), str(rep)


# --- a pin that a later flange joins to its plate ---
FLANGED = {"variables": {}, "features": [on("s", 0, {"kind": "rectangle", "center": [0, 0], "size": [20, 20]}), block("e", "s", 5),
                                         on("h", 0, {"kind": "rectangle", "center": [0, 0], "size": [6, 6]}), block("c", "h", "through", "REMOVE"), block("pin", "h", 5),
                                         on("f", 5, {"kind": "rectangle", "center": [0, 0], "size": [10, 10]}), block("fl", "f", 2, "ADD")]}


def flanged():
    x = [-10, -5, -3, 3, 5, 10]
    flange = lambda i, j: 1 <= i <= 3 and 1 <= j <= 3
    return grid(x, x, [0, 5, 7, 20], lambda i, j, k: 2 if k == 0 or k == 1 and flange(i, j) else 1)  # 1 is air


@pytest.mark.parametrize("more", [{}, {"all": True}])
def test_a_later_flange_makes_one_body(step, more):
    b, write = step
    bodies = plan.build(FLANGED)[0]
    assert len(bodies) == 1
    find, r, s = {"feature": "e", "side": "start", **more}, cm.Recipe(plan, FLANGED), cm.read(write("flanged", bodies))
    low = [f.number for f in s.faces if abs(f.samples()[0][:, 2]).max() < 1e-9]
    assert cm.shape_faces(s, r, find) == low
    mesh = flanged()
    hit = cm.mesh_faces(mesh, r, find)
    assert sum(mesh.face_measures()[i][0] for i in hit) == pytest.approx(4e-4)


def test_a_loose_pin_is_still_another_body():
    p = {"variables": {}, "features": FLANGED["features"][:5]}
    x = [-10, -3, 3, 10]
    mesh = grid(x, x, [0, 5], lambda i, j, k: 2 if i == j == 1 else 1)
    with pytest.raises(cm.ModelError, match="another body"):
        cm.mesh_faces(mesh, cm.Recipe(plan, p), {"feature": "e", "side": "start"})


# --- saving ---
@pytest.mark.parametrize("name", ["x.old-2025", "x.old-pics", "x.old-0123456789AB", "x.old-0123456789abc"])
def test_a_users_backup_is_left_alone(saved, name):
    folder, save, _ = saved
    os.replace(folder / "x", folder / name)
    (folder / name / "notes.txt").write_text("mine", encoding="utf-8")
    before = sorted(os.listdir(folder / name))
    save(over=False)
    save(over=True)
    assert sorted(os.listdir(folder / name)) == before and cm.load(folder / name) and "notes.txt" not in os.listdir(folder / "x")


def test_what_is_no_model_is_not_taken_back(saved):
    folder, save, _ = saved
    os.replace(folder / "x", folder / "x.old-0123456789ab")
    os.remove(folder / "x.old-0123456789ab" / "model.json")
    (folder / "x.old-ba9876543210").write_text("mine", encoding="utf-8")
    save()
    assert beside(folder) == ["x.old-0123456789ab", "x.old-ba9876543210"] and (folder / "x.old-ba9876543210").read_text(encoding="utf-8") == "mine"


def test_a_damaged_model_is_called_so(saved):
    folder, save, _ = saved
    (folder / "x" / "model.json").write_text("{", encoding="utf-8")
    with pytest.raises(cm.ModelError, match="model.json.*damaged"):
        save()
    assert (folder / "x" / "model.json").read_text(encoding="utf-8") == "{"


def test_step_to_a_place_that_cannot_be_written(tmp_path, step):
    b, write = step
    s = cm.read(write("plain", [b.Box(1, 1, 1)]))
    with pytest.raises(cm.ModelError, match="no such folder"):
        cm.write_step(s, {"p": 0}, tmp_path / "none" / "a.step")
    (tmp_path / "b.step").mkdir()
    with pytest.raises(cm.ModelError, match="b.step"):
        cm.write_step(s, {"p": 0}, tmp_path / "b.step")
    assert sorted(os.listdir(tmp_path)) == ["b.step"]
