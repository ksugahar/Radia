"""Named coils: path, section, turns and current, against exact numbers, a body and Radia."""
import pytest
import copy
import json
from math import pi

from radia_mcp import cad_mesh as cm
np = pytest.importorskip("numpy")
pytest.importorskip("scipy")
from radia_mcp.cad_mesh._coils import Coil
from radia_mcp.build123d import plan

A, B, R = 25, 31.25, 22.5  # half straight lengths and corner radius, mm


def track(**kw):
    a, b, r = A, B, R
    row = {"origin": "person", "turns": 10, "current_A": 200, "up": [0, 0, 1], "width_mm": 35, "height_mm": 105, "start_mm": [-a, -b - r, 0], "path": [
        {"to_mm": [a, -b - r, 0]}, {"center_mm": [a, -b, 0], "angle_deg": 90}, {"to_mm": [a + r, b, 0]}, {"center_mm": [a, b, 0], "angle_deg": 90},
        {"to_mm": [-a, b + r, 0]}, {"center_mm": [-a, b, 0], "angle_deg": 90}, {"to_mm": [-a - r, -b, 0]}, {"center_mm": [-a, -b, 0], "angle_deg": 90}]}
    return {**row, **kw}


def ring(angles=(360,), up=(0, 0, 1), start=(20, 0, 0), center=(0, 0, 0), **kw):
    return {"origin": "person", "turns": 1, "current_A": 100, "up": list(up), "width_mm": 4, "height_mm": 6, "start_mm": list(start), "path": [{"center_mm": list(center), "angle_deg": q} for q in angles], **kw}


def test_volume_and_ampere_turns():
    c = Coil("c", track())
    assert c.volume_m3 == pytest.approx((4 * (A + B) + 2 * pi * R) * 35 * 105 * 1e-9, rel=1e-13) and c.ampere_turns == 2000
    assert Coil("r", ring()).volume_m3 == pytest.approx(2 * pi * 20 * 24e-9, rel=1e-13)


@pytest.mark.parametrize("angles", [(360,), (-360,), (180, 180), (-90, -200, -70), (300, 60)])
def test_inside_and_outside_of_a_ring(angles):
    c = Coil("r", ring(angles))
    f = np.linspace(0, 2 * pi, 37)
    at = lambda r, z: np.c_[r * np.cos(f), r * np.sin(f), 0 * f + z] * 1e-3
    assert np.allclose(c.beyond(at(22, 3)), 0, atol=1e-12) and (c.beyond(at(20, 0)) <= 1e-12).all()  # zero on the joints inside
    assert np.allclose(c.beyond(at(23, 0)), 1e-3, atol=1e-12) and np.allclose(c.beyond(at(20, 5)), 2e-3, atol=1e-12)


@pytest.mark.parametrize("change, text", [
    (lambda r: r["path"].pop(), "from its start"), (lambda r: r.update(turns=-1), "sign belongs"), (lambda r: r.update(width_mm=46), "centre of the arc"),
    (lambda r: r["path"][0].update(to_mm=[A, -B - R, 1]), "leaves the plane"), (lambda r: r.update(up=[0, 0, 2]), "unit vector"), (lambda r: r.update(current_A=float("nan")), "finite"),
    (lambda r: r.update(height_mm="#h"), "needs a recipe"), (lambda r: r.update(path=[{"to_mm": [A, -B - R, 0]}, {"to_mm": [A, B, 0]}, {"to_mm": [-A, -B - R, 0]}]), "kink")])
def test_wrong_coils_are_refused(change, text):
    row = copy.deepcopy(track())
    change(row)
    with pytest.raises(cm.ModelError, match=text):
        Coil("c", row)


def test_coil_is_compared_with_its_body(tmp_path):
    b = pytest.importorskip("build123d")
    solid = lambda w, h: b.extrude(b.make_face(b.offset(b.Rectangle(2 * A, 2 * B), R + w / 2).edges()) - b.make_face(b.offset(b.Rectangle(2 * A, 2 * B), R - w / 2).edges()), h / 2, both=True)
    b.export_step(solid(35, 105), str(tmp_path / "c.step"))
    base = {"regions": {"winding": {"origin": "person", "find": {"by": "shape", "shape": "c.step", "bodies": [0]}}}, "faces": {}}
    ok = lambda k, row: cm.check(str(cm.save(tmp_path / k, {**base, "coils": {"c": row}}, shapes=[(tmp_path / "c.step", "c.step", "mm")]) and tmp_path / k), plan)
    r = ok("good", track(region="winding"))
    assert r.ok and not r.notes, str(r)
    assert "not compared" in str(ok("loose", track()))
    swapped = track(region="winding", width_mm=30, height_mm=122.5)  # the same volume
    assert "beyond" in str(ok("swapped", swapped))
    assert "volume" in str(ok("big", track(region="winding", height_mm=106)))
    with pytest.raises(cm.ModelError, match="unknown region"):
        ok("nobody", track(region="iron"))


def test_field_of_a_coil_in_radia():
    radia = pytest.importorskip("radia")
    field = lambda row, P: np.array(radia.Field(radia.Compound(Coil("c", row).to_radia()), "b", P))
    # thin ring: B = mu0 I / 2R, right-handed about up, and the same ring built from other pieces or turned in space
    thin = dict(width_mm=0.02, height_mm=0.02)
    B0 = 4e-7 * pi * 100 / (2 * 0.02)
    assert field(ring(**thin), [[0, 0, 0]])[0] == pytest.approx([0, 0, B0], rel=1e-5, abs=B0 * 1e-6)
    assert field(ring((-180, -180), **thin), [[0, 0, 0]])[0] == pytest.approx([0, 0, -B0], rel=1e-5, abs=B0 * 1e-6)
    assert field(ring((120, 240), up=(1, 0, 0), start=(5, 20, 0), center=(5, 0, 0), **thin), [[5e-3, 0, 0]])[0] == pytest.approx([B0, 0, 0], rel=1e-5, abs=B0 * 1e-6)


def bean(sign):
    """a loop with left and right turns, in a tilted plane; sign mirrors the way it runs"""
    s, r = np.sqrt(0.5), 20
    ex, ey, up = np.array([1, 0, 0]), np.array([0, s, s]), np.array([0, -s, s])
    at = lambda x, y: [float(v) for v in x * ex + y * ey]
    row = {"origin": "person", "turns": 3, "current_A": 50, "up": up.tolist(), "width_mm": 0.02, "height_mm": 0.02, "start_mm": at(3 * r, 0),
           "path": [{"center_mm": at(2 * r, 0), "angle_deg": 180}, {"center_mm": at(0, 0), "angle_deg": -180}, {"center_mm": at(-2 * r, 0), "angle_deg": 180}, {"center_mm": at(0, 0), "angle_deg": 180}]}
    return {**row, "up": (-up).tolist(), "path": [{**q, "angle_deg": -q["angle_deg"]} for q in row["path"]]} if sign < 0 else row


def filament(c, P, n=4000):
    """independent value: straight bits of the centre line, Biot-Savart"""
    B = np.zeros((len(P), 3))
    for q in c.pieces:
        if "center" in q:
            a = np.linspace(0, q["angle"], n + 1)[:, None]
            r = q["p"] - q["center"]
            X = q["center"] + r * np.cos(a) + np.cross(c.up, r) * np.sin(a)
        else:
            X = q["p"] + np.linspace(0, 1, n + 1)[:, None] * (q["q"] - q["p"])
        d, m = np.diff(X, axis=0), (X[1:] + X[:-1]) / 2
        for k, p in enumerate(P):
            s = p - m
            B[k] += 1e-7 * c.ampere_turns * (np.cross(d, s) / np.linalg.norm(s, axis=1)[:, None] ** 3).sum(0)
    return B


# a straight block of Radia loses digits when it is thinner, and a thicker one is no filament any more
@pytest.mark.parametrize("row", [bean(1), bean(-1), track(width_mm=0.2, height_mm=0.2), ring((-180, -180), width_mm=0.02, height_mm=0.02)])
def test_left_and_right_turns_against_biot_savart(row):
    radia = pytest.importorskip("radia")
    P = np.array([[0.003, 0.002, 0.001], [0.03, -0.01, 0.02], [-0.05, 0.04, -0.03]])
    c = Coil("c", row)
    want = filament(c, P)
    assert np.abs(np.array(radia.Field(radia.Compound(c.to_radia()), "b", P)) - want).max() < 1e-5 * np.abs(want).max()


def test_turns_and_current_for_modelir():
    from radia_mcp.modelir import Source

    c = Coil("c", track(region="winding"))
    s = Source(**c.to_modelir())
    assert (s.kind, s.domain, s.n_turns, s.current) == ("coil", "winding", 10, 200)
    assert c.to_modelir({"n_turns": 10, "current": None, "phase_rad": 0.5}) == {**c.to_modelir(), "phase_rad": 0.5}
    for other in ({"current": -200}, {"n_turns": 1}, {"domain": "iron"}):
        with pytest.raises(cm.ModelError, match="in ModelIR"):
            c.to_modelir(other)
    with pytest.raises(cm.ModelError, match="needs the region"):
        Coil("c", track()).to_modelir()


# --- Invalid winding inputs ---
def swept(row, w, h, n=60, drop=0, dz=0.0):
    """hexahedra of a w x h section along the coil's path; drop: last slices left out"""
    from radia_mcp.cad_mesh import elements as el
    from radia_mcp.cad_mesh.meshes import pack

    c = Coil("c", row)
    X, N = [], []
    for q in c.pieces:
        for s in np.linspace(0, 1, (n if "center" in q else 6) + 1)[:-1]:
            if "center" in q:
                r, a = q["p"] - q["center"], s * q["angle"]
                X.append(q["center"] + r * np.cos(a) + np.cross(c.up, r) * np.sin(a))
                t = q["t"] * np.cos(a) + np.cross(c.up, q["t"]) * np.sin(a)
            else:
                X.append(q["p"] + s * (q["q"] - q["p"]))
                t = q["t"]
            N.append(np.cross(c.up, t))
    X, N, m = np.array(X) * 1e3, np.array(N), len(X)
    P = np.vstack([X + N * i * w / 2 + c.up * (dz + k * h / 2) for i, k in ((-1, -1), (1, -1), (1, 1), (-1, 1))])
    i = np.arange(m - drop)
    j = (i + 1) % m
    return pack(P, "mm", [("hex8", np.c_[i, i + m, i + 2 * m, i + 3 * m, j, j + m, j + 2 * m, j + 3 * m], np.ones(len(i), int), el.edges("hex8"))])


def report(folder, row, mesh, **kw):
    cm.save(folder, {"regions": {"w": {"origin": "person", "mesh": [1]}}, "faces": {}, "coils": {"c": {**row, "region": "w"}}}, mesh)
    return cm.check(str(folder), plan, **kw)


@pytest.mark.parametrize("w, h, kw", [(35, 102.1, {}), (35, 102.1, {"dz": 1.4}), (34.1, 105, {}), (35, 105, {"drop": 2}), (35, 105, {"dz": 0.1}), (35, 106, {})])
def test_mesh_of_another_section_is_refused(tmp_path, w, h, kw):
    assert not report(tmp_path / "x", track(), swept(track(), w, h, **kw)).ok


@pytest.mark.parametrize("row, w, h, n", [(track(), 35, 105, 60), (track(), 35, 105, 12), (ring(), 4, 6, 24), (ring((-360,)), 4, 6, 24)])
def test_mesh_with_flat_sides_is_accepted(tmp_path, row, w, h, n):
    r = report(tmp_path / "x", row, swept(row, w, h, n))
    assert r.ok, str(r)


def step_report(tmp_path, solids, row, bodies, find=None):
    b = pytest.importorskip("build123d")
    b.export_step(b.Compound(children=solids), str(tmp_path / "s.step"))
    find = find or {"find": {"by": "shape", "shape": "s.step", "bodies": bodies}}
    cm.save(tmp_path / "x", {"regions": {"w": {"origin": "person", **find}}, "faces": {}, "coils": {"c": {**row, "region": "w"}}}, shapes=[(tmp_path / "s.step", "s.step", "mm")])
    return cm.check(str(tmp_path / "x"), plan)


def test_the_same_half_twice_is_not_the_whole(tmp_path):
    b = pytest.importorskip("build123d")
    tube = b.Cylinder(22, 6) - b.Cylinder(18, 6)
    half = lambda x: tube & (b.Pos(x, 0, 0) * b.Box(100, 100, 100))
    assert not step_report(tmp_path, [half(50), copy.copy(half(50))], ring(), [0, 1]).ok


def test_two_halves_are_the_whole(tmp_path):
    b = pytest.importorskip("build123d")
    tube = b.Cylinder(22, 6) - b.Cylinder(18, 6)
    r = step_report(tmp_path, [tube & (b.Pos(x, 0, 0) * b.Box(100, 100, 100)) for x in (50, -50)], ring(), [0, 1])
    assert r.ok, str(r)


def test_thin_long_coil_moved_by_its_width(tmp_path):
    b = pytest.importorskip("build123d")
    a, r = 1000, 5
    row = track(width_mm=0.02, height_mm=1, start_mm=[-a, -5 - r, 0], path=[
        {"to_mm": [a, -5 - r, 0]}, {"center_mm": [a, -5, 0], "angle_deg": 90}, {"to_mm": [a + r, 5, 0]}, {"center_mm": [a, 5, 0], "angle_deg": 90},
        {"to_mm": [-a, 5 + r, 0]}, {"center_mm": [-a, 5, 0], "angle_deg": 90}, {"to_mm": [-a - r, -5, 0]}, {"center_mm": [-a, -5, 0], "angle_deg": 90}])
    face = lambda d: b.make_face(b.offset(b.Rectangle(2 * a, 10), r + d).edges())
    solid = b.extrude(face(0.01) - face(-0.01), 0.5, both=True)
    r1 = step_report(tmp_path, [solid], row, [0])
    assert r1.ok, str(r1)
    (tmp_path / "2").mkdir()
    assert not step_report(tmp_path / "2", [b.Pos(0, 0.0199, 0) * solid], row, [0]).ok


@pytest.mark.parametrize("row", [track(up=[0, 0, 1 + 9e-10]), ring((360 + 4e-11,)), ring((-360 - 4e-11,)), track(path=[{**q, "to_mm": [*q["to_mm"][:2], 9e-7]} if i == 0 else q for i, q in enumerate(track()["path"])])])
def test_every_accepted_coil_goes_to_radia(row):
    pytest.importorskip("radia")
    c = Coil("c", row)
    assert len(c.to_radia()) == len(c.pieces)


def test_modelir_values_that_contradict_are_refused():
    c = Coil("c", track(region="w"))
    for have in ({"geometry": {"kind": "circular_loop", "radius": 9, "width": 1, "height": 1}}, {"direction": [0, 0, -1]}, {"j_density": [1, 2, 3]}, {"turns": 99}, {"n_turns": "10"}, {"current": float("nan")}, {"n_turns": np.array([10, 10])}, {"magnitude": 5.0}):
        with pytest.raises(cm.ModelError):
            c.to_modelir(have)
    assert c.to_modelir({"geometry": {}, "direction": None, "n_turns": np.float64(10), "magnitude": 0.0}) == c.to_modelir()


def saved(tmp_path, coils, edit=None):
    cm.save(tmp_path / "x", {"regions": {"w": {"origin": "person", "point_m": [0, 0, 0]}}, "faces": {}, "coils": coils})
    if edit:
        m = json.loads((tmp_path / "x/model.json").read_text(encoding="utf-8"))
        edit(m)
        (tmp_path / "x/model.json").write_text(json.dumps(m), encoding="utf-8")
    return cm.load(tmp_path / "x")


def test_one_region_holds_one_coil(tmp_path):
    with pytest.raises(cm.ModelError, match="one coil"):
        saved(tmp_path, {"a": track(region="w"), "b": track(region="w", current_A=-1)})


@pytest.mark.parametrize("coils", [[1], None, {"a": [1]}, {"a": None}, {"a": track(region=["w"])}, {"a": track(region={})}, {"a": track(turns=10**400)}, {"a": track(turns=float("nan"))}, {"a": track(path=None)},
                                   {"a": track(path=[{"to_mm": None}])}, {"a": track(current_A="600000")}, {"a": track(turns="3 mm")}, {"a": track(up=["#a", 0, 1])}, {"a": track(turns=True)}])
def test_damaged_coils_are_refused(tmp_path, coils):
    with pytest.raises(cm.ModelError):
        saved(tmp_path, coils)


def test_missing_coils_are_refused(tmp_path):
    for edit in (lambda m: m.pop("coils"), lambda m: m.update(coils=None), lambda m: m.update(coils=[])):
        with pytest.raises(cm.ModelError):
            saved(tmp_path / str(id(edit)), {}, edit)


def test_empty_path_is_no_coil():
    with pytest.raises(cm.ModelError, match="empty"):
        Coil("c", track(path=[]))


def test_find_without_bodies_is_refused_and_reader_without_body_at_is_reported(tmp_path, monkeypatch):
    b = pytest.importorskip("build123d")
    from radia_mcp.cad_mesh import shapes as shp

    tube = b.Cylinder(22, 6) - b.Cylinder(18, 6)
    with pytest.raises(cm.ModelError, match="needs .'bodies'"):
        step_report(tmp_path, [tube], ring(), [0], {"find": {"by": "shape", "shape": "s.step"}})
    whole = shp.read(str(tmp_path / "s.step"))
    monkeypatch.setitem(shp.READERS, "foo", lambda p: shp.Shape(whole.faces, whole.volumes_m3))
    cm.save(tmp_path / "y", {"regions": {"w": {"origin": "person", "point_m": [0.02, 0, 0]}}, "faces": {}, "coils": {"c": ring(region="w")}}, shapes=[(tmp_path / "s.step", "s.foo", "mm")])
    assert "cannot tell" in str(cm.check(str(tmp_path / "y"), plan))


def test_numpy_numbers_and_rounded_coordinates(tmp_path):
    m, _ = saved(tmp_path, {"c": track(turns=np.int64(3), width_mm=np.float32(35))})
    assert m["coils"]["c"]["turns"] == 3
    # a 1 mm straight between arcs, coordinates kept to a millionth of a millimetre
    c, s = np.cos(np.radians(70.3)), np.sin(np.radians(70.3))
    d = np.array([1.0, 0, 0]), np.array([c, s, 0])
    p, path, up = np.zeros(3), [], np.array([0, 0, 1.0])
    out = lambda v: [round(float(x), 6) for x in v]
    for k, (t, u, a) in enumerate([(d[0], d[1], 70.3), (d[1], -d[0], 109.7), (-d[0], -d[1], 70.3), (-d[1], d[0], 109.7)]):
        p = p + t
        path.append({"to_mm": out(p)})
        o = p + 30 * np.cross(up, t)
        path.append({"center_mm": out(o), "angle_deg": a})
        p = o - 30 * np.cross(up, u)
    assert Coil("c", track(start_mm=[0, 0, 0], path=path, width_mm=5)).volume_m3 > 0


@pytest.mark.parametrize("row", [ring((360, 360)), ring((360, -360)), track(start_mm=[0, 0, 0], path=[
    {"to_mm": [40, 0, 0]}, {"center_mm": [40, 40, 0], "angle_deg": 270}, {"to_mm": [0, -40, 0]}, {"center_mm": [-40, -40, 0], "angle_deg": -270}, {"to_mm": [0, 0, 0]}])])
def test_a_path_that_overlaps_itself_is_refused(row):
    with pytest.raises(cm.ModelError):
        Coil("c", row)


def test_second_order_mesh_with_straight_edges_is_accepted(tmp_path):
    from radia_mcp.cad_mesh import elements as el
    from radia_mcp.cad_mesh.meshes import pack

    m = swept(track(), 35, 105, 12)
    c, P = m.arrays["hex8"], m.points
    pairs = np.array(el.edges("hex20"))
    mids = {}
    cells = [[*q, *(mids.setdefault(tuple(sorted((q[a], q[b]))), len(P) + len(mids)) for a, b in pairs)] for q in c.tolist()]
    P = np.vstack([P, [(P[a] + P[b]) / 2 for a, b in mids]])
    r = report(tmp_path / "x", track(), pack(P, "mm", [("hex20", np.array(cells), np.ones(len(c), int), pairs)]))
    assert r.ok, str(r)


# --- Bodies that hide a gap, filled holes, doubled elements, one body under two names, loose nodes ---
def sector(a, e):
    b = pytest.importorskip("build123d")
    return b.Rot(0, 0, a) * b.revolve(b.Plane.XZ * b.Pos(20, 0) * b.Rectangle(4, 6), b.Axis.Z, e - a)


def test_overlapping_bodies_do_not_hide_a_gap(tmp_path):
    b = pytest.importorskip("build123d")
    tube, cube = b.Cylinder(22, 6) - b.Cylinder(18, 6), b.Box(1, 1, 1)
    for k, solids in enumerate(([sector(0, 200), sector(160, 320)], [tube - b.Pos(20, 0, 0) * cube, b.Pos(0, 20, 0) * cube])):
        (tmp_path / str(k)).mkdir()
        assert not step_report(tmp_path / str(k), solids, ring(), [0, 1]).ok


def blocks(P, cells, kind="hex8", ids=None):
    from radia_mcp.cad_mesh import elements as el
    from radia_mcp.cad_mesh.meshes import pack

    return pack(P, "mm", [(kind, cells, np.ones(len(cells), int) if ids is None else ids, el.edges(kind))])


def test_a_filled_hole_is_seen(tmp_path):
    from radia_mcp.cad_mesh import elements as el
    from radia_mcp.cad_mesh.meshes import pack

    m = swept(ring(width_mm=36), 36, 6, 32)
    P, c = m.points, m.arrays["hex8"]
    r = np.linalg.norm(P[:, :2], axis=1)
    lo, hi = (np.flatnonzero((r < 2.1) & (s * P[:, 2] > 0)) for s in (-1, 1))
    lo, hi = (q[np.argsort(np.arctan2(P[q, 1], P[q, 0]))] for q in (lo, hi))
    plug = np.array([[lo[0], lo[i], lo[i + 1], hi[0], hi[i], hi[i + 1]] for i in range(1, 31)])
    assert report(tmp_path / "a", ring(width_mm=36), m).ok
    full = pack(P, "mm", [("hex8", c, np.ones(len(c), int), el.edges("hex8")), ("prism6", plug, np.ones(30, int), el.edges("prism6"))])
    assert not report(tmp_path / "b", ring(width_mm=36), full).ok


def test_doubled_elements_are_refused(tmp_path):
    m = swept(ring(), 4, 6, 32)
    P, c = np.vstack([m.points] * 2), m.arrays["hex8"]
    far = c + len(m.points)
    for k, cells in enumerate((np.vstack([c[:16], far[:16]]), np.vstack([np.delete(c, 5, 0), far[9:10]]))):
        assert "twice" in str(report(tmp_path / str(k), ring(), blocks(P, cells)))


@pytest.mark.parametrize("noise", [0, 1e-7, 1e-6, 1e-5])
def test_halves_with_their_own_nodes_are_accepted(tmp_path, noise):
    m = swept(ring(), 4, 6, 32)
    c, rng = m.arrays["hex8"], np.random.default_rng(1)
    for k in range(10):
        P = np.vstack([m.points, m.points + rng.uniform(-noise, noise, m.points.shape)]) + rng.uniform(-50, 50, 3) * [1, 1, 0]
        shift = P[: len(m.points)].mean(0)
        row = ring(start_mm=(np.array([20.0, 0, 0]) + shift).tolist(), path=[{"center_mm": shift.tolist(), "angle_deg": 360}])
        r = report(tmp_path / str(k), row, blocks(P, np.vstack([c[:16], c[16:] + len(m.points)])))
        assert r.ok, str(r)


def test_one_body_under_two_names_holds_one_coil(tmp_path):
    b = pytest.importorskip("build123d")
    b.export_step(b.Cylinder(22, 6) - b.Cylinder(18, 6), str(tmp_path / "s.step"))
    two = {"a": ring(region="a"), "b": ring(region="b", current_A=-5)}
    by = {"find": {"by": "shape", "shape": "s.step", "bodies": [0]}}
    for k, regions in enumerate(({"a": {"point_m": [0.02, 0, 0]}, "b": {"point_m": [0, 0.02, 0]}}, {"a": by, "b": by})):
        cm.save(tmp_path / str(k), {"regions": {n: {"origin": "person", **r} for n, r in regions.items()}, "faces": {}, "coils": two}, shapes=[(tmp_path / "s.step", "s.step", "mm")])
        assert "one coil" in str(cm.check(str(tmp_path / str(k)), plan))


def test_loops_that_cancel_are_refused():
    with pytest.raises(cm.ModelError):
        Coil("c", ring((360, -360, 360)))
