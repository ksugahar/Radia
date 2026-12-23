"""Compare CAD openings against synthetic mesh tables."""
import pytest

from radia_mcp import cad_mesh as cm
from radia_mcp.build123d import plan
from test_cad_mesh_core import grid, step  # noqa: F401
from test_cad_mesh_coverage_and_recovery import block, on

np = pytest.importorskip("numpy")
pytest.importorskip("scipy")

PLATE = [on("s", 0, {"kind": "rectangle", "center": [0, 0], "size": [40, 40]}), block("e", "s", 5)]
TOP = {"top": {"feature": "e", "side": "end"}, "bottom": {"feature": "e", "side": "start"}}


def plate(opening):
    features = list(PLATE)
    if opening:
        x, width = opening
        square = {"kind": "rectangle", "center": [x, 0], "size": [width, width]}
        features += [on("h", 0, square), block("c", "h", "through", "REMOVE")]
    return {"variables": {}, "features": features}


def mesh_plate(opening):
    if opening is None:
        return grid([-20, 20], [-20, 20], [0, 5], lambda i, j, k: 1)
    x, width = opening
    half = width / 2
    xs = [-20, x - half, x + half, 20]
    ys = [-20, -half, half, 20]
    # Grid region IDs must be positive, so omit the opening cell from
    # connectivity while keeping its surrounding boundary faces.
    points = np.array([(x, y, z) for z in (0, 5) for y in ys for x in xs], dtype=float)
    from test_cad_mesh_core import HEX
    from radia_mcp.cad_mesh import elements

    cells, quads, ids = [], [], []
    directions = ((0, 0, -1), (0, 0, 1), (0, -1, 0), (1, 0, 0), (0, 1, 0), (-1, 0, 0))
    occupied = {(i, j, 0) for i in range(3) for j in range(3)} - {(1, 1, 0)}
    for i, j, k in sorted(occupied):
        cell = np.array([(k + dz) * 16 + (j + dy) * 4 + i + dx for dx, dy, dz in HEX])
        cells.append(cell)
        for face, ((_, local), (di, dj, dk)) in enumerate(zip(elements.face_nodes("hex8"), directions)):
            if (i + di, j + dj, k + dk) not in occupied:
                quads.append(cell[local])
                ids.append(face + 1)
    return cm.Mesh({"points": points, "hex8": np.array(cells), "hex8_region": np.ones(len(cells), dtype=int),
                    "quad4": np.array(quads), "quad4_face": np.array(ids)}, "mm")


@pytest.mark.parametrize("cad, meshed", [
    (None, (8, 6)), (None, (8, .3)), ((8, 6), None), ((8, .3), None),
    ((8, 6), (8.2, 6)), ((8, 6), (8, 6.1)),
    (None, None), ((8, 6), (8, 6)),
])
def test_recipe_and_step_openings(tmp_path, step, cad, meshed):
    recipe = plate(cad)
    path = step[1]("plate", plan.build(recipe)[0])
    mesh = mesh_plate(meshed)
    names = cm.name_mesh(mesh, cm.Recipe(plan, recipe), {"A": {"point": [-15, 1, 2]}}, TOP)
    cm.save(tmp_path / "model", {"recipe": {"plan": recipe}, **names}, mesh, [(path, "a.step", "mm")])
    report = cm.check(tmp_path / "model", plan)
    if cad == meshed:
        assert report.ok, str(report)
        assert "not laid over" not in str(report)
    else:
        assert not report.verdict("names"), str(report)


@pytest.mark.parametrize("cad, meshed", [((8, 6), None), (None, (8, 6))])
def test_shape_names_detect_mesh_opening_mismatch(tmp_path, step, cad, meshed):
    path = step[1]("plate", plan.build(plate(cad))[0])
    shape = cm.read(path)
    matching = mesh_plate(cad)
    top = [face.number for face in shape.faces if abs(face.samples()[0][:, 2] - 5e-3).max() < 1e-9]
    names = cm.name_mesh_by_shape(matching, shape, "a.step", {"A": 0}, {"top": top})
    folder = tmp_path / "model"
    shapes = [(path, "a.step", "mm")]
    cm.save(folder, names, matching, shapes)
    assert cm.check(folder, plan).ok

    wrong = mesh_plate(meshed)
    names["faces"]["top"]["mesh"] = sorted(
        i for i, corners in wrong.face_corners().items()
        if abs(wrong.metres[corners][:, 2] - 5e-3).max() < 1e-9
    )
    names["regions"]["A"]["cad_volume_m3"] = None
    cm.save(folder, names, wrong, shapes, overwrite=True)
    report = cm.check(folder, plan)
    assert any(problem.part == "shape" and f"CAD face {top[0]}" in problem.text
               for problem in report.problems), str(report)


# --- distance to a face, many points at once ---
def solids(b):
    box, ring = b.Box(6, 5, 4), b.Torus(6, 2)
    return {"holes": box - b.Pos(1, 0, 0) * b.Cylinder(1, 9) - b.Pos(-2, 1, 0) * b.Cone(.5, 1, 4), "ball": b.Sphere(3) - b.Pos(0, 0, 3) * b.Box(9, 9, 2) - b.Pos(2, 0, 0) * b.Cylinder(.5, 9),
            "ring": ring - b.Pos(6, 0, 0) * b.Box(5, 3, 9), "tip": b.Cone(2, 0, 3) - b.Pos(1.5, 0, 0) * b.Box(2, 1, 9), "round": b.fillet(box.edges(), .7),
            "mirrored": b.mirror(b.Rot(20, 30, 40) * (box - b.Pos(1, 0, 0) * b.Cylinder(1, 9)), b.Plane.XZ), "crossed": b.Cylinder(2, 9) - b.Rot(90, 0, 0) * b.Cylinder(1, 9)}


@pytest.mark.parametrize("name", ["holes", "ball", "ring", "tip", "round", "mirrored", "crossed"])
def test_distance_agrees_with_the_kernel(step, name):
    from nanocct.BRepExtrema import BRepExtrema_DistShapeShape
    b, write = step
    s, rng = cm.read(write(name, [b.Pos(3, 1, 2) * solids(b)[name]])), np.random.default_rng(1)
    for f in s.faces:
        P, N = f.samples()
        pick = rng.integers(0, len(P), 25)
        X = np.vstack([P[pick], P[pick] + N[pick] * rng.uniform(-1, 1, 25)[:, None] * 2e-6, P[pick] + rng.normal(size=(25, 3)) * 1e-6, P[pick] + rng.normal(size=(25, 3)) * 1e-3])
        exact = np.array([BRepExtrema_DistShapeShape(b.Vertex(*x).wrapped, f.native.wrapped).Value() for x in X * 1e3]) * 1e-3
        for tol in (1e-6, 1.0):
            got = f.each(X, tol)
            sure = abs(exact - tol) > 1e-10
            assert (np.isfinite(got) == (exact <= tol))[sure].all(), (f.kind, tol)
            both = np.isfinite(got) & (exact <= tol)
            assert abs(got - exact)[both].max(initial=0) < 2e-10, (f.kind, tol)
            assert f.distance(X[:25], tol) == pytest.approx(got[:25].max(), abs=2e-10)  # on an outline either distance may be told
        want = np.array([tuple(f.native.normal_at(b.Vector(*x))) for x in P * 1e3])
        assert abs(f.outward(P) - want).max() < 1e-6, f.kind


def test_fine_mesh_link_batches_kernel_queries(step, monkeypatch):
    import nanocct.BRepExtrema as extrema

    recipe = plate(None)
    path = step[1]("fine", plan.build(recipe)[0])
    coordinates = np.linspace(-20, 20, 41)
    mesh = grid(coordinates, coordinates, [0, 5], lambda i, j, k: 1)
    calls = []
    real = extrema.BRepExtrema_DistShapeShape

    def count(*args):
        calls.append(1)
        return real(*args)

    monkeypatch.setattr(extrema, "BRepExtrema_DistShapeShape", count)
    links = cm.link(mesh, cm.read(path))
    assert all(links.values())
    assert sum(len(c) for _, c, _ in mesh.blocks(2)) > 3000
    assert len(calls) < 100
