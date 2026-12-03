"""Guards: onshape authoring checks, request order, ledger and privacy. Assumes: no network; Onshape replies are stubs."""
import asyncio
import io
import json
import math

import pytest

from radia_mcp.onshape import authoring, server

DID, WID, EID = "a" * 24, "b" * 24, "c" * 24
PLATE = {"variables": {"w": 100, "t": 10, "hole": 8}, "features": [
    {"type": "sketch", "id": "base", "plane": "Top", "shapes": [{"kind": "rectangle", "center": [0, 0], "size": ["#w", 60]}]},
    {"type": "extrude", "id": "body", "sketch": "base", "operation": "NEW", "depth": "#t"},
    {"type": "sketch", "id": "holes", "plane": "Top", "shapes": [
        {"kind": "circle", "center": [x, y], "diameter": "#hole"} for x in (-40, 40) for y in (-20, 20)]},
    {"type": "extrude", "id": "cut", "sketch": "holes", "operation": "REMOVE", "depth": "through"}]}
SHAFT = {"features": [
    {"type": "sketch", "id": "s", "plane": "Front", "shapes": [{"kind": "polygon", "points": [[0, 0], [0, 50], [10, 50], [10, 0]]}]},
    {"type": "revolve", "id": "r", "sketch": "s", "operation": "NEW", "axis_edge": 0},
    {"type": "fillet", "id": "f", "of": "r", "radius": 1},
    {"type": "linear_pattern", "id": "p", "features": ["r"], "direction": "X", "spacing": 30, "count": 3}]}


@pytest.fixture
def onshape(monkeypatch, tmp_path):
    monkeypatch.setenv("ONSHAPE_AUTHORING_LEDGER", str(tmp_path / "ledger.json"))
    monkeypatch.setenv("ONSHAPE_ACCESS_KEY", "dummy-access")
    monkeypatch.setenv("ONSHAPE_SECRET_KEY", "dummy-secret")

    class Stub:
        sent, public, bad, replies = [], False, None, {}

        def open(self, request, timeout):
            path = request.full_url.removeprefix("https://cad.onshape.com/api/v11")
            assert path != request.full_url
            if path == f"/documents/{DID}":
                return io.BytesIO(json.dumps({"public": self.public}).encode())
            body = request.data
            if body and request.headers["Content-type"] == "application/json":
                body = json.loads(body)
            self.sent.append((request.get_method(), path, body))
            for end, reply in self.replies.items():
                if path.endswith(end):
                    return io.BytesIO(json.dumps(reply).encode())
            if path == "/documents":
                reply = {"id": DID, "public": self.public, "defaultWorkspace": {"id": WID}}
            elif path.endswith("/elements"):
                reply = [{"id": EID, "elementType": "PARTSTUDIO"}]
            elif request.get_method() == "POST":
                n = sum(1 for m, p, b in self.sent if p.endswith("/features"))
                reply = {"feature": {"featureId": f"F{n}"}, "featureState": {"featureStatus": "ERROR" if n == self.bad else "OK"}}
            else:
                reply = {"featureStates": {}}
            return io.BytesIO(json.dumps(reply).encode())

    stub = Stub()
    stub.sent, stub.replies = [], {}
    monkeypatch.setattr(server, "build_opener", lambda *args: stub)
    return stub


def call(tool, *args, **kwargs):
    return asyncio.run(tool(*args, **kwargs))


def make(stub):
    assert call(server.onshape_create_document, "test")["status"] == "ok"
    stub.sent.clear()


def test_plate_requests_are_in_order_and_driven_by_variables(onshape):
    make(onshape)
    result = call(server.onshape_build_part, DID, PLATE, dry_run=False)
    assert result["status"] == "ok", result
    kinds = [b["feature"]["featureType"] for _, _, b in onshape.sent]
    assert kinds == ["assignVariable"] * 3 + ["newSketch", "extrude", "newSketch", "extrude"]
    text = json.dumps([b for _, _, b in onshape.sent])
    assert '"expression": "#hole"' in text and '"expression": "#t"' in text and "#w" in json.dumps(onshape.sent[3][2])
    assert '"featureId": "F4"' in json.dumps(onshape.sent[4][2]) and '"featureId": "F6"' in json.dumps(onshape.sent[6][2])
    sketch = onshape.sent[3][2]["feature"]
    starts = sorted((round(e["geometry"]["pntX"], 9), round(e["geometry"]["pntY"], 9)) for e in sketch["entities"])
    assert starts == [(-0.05, -0.03), (-0.05, 0.03), (0.05, -0.03), (0.05, 0.03)]


def test_shaft_fillet_and_pattern_refer_to_returned_ids(onshape):
    make(onshape)
    assert call(server.onshape_build_part, DID, SHAFT, dry_run=False)["status"] == "ok"
    assert [b["feature"]["featureType"] for _, _, b in onshape.sent] == ["newSketch", "revolve", "fillet", "linearPattern"]
    assert 's_0_0' in json.dumps(onshape.sent[1][2]) and 'makeId(\\"F2\\")' in json.dumps(onshape.sent[2][2])
    assert '"featureIds": ["F2"]' in json.dumps(onshape.sent[3][2])


def edit(plan, path, value):
    plan = json.loads(json.dumps(plan))
    node = plan
    for key in path[:-1]:
        node = node[key]
    node[path[-1]] = value
    return plan


BAD = [
    edit(PLATE, ["features", 1, "depth"], "#nope"), edit(PLATE, ["features", 1, "id"], "base"),
    edit(PLATE, ["features", 1, "sketch"], "none"), edit(PLATE, ["variables", "t"], 0),
    edit(PLATE, ["features", 1, "operation"], "CUT"), edit(PLATE, ["features", 1, "operation"], "ADD"),
    edit(PLATE, ["features", 1, "depth"], "__import__('os').getcwd()"), edit(PLATE, ["features", 1, "depth"], "#t.real"),
    edit(PLATE, ["features", 1, "depth"], "#t*#t"), edit(PLATE, ["features", 1, "depth"], "1/0"),
    edit(PLATE, ["features", 1, "depth"], True), edit(PLATE, ["features", 0, "plane"], "Left"),
    edit(SHAFT, ["features", 1, "axis_edge"], 9), edit(SHAFT, ["features", 0, "shapes", 0, "points", 2], [-10, 50]),
    edit(SHAFT, ["features", 3, "count"], 1), edit(PLATE, ["features", 0, "shapes", 0, "center"], [1e20, 0]), {"features": []}, {"features": [{"type": "sketch"}]},
]


@pytest.mark.parametrize("plan", BAD)
def test_bad_plan_sends_nothing(onshape, plan):
    make(onshape)
    for dry_run in (True, False):
        result = call(server.onshape_build_part, DID, plan, dry_run=dry_run)
        assert (result["status"], result["stage"]) == ("error", "input"), result
    assert onshape.sent == []


def test_dry_run_is_the_default_and_sends_nothing(onshape):
    result = call(server.onshape_build_part, DID, PLATE)
    assert result["status"] == "ok" and result["dry_run"] and result["variables_mm"]["w"] == 100 and onshape.sent == []


def test_only_listed_documents_are_written(onshape, tmp_path):
    f = tmp_path / "a.x_t"
    f.write_text("**PARASOLID !\n")
    for result in (call(server.onshape_build_part, DID, PLATE, dry_run=False), call(server.onshape_set_variables, DID, {"t": 1}),
                   call(server.onshape_check_part, DID, {"faces": 1}), call(server.onshape_import_cad, DID, str(f))):
        assert (result["status"], result["stage"]) == ("error", "input")
    assert onshape.sent == []


@pytest.mark.parametrize("public", [True, None])
def test_a_document_not_confirmed_private_is_not_listed(onshape, public):
    onshape.public = public
    result = call(server.onshape_create_document, "test")
    assert (result["status"], result["stage"]) == ("error", "privacy")
    assert onshape.sent[0][2]["isPublic"] is False and authoring.owned_documents() == {}


def test_build_stops_at_the_first_failed_feature(onshape):
    make(onshape)
    onshape.bad = 2
    result = call(server.onshape_build_part, DID, PLATE, dry_run=False)
    assert result["status"] == "error" and [f["state"] for f in result["features"]] == ["OK", "ERROR"]
    assert len(onshape.sent) == 2
    assert call(server.onshape_build_part, DID, PLATE, dry_run=False)["stage"] == "input"     # never built twice


def test_no_keys_sends_nothing(onshape, monkeypatch):
    make(onshape)
    monkeypatch.delenv("ONSHAPE_SECRET_KEY")
    result = call(server.onshape_build_part, DID, PLATE, dry_run=False)
    assert result["stage"] == "auth" and onshape.sent == [] and "dummy" not in json.dumps(result)


def test_set_variables_updates_the_feature_and_reports_breaks(onshape):
    make(onshape)
    call(server.onshape_build_part, DID, PLATE, dry_run=False)
    onshape.sent.clear()
    assert call(server.onshape_set_variables, DID, {"t": 12})["status"] == "ok"
    assert onshape.sent[0][1].endswith("/features/featureid/F2") and '"(12) * 1 mm"' in json.dumps(onshape.sent[0][2])
    for bad in ({"zz": 1}, {"t": -1}, {"t": "#w"}, {}):
        onshape.sent.clear()
        assert call(server.onshape_set_variables, DID, bad)["status"] == "error" and onshape.sent == []
    onshape.replies["/features"] = {"featureStates": {"F5": {"featureStatus": "ERROR"}}}
    assert call(server.onshape_set_variables, DID, {"t": 12})["not_ok"] == ["F5"]


@pytest.mark.parametrize("scale,passed", [(1.0, True), (1 + 2e-6, False)])
def test_check_compares_with_the_closed_form(onshape, scale, passed):
    make(onshape)
    volume = 60000 - 4 * math.pi * 16 * 10
    onshape.replies = {"massAsGroup=false": {"bodies": {"J": {"volume": [volume * scale * 1e-9] * 3, "periphery": [1e-2] * 3}}},
                       "/bodydetails": {"bodies": [{"faces": [{}] * 10}]}}
    result = call(server.onshape_check_part, DID, {"volume_mm3": volume, "faces": 10, "bodies": 1})
    assert result["passed"] is passed, result
    onshape.replies["massAsGroup=false"] = {"bodies": {}}
    assert call(server.onshape_check_part, DID, {"volume_mm3": volume})["passed"] is False


def test_import_checks_the_file_and_refuses_faulty_parts(onshape, tmp_path):
    make(onshape)
    for name, text in (("a.txt", "**PARASOLID"), ("a.step", "**PARASOLID"), ("a.x_t", "ISO-10303-21;"), ("a.sat", "x")):
        f = tmp_path / name
        f.write_text(text)
        assert call(server.onshape_import_cad, DID, str(f))["stage"] == "input"
    assert onshape.sent == []
    f = tmp_path / "ok.x_t"
    f.write_text("**PARASOLID !\n")
    tid = "d" * 24
    onshape.replies = {f"/w/{WID}": {"translationId": tid}, f"/translations/{tid}": {"requestState": "DONE", "resultElementIds": [EID]}}
    result = call(server.onshape_import_cad, DID, str(f))
    assert result["element_ids"] == [EID], result
    body = onshape.sent[0][2]
    assert b'name="allowFaultyParts"\r\n\r\nfalse' in body and b"**PARASOLID !" in body


@pytest.mark.parametrize("expression,value,text", [
    (10, 10, "(10) * 1 mm"), ("10", 10, "(10) * 1 mm"), ("12 mm", 12, "12 mm"), ("#w/2", 50, "#w/2"),
    ("#w - 10 mm", 90, "#w - 10 mm"), ("-(#w + 5 mm)*2", -210, "-(#w + 5 mm)*2"), ("#w/(2+3)", 20, "#w/(2+3)")])
def test_expressions(expression, value, text):
    assert authoring.evaluate(expression, {"w": 100.0}) == pytest.approx(value)
    assert authoring.onshape_text(expression) == text


@pytest.mark.parametrize("expression", ["#w - 10", "#w*#w", "#w/#w", "2 mm * 3 mm", "1e999", "#w**2", "600000", "(1", ""])
def test_wrong_expressions(expression):
    with pytest.raises(authoring.PlanError):
        authoring.evaluate(expression, {"w": 100.0})


def test_a_document_made_public_later_is_not_written(onshape, tmp_path):
    make(onshape)
    call(server.onshape_build_part, DID, PLATE, dry_run=False)
    f = tmp_path / "ok.x_t"
    f.write_text("**PARASOLID !\n")
    onshape.public = True
    onshape.sent.clear()
    for result in (call(server.onshape_set_variables, DID, {"t": 1}), call(server.onshape_import_cad, DID, str(f))):
        assert (result["status"], result["stage"]) == ("error", "input")
    assert onshape.sent == []


def test_network_path_and_empty_import_are_refused(onshape, tmp_path):
    make(onshape)
    for path in ("//host/share/a.x_t", "\\\\host\\share\\a.x_t"):
        assert "local path" in call(server.onshape_import_cad, DID, path)["error"]
    f = tmp_path / "ok.x_t"
    f.write_text("**PARASOLID !\n")
    tid = "d" * 24
    onshape.replies = {f"/w/{WID}": {"translationId": tid}, f"/translations/{tid}": {"requestState": "DONE", "resultElementIds": []}}
    assert call(server.onshape_import_cad, DID, str(f))["status"] == "error"


@pytest.mark.parametrize("direction,opposite,flag", [
    ("X", False, False), ("Y", False, True), ("Z", False, False), ("X", True, True), ("Y", True, False)])
def test_pattern_goes_to_the_named_side(direction, opposite, flag):
    """The Front plane normal is -Y, so +Y needs the opposite direction."""
    row = {"type": "linear_pattern", "id": "p", "features": ["e"], "direction": direction, "spacing": 30,
           "count": 3, "opposite": opposite}
    parameters = authoring.feature_json(row, {}, {"e": "F"})["parameters"]
    assert [p["value"] for p in parameters if p["parameterId"] == "oppositeDirection"] == [flag]


COIL = {"variables": {"z": 15}, "features": [
    {"type": "sketch", "id": "s", "plane": {"plane": "Top", "offset": "#z"}, "shapes": [
        {"kind": "path", "points": [[-40, -10], [40, -10], [40, 10], [-40, 10]],
         "arcs": [{"edge": 1, "center": [40, 0]}, {"edge": 3, "center": [-40, 0]}]}]},
    {"type": "extrude", "id": "e", "sketch": "s", "operation": "NEW", "depth": 8},
    {"type": "circular_pattern", "id": "c", "features": ["e"], "axis": "Z", "count": 3}]}


def test_helpers_come_first_and_are_referred_to(onshape):
    make(onshape)
    assert call(server.onshape_build_part, DID, COIL, dry_run=False)["status"] == "ok"
    sent = [b for _, _, b in onshape.sent]
    assert [b["feature"]["featureType"] for b in sent] == [
        "assignVariable", "cPlane", "newSketch", "extrude", "newSketch", "circularPattern"]
    assert '"#z"' in json.dumps(sent[1]) and 'makeId(\\"F2\\")' in json.dumps(sent[2])
    assert 'makeId(\\"F5\\")' in json.dumps(sent[5]) and '"featureIds": ["F4"]' in json.dumps(sent[5])
    # 4 corners x 2, one dropped after each arc, 2 centers x 2, 4 joins
    assert len(sent[2]["feature"]["constraints"]) == 8 - 2 + 4 + 4


@pytest.mark.parametrize("plane,offset,flag", [
    ("Top", 5, False), ("Top", -5, True), ("Front", 5, True), ("Front", -5, False), ("Right", -5, True)])
def test_offset_follows_the_positive_axis(plane, offset, flag):
    _, feature = authoring.helper_feature({"type": "sketch", "id": "s", "plane": plane, "offset": offset}, {})
    assert [p["value"] for p in feature["parameters"] if p["parameterId"] == "oppositeDirection"] == [flag]


def test_clockwise_arc_is_the_same_curve_with_swapped_ends():
    a, b = (25, 20), (15, 20)
    assert authoring._arc("x", a, b, (20, 20), True) == authoring._arc("x", b, a, (20, 20), False)
    assert authoring._arc_area(a, b, (20, 20), True) == pytest.approx(-12.5 * math.pi)


@pytest.mark.parametrize("path,value", [
    (["features", 0, "plane", "offset"], "#nope"), (["features", 0, "plane", "plane"], "Left"),
    (["features", 0, "plane"], {"plane": "Top"}), (["features", 0, "plane"], []),
    (["features", 0, "shapes", 0, "arcs"], []), (["features", 0, "shapes", 0, "arcs", 0, "center"], [41, 1]),
    (["features", 0, "shapes", 0, "arcs", 0, "edge"], 3), (["features", 0, "shapes", 0, "arcs", 0, "edge"], True),
    (["features", 0, "shapes", 0, "arcs", 0, "clockwise"], 1), (["features", 2, "axis"], "W"),
    (["features", 2, "axis"], []), (["features", 2, "count"], 1)])
def test_bad_new_plans_send_nothing(onshape, path, value):
    make(onshape)
    assert call(server.onshape_build_part, DID, edit(COIL, path, value), dry_run=False)["status"] == "error"
    assert onshape.sent == []


BOX = {"features": [
    PLATE["features"][0] | {"shapes": [{"kind": "rectangle", "center": [0, 0], "size": [40, 30]}]},
    {"type": "extrude", "id": "e", "sketch": "base", "operation": "NEW", "depth": 20},
    {"type": "chamfer", "id": "c", "of": "e", "width": 2, "parallel_to": "Z"},
    {"type": "shell", "id": "s", "of": "e", "thickness": 2, "open": "both"},
    {"type": "mirror", "id": "m", "features": ["e"], "plane": "Right"}]}


def test_chamfer_shell_and_mirror_refer_to_the_extrude(onshape):
    make(onshape)
    assert call(server.onshape_build_part, DID, BOX, dry_run=False)["status"] == "ok"
    sent = [b["feature"] for _, _, b in onshape.sent]
    assert [f["featureType"] for f in sent[2:]] == ["chamfer", "shell", "mirror"]
    shell = json.dumps(sent[3])
    assert "CapType.START" in shell and "CapType.END" in shell and "F2" in shell
    assert '"featureIds": ["F2"]' in json.dumps(sent[4])


@pytest.mark.parametrize("path,value", [
    (["features", 2, "width"], 0), (["features", 2, "of"], "base"), (["features", 3, "open"], "side"),
    (["features", 3, "thickness"], "-1"), (["features", 3, "of"], "c"), (["features", 4, "plane"], "X"),
    (["features", 4, "plane"], {"plane": "Top", "offset": 1}), (["features", 4, "features"], ["c"])])
def test_bad_chamfer_shell_mirror_send_nothing(onshape, path, value):
    make(onshape)
    assert call(server.onshape_build_part, DID, edit(BOX, path, value), dry_run=False)["status"] == "error"
    assert onshape.sent == []


SWEEP = {"features": [
    {"type": "sketch", "id": "line", "plane": "Top", "shapes": [
        {"kind": "open_path", "points": [[0, 0], [40, 0], [60, 20], [60, 50]], "arcs": [{"edge": 1, "center": [40, 20]}]}]},
    {"type": "sketch", "id": "sec", "plane": "Right", "shapes": [{"kind": "circle", "center": [0, 0], "diameter": 6}]},
    {"type": "sweep", "id": "w", "profile": "sec", "path": "line", "operation": "NEW"}]}


def test_sweep_uses_the_profile_and_the_open_path(onshape):
    make(onshape)
    assert call(server.onshape_build_part, DID, SWEEP, dry_run=False)["status"] == "ok"
    sent = [b["feature"] for _, _, b in onshape.sent]
    assert [f["featureType"] for f in sent] == ["newSketch", "newSketch", "sweep"]
    assert len(sent[0]["entities"]) == 3
    # 4 points x 2, one dropped after the arc, its center x 2, 2 joins
    assert len(sent[0]["constraints"]) == 8 - 1 + 2 + 2
    q = {p["parameterId"]: json.dumps(p) for p in sent[2]["parameters"]}
    assert "F2" in q["profiles"] and "F1" in q["path"] and "BodyType.WIRE" in q["path"] and "extendToFullPath" in q


@pytest.mark.parametrize("path,value", [
    (["features", 2, "profile"], "line"), (["features", 2, "path"], "sec"), (["features", 2, "path"], []),
    (["features", 2, "operation"], "REMOVE"), (["features", 0, "shapes", 0, "arcs", 0, "edge"], 3),
    (["features", 0, "shapes", 0, "points"], [[0, 0]]), (["features", 1, "shapes", 0], SWEEP["features"][0]["shapes"][0]),
    (["features", 2], {"type": "extrude", "id": "w", "sketch": "line", "operation": "NEW", "depth": 1})])
def test_bad_sweeps_send_nothing(onshape, path, value):
    make(onshape)
    assert call(server.onshape_build_part, DID, edit(SWEEP, path, value), dry_run=False)["status"] == "error"
    assert onshape.sent == []


AID, PID = "d" * 24, "e" * 24


def assembly_stub(stub, moved=True, solids=1):
    """A small stand-in for the assembly part of Onshape."""
    made, sent = [], []

    def request(path, body=None, *_):
        sent.append((path, body))
        if path.startswith("/documents/"):
            return {"public": False}
        if path.startswith("/parts/"):
            return [{"partId": "JHD", "bodyType": "solid"}] * solids
        if path.endswith("/instances"):
            made.append({"id": f"I{len(made)}", "t": None})
        elif path.endswith("/occurrencetransforms"):
            next(m for m in made if [m["id"]] == body["occurrences"][0]["path"])["t"] = body["transform"]
        elif body is not None:
            return {"id": AID}
        else:
            return {"rootAssembly": {"instances": made, "occurrences": [
                {"path": [m["id"]], "transform": m["t"] if moved else [1.0] * 16} for m in made]}}
        return {}

    return request, sent


INSTANCES = [{"part": "", "position": [0, 0, 0]},
             {"part": "arm", "position": [50, 0, 0], "rotate": {"axis": "Z", "degrees": 90}}]


@pytest.fixture
def two_parts(onshape):
    make(onshape)
    assert call(server.onshape_build_part, DID, PLATE, dry_run=False)["status"] == "ok"
    onshape.replies = {f"/partstudios/d/{DID}/w/{WID}": {"id": PID}}
    assert call(server.onshape_add_part, DID, "arm")["status"] == "ok"
    assert call(server.onshape_add_part, DID, "arm")["stage"] == "input"
    onshape.replies = {}
    onshape.sent.clear()
    assert call(server.onshape_build_part, DID, COIL, dry_run=False, part="arm")["status"] == "ok"
    assert all(f"/e/{PID}/" in path for _, path, _ in onshape.sent)
    onshape.sent.clear()
    return onshape


def test_each_part_keeps_its_own_variables(two_parts):
    assert sorted(authoring.owned_part(DID)["variables"]) == ["hole", "t", "w"]
    assert list(authoring.owned_part(DID, "arm")["variables"]) == ["z"]
    assert call(server.onshape_set_variables, DID, {"t": 5}, part="arm")["status"] == "error"
    assert two_parts.sent == []


def test_assembly_places_each_part_and_reads_it_back(two_parts):
    request, sent = assembly_stub(two_parts)
    result = authoring.assemble(request, DID, "asm", INSTANCES)
    assert [r["placed_as_asked"] for r in result["instances"]] == [True, True]
    turns = [b["transform"] for p, b in sent if p.endswith("/occurrencetransforms")]
    assert turns[1] == [0, -1, 0, 0.05, 1, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1]
    assert [b["elementId"] for p, b in sent if p.endswith("/instances")] == [EID, PID]


def test_misplaced_part_is_an_error(two_parts):
    assert authoring.assemble(assembly_stub(two_parts, moved=False)[0], DID, "asm", INSTANCES)["status"] == "error"


def test_part_with_two_solids_makes_no_assembly(two_parts):
    request, sent = assembly_stub(two_parts, solids=2)
    with pytest.raises(authoring.PlanError):
        authoring.assemble(request, DID, "asm", INSTANCES)
    assert all(body is None for _, body in sent)


@pytest.mark.parametrize("path,value", [
    ([1, "part"], "none"), ([1, "part"], []), ([1, "position"], [0, 0]), ([1, "position", 0], "1"),
    ([1, "position", 0], True), ([1, "rotate", "axis"], "W"), ([1, "rotate", "axis"], []),
    ([1, "rotate", "degrees"], 361), ([1, "rotate"], {"axis": "Z"}), ([1], {"part": ""})])
@pytest.mark.parametrize("dry_run", [True, False])
def test_bad_instances_send_nothing(two_parts, path, value, dry_run):
    result = call(server.onshape_assemble, DID, "asm", edit(INSTANCES, path, value), dry_run=dry_run)
    assert result["stage"] == "input" and two_parts.sent == []


def test_unbuilt_part_cannot_be_assembled(onshape):
    make(onshape)
    assert call(server.onshape_assemble, DID, "asm", INSTANCES[:1])["stage"] == "input"


def test_assembly_tool_accepts_the_empty_replies_of_onshape(two_parts, monkeypatch):
    request, sent = assembly_stub(two_parts)

    class Opener:
        def open(self, req, timeout):
            path = req.full_url.removeprefix("https://cad.onshape.com/api/v11")
            reply = request(path, json.loads(req.data) if req.data else None)
            empty = path.endswith(("/instances", "/occurrencetransforms"))
            return io.BytesIO(b"" if empty else json.dumps(reply).encode())

    monkeypatch.setattr(server, "build_opener", lambda *args: Opener())
    result = call(server.onshape_assemble, DID, "asm", INSTANCES, dry_run=False)
    assert result["status"] == "ok" and len(result["instances"]) == 2, result


def revolved(points, arcs, axis_edge=0):
    return {"features": [
        {"type": "sketch", "id": "s", "plane": "Front", "shapes": [{"kind": "path", "points": points, "arcs": arcs}]},
        {"type": "revolve", "id": "r", "sketch": "s", "operation": "NEW", "axis_edge": axis_edge}]}


BALL = ([[0, -10], [0, 10]], [{"edge": 1, "center": [0, 0], "clockwise": True}])


def waist(radius):
    """A concave arc reaching the radius 15 - radius from the axis."""
    return [[0, 0], [0, 2 * radius], [15, 2 * radius], [15, 0]], [{"edge": 2, "center": [15, radius]}]


def test_arcs_may_be_revolved():
    for shape in (BALL, waist(10)):
        assert authoring.check_plan(revolved(*shape))


@pytest.mark.parametrize("shape,axis_edge", [
    (BALL, 1), (waist(16), 0), (([[0, 0], [0, 20], [10, 20], [10, 0]], [{"edge": 1, "center": [5, 20], "clockwise": True}]), 1)])
def test_arc_axis_and_arc_over_the_axis_are_refused(shape, axis_edge):
    with pytest.raises(authoring.PlanError):
        authoring.check_plan(revolved(*shape, axis_edge=axis_edge))


def test_arc_extremes_only_inside_the_arc():
    assert authoring._arc_extremes((0, 10), (0, -10), (0, 0), True, (1, 0)) == [(10, 0)]
    assert authoring._arc_extremes((0, 10), (0, -10), (0, 0), False, (1, 0)) == [(-10, 0)]


def ring(plane="Front", center=(30, 0), axis="Z", **more):
    return {"features": [
        {"type": "sketch", "id": "s", "plane": plane, "shapes": [{"kind": "circle", "center": list(center), "diameter": 10}]},
        {"type": "revolve", "id": "r", "sketch": "s", "operation": "NEW", "axis": axis, **more}]}


def test_ring_turns_about_a_helper_line(onshape):
    make(onshape)
    assert call(server.onshape_build_part, DID, ring(), dry_run=False)["status"] == "ok"
    sent = [b["feature"] for _, _, b in onshape.sent]
    assert [f["featureType"] for f in sent] == ["newSketch", "newSketch", "revolve"]
    axis = next(json.dumps(p) for p in sent[2]["parameters"] if p["parameterId"] == "axis")
    assert "F2" in axis and "F1" in json.dumps(sent[2]["parameters"])


@pytest.mark.parametrize("plan", [
    ring(axis="Y"), ring("Top"), ring(center=(3, 0)), ring(axis="W"), ring(axis=[]), ring(axis_edge=0),
    ring({"plane": "Front", "offset": 1})])
def test_bad_rings_send_nothing(onshape, plan):
    make(onshape)
    assert call(server.onshape_build_part, DID, plan, dry_run=False)["stage"] == "input"
    assert onshape.sent == []


def test_revolve_needs_an_axis_and_checks_every_shape():
    plan = ring()
    del plan["features"][1]["axis"]
    with pytest.raises(authoring.PlanError):
        authoring.check_plan(plan)
    plan = ring()
    plan["features"][0]["shapes"].append({"kind": "circle", "center": [-2, 40], "diameter": 10})
    with pytest.raises(authoring.PlanError):
        authoring.check_plan(plan)
