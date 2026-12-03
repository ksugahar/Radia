"""Build native, parametric parts in private Onshape documents made by this server.

A plan is checked completely before the first request. Lengths are in mm. An expression is a number (mm), or
"#name" and "12 mm" with + - * /, parentheses and plain factors: "#w/2 - 10 mm".
"""

import ast
import json
import math
import os
import re
from pathlib import Path

from .discovery import ID

NAME = re.compile(r"[A-Za-z][A-Za-z0-9_]{0,31}")
PLANES = {"Top", "Front", "Right"}
OPERATIONS = {"NEW", "ADD", "REMOVE"}
AXES = {"X", "Y", "Z"}
SOLIDS = {"extrude", "revolve", "sweep"}


class PlanError(ValueError):
    """The plan or an input is wrong; nothing was sent."""


# --- ledger: the only documents that may be written to ---
def _ledger_path():
    return Path(os.environ.get("ONSHAPE_AUTHORING_LEDGER")
                or Path.home() / ".radia-mcp" / "onshape_documents.json")


def owned_documents():
    path = _ledger_path()
    return json.loads(path.read_text(encoding="utf-8")) if path.exists() else {}


def record_document(document_id, entry):
    path = _ledger_path()
    path.parent.mkdir(parents=True, exist_ok=True)
    rows = {**owned_documents(), document_id: entry}
    tmp = path.with_suffix(".tmp")
    tmp.write_text(json.dumps(rows, indent=1) + "\n", encoding="utf-8")
    tmp.replace(path)


def owned(document_id):
    entry = owned_documents().get(document_id) if ID.fullmatch(document_id) else None
    if entry is None:
        raise PlanError("This server may write only to documents made by onshape_create_document.")
    return entry


def owned_part(document_id, part=""):
    """The Part Studio of a part; the first one of the document has no name."""
    entry = owned(document_id)
    if part == "":
        return entry
    row = entry.get("parts", {}).get(part) if isinstance(part, str) else None
    if row is None:
        raise PlanError(f"No part {part!r} in this document; make it with onshape_add_part.")
    return {**entry, **row, "part": part}


def record_variables(document_id, entry, names):
    current = owned(document_id)
    if entry.get("part"):
        parts = current["parts"]
        current["parts"] = {**parts, entry["part"]: {**parts[entry["part"]], "variables": names}}
    else:
        current = {**current, "variables": names}
    record_document(document_id, current)


# --- expressions ---
_OPS = {ast.Add: lambda a, b: a + b, ast.Sub: lambda a, b: a - b,
        ast.Mult: lambda a, b: a * b, ast.Div: lambda a, b: a / b}


def evaluate(expression, variables):
    """Value in mm. Parsed, never executed. Units are tracked as Onshape does, and the text is sent unchanged."""
    if isinstance(expression, bool) or not isinstance(expression, (int, float, str)):
        raise PlanError("A dimension must be a number or an expression.")
    source = str(expression)
    if len(source) > 200 or not re.fullmatch(r"[\w#.+\-*/() ]+", source, re.ASCII):
        raise PlanError(f"Cannot read the expression {expression!r}.")
    names = set(re.findall(r"#(\w+)", source))
    for name in names:
        if name not in variables:
            raise PlanError(f"Unknown variable #{name}.")
    text = re.sub(r"(?<![\w.])(\d+(?:\.\d+)?)\s*mm\b", r"(\1*_mm)", source)
    text = re.sub(r"#(\w+)", r"_v_\1", text)
    try:
        tree = ast.parse(text.strip(), mode="eval").body
    except (SyntaxError, ValueError, RecursionError):
        raise PlanError(f"Cannot read the expression {expression!r}.") from None

    def walk(node):
        """(value, power of length)"""
        if isinstance(node, ast.Constant) and type(node.value) in (int, float):
            return float(node.value), 0
        if isinstance(node, ast.Name) and node.id == "_mm":
            return 1.0, 1
        if isinstance(node, ast.Name) and node.id.startswith("_v_") and node.id[3:] in names:
            return variables[node.id[3:]], 1
        if isinstance(node, ast.UnaryOp) and isinstance(node.op, (ast.USub, ast.UAdd)):
            v, p = walk(node.operand)
            return (-v if isinstance(node.op, ast.USub) else v), p
        if isinstance(node, ast.BinOp) and type(node.op) in _OPS:
            (a, p), (b, q) = walk(node.left), walk(node.right)
            if isinstance(node.op, (ast.Add, ast.Sub)) and p != q:
                raise PlanError(f"{expression!r} adds a length to a plain number; write mm.")
            try:
                value = _OPS[type(node.op)](a, b)
            except (ZeroDivisionError, OverflowError):
                raise PlanError(f"Cannot compute {expression!r}.") from None
            return value, p + q if isinstance(node.op, ast.Mult) else p - q if isinstance(node.op, ast.Div) else p
        raise PlanError(f"Only numbers, #names and + - * / are allowed: {expression!r}.")

    value, power = walk(tree)
    if power != 1 and (power != 0 or names or "mm" in source):
        raise PlanError(f"{expression!r} is not a length.")
    if not math.isfinite(value) or abs(value) > 500000:
        raise PlanError(f"{expression!r} is outside +-500 m.")
    return value


def onshape_text(expression):
    """The expression as Onshape reads it: unchanged, except that a plain number is in mm."""
    text = format(expression, ".17g") if isinstance(expression, float) else str(expression).strip()
    return text if "#" in text or "mm" in text else f"({text}) * 1 mm"


# --- Onshape feature JSON ---
def _quantity(parameter, expression):
    return {"btType": "BTMParameterQuantity-147", "parameterId": parameter, "expression": expression}


def _enum(parameter, name, value):
    return {"btType": "BTMParameterEnum-145", "parameterId": parameter, "enumName": name, "value": value}


def _boolean(parameter, value):
    return {"btType": "BTMParameterBoolean-144", "parameterId": parameter, "value": value}


def _queries(parameter, *queries):
    rows = [q if isinstance(q, dict) else {"btType": "BTMIndividualQuery-138", "queryString": f"query={q};"}
            for q in queries]
    return {"btType": "BTMParameterQueryList-148", "parameterId": parameter, "queries": rows}


def _string(parameter, value):
    return {"btType": "BTMParameterString-149", "parameterId": parameter, "value": value}


def _feature(kind, name, parameters):
    return {"btType": "BTMFeature-134", "featureType": kind, "name": name, "parameters": parameters}


def _plane(name):
    return f'qCreatedBy(makeId("{name}"), EntityType.FACE)'


def variable_feature(name, expression):
    return _feature("assignVariable", name, [
        _enum("variableType", "VariableType", "LENGTH"), _string("name", name),
        _quantity("lengthValue", onshape_text(expression)),
        _quantity("value", onshape_text(expression))])


def _constraint(kind, name, *parameters):
    return {"btType": "BTMSketchConstraint-2", "constraintType": kind, "entityId": name, "parameters": list(parameters)}


def _line(name, a, b):
    length = math.dist(a, b)
    return {"btType": "BTMSketchCurveSegment-155", "entityId": name, "startPointId": f"{name}.start",
            "endPointId": f"{name}.end", "startParam": 0.0, "endParam": length / 1e3, "isConstruction": False,
            "geometry": {"btType": "BTCurveGeometryLine-117", "pntX": a[0] / 1e3, "pntY": a[1] / 1e3,
                         "dirX": (b[0] - a[0]) / length, "dirY": (b[1] - a[1]) / length}}


def _arc(name, a, b, center, clockwise):
    """Always written counterclockwise; a clockwise edge is the same arc with its ends swapped."""
    if clockwise:
        a, b = b, a
    t0 = math.atan2(a[1] - center[1], a[0] - center[0])
    t1 = math.atan2(b[1] - center[1], b[0] - center[0])
    if t1 <= t0:
        t1 += 2 * math.pi
    return {"btType": "BTMSketchCurveSegment-155", "entityId": name, "startPointId": f"{name}.start",
            "endPointId": f"{name}.end", "centerId": f"{name}.center", "startParam": t0, "endParam": t1,
            "isConstruction": False,
            "geometry": {"btType": "BTCurveGeometryCircle-115", "radius": math.dist(a, center) / 1e3,
                         "xCenter": center[0] / 1e3, "yCenter": center[1] / 1e3, "xDir": 1.0, "yDir": 0.0,
                         "clockwise": False}}


def _arc_area(a, b, center, clockwise):
    """Signed area between the chord and the arc; add it to the shoelace area."""
    turn = math.atan2(b[1] - center[1], b[0] - center[0]) - math.atan2(a[1] - center[1], a[0] - center[0])
    turn = -((-turn) % (2 * math.pi)) if clockwise else turn % (2 * math.pi)
    return 0.5 * math.dist(a, center) ** 2 * (turn - math.sin(turn))


def _arc_extremes(a, b, center, clockwise, direction):
    """The points of the arc farthest along +direction and -direction, where they lie inside the arc."""
    if clockwise:
        a, b = b, a
    angle = lambda p: math.atan2(p[1] - center[1], p[0] - center[0])
    span, radius, length = (angle(b) - angle(a)) % (2 * math.pi), math.dist(a, center), math.hypot(*direction)
    points = [tuple(m + sign * radius * d / length for m, d in zip(center, direction)) for sign in (1, -1)]
    return [p for p in points if (angle(p) - angle(a)) % (2 * math.pi) <= span]


def _at(sketch_id, point, expressions, values, keep=(0, 1)):
    """Fix a sketch point by its signed distances from the origin."""
    out = []
    rows = zip(("HORIZONTAL", "VERTICAL"), ("VERTICAL", "HORIZONTAL"), expressions, values)
    for axis, (direction, alignment, expression, value) in enumerate(rows):
        if axis not in keep:
            continue
        name = f"{point}.{direction.lower()}"
        ends = (_string("localFirst", point), _queries("externalSecond", 'qCreatedBy(makeId("Origin"), EntityType.VERTEX)'))
        if value == 0:
            out.append(_constraint(alignment, name, *ends))
            continue
        text = onshape_text(expression)
        out.append(_constraint("DISTANCE", name, *ends, _enum("direction", "DimensionDirection", direction),
                               _quantity("length", text if value > 0 else f"-({text})")))
    return out


def sketch_feature(row, variables, plane=None):
    entities, constraints = [], []
    v = lambda e: evaluate(e, variables)
    for k, shape in enumerate(row["shapes"]):
        tag = f"{row['id']}_{k}"
        kind = shape["kind"]
        if kind == "circle":
            x, y = (v(e) for e in shape["center"])
            entities.append({"btType": "BTMSketchCurve-4", "entityId": tag, "centerId": f"{tag}.center",
                             "isConstruction": False,
                             "geometry": {"btType": "BTCurveGeometryCircle-115", "radius": v(shape["diameter"]) / 2e3,
                                          "xCenter": x / 1e3, "yCenter": y / 1e3, "xDir": 1.0, "yDir": 0.0,
                                          "clockwise": False}})
            constraints.append(_constraint("DIAMETER", f"{tag}.d", _string("localFirst", tag),
                                           _quantity("length", onshape_text(shape["diameter"]))))
            constraints += _at(row["id"], f"{tag}.center", shape["center"], (x, y))
            continue
        points = shape["points"]
        xy = [tuple(v(e) for e in p) for p in points]
        n, closed = len(points), kind != "open_path"
        arcs = {arc["edge"]: arc for arc in shape.get("arcs", [])}
        end = lambda i, first: f"{tag}_{i}." + ("start" if first != (i in arcs and arcs[i]["clockwise"]) else "end")
        for i in range(n):
            before, keep = arcs.get((i - 1) % n if closed else i - 1), (0, 1)
            last = not closed and i == n - 1  # the free end has no edge of its own
            if last:
                pass
            elif i in arcs:
                center = tuple(v(e) for e in arcs[i]["center"])
                entities.append(_arc(f"{tag}_{i}", xy[i], xy[(i + 1) % n], center, arcs[i]["clockwise"]))
                constraints += _at(row["id"], f"{tag}_{i}.center", arcs[i]["center"], center)
            else:
                entities.append(_line(f"{tag}_{i}", xy[i], xy[(i + 1) % n]))
            if before:
                # the arc before already fixes this point in one direction: keep the dimension along its tangent
                c = tuple(v(e) for e in before["center"])
                keep = (0,) if abs(xy[i][1] - c[1]) > abs(xy[i][0] - c[0]) else (1,)
            if closed or i < n - 2:
                constraints.append(_constraint("COINCIDENT", f"{tag}_{i}.join", _string("localFirst", end(i, False)),
                                               _string("localSecond", end((i + 1) % n, True))))
            constraints += _at(row["id"], end(i - 1, False) if last else end(i, True), points[i], xy[i], keep)
    return {"btType": "BTMSketch-151", "featureType": "newSketch", "name": row["id"],
            "parameters": [_queries("sketchPlane", plane or _plane(row["plane"]))],
            "entities": entities, "constraints": constraints}


def _profile(feature_id):
    return {"btType": "BTMIndividualSketchRegionQuery-140", "featureId": feature_id}


def _axis_query(row, ids):
    helper = ids[f"{row['id']} axis"]
    return f'sketchEntityQuery(makeId("{helper}"), EntityType.EDGE, "axis")'


def feature_json(row, variables, ids):
    kind = row["type"]
    text = lambda key: onshape_text(row[key])
    if kind == "sketch":
        return sketch_feature(row, variables, _plane(ids[f"{row['id']} plane"]) if "offset" in row else None)
    if kind in ("extrude", "revolve"):
        common = [_enum("bodyType", "ExtendedToolBodyType", "SOLID"),
                  _enum("operationType", "NewBodyOperationType", row["operation"]),
                  _queries("entities", _profile(ids[row["sketch"]])), _boolean("defaultScope", True)]
        if kind == "extrude":
            through = row.get("depth") == "through"
            end = [_enum("endBound", "BoundingType", "THROUGH_ALL" if through else "BLIND")]
            if not through:
                end.append(_quantity("depth", text("depth")))
            return _feature("extrude", row["id"], common + end + [
                _boolean("oppositeDirection", bool(row.get("opposite", False)))])
        if "axis" in row:
            edge = _axis_query(row, ids)
        else:
            edge = f'sketchEntityQuery(makeId("{ids[row["sketch"]]}"), EntityType.EDGE, "{row["sketch"]}_0_{row["axis_edge"]}")'
        return _feature("revolve", row["id"], common + [_queries("axis", edge),
                                                        _enum("revolveType", "RevolveType", "FULL")])
    if kind == "sweep":
        return _feature("sweep", row["id"], [
            _enum("bodyType", "ExtendedToolBodyType", "SOLID"),
            _enum("operationType", "NewBodyOperationType", row["operation"]),
            _queries("profiles", _profile(ids[row["profile"]])),
            # only the lines: a closed sketch also makes a face, whose edges would be taken twice
            _queries("path", f'qBodyType(qCreatedBy(makeId("{ids[row["path"]]}"), EntityType.EDGE), BodyType.WIRE)'),
            _boolean("extendToFullPath", False), _boolean("defaultScope", True)])
    if kind in ("fillet", "chamfer"):
        edges = f'qCreatedBy(makeId("{ids[row["of"]]}"), EntityType.EDGE)'
        if row.get("parallel_to"):
            vector = {"X": "1, 0, 0", "Y": "0, 1, 0", "Z": "0, 0, 1"}[row["parallel_to"]]
            edges = f"qParallelEdges({edges}, vector({vector}))"
        if kind == "chamfer":
            return _feature("chamfer", row["id"], [_queries("entities", edges), _enum(
                "chamferType", "ChamferType", "EQUAL_OFFSETS"), _quantity("width", text("width"))])
        return _feature("fillet", row["id"], [_queries("entities", edges), _quantity("radius", text("radius"))])
    if kind == "shell":
        caps = ["START", "END"] if row["open"] == "both" else [row["open"].upper()]
        faces = [f'qCapEntity(makeId("{ids[row["of"]]}"), CapType.{cap}, EntityType.FACE)' for cap in caps]
        return _feature("shell", row["id"], [_queries("entities", *faces), _quantity("thickness", text("thickness")),
                                             _boolean("oppositeDirection", False)])
    if kind == "mirror":
        return _feature("mirror", row["id"], [
            _enum("patternType", "MirrorType", "FEATURE"),
            {"btType": "BTMParameterFeatureList-1749", "parameterId": "instanceFunction",
             "featureIds": [ids[f] for f in row["features"]]},
            _queries("mirrorPlane", _plane(row["plane"]))])
    if kind == "circular_pattern":
        return _feature("circularPattern", row["id"], [
            _enum("patternType", "PatternType", "FEATURE"),
            {"btType": "BTMParameterFeatureList-1749", "parameterId": "instanceFunction",
             "featureIds": [ids[f] for f in row["features"]]},
            _queries("axis", _axis_query(row, ids)),
            _quantity("angle", "360 deg"), _quantity("instanceCount", str(row["count"])), _boolean("equalSpace", True)])
    # linear pattern of features along the normal of a default plane; the Front normal is -Y
    normal = {"X": "Right", "Y": "Front", "Z": "Top"}[row["direction"]]
    return _feature("linearPattern", row["id"], [
        _enum("patternType", "PatternType", "FEATURE"),
        {"btType": "BTMParameterFeatureList-1749", "parameterId": "instanceFunction",
         "featureIds": [ids[f] for f in row["features"]]},
        _queries("directionOne", _plane(normal)), _quantity("distance", text("spacing")),
        _quantity("instanceCount", str(row["count"])),
        _boolean("oppositeDirection", bool(row.get("opposite", False)) != (row["direction"] == "Y"))])


def helper_feature(row, variables):
    """(name, feature) that must come before this row: an offset plane or the line to turn about; or None."""
    if row["type"] == "sketch" and "offset" in row:
        name, value = f"{row['id']} plane", evaluate(row["offset"], variables)
        text = onshape_text(row["offset"])
        return name, _feature("cPlane", name, [
            _queries("entities", _plane(row["plane"])), _enum("cplaneType", "CPlaneType", "OFFSET"),
            _quantity("offset", text if value >= 0 else f"-({text})"),
            # offsets follow +X, +Y, +Z; the Front normal is -Y
            _boolean("oppositeDirection", (value < 0) != (row["plane"] == "Front"))])
    if row["type"] in ("circular_pattern", "revolve") and "axis" in row:
        name = f"{row['id']} axis"
        plane, tip = {"X": ("Top", (10, 0)), "Y": ("Top", (0, 10)), "Z": ("Front", (0, 10))}[row["axis"]]
        return name, {"btType": "BTMSketch-151", "featureType": "newSketch", "name": name,
                      "parameters": [_queries("sketchPlane", _plane(plane))], "entities": [_line("axis", (0, 0), tip)],
                      "constraints": _at(name, "axis.start", (0, 0), (0, 0)) + _at(name, "axis.end", tip, tip)}
    return None


def plan_steps(checked, variables, ids):
    """(type, name, make) in order; make() needs the ids of the earlier steps."""
    steps = [("variable", n, lambda n=n, e=e: variable_feature(n, e)) for n, e in checked["variables"].items()]
    for row in checked["features"]:
        helper = helper_feature(row, variables)
        if helper:
            steps.append(("helper", helper[0], lambda f=helper[1]: f))
        steps.append((row["type"], row["id"], lambda r=row: feature_json(r, variables, ids)))
    return steps


# --- plan check ---
_KEYS = {
    "sketch": ({"type", "id", "plane", "shapes"}, set()),
    "extrude": ({"type", "id", "sketch", "operation", "depth"}, {"opposite"}),
    "revolve": ({"type", "id", "sketch", "operation"}, {"axis_edge", "axis"}),
    "fillet": ({"type", "id", "of", "radius"}, {"parallel_to"}),
    "sweep": ({"type", "id", "profile", "path", "operation"}, set()),
    "chamfer": ({"type", "id", "of", "width"}, {"parallel_to"}),
    "shell": ({"type", "id", "of", "thickness", "open"}, set()),
    "mirror": ({"type", "id", "features", "plane"}, set()),
    "circular_pattern": ({"type", "id", "features", "axis", "count"}, set()),
    "linear_pattern": ({"type", "id", "features", "direction", "spacing", "count"}, {"opposite"}),
}


def _need(condition, message):
    if not condition:
        raise PlanError(message)


def _positive(row, key, variables):
    _need(evaluate(row[key], variables) > 0, f"{row.get('id', key)}: {key} must be positive.")


def _pair(value, what):
    _need(isinstance(value, (list, tuple)) and len(value) == 2, f"{what} must be two values.")


def _check_arcs(name, arcs, xy, variables, closed):
    _need(isinstance(arcs, list) and arcs, f"{name}: a path needs arcs.")
    out, used = [], set()
    for arc in arcs:
        _need(isinstance(arc, dict) and {"edge", "center"} <= set(arc) <= {"edge", "center", "clockwise"},
              f"{name}: an arc needs edge and center, and may have clockwise.")
        k = arc["edge"]
        _need(type(k) is int and 0 <= k < len(xy) - (not closed) and k not in used, f"{name}: bad arc edge {k!r}.")
        used.add(k)
        _need(type(arc.get("clockwise", False)) is bool, f"{name}: clockwise must be true or false.")
        _pair(arc["center"], "center")
        center = tuple(evaluate(e, variables) for e in arc["center"])
        r, q = math.dist(xy[k], center), math.dist(xy[(k + 1) % len(xy)], center)
        _need(r > 1e-5 and abs(r - q) <= 1e-6 * r, f"{name}: both ends of arc {k} must be equally far from its center.")
        out.append({"edge": k, "center": arc["center"], "clockwise": arc.get("clockwise", False)})
    _need(not closed or len(used) < len(xy), f"{name}: a path needs at least one straight edge; use a circle.")
    return out


def _check_sketch(row, variables):
    if isinstance(row["plane"], dict):
        _need(set(row["plane"]) == {"plane", "offset"}, f"{row['id']}: a plane object needs plane and offset.")
        row = {**row, **row["plane"]}
        evaluate(row["offset"], variables)
    _need(isinstance(row["plane"], str) and row["plane"] in PLANES, f"{row['id']}: plane must be Top, Front or Right.")
    _need(isinstance(row["shapes"], list) and 1 <= len(row["shapes"]) <= 100, f"{row['id']}: give 1 to 100 shapes.")
    shapes = []
    for shape in row["shapes"]:
        _need(isinstance(shape, dict), f"{row['id']}: a shape must be an object.")
        kind = shape.get("kind")
        if kind == "circle":
            _need(set(shape) == {"kind", "center", "diameter"}, f"{row['id']}: a circle needs center and diameter.")
            _pair(shape["center"], "center")
            _positive(shape, "diameter", variables)
            for e in shape["center"]:
                evaluate(e, variables)
        elif kind == "rectangle":
            _need(set(shape) == {"kind", "center", "size"}, f"{row['id']}: a rectangle needs center and size.")
            _pair(shape["center"], "center")
            _pair(shape["size"], "size")
            for e in shape["size"]:
                _need(evaluate(e, variables) > 0, f"{row['id']}: size must be positive.")
            for e in shape["center"]:
                evaluate(e, variables)
            # plain numbers become text with mm, so that sums stay lengths
            c, s = ([onshape_text(e) for e in shape[k]] for k in ("center", "size"))
            c = [None if evaluate(e, variables) == 0 else t for e, t in zip(shape["center"], c)]
            corner = lambda i, sign: (f"{sign}({s[i]})/2" if c[i] is None else f"({c[i]}) {sign} ({s[i]})/2")
            shape = {"kind": "polygon", "points": [[corner(0, a), corner(1, b)] for a, b in
                                                   (("-", "-"), ("+", "-"), ("+", "+"), ("-", "+"))]}
            shape["points"] = [[e.removeprefix("+") for e in p] for p in shape["points"]]
            xy = [tuple(evaluate(e, variables) for e in p) for p in shape["points"]]
            _need(all(math.dist(q, r) > 1e-5 for q, r in zip(xy, xy[1:] + xy[:1])), f"{row['id']}: the rectangle is too thin.")
        elif kind in ("polygon", "path"):
            keys, least = ({"kind", "points"}, 3) if kind == "polygon" else ({"kind", "points", "arcs"}, 2)
            _need(set(shape) == keys and isinstance(shape["points"], list)
                  and least <= len(shape["points"]) <= 100, f"{row['id']}: a {kind} needs {sorted(keys)}, {least} to 100 points.")
            for p in shape["points"]:
                _pair(p, "point")
            xy = [tuple(evaluate(e, variables) for e in p) for p in shape["points"]]
            _need(all(math.dist(a, b) > 1e-5 for a, b in zip(xy, xy[1:] + xy[:1])),
                  f"{row['id']}: two neighbouring points coincide.")
            area = 0.5 * sum(a[0] * b[1] - b[0] * a[1] for a, b in zip(xy, xy[1:] + xy[:1]))
            if kind == "path":
                shape = {**shape, "arcs": _check_arcs(row["id"], shape["arcs"], xy, variables, True)}
                area += sum(_arc_area(xy[k], xy[(k + 1) % len(xy)], tuple(evaluate(e, variables) for e in a["center"]),
                                      a["clockwise"]) for a in shape["arcs"] for k in [a["edge"]])
            _need(abs(area) > 1e-8, f"{row['id']}: the polygon has no area.")
        elif kind == "open_path":
            _need({"kind", "points"} <= set(shape) <= {"kind", "points", "arcs"} and isinstance(shape["points"], list)
                  and 2 <= len(shape["points"]) <= 100, f"{row['id']}: an open_path needs 2 to 100 points.")
            for p in shape["points"]:
                _pair(p, "point")
            xy = [tuple(evaluate(e, variables) for e in p) for p in shape["points"]]
            _need(all(math.dist(a, b) > 1e-5 for a, b in zip(xy, xy[1:])), f"{row['id']}: two neighbouring points coincide.")
            if "arcs" in shape:
                shape = {**shape, "arcs": _check_arcs(row["id"], shape["arcs"], xy, variables, False)}
        else:
            raise PlanError(f"{row['id']}: unknown shape {kind!r}.")
        shapes.append(shape)
    return {**row, "shapes": shapes}


def _is_closed(sketch):
    return all(shape["kind"] != "open_path" for shape in sketch["shapes"])


def _check_operation(row, seen):
    _need(row["operation"] in OPERATIONS, f"{row['id']}: operation must be NEW, ADD or REMOVE.")
    _need(row["operation"] == "NEW" or any(r["type"] in SOLIDS for r in seen.values()),
          f"{row['id']}: there is no body yet, use NEW.")


def _outline(shape, direction, variables):
    """Corner points, and the points of circles and arcs farthest along +-direction."""
    pair = lambda p: tuple(evaluate(e, variables) for e in p)
    if shape["kind"] == "circle":
        center, radius, length = pair(shape["center"]), evaluate(shape["diameter"], variables) / 2, math.hypot(*direction)
        return [tuple(m + sign * radius * d / length for m, d in zip(center, direction)) for sign in (1, -1)]
    xy = [pair(p) for p in shape["points"]]
    out = list(xy)
    for arc in shape.get("arcs", []):
        k = arc["edge"]
        out += _arc_extremes(xy[k], xy[(k + 1) % len(xy)], pair(arc["center"]), arc["clockwise"], direction)
    return out


def _check_revolve(row, sketch, variables):
    name = row["id"]
    _need(("axis" in row) != ("axis_edge" in row), f"{name}: give axis or axis_edge, not both.")
    if "axis" in row:
        _need(isinstance(row["axis"], str) and row["axis"] in AXES, f"{name}: axis must be X, Y or Z.")
        in_plane = {"Top": "XY", "Front": "XZ", "Right": "YZ"}[sketch["plane"]]
        _need("offset" not in sketch and row["axis"] in in_plane, f"{name}: the axis must lie in the sketch plane.")
        a, b = (0.0, 0.0), ((1.0, 0.0) if in_plane.index(row["axis"]) == 0 else (0.0, 1.0))
    else:
        shape = sketch["shapes"][0]
        _need(shape["kind"] in ("polygon", "path") and type(row["axis_edge"]) is int
              and 0 <= row["axis_edge"] < len(shape["points"]),
              f"{name}: axis_edge must be an edge number of the sketch's first shape, a polygon or path.")
        _need(all(arc["edge"] != row["axis_edge"] for arc in shape.get("arcs", [])), f"{name}: the axis edge must be straight.")
        a, b = (tuple(evaluate(e, variables) for e in shape["points"][(row["axis_edge"] + k) % len(shape["points"])])
                for k in (0, 1))
    normal = (a[1] - b[1], b[0] - a[0])
    for shape in sketch["shapes"]:
        side = [normal[0] * (q[0] - a[0]) + normal[1] * (q[1] - a[1]) for q in _outline(shape, normal, variables)]
        _need(min(side) >= -1e-9 or max(side) <= 1e-9, f"{name}: the profile crosses the axis.")


def check_plan(plan):
    """The plan with rectangles written as polygons, and its variable values in mm; PlanError if anything is wrong."""
    _need(isinstance(plan, dict) and set(plan) <= {"variables", "features"}, "A plan has variables and features.")
    variables = {}
    given = plan.get("variables", {})
    _need(isinstance(given, dict), "variables must be an object.")
    for name, expression in given.items():
        _need(isinstance(name, str) and NAME.fullmatch(name), f"Bad variable name {name!r}.")
        variables[name] = evaluate(expression, variables)
    rows = plan.get("features")
    _need(isinstance(rows, list) and 1 <= len(rows) <= 100, "Give 1 to 100 features.")
    seen, out = {}, []
    for row in rows:
        _need(isinstance(row, dict) and row.get("type") in _KEYS, "Unknown feature type.")
        required, optional = _KEYS[row["type"]]
        _need(required <= set(row) <= required | optional,
              f"{row['type']} needs {sorted(required)} and may have {sorted(optional)}.")
        name = row["id"]
        _need(isinstance(name, str) and NAME.fullmatch(name), f"Bad id {name!r}.")
        _need(name not in seen and name not in variables, f"The id {name} is used twice.")
        kind = row["type"]
        if kind == "sketch":
            row = _check_sketch(row, variables)
        elif kind == "sweep":
            for key in ("profile", "path"):
                _need(isinstance(row[key], str) and seen.get(row[key], {}).get("type") == "sketch",
                      f"{name}: no earlier sketch {row[key]!r}.")
            _need(row["profile"] != row["path"], f"{name}: profile and path must be different sketches.")
            _need(_is_closed(seen[row["profile"]]), f"{name}: the profile must be closed.")
            _need(len(seen[row["path"]]["shapes"]) == 1, f"{name}: the path sketch must have one shape.")
            _check_operation(row, seen)
        elif kind in ("extrude", "revolve"):
            _need(seen.get(row["sketch"], {}).get("type") == "sketch", f"{name}: no earlier sketch {row['sketch']!r}.")
            _need(_is_closed(seen[row["sketch"]]), f"{name}: the sketch must be closed.")
            _check_operation(row, seen)
            if kind == "extrude":
                if row["depth"] == "through":
                    _need(row["operation"] == "REMOVE", f"{name}: depth through is for REMOVE only.")
                else:
                    _positive(row, "depth", variables)
            else:
                _check_revolve(row, seen[row["sketch"]], variables)
        elif kind in ("fillet", "chamfer"):
            _need(seen.get(row["of"], {}).get("type") in SOLIDS, f"{name}: no earlier solid {row['of']!r}.")
            _need(row.get("parallel_to", "X") in AXES, f"{name}: parallel_to must be X, Y or Z.")
            _positive(row, "radius" if kind == "fillet" else "width", variables)
        elif kind == "shell":
            base = seen.get(row["of"], {})
            _need(base.get("type") == "extrude" and base["operation"] == "NEW", f"{name}: shell an earlier NEW extrude.")
            _need(row["open"] in ("start", "end", "both"), f"{name}: open must be start, end or both.")
            _positive(row, "thickness", variables)
        else:
            _need(isinstance(row["features"], list) and row["features"]
                  and all(seen.get(f, {}).get("type") in SOLIDS for f in row["features"]),
                  f"{name}: use earlier extrude, revolve or sweep features.")
            axis, allowed = {"linear_pattern": ("direction", AXES), "circular_pattern": ("axis", AXES),
                             "mirror": ("plane", PLANES)}[kind]
            _need(isinstance(row[axis], str) and row[axis] in allowed, f"{name}: {axis} must be one of {sorted(allowed)}.")
            if kind != "mirror":
                _need(type(row["count"]) is int and 2 <= row["count"] <= 1000, f"{name}: count must be 2 to 1000.")
            if kind == "linear_pattern":
                _positive(row, "spacing", variables)
        _need(type(row.get("opposite", False)) is bool, f"{name}: opposite must be true or false.")
        seen[name] = row
        out.append(row)
    return {"variables": given, "features": out}, variables


# --- requests ---
def create_document(request, name):
    reply = request("/documents", {"name": name, "isPublic": False})
    document_id, workspace = reply["id"], reply["defaultWorkspace"]["id"]
    if not ID.fullmatch(document_id) or not ID.fullmatch(workspace):
        raise ValueError("Unexpected document reply.")
    if reply.get("public") is not False:
        return {"status": "error", "stage": "privacy", "document_id": document_id,
                "error": "Onshape did not confirm that the document is private. It was not recorded, check it by hand."}
    elements = request(f"/documents/d/{document_id}/w/{workspace}/elements")
    studios = [e["id"] for e in elements if e.get("elementType") == "PARTSTUDIO"]
    if len(studios) != 1:
        raise ValueError("Expected one Part Studio.")
    entry = {"name": name, "workspace_id": workspace, "element_id": studios[0], "variables": {}}
    record_document(document_id, entry)
    return {"document_id": document_id, **entry, "public": False,
            "url": f"https://cad.onshape.com/documents/{document_id}/w/{workspace}/e/{studios[0]}"}


def confirm_private(request, document_id):
    """Read the document again before every write: someone may have made it public."""
    if request(f"/documents/{document_id}").get("public") is not False:
        raise PlanError("Onshape does not confirm that this document is private now. Nothing was written.")


def check_part_name(document_id, part):
    _need(isinstance(part, str) and NAME.fullmatch(part), f"Bad part name {part!r}.")
    _need(part not in owned(document_id).get("parts", {}), f"The part {part} exists already.")


def add_part(request, document_id, part):
    check_part_name(document_id, part)
    entry = owned(document_id)
    confirm_private(request, document_id)
    element_id = request(f"/partstudios/d/{document_id}/w/{entry['workspace_id']}", {"name": part})["id"]
    if not isinstance(element_id, str) or not ID.fullmatch(element_id):
        raise ValueError("Unexpected Part Studio reply.")
    entry = owned(document_id)
    record_document(document_id, {**entry, "parts": {**entry.get("parts", {}),
                                                     part: {"element_id": element_id, "variables": {}}}})
    return {"part": part, "element_id": element_id}


# --- assembly ---
def placement(row):
    """4x4 matrix by rows, lengths in m: turn about an axis through the origin, then move."""
    turn = row.get("rotate")
    angle = math.radians(turn["degrees"]) if turn else 0.0
    cos, sin = round(math.cos(angle), 15), round(math.sin(angle), 15)
    axis = turn["axis"] if turn else "Z"
    r = {"X": [[1, 0, 0], [0, cos, -sin], [0, sin, cos]], "Y": [[cos, 0, sin], [0, 1, 0], [-sin, 0, cos]],
         "Z": [[cos, -sin, 0], [sin, cos, 0], [0, 0, 1]]}[axis]
    return [float(x) for line, p in zip(r, row["position"]) for x in (*line, p / 1e3)] + [0.0, 0.0, 0.0, 1.0]


def check_instances(document_id, name, instances):
    number = lambda x: type(x) in (int, float) and math.isfinite(x)
    _need(isinstance(name, str) and name.strip() and len(name) <= 200, "Give the assembly a name of 1 to 200 characters.")
    _need(isinstance(instances, list) and 1 <= len(instances) <= 100, "Give 1 to 100 instances.")
    for k, row in enumerate(instances):
        _need(isinstance(row, dict) and {"part", "position"} <= set(row) <= {"part", "position", "rotate"},
              f"Instance {k} needs part and position, and may have rotate.")
        _need(isinstance(row["position"], (list, tuple)) and len(row["position"]) == 3
              and all(number(x) and abs(x) <= 500000 for x in row["position"]), f"Instance {k}: position is three numbers in mm.")
        if "rotate" in row:
            turn = row["rotate"]
            _need(isinstance(turn, dict) and set(turn) == {"axis", "degrees"} and isinstance(turn["axis"], str)
                  and turn["axis"] in AXES and number(turn["degrees"]) and abs(turn["degrees"]) <= 360,
                  f"Instance {k}: rotate needs axis (X, Y, Z) and degrees (up to 360).")
        _need(owned_part(document_id, row["part"])["variables"], f"Instance {k}: the part {row['part']!r} is not built yet.")


def _instance_ids(definition):
    return [i["id"] for i in definition["rootAssembly"]["instances"]]


def assemble(request, document_id, name, instances):
    check_instances(document_id, name, instances)
    confirm_private(request, document_id)
    entry = owned(document_id)
    at = f"/d/{document_id}/w/{entry['workspace_id']}"
    solids = {}
    for part in dict.fromkeys(row["part"] for row in instances):
        element = owned_part(document_id, part)["element_id"]
        rows = request(f"/parts{at}/e/{element}")
        _need(len(rows) == 1 and rows[0].get("bodyType") == "solid",
              f"The part {part!r} must be exactly one solid. Nothing was written.")
        solids[part] = (element, rows[0]["partId"])
    element_id = request(f"/assemblies{at}", {"name": name.strip()})["id"]
    if not isinstance(element_id, str) or not ID.fullmatch(element_id):
        raise ValueError("Unexpected assembly reply.")
    base, placed = f"/assemblies{at}/e/{element_id}", []
    for row in instances:
        element, part_id = solids[row["part"]]
        request(f"{base}/instances", {"documentId": document_id, "elementId": element, "partId": part_id,
                                      "isAssembly": False, "isWholePartStudio": False})
        new = [i for i in _instance_ids(request(base)) if i not in placed]
        if len(new) != 1:
            return {"status": "error", "stage": "assembly", "element_id": element_id, "placed": len(placed),
                    "error": "Onshape did not add exactly one instance. Stopped here."}
        placed += new
        request(f"{base}/occurrencetransforms", {"isRelative": False, "occurrences": [{"path": new}],
                                                 "transform": placement(row)})
    found = {o["path"][0]: o["transform"] for o in request(base)["rootAssembly"]["occurrences"] if len(o["path"]) == 1}
    rows = [{"part": row["part"], "instance_id": i, "placed_as_asked": i in found and len(found[i]) == 16 and all(
        abs(a - b) <= 1e-9 for a, b in zip(found[i], placement(row)))} for row, i in zip(instances, placed)]
    result = {"element_id": element_id, "instances": rows}
    if not all(r["placed_as_asked"] for r in rows):
        return {"status": "error", "stage": "assembly", "error": "A part is not where it was asked to be.", **result}
    return result


def _features_path(document_id, entry):
    return f"/partstudios/d/{document_id}/w/{entry['workspace_id']}/e/{entry['element_id']}/features"


def _call(feature):
    return {"btType": "BTFeatureDefinitionCall-1406", "feature": feature}


def _state(reply):
    return reply.get("featureState", {}).get("featureStatus")


def build_part(request, document_id, plan, entry):
    checked, variables = check_plan(plan)
    _need(not entry["variables"], "This Part Studio already has a part; make a new one with onshape_add_part.")
    confirm_private(request, document_id)
    path, ids, made, names = _features_path(document_id, entry), {}, [], {}
    steps = plan_steps(checked, variables, ids)
    try:
        for kind, name, make in steps:
            reply = request(path, _call(make()))
            feature_id, state = reply["feature"]["featureId"], _state(reply)
            if not isinstance(feature_id, str) or not re.fullmatch(r"[A-Za-z0-9_+/=-]{1,64}", feature_id):
                raise ValueError("Unexpected feature id.")
            ids[name] = feature_id
            made.append({"id": name, "type": kind, "feature_id": feature_id, "state": state})
            if kind == "variable":
                names[name] = feature_id
            if state != "OK":
                return {"status": "error", "stage": "feature", "features": made,
                        "error": f"{name} is {state}. Stopped here; later features were not sent."}
    except Exception as exc:
        exc.features_made = made
        raise
    finally:
        if made:
            record_variables(document_id, entry, names or {"": ""})
    return {"features": made}


def set_variables(request, document_id, values, entry):
    known = {k: v for k, v in entry["variables"].items() if k}
    _need(isinstance(values, dict) and values, "Give at least one variable.")
    for name, expression in values.items():
        _need(name in known, f"Unknown variable {name!r}.")
        _need("#" not in str(expression), "Give a number in mm.")
        _need(evaluate(expression, {}) > 0, f"{name} must be positive.")
    confirm_private(request, document_id)
    path, rows = _features_path(document_id, entry), []
    for name, expression in values.items():
        reply = request(f"{path}/featureid/{known[name]}",
                        _call({**variable_feature(name, expression), "featureId": known[name]}))
        rows.append({"variable": name, "state": _state(reply)})
        if rows[-1]["state"] != "OK":
            return {"status": "error", "stage": "feature", "variables": rows, "error": f"{name} is {rows[-1]['state']}."}
    listed = request(path)
    bad = sorted(k for k, s in listed.get("featureStates", {}).items() if s.get("featureStatus") != "OK")
    if bad:
        return {"status": "error", "stage": "feature", "variables": rows, "not_ok": bad,
                "error": "A feature broke after the change."}
    return {"variables": rows}


def check_part(request, document_id, expected, tolerance, entry):
    allowed = {"volume_mm3", "area_mm2", "bodies", "faces"}
    _need(isinstance(expected, dict) and expected and set(expected) <= allowed, f"expected may have {sorted(allowed)}.")
    _need(all(type(v) in (int, float) and math.isfinite(v) and v > 0 for v in expected.values()),
          "Expected values must be positive numbers.")
    _need(type(tolerance) in (int, float) and 0 < tolerance < 1, "tolerance must be between 0 and 1.")
    base = _features_path(document_id, entry)
    studio = base.removesuffix("/features")
    states = request(base).get("featureStates", {})
    bad = sorted(k for k, s in states.items() if s.get("featureStatus") != "OK")
    mass = [b for b in request(f"{studio}/massproperties?massAsGroup=false").get("bodies", {}).values()]
    details = request(f"{studio}/bodydetails").get("bodies", [])
    measured = {"volume_mm3": sum(b["volume"][0] for b in mass) * 1e9, "area_mm2": sum(b["periphery"][0] for b in mass) * 1e6,
                "bodies": len(details), "faces": sum(len(b.get("faces", [])) for b in details)}
    rows = {}
    for key, want in expected.items():
        got = measured[key]
        ok = got == want if key in ("bodies", "faces") else abs(got / want - 1) <= tolerance
        rows[key] = {"expected": want, "measured": got, "passed": bool(ok)}
    return {"passed": all(r["passed"] for r in rows.values()) and not bad, "checks": rows, "measured": measured,
            "features_not_ok": bad}


_HEADS = {".x_t": lambda h: b"**PARASOLID" in h, ".step": lambda h: h.lstrip().startswith(b"ISO-10303-21"),
          ".stp": lambda h: h.lstrip().startswith(b"ISO-10303-21"),
          ".sat": lambda h: re.match(rb"\d+[ \t]+\d+[ \t]+\d+[ \t]+\d+[ \t]*\r?\n", h.lstrip()) is not None}


def read_cad_file(path, max_bytes):
    _need(not str(path).startswith(("\\\\", "//")), "Give a local path, not a network share.")
    path = Path(path)
    check = _HEADS.get(path.suffix.lower())
    _need(check is not None and path.is_file(), "Give an existing .x_t, .step, .stp or .sat file.")
    _need(path.stat().st_size <= max_bytes, f"The file is larger than {max_bytes} bytes.")
    data = path.read_bytes()
    _need(check(data[:4096]), "The file content does not match its extension.")
    return path.name, data


def multipart(fields, filename, data, boundary):
    safe = re.sub(r"[^A-Za-z0-9._-]", "_", filename)
    parts = [f'--{boundary}\r\nContent-Disposition: form-data; name="{k}"\r\n\r\n{v}\r\n'.encode()
             for k, v in fields.items()]
    parts.append(f'--{boundary}\r\nContent-Disposition: form-data; name="file"; filename="{safe}"\r\n'
                 f"Content-Type: application/octet-stream\r\n\r\n".encode() + data + b"\r\n")
    return b"".join(parts) + f"--{boundary}--\r\n".encode()


def import_fields(filename):
    safe = re.sub(r"[^A-Za-z0-9._-]", "_", filename)
    return {"encodedFilename": safe, "translate": "true", "flattenAssemblies": "true",
            "allowFaultyParts": "false", "storeInDocument": "false"}
