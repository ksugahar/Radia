"""Build parametric parts from a JSON plan with build123d.

A plan is checked completely before anything is built. Lengths are in mm. An expression is a number (mm), or
"#name" and "12 mm" with + - * /, parentheses and plain factors: "#w/2 - 10 mm". Nothing in a plan is executed.
"""

import ast
import math
import re

NAME = re.compile(r"[A-Za-z][A-Za-z0-9_]{0,31}")
PLANES = {"Top", "Front", "Right"}
OPERATIONS = {"NEW", "ADD", "REMOVE"}
AXES = {"X", "Y", "Z"}
SOLIDS = {"extrude", "revolve", "sweep"}


class PlanError(ValueError):
    """The plan is wrong; nothing was built."""


class BuildError(ValueError):
    """A checked plan did not make the part."""


# --- expressions ---
_OPS = {ast.Add: lambda a, b: a + b, ast.Sub: lambda a, b: a - b,
        ast.Mult: lambda a, b: a * b, ast.Div: lambda a, b: a / b}


def evaluate(expression, variables):
    """Value in mm. Parsed, never executed. Units are tracked."""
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
                raise PlanError(f"{expression!r} adds a length to a plain number; write the number with mm, like '#r + 8 mm'.")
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


def length_text(expression):
    """The expression as text with a unit."""
    text = format(expression, ".17g") if isinstance(expression, float) else str(expression).strip()
    return text if "#" in text or "mm" in text else f"({text}) * 1 mm"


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
            c, s = ([length_text(e) for e in shape[k]] for k in ("center", "size"))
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
    _need(isinstance(plan, dict) and set(plan) <= {"variables", "features", "label"},
          "A plan has variables, features and an optional label.")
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
    label = plan.get("label")
    names = [label] if isinstance(label, str) else label
    _need(label is None or isinstance(label, (str, dict)) and names and all(
        isinstance(n, str) and NAME.fullmatch(n) for n in names), "label must be a name or {name: [x, y, z]}.")
    _need(label is None or len({n.lower() for n in names}) == len(names), "Two labels differ only by letter case.")
    if isinstance(label, dict):
        for name, point in label.items():
            _need(isinstance(point, list) and len(point) == 3, f"label {name}: give a point [x, y, z] inside the solid.")
            for value in point:
                evaluate(value, variables)
    return {"variables": given, "features": out}, variables


# --- build ---
def with_values(plan, values):
    """The plan with other numbers (mm) for some of its variables."""
    if not values:
        return plan
    _need(isinstance(plan, dict) and isinstance(plan.get("variables"), dict), "The plan has no variables.")
    for name, value in values.items():
        _need(name in plan["variables"], f"Unknown variable {name!r}.")
        _need(type(value) in (int, float) and math.isfinite(value), f"{name} must be a number in mm.")
    return {**plan, "variables": {**plan["variables"], **values}}


def _signature(edge):
    box = edge.bounding_box()
    return tuple(round(x, 5) for x in (*box.min, *box.max, edge.length, *(edge @ 0.5)))


class _Builder:
    def __init__(self, checked, variables):
        import build123d
        self.b, self.rows, self.variables = build123d, checked["features"], variables
        self.sketches, self.bodies, self.tools, self.made, self.ends = {}, [], {}, {}, {}

    def value(self, expression):
        return evaluate(expression, self.variables)

    def plane(self, sketch):
        offset = self.value(sketch["offset"]) if "offset" in sketch else 0.0
        origin, x, z = {"Top": ((0, 0, offset), (1, 0, 0), (0, 0, 1)), "Front": ((0, offset, 0), (1, 0, 0), (0, -1, 0)),
                        "Right": ((offset, 0, 0), (0, 1, 0), (1, 0, 0))}[sketch["plane"]]
        return self.b.Plane(origin, x, z)

    def wire(self, sketch, shape):
        b, point = self.b, lambda p: tuple(self.value(e) for e in p)
        if shape["kind"] == "circle":
            edges = [b.Edge.make_circle(self.value(shape["diameter"]) / 2, b.Plane((*point(shape["center"]), 0)))]
        else:
            xy, edges = [point(p) for p in shape["points"]], []
            arcs = {arc["edge"]: arc for arc in shape.get("arcs", [])}
            for k in range(len(xy) - (shape["kind"] == "open_path")):
                p, q = xy[k], xy[(k + 1) % len(xy)]
                if k not in arcs:
                    edges.append(b.Edge.make_line((*p, 0), (*q, 0)))
                    continue
                c = point(arcs[k]["center"])
                t = math.atan2(p[1] - c[1], p[0] - c[0])
                turn = (math.atan2(q[1] - c[1], q[0] - c[0]) - t) % (2 * math.pi)
                turn -= 2 * math.pi if arcs[k]["clockwise"] else 0
                r = math.dist(p, c)
                middle = (c[0] + r * math.cos(t + turn / 2), c[1] + r * math.sin(t + turn / 2), 0)
                edges.append(b.Edge.make_three_point_arc((*p, 0), middle, (*q, 0)))
        return b.Wire(edges).moved(self.plane(sketch).location)

    def faces(self, sketch):
        return [self.b.Face(self.wire(sketch, shape)) for shape in sketch["shapes"]]

    def axis(self, row):
        return {"X": self.b.Axis.X, "Y": self.b.Axis.Y, "Z": self.b.Axis.Z}[row]

    def joined(self, shapes):
        out = shapes[0]
        for shape in shapes[1:]:
            out = out + shape
        return list(out.solids())

    def apply(self, name, operation, tools):
        before = {_signature(e) for s in self.bodies for e in s.edges()}
        volume, size = self.volume(), len(self.bodies)
        if operation == "NEW":
            self.bodies += self.joined(tools)
        elif operation == "ADD":
            self.bodies = self.joined(self.bodies + tools)
        else:
            cut = []
            for body in self.bodies:
                for tool in tools:
                    body = body - tool
                cut += list(body.solids())
            self.bodies = cut
        if len(self.bodies) == size and abs(self.volume() - volume) <= 1e-9 * max(volume, 1e-9):
            raise BuildError("it changed nothing.")
        self.made[name] = {_signature(e) for s in self.bodies for e in s.edges()} - before

    def volume(self):
        return sum(s.volume for s in self.bodies)

    def tool(self, row):
        b, kind = self.b, row["type"]
        if kind == "sweep":
            path = self.sketches[row["path"]]
            return [b.sweep(f, path=self.wire(path, path["shapes"][0])) for f in self.faces(self.sketches[row["profile"]])]
        sketch = self.sketches[row["sketch"]]
        plane = self.plane(sketch)
        if kind == "revolve":
            if "axis" in row:
                axis = self.axis(row["axis"])
            else:
                points = sketch["shapes"][0]["points"]
                start, end = (plane.from_local_coords((*(self.value(e) for e in points[(row["axis_edge"] + i) % len(points)]), 0))
                              for i in (0, 1))
                axis = b.Axis(start, end - start)
            return [b.revolve(f, axis=axis) for f in self.faces(sketch)]
        z = plane.z_dir * (-1 if row.get("opposite") else 1)
        if row["depth"] == "through":
            box = [s.bounding_box() for s in self.bodies]
            corners = [b.Vector(x, y, w) for s in box for x in (s.min.X, s.max.X) for y in (s.min.Y, s.max.Y)
                       for w in (s.min.Z, s.max.Z)]
            depth = max(((c - plane.origin).dot(z) for c in corners), default=0) + 1
            if depth <= 1:
                raise BuildError("there is nothing to cut on that side.")
        else:
            depth = self.value(row["depth"])
            self.ends[row["id"]] = (plane.origin, plane.origin + z * depth, z)
        return [b.extrude(f, amount=depth, dir=z) for f in self.faces(sketch)]

    def copies(self, row, shape):
        b, kind = self.b, row["type"]
        if kind == "mirror":
            return [b.mirror(shape, about={"Top": b.Plane.XY, "Front": b.Plane.XZ, "Right": b.Plane.YZ}[row["plane"]])]
        if kind == "circular_pattern":
            return [shape.rotate(self.axis(row["axis"]), 360 * i / row["count"]) for i in range(1, row["count"])]
        step = self.axis(row["direction"]).direction * (self.value(row["spacing"]) * (-1 if row.get("opposite") else 1))
        return [shape.moved(b.Location(step * i)) for i in range(1, row["count"])]

    def edges(self, row):
        found, left = [], []
        for body in self.bodies:
            edges = body.edges()
            if "parallel_to" in row:
                edges = edges.filter_by(self.axis(row["parallel_to"]))
            edges = [e for e in edges if _signature(e) in self.made[row["of"]]]
            (found if edges else left).append((body, edges))
        if not found:
            raise BuildError("no edge of that feature is left to use.")
        return found, [body for body, _ in left]

    def feature(self, row):
        b, kind, name = self.b, row["type"], row["id"]
        if kind in SOLIDS:
            tools = self.tool(row)
            self.apply(name, row["operation"], tools)
            self.tools[name] = (row["operation"], tools)
        elif kind in ("fillet", "chamfer"):
            found, self.bodies = self.edges(row)
            for body, edges in found:
                done = (body.fillet(self.value(row["radius"]), edges) if kind == "fillet"
                        else body.chamfer(self.value(row["width"]), None, edges))
                self.bodies += list(done.solids())
        elif kind == "shell":
            start, end, z = self.ends[row["of"]]
            out, opened = [], 0
            for body in self.bodies:
                picked = [f for f in body.faces() if f.geom_type == b.GeomType.PLANE and any(
                    abs((f.center() - at).dot(z)) < 1e-6 and (f.normal_at(f.center()) - z * sign).length < 1e-6
                    for at, sign, side in ((start, -1, "start"), (end, 1, "end")) if row["open"] in (side, "both"))]
                opened += len(picked)
                out += list(b.offset(body, amount=-self.value(row["thickness"]), openings=picked).solids()) if picked else [body]
            if not opened:
                raise BuildError("the end face is gone.")
            self.bodies = out
        else:
            for source in row["features"]:
                operation, shapes = self.tools[source]
                self.apply(name, operation, [c for s in shapes for c in self.copies(row, s)])

    def run(self):
        steps = []
        for row in self.rows:
            if row["type"] == "sketch":
                self.sketches[row["id"]] = row
                continue
            try:
                self.feature(row)
                if not self.bodies or not all(s.is_valid and math.isfinite(s.volume) and s.volume > 0 for s in self.bodies):
                    raise BuildError("the result is not a valid solid.")
            except Exception as exc:
                raise BuildError(f"{row['id']} ({row['type']}): {exc}") from exc
            steps.append({"id": row["id"], "type": row["type"], "bodies": len(self.bodies), "volume_mm3": self.volume()})
        if not self.bodies:
            raise BuildError("The plan makes no body.")
        return self.bodies, steps


def build(plan, values=None):
    """(solids, one row per feature)"""
    return _Builder(*check_plan(with_values(plan, values))).run()


def apply_labels(plan, values, solids):
    """Name the solids as the plan's label says."""
    label = plan.get("label")
    if label is None:
        return
    if isinstance(label, str):
        if len(solids) != 1:
            raise BuildError(f"label is one name, but there are {len(solids)} solids; give {{name: [x, y, z]}}.")
        solids[0].label = label
        return
    from build123d import Vector
    _, variables = check_plan(with_values(plan, values))
    taken = {}
    for name, point in label.items():
        at = Vector(*(evaluate(v, variables) for v in point))
        found = [i for i, s in enumerate(solids) if s.is_inside(at)]
        if len(found) != 1:
            raise BuildError(f"label {name}: the point is inside {len(found)} solids, not one.")
        if found[0] in taken:
            raise BuildError(f"labels {taken[found[0]]} and {name} are on the same solid.")
        taken[found[0]] = name
    if len(taken) != len(solids):
        raise BuildError(f"{len(solids) - len(taken)} solids have no label.")
    for i, name in taken.items():
        solids[i].label = name


_EXPECTED = {"volume_mm3", "area_mm2", "bodies", "box_mm"}


def check_expected(expected, tolerance):
    _need(isinstance(expected, dict) and set(expected) <= _EXPECTED, f"expected may have {sorted(_EXPECTED)}.")
    _need(type(tolerance) in (int, float) and 0 < tolerance < 1, "tolerance must be between 0 and 1.")
    number = lambda v: type(v) in (int, float) and math.isfinite(v)
    for key, value in expected.items():
        if key == "box_mm":
            _need(isinstance(value, list) and len(value) == 6 and all(map(number, value)), "box_mm is [x0, y0, z0, x1, y1, z1].")
        else:
            _need(number(value) and value > 0, f"{key} must be a positive number.")


def measure(solids):
    boxes = [s.bounding_box() for s in solids]
    return {"volume_mm3": sum(s.volume for s in solids), "area_mm2": sum(s.area for s in solids), "bodies": len(solids),
            "box_mm": [min(getattr(x.min, a) for x in boxes) for a in "XYZ"] + [max(getattr(x.max, a) for x in boxes) for a in "XYZ"]}


def compare(measured, expected, tolerance):
    rows = {}
    for key, want in expected.items():
        got = measured[key]
        if key == "bodies":
            ok = got == want
        elif key == "box_mm":
            ok = all(abs(a - b) <= 1e-3 for a, b in zip(got, want))
        else:
            ok = abs(got / want - 1) <= tolerance
        rows[key] = {"expected": want, "measured": got, "passed": bool(ok)}
    return rows


def circular_edges(shape, radius=None, tolerance=1e-3):
    """Circles and arcs (mm), optionally only those of one radius."""
    from build123d import GeomType
    rows = []
    for index, edge in enumerate(shape.edges()):
        if edge.geom_type != GeomType.CIRCLE or (radius is not None and abs(edge.radius - radius) > tolerance):
            continue
        rows.append({"edge_index": index, "radius_mm": edge.radius, "center_mm": list(edge.arc_center),
                     "axis": list(edge.normal()), "length_mm": edge.length, "full_circle": bool(edge.is_closed)})
    return rows
