"""Build a recipe (radia-mcp build_plan) natively in Coreform Cubit, and write it as a named journal.

Blocks are the regions, sidesets the faces.  The numbers in a journal are those Cubit gives when the same commands run from an
empty model, so they hold for the Cubit version that wrote it.  Sketch, extrude, revolve, fillet, chamfer, patterns and mirror."""
import math

from ._check import name_mesh
from .meshes import from_cubit
from .model import need, number, usable
from .recipe import Recipe

SUPPORTED = {"fillet", "chamfer", "sketch", "extrude", "revolve", "linear_pattern", "circular_pattern", "mirror"}
FRAMES = {"Top": ((1,0,0),(0,1,0),(0,0,1)), "Front": ((1,0,0),(0,0,1),(0,-1,0)), "Right": ((0,1,0),(0,0,1),(1,0,0))}
AX = {"X": (1,0,0), "Y": (0,1,0), "Z": (0,0,1)}
n = lambda *v: " ".join(format(float(x) + 0.0, ".17g") for x in v)
ids = lambda v: " ".join(map(str, v))


class CubitBuilder:
    def __init__(self, cubit, plan_module, the_plan, values=None):
        self.c, self.plan = cubit, plan_module
        checked, self.vars = self.plan.check_plan(self.plan.with_values(the_plan, values))
        self.rows = checked["features"]
        bad = [r["type"] for r in self.rows if r["type"] not in SUPPORTED]
        if bad: raise self.plan.PlanError(f"not supported in Cubit yet: {sorted(set(bad))}")
        self.sk, self.tools, self.bodies, self.made, self.picked = {}, {}, [], {}, {}

    def cmd(self, text):
        before = self.c.get_error_count()
        ok = self.c.cmd(text)
        if ok is False or self.c.get_error_count() > before: raise self.plan.BuildError(f"Cubit refused: {text}")

    def val(self, e): return self.plan.evaluate(e, self.vars)
    def vols(self): return set(self.c.get_entities("volume"))
    def new(self, kind, text):
        old = set(self.c.get_entities(kind)); self.cmd(text)
        out = sorted(set(self.c.get_entities(kind)) - old)
        if not out: raise self.plan.BuildError(f"nothing was made: {text}")
        return out

    def frame(self, sk):
        x, y, z = FRAMES[sk["plane"]]
        off = self.val(sk["offset"]) if "offset" in sk else 0.0
        axis = {"Top": (0,0,1), "Front": (0,1,0), "Right": (1,0,0)}[sk["plane"]]     # offsets run along +X, +Y, +Z
        o = tuple(off * a for a in axis)
        return o, x, y, z

    def at(self, fr, p):
        o, x, y, _ = fr
        return tuple(o[i] + p[0]*x[i] + p[1]*y[i] for i in range(3))

    def face(self, sk, sh):
        fr = self.frame(sk); pair = lambda p: tuple(self.val(e) for e in p)
        if sh["kind"] == "circle":
            curves = self.new("curve", f"create curve arc radius {n(self.val(sh['diameter'])/2)} center location "
                              f"{n(*self.at(fr, pair(sh['center'])))} normal {n(*fr[3])}")
        else:
            xy = [pair(p) for p in sh["points"]]; arcs = {a["edge"]: a for a in sh.get("arcs", [])}
            v = [self.new("vertex", f"create vertex {n(*self.at(fr, p))}")[0] for p in xy]; curves = []
            for k in range(len(xy)):
                a, b = v[k], v[(k+1) % len(v)]
                if k not in arcs:
                    curves += self.new("curve", f"create curve vertex {a} vertex {b}"); continue
                c = pair(arcs[k]["center"]); m = self.new("vertex", f"create vertex {n(*self.at(fr, c))}")[0]
                s = -1 if arcs[k]["clockwise"] else 1
                curves += self.new("curve", f"create curve arc center vertex {m} {a} {b} radius {n(math.dist(xy[k], c))} normal {n(*(s*q for q in fr[3]))}")
                self.cmd(f"delete vertex {m}")
        return self.new("surface", f"create surface curve {ids(curves)}")[0]

    def make(self, row):
        """Fresh tool volumes for one extrude or revolve."""
        sk = self.sk[row["sketch"]]; fr = self.frame(sk); out = []
        for sh in sk["shapes"]:
            f = self.face(sk, sh)
            if row["type"] == "revolve":
                if "axis" in row: o, d = (0,0,0), AX[row["axis"]]
                else:
                    P = sk["shapes"][0]["points"]; k = row["axis_edge"]
                    a, b = (self.at(fr, tuple(self.val(e) for e in P[(k+i) % len(P)])) for i in (0, 1))
                    o, d = a, tuple(q-p for p, q in zip(a, b))
                text = f"sweep surface {f} axis {n(*o)} {n(*d)} angle 360"
            else:
                z = tuple(q * (-1 if row.get("opposite") else 1) for q in fr[3])
                text = f"sweep surface {f} vector {n(*z)} distance {n(self.depth(row, fr[0], z))}"
            old = self.vols()
            sheet = self.c.get_owning_volume("surface", f)
            self.cmd(text)
            out += sorted((self.vols() - old) | ({sheet} & self.vols()))
        return out

    def depth(self, row, o, z):
        if row["depth"] != "through": return self.val(row["depth"])
        if "_depth" not in row:
            far = 0.0
            for v in self.bodies:
                b = self.c.get_bounding_box("volume", v)
                far = max([far] + [sum((p[i]-o[i])*z[i] for i in range(3)) for p in
                                   ((x, y, w) for x in (b[0], b[1]) for y in (b[3], b[4]) for w in (b[6], b[7]))])
            if far <= 0: raise self.plan.BuildError("there is nothing to cut on that side.")
            row["_depth"] = far + 1
        return row["_depth"]

    def apply(self, op, tools):
        if op == "NEW":
            if len(tools) > 1: tools = self.boolean(f"unite volume {ids(tools)}", tools)
            self.bodies += tools
        elif op == "ADD":
            self.bodies = self.boolean(f"unite volume {ids(self.bodies + tools)}", self.bodies + tools)
        else:
            self.bodies = self.boolean(f"subtract volume {ids(tools)} from volume {ids(self.bodies)}", self.bodies + tools)

    def signature(self, curve):
        """Kernel-neutral identity of an edge: ends and middle, or centre for a closed one, and length."""
        k = self.c.curve(curve); at = lambda f: self.c.curve(curve).position_from_fraction(f)
        a, b = at(0.0), at(1.0)
        if math.dist(a, b) < 1e-6:
            q = [at(i / 8) for i in range(8)]
            return ("closed", *(round(sum(p[i] for p in q) / 8, 4) + 0.0 for i in range(3)), round(k.length(), 4))
        a, b = sorted(tuple(round(x, 4) + 0.0 for x in p) for p in (a, b))
        return ("open", *a, *b, *(round(x, 4) + 0.0 for x in at(0.5)), round(k.length(), 4))

    def edges(self):
        return {self.signature(c): c for v in self.bodies for c in self.c.get_relatives("volume", v, "curve")}

    def clean(self):
        self.cmd(f"regularize volume {ids(self.bodies)}")   # Cubit sweeps leave a seam curve on full cylinders

    def round_off(self, row):
        """Fillet or chamfer the edges that feature `of` made and that are still there."""
        now = self.edges(); keep = self.made[row["of"]]
        if "parallel_to" in row:
            ax = AX[row["parallel_to"]]
            keep = {s for s in keep if s[0] == "open" and abs(abs(sum((s[4+i]-s[1+i])*ax[i] for i in range(3))) - s[7+3]) < 1e-3}
        pick = sorted(s for s in now if s in keep)
        if not pick: raise self.plan.BuildError("no edge of that feature is left to use.")
        self.picked[row["id"]] = pick
        size = self.val(row["radius"] if row["type"] == "fillet" else row["width"])
        self.cmd(f"modify curve {ids(now[s] for s in pick)} {'blend' if row['type'] == 'fillet' else 'chamfer'} radius {n(size)}")
        left = [s for s in pick if s in self.edges()]
        if left: raise self.plan.BuildError(f"{len(left)} of {len(pick)} edges were not changed.")

    def boolean(self, text, used):
        rest = self.vols() - set(used); self.cmd(text)
        for body in self.c.get_entities("body"):          # separate lumps stay separate bodies, as in build123d
            if len(self.c.get_relatives("body", body, "volume")) > 1: self.cmd(f"split body {body}")
        return sorted(self.vols() - rest)

    def run(self):
        for row in map(dict, self.rows):
            kind = row["type"]
            if kind == "sketch": self.sk[row["id"]] = row; continue
            try:
                if kind in ("fillet", "chamfer"): self.round_off(row); continue
                before = set(self.edges())
                if kind in ("extrude", "revolve"):
                    tools = self.make(row); self.tools[row["id"]] = row; self.apply(row["operation"], tools)
                    self.clean(); self.made[row["id"]] = set(self.edges()) - before; continue
                for src in row["features"]:
                    base, tools = self.tools[src], []
                    for i in range(1, 2 if kind == "mirror" else row["count"]):
                        t = self.make(base)
                        if kind == "mirror": self.cmd(f"volume {ids(t)} reflect {n(*{'Top':(0,0,1),'Front':(0,1,0),'Right':(1,0,0)}[row['plane']])}")
                        elif kind == "circular_pattern": self.cmd(f"rotate volume {ids(t)} angle {n(360*i/row['count'])} about {row['axis'].lower()}")
                        else:
                            s = self.val(row["spacing"]) * i * (-1 if row.get("opposite") else 1)
                            self.cmd(f"move volume {ids(t)} {row['direction'].lower()} {n(s)}")
                        tools += t
                    self.apply(base["operation"], tools); self.clean()
            except self.plan.BuildError as e: raise self.plan.BuildError(f"{row['id']} ({kind}): {e}") from e
        for k in ("curve", "vertex"):
            free = [e for e in self.c.get_entities(k) if not self.c.get_relatives(k, e, "volume")]
            if free: self.cmd(f"delete {k} {ids(free)}")
        return self.bodies


class _Log:
    """a cubit whose commands are kept"""
    def __init__(self, cubit):
        self.c, self.log = cubit, []

    def __getattr__(self, name):
        return getattr(self.c, name)

    def cmd(self, text):
        self.log.append(text)
        return self.c.cmd(text)


def _size(v, what):
    need(number(v) and 0 < v < math.inf, f"{what} must be a positive number in mm")
    return n(v)


def _go(c, text):
    before = c.get_error_count()
    ok = c.cmd(text)
    need(ok is not False and c.get_error_count() == before, f"Cubit refused: {text}")


def cubit_journal(cubit, plan_module, plan, regions, faces, size, sizes=None, air=None, values=None, order=1, trial=4):
    """(journal text, {"regions": {name: volumes}, "faces": {name: surfaces}}).

    Resets the open Cubit model; the caller owns that session.
    air: (commands that make one volume around everything, its centre); sizes {face name: mm}; trial: size of the mesh that finds the names"""
    for g, names in (("regions", regions), ("faces", faces)):
        for q in names:
            usable(q, g)
    need(set(sizes or {}) <= set(faces), f"sizes: unknown face {sorted(set(sizes or {}) - set(faces))}")
    need(order in (1, 2), "order must be 1 or 2")
    size, trial, sizes = _size(size, "size"), _size(trial, "trial"), {q: _size(v, f"size of {q}") for q, v in (sizes or {}).items()}
    if air:
        need(all(isinstance(a, str) and a.isprintable() for a in air[0]), "air: one command per line")
        need(len(air[1]) == 3 and all(number(x) and math.isfinite(x) for x in air[1]), "air: its centre has three numbers")
    c, some = _Log(cubit), lambda v: ids(sorted(v))
    _go(c, "reset")
    _go(c, "set node constraint on")  # else middle nodes may stay off round faces next to thin gaps
    made = CubitBuilder(c, plan_module, plan, values).run()
    if air:
        for a in air[0]:
            _go(c, a)
        v = max(c.get_entities("volume"))
        _go(c, f"move volume {v} location {n(*air[1])}")
        _go(c, f"subtract volume {some(made)} from volume {v} keep_tool")
    _go(c, "imprint all")
    _go(c, "merge all")
    shape = list(c.log)
    for q in ("volume all scheme tetmesh", f"volume all size {size}", f"curve all size {trial}", "mesh volume all"):  # not part of the journal
        _go(c, q)
    m, names = name_mesh(from_cubit(cubit), Recipe(plan_module, plan, values), regions, faces), []
    for i, (name, r) in enumerate(m["regions"].items(), 1):
        names += [f"block {i} add volume {some(r['mesh'])}", f'block {i} name "{name}"']
    for i, (name, r) in enumerate(m["faces"].items(), 1):
        names += [f"sideset {i} add surface {some(r['mesh'])}", f'sideset {i} name "{name}"']
    mesh = ["volume all scheme tetmesh", f"volume all size {size}"] + [f"surface {some(m['faces'][q]['mesh'])} size {s}" for q, s in sizes.items()]
    mesh += ["mesh volume all", f"block all element type tetra{4 if order == 1 else 10}"]
    head = ["# made from a recipe; change the recipe and write this file again rather than editing the numbers",
            f"# made with Cubit {cubit.get_version()}; another version may number volumes and surfaces differently",
            "# lengths in mm; dimensions: " + ", ".join(f"{k}={v}" for k, v in {**plan["variables"], **(values or {})}.items())]
    head += [f"# volume of {q}: {c.get_volume_volume(r['mesh'][0]):.9g} mm3" for q, r in m["regions"].items()]
    text = "\n".join(head + ["", "# --- shape"] + shape + ["", "# --- names"] + names + ["", "# --- mesh"] + mesh) + "\n"
    return text, {g: {q: r["mesh"] for q, r in m[g].items()} for g in ("regions", "faces")}
