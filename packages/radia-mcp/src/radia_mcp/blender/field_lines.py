"""Traced field lines drawn as tubes in Blender, then verified after reopening.

Reads a ``radia.field-lines.v1`` HDF5 file (``radia.field_lines.WriteFieldLinesHierarchicalDataFormat5``),
has the bpy worker write a ``.blend`` and previews, reopens the ``.blend`` in a
second process and compares the drawn tubes with the dataset.  No smoothing,
resampling or Gmsh step: each traced point is one ring of the tube.
"""
from __future__ import annotations

import json
import tempfile
from pathlib import Path

import numpy as np

from . import remote
from .field_animation import CAMERAS, COLORMAPS, DEVICES, _run, _sha256, resolve_worker

SCHEMA = "radia.field-lines.v1"
# Traced vector: exactly one per file; it keeps its own symbol and unit in the scene.
FIELDS = {"B_T": ("B", "T"), "E_V_per_m": ("E", "V/m")}
DEFAULT_SPEC = {
    "tube_radius_m": None, "tube_sides": 8, "field_scale": "global", "colormap": "viridis",
    "cameras": ["isometric"], "up_axis": "z", "body_alpha": 0.35, "title": "Magnetic field lines",
    "samples": 32, "threads": 8, "resolution": [1280, 720], "render": True,
    "device": "CPU", "hosts": ["local"],
}


def load_dataset(path):
    """Read and check a field-line dataset; return arrays and provenance."""
    import h5py
    with h5py.File(path, "r") as f:
        schema = f.attrs.get("schema")
        schema = schema.decode() if isinstance(schema, bytes) else schema
        if schema != SCHEMA:
            raise ValueError(f"dataset schema {schema!r} is not {SCHEMA!r}")
        off = f["lines/offset"][()]
        closed = f["lines/closed"][()].astype(bool)
        seed = f["lines/seed_index"][()]
        end = [v.decode() if isinstance(v, bytes) else str(v) for v in f["lines/end"][()]]
        present = [k for k in FIELDS if f"points/{k}" in f]
        if len(present) != 1:
            raise ValueError(f"invalid dataset: needs exactly one of {['points/' + k for k in FIELDS]}, "
                             f"found {present}")
        key = present[0]
        xyz, b = f["points/xyz_m"][()], f[f"points/{key}"][()]
        bodies = {name: (g["vertices_m"][()], g["triangles"][()])
                  for name, g in f.get("bodies", {}).items()}
        looks = {name: {k: np.asarray(g.attrs[k], float) for k in ("rgb", "alpha") if k in g.attrs}
                 for name, g in f.get("bodies", {}).items()}
        surfaces = {name: {"vertices": g["vertices_m"][()], "triangles": g["triangles"][()],
                           "values": g["values"][()],
                           "unit": _text(g.attrs.get("unit", "")), "quantity": _text(g.attrs.get("quantity", name))}
                    for name, g in f.get("surfaces", {}).items()}
        prov = {k: (v.decode() if isinstance(v, bytes) else
                    v.tolist() if hasattr(v, "tolist") else v) for k, v in f.attrs.items()}
    n, size = len(closed), np.diff(off)
    if not (n >= 1 and off.shape == (n + 1,) and len(seed) == n and len(end) == n):
        raise ValueError("invalid dataset: per-line arrays disagree in length")
    if xyz.ndim != 2 or xyz.shape[1] != 3 or b.shape != xyz.shape:
        raise ValueError(f"invalid dataset: points {xyz.shape}, B {b.shape}")
    if off[0] != 0 or off[-1] != len(xyz) or np.any(size < np.where(closed, 3, 2)):
        raise ValueError("invalid dataset: line offsets do not delimit the points")
    if not (np.all(np.isfinite(xyz)) and np.all(np.isfinite(b))):
        raise ValueError("invalid dataset: non-finite points or B")
    for name, (v, t) in bodies.items():
        _check_triangles(v, t, f"body {name!r}")
        rgb, alpha = looks[name].get("rgb"), looks[name].get("alpha")
        if rgb is not None and (rgb.shape != (3,) or not np.all((rgb >= 0) & (rgb <= 1))):
            raise ValueError(f"invalid dataset: body {name!r} rgb must be 3 values in [0, 1]")
        if alpha is not None and not (alpha.shape == () and 0 < float(alpha) <= 1):
            raise ValueError(f"invalid dataset: body {name!r} alpha must be in (0, 1]")
    for name, sf in surfaces.items():
        _check_triangles(sf["vertices"], sf["triangles"], f"surface {name!r}")
        val = sf["values"]
        if val.shape != (len(sf["vertices"]),) or not np.all(np.isfinite(val)) or np.any(val < 0):
            raise ValueError(f"invalid dataset: surface {name!r} values must be finite, >= 0, one per vertex")
    data = {"offset": off, "closed": closed, "seed_index": seed, "end": end,
            "xyz": xyz, "B": b, "bodies": bodies, "provenance": prov,
            "field": {"key": key, "symbol": FIELDS[key][0], "unit": FIELDS[key][1]},
            "body_looks": {k: {kk: vv.tolist() for kk, vv in v.items()} for k, v in looks.items()},
            "surfaces": surfaces}
    seg = segments(data)
    if np.any(np.linalg.norm(xyz[seg[:, 1]] - xyz[seg[:, 0]], axis=1) <= 0):
        raise ValueError("invalid dataset: repeated consecutive points")
    return data


def _text(v):
    return v.decode() if isinstance(v, bytes) else str(v)


def _check_triangles(v, t, what):
    if (v.ndim != 2 or v.shape[1] != 3 or not np.all(np.isfinite(v)) or t.ndim != 2
            or t.shape[1] != 3 or not len(t) or t.min() < 0 or t.max() >= len(v)):
        raise ValueError(f"invalid dataset: {what}")


def segments(data):
    """(s, 2) point rows joined by the lines; a closed line also joins last to first."""
    out = []
    for lo, hi, closed in zip(data["offset"][:-1], data["offset"][1:], data["closed"]):
        rows = np.arange(lo, hi)
        out.append(np.column_stack([rows[:-1], rows[1:]]))
        if closed:
            out.append(np.array([[hi - 1, lo]]))
    return np.concatenate(out)


def _diagonal(data):
    pts = np.concatenate([data["xyz"], *(v for v, _ in data["bodies"].values()),
                          *(sf["vertices"] for sf in data.get("surfaces", {}).values())])
    return float(np.linalg.norm(pts.max(0) - pts.min(0)))


def field_lines(dataset_path, out_dir, spec=None, timeout_s=3600):
    """Write, reopen and verify the tubes; return the result record."""
    dataset_path, out = Path(dataset_path).resolve(), Path(out_dir).resolve()
    s = dict(DEFAULT_SPEC)
    unknown = set(spec or {}) - set(DEFAULT_SPEC)
    if unknown:
        raise ValueError(f"unknown spec keys: {sorted(unknown)}")
    s.update(spec or {})
    if s["colormap"] not in COLORMAPS:
        raise ValueError(f"unknown colormap {s['colormap']!r}; expected one of {tuple(COLORMAPS)}")
    if not isinstance(s["cameras"], list) or not s["cameras"] or set(s["cameras"]) - set(CAMERAS):
        raise ValueError(f"cameras {s['cameras']!r} must be a list chosen from {CAMERAS}")
    if s["device"] not in DEVICES:
        raise ValueError(f"unknown device {s['device']!r}; expected one of {DEVICES}")
    remote.check_hosts(s["hosts"])
    if s["up_axis"] not in ("y", "z"):
        raise ValueError(f"up_axis {s['up_axis']!r} is not y or z")
    if int(s["tube_sides"]) < 3:
        raise ValueError("tube_sides must be at least 3")
    data = load_dataset(dataset_path)
    diag = _diagonal(data)
    if s["tube_radius_m"] is None:
        s["tube_radius_m"] = 0.0025 * diag
    mag = np.linalg.norm(data["B"], axis=1)
    scale = float(mag.max()) if s["field_scale"] == "global" else float(s["field_scale"])
    if not (np.isfinite(scale) and scale > 0 and s["tube_radius_m"] > 0):
        raise ValueError("field scale and tube radius must be positive")
    exe, worker, version = resolve_worker()
    out.mkdir(parents=True, exist_ok=True)
    stem = dataset_path.stem
    payload = {"schema": SCHEMA, "provenance": data["provenance"], "scale_max": scale,
               "offset": data["offset"].tolist(), "closed": data["closed"].tolist(),
               "seed_index": data["seed_index"].tolist(), "xyz": data["xyz"].tolist(),
               "B": data["B"].tolist(),
               "bodies": {k: {"vertices": v.tolist(), "triangles": t.tolist()}
                          for k, (v, t) in data["bodies"].items()}}
    with tempfile.TemporaryDirectory(prefix="radia_blender_") as wd:
        pp = Path(wd) / "payload.json"
        pp.write_text(json.dumps(payload), encoding="utf-8")
        req = {"payload_path": str(pp), "spec": s, "colormap_rgb": COLORMAPS[s["colormap"]],
               "blend_path": str(out / f"{stem}.blend"),
               "preview_pattern": str(out / f"{stem}_{{camera}}.png")}
        written = _run(exe, worker, "write_lines", req, wd, timeout_s, s["hosts"][0])
        back = _run(exe, worker, "inspect_lines", {"blend_path": written["blend_path"]}, wd, 600)
    check = compare(data, back, s, scale)
    files = [written["blend_path"], *written["previews"]]
    return {"status": "ok" if check["passed"] else "mismatch",
            "artifacts": {"blend": written["blend_path"], "previews": written["previews"]},
            "sha256": {p: _sha256(p) for p in files},
            "dataset": {"path": str(dataset_path), "sha256": _sha256(dataset_path),
                        "provenance": data["provenance"], "lines": len(data["closed"]),
                        "closed_lines": int(data["closed"].sum()), "points": len(data["xyz"])},
            "blender": version, "worker_sha256": _sha256(worker), "spec": s,
            "field_scale_T": [0.0, scale], "readback": check,
            "note": "Rendering readability is not numerical validation; points and B are the tracer's."}


def color_fraction(values, mode, lo, hi):
    """Colour-table position in [0, 1] of values on a fixed linear or log scale."""
    v = np.asarray(values, float)
    if mode == "log":
        u = np.log(np.maximum(v, 1e-300) / lo) / np.log(hi / lo)
    else:
        u = (v - lo) / (hi - lo)
    return np.clip(u, 0.0, 1.0)


def table_colors(fraction, colormap):
    """Lookup convention of colormaps.json: 256 equal bins, no interpolation."""
    table = np.asarray(COLORMAPS[colormap], dtype=float)
    return table[np.minimum((np.asarray(fraction) * 256).astype(int), 255)]


def compare(data, back, spec, scale, color_t=None, surface_t=None):
    """Independent comparison of the reopened tubes with the dataset.

    color_t / surface_t: expected colour-table positions (lines; {surface: per vertex}) when the
    caller uses its own fixed scale; otherwise lines use abs field / scale on a linear scale."""
    fails, err = [], {}
    diag, radius = _diagonal(data), float(spec["tube_radius_m"])
    n = len(data["xyz"])
    if back.get("schema") != SCHEMA:
        fails.append(f"schema {back.get('schema')!r}")
    if back.get("colormap") != spec["colormap"] or not np.isclose(
            back.get("scale_max", np.nan), scale, rtol=1e-9, atol=0):
        fails.append("color scale or colormap differs")
    if back.get("hidden"):
        fails.append(f"hidden objects {back['hidden']}")
    if back.get("view_transform") != "Standard":
        fails.append(f"view transform {back.get('view_transform')!r} changes the colors")
    if back.get("color_attribute") != "line_color":
        fails.append(f"tube material color source {back.get('color_attribute')!r}")
    rows = np.asarray(back.get("ring_row", []), dtype=np.int64)
    if not np.array_equal(np.sort(rows), np.arange(n)):
        fails.append(f"rings {len(rows)} do not match the {n} dataset points one to one")
        return {"passed": False, "failures": fails, "errors": err}
    order = np.argsort(rows)
    centre = np.asarray(back["ring_centre"], dtype=float)[order]
    rmin, rmax = (np.asarray(back[k], dtype=float)[order] for k in ("ring_rmin", "ring_rmax"))
    colour = np.asarray(back["ring_color"], dtype=float)[order]  # (n, 2, 3): ring min and max
    err["position_over_diagonal"] = float(np.linalg.norm(centre - data["xyz"], axis=1).max() / diag)
    err["radius_m"] = float(max(np.abs(rmin - radius).max(), np.abs(rmax - radius).max()))
    mag = np.linalg.norm(data["B"], axis=1)
    want = table_colors(np.clip(mag / scale, 0.0, 1.0) if color_t is None else color_t, spec["colormap"])
    err["color"] = float(np.abs(colour - want[:, None, :]).max())
    stored = np.asarray(back["B"], dtype=float).reshape(-1, 3)
    if stored.shape != data["B"].shape:
        fails.append("stored B has the wrong size")
    else:
        err["B_rel"] = float(np.abs(stored - data["B"]).max() / np.abs(data["B"]).max())
        if not err["B_rel"] <= 1e-6:
            fails.append(f"stored B error {err['B_rel']:.2e}")
    radius_tol = 1e-3 * radius + 1e-6 * diag
    if not err["position_over_diagonal"] <= 1e-6:
        fails.append(f"tube position error {err['position_over_diagonal']:.2e} of the diagonal")
    if not err["radius_m"] <= radius_tol:
        fails.append(f"tube radius error {err['radius_m']:.2e} m")
    if not err["color"] <= 1e-5:
        fails.append(f"tube color error {err['color']:.2e}")
    want_links = np.unique(np.sort(segments(data), axis=1), axis=0)
    links = np.asarray(back["links"], dtype=np.int64).reshape(-1, 3)  # row, row, faces
    if not np.array_equal(links[:, :2], want_links) or np.any(links[:, 2] != int(spec["tube_sides"])):
        fails.append("tube links differ from the dataset segments")
    if back.get("closed") != data["closed"].tolist() or back.get("offset") != data["offset"].tolist():
        fails.append("line offsets or closed flags differ")
    if set(back.get("bodies", {})) != set(data["bodies"]):
        fails.append("body names differ")
    else:
        for name, (v, t) in data["bodies"].items():
            got = back["bodies"][name]
            gv = np.asarray(got["vertices"], dtype=float)
            if (gv.shape != v.shape or np.abs(gv - v).max() > 1e-6 * diag
                    or not np.array_equal(np.asarray(got["triangles"]), t)):
                fails.append(f"body {name!r} differs")
    for name, look in data.get("body_looks", {}).items():
        got = back.get("bodies", {}).get(name, {})
        for key, value in look.items():
            if key not in got or np.abs(np.asarray(got[key], float) - np.asarray(value, float)).max() > 1e-6:
                fails.append(f"body {name!r} {key} differs")
    surfaces = data.get("surfaces", {})
    if set(back.get("surfaces", {})) != set(surfaces):
        fails.append("surface names differ")
    else:
        for name, sf in surfaces.items():
            got = back["surfaces"][name]
            gv = np.asarray(got["vertices"], dtype=float)
            if (gv.shape != sf["vertices"].shape or np.abs(gv - sf["vertices"]).max() > 1e-6 * diag
                    or not np.array_equal(np.asarray(got["triangles"]), sf["triangles"])):
                fails.append(f"surface {name!r} geometry differs")
                continue
            if surface_t is not None:
                want_s = table_colors(surface_t[name], spec["surface_colormap"])
                e = float(np.abs(np.asarray(got["color"], float) - want_s).max())
                err[f"surface_color_{name}"] = e
                if not e <= 1e-5:
                    fails.append(f"surface {name!r} color error {e:.2e}")
    return {"passed": not fails, "failures": fails, "errors": err,
            "tolerances": {"position_over_diagonal": 1e-6, "radius_m": radius_tol,
                           "color": 1e-5, "B_rel": 1e-6}}
