"""Solver-faithful 3-D field animation through an optional headless Blender.

The adapter reads a ``radia.field-animation.v1`` HDF5 dataset (solved
conductor J(x, t) plus the magnet pose of the same solver steps), drives the
bpy worker in headless Blender in one process to write the ``.blend``, previews and MP4,
then reopens the ``.blend`` in a SECOND process and compares pose, timing,
colour scale and signed J per sample identifier with the dataset.

The worker lives outside the wheel.  Resolution (fail loud, no fallback):
    RADIA_BLENDER_EXE     Blender executable (runs the worker in its own Python)
    RADIA_BLENDER_WORKER  path to field_animation_worker.py; defaults to the
                          editable source tree (packages/radia-mcp/tools/blender)
"""
from __future__ import annotations

import hashlib
import json
import os
import subprocess
import tempfile
from pathlib import Path

import numpy as np

from . import remote
from .remote import DEVICES

SCHEMA = "radia.field-animation.v1"
WORKER_NAME = "field_animation_worker.py"
DEFAULT_SPEC = {
    "fps": 12, "samples": 16, "threads": 8, "resolution": [1280, 720],
    "title": None,
    "arrow_length_m": None, "arrow_width_m": None, "glyph_stride": 1,
    "preview_steps": None, "video": True, "field_scale": "global",
    "style": "standard", "camera": "isometric", "colormap": "viridis", "device": "CPU",
    "hosts": ["local"],
}


# Supported vector fields: dataset key -> (symbol, SI unit, region group, region object).
# Each keeps its own name and unit through the scene; nothing is relabelled.
FIELDS = {"J_A_per_m2": ("J", "A/m^2", "conductor", "Conductor"),
          "B_T": ("B", "T", "body", "Body")}

# Canonical 256-entry colormap tables (package data, see colormaps.json for the
# pinned upstream source, authors and licenses).  The wrapper sends the selected
# table to the worker; tests check the table and the lookup against upstream.
COLORMAP_LUT = json.loads((Path(__file__).with_name("colormaps.json")).read_text(encoding="utf-8"))
COLORMAPS = {k: v["rgb"] for k, v in COLORMAP_LUT["maps"].items()}
STYLES = ("standard", "studio")
CAMERAS = ("isometric", "top", "front", "side")


def expected_color(t, colormap="viridis"):
    """Lookup convention of colormaps.json: 256 equal bins, no interpolation."""
    t = min(max(float(t), 0.0), 1.0)
    return np.array(COLORMAPS[colormap][min(int(t * 256), 255)])


def check_glyphs(pay, glyphs, k, arrow_length, offset, colormap="viridis"):
    """Rendered arrows vs the dataset: one per nonzero in-plane J, at the sample
    (plus the declared vertical display offset), pointing along signed J,
    length and colour linear in |J| on the fixed scale."""
    fails = []
    jmax = pay["scale_max"]
    pts = np.asarray(pay["samples"]["point_m"])
    J = np.asarray(pay["vectors"][k])
    pos = {int(i): j for j, i in enumerate(pay["samples"]["id"])}
    expect = {int(i) for i, v in zip(pay["samples"]["id"], J) if np.hypot(v[0], v[2]) > 0}
    got = [int(g["id"]) for g in glyphs]
    if len(got) != len(set(got)) or set(got) != expect:
        return [f"step {k}: rendered arrow ids differ ({len(set(got))} vs {len(expect)} expected)"], {}
    worst = {"position_m": 0.0, "direction": 0.0, "length_rel": 0.0, "color": 0.0}
    for g in glyphs:
        j = pos[int(g["id"])]
        v = J[j]
        mag = float(np.linalg.norm(v))
        d = np.array([v[0], 0.0, v[2]]); d /= np.linalg.norm(d)
        base = np.asarray(g["base"]); tip = np.asarray(g["tip"])
        centre = 0.5 * (base + tip)
        want = np.array([pts[j][0], pts[j][1] + offset, pts[j][2]])
        L = float(np.linalg.norm(tip - base))
        Lw = arrow_length * min(mag / jmax, 1.0)
        worst["position_m"] = max(worst["position_m"], float(np.abs(centre - want).max()))
        worst["direction"] = max(worst["direction"], float(1.0 - np.dot((tip - base) / max(L, 1e-300), d)))
        # float32 vertices: judge length against the full-scale arrow, not a tiny one
        worst["length_rel"] = max(worst["length_rel"], abs(L - Lw) / arrow_length)
        worst["color"] = max(worst["color"], float(np.abs(np.asarray(g["color"]) - expected_color(mag / jmax, colormap)).max()))
    tol = {"position_m": 1e-8, "direction": 1e-6, "length_rel": 1e-5, "color": 1e-5}
    for key, lim in tol.items():
        if worst[key] > lim:
            fails.append(f"step {k}: rendered arrow {key} error {worst[key]:.3e} > {lim}")
    return fails, worst


class BlenderWorkerError(RuntimeError):
    """The optional worker is missing, misconfigured or failed."""


class BlenderExecutableError(BlenderWorkerError):
    """The configured Blender executable is unavailable."""


def _sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def resolve_worker():
    """Return (blender_executable, worker_script, version) or raise with the setting to fix."""
    exe = os.environ.get("RADIA_BLENDER_EXE", "").strip()
    if not exe:
        raise BlenderExecutableError(
            "RADIA_BLENDER_EXE is not set: point it to the Blender executable (it brings its own "
            "Python and NumPy; the Python that runs radia-mcp needs no bpy).")
    if not Path(exe).is_file():
        raise BlenderExecutableError(f"RADIA_BLENDER_EXE does not exist: {exe}")
    worker = os.environ.get("RADIA_BLENDER_WORKER", "").strip()
    if worker:
        wpath = Path(worker)
    else:
        wpath = Path(__file__).resolve().parents[3] / "tools" / "blender" / WORKER_NAME
    if not wpath.is_file():
        raise BlenderWorkerError(
            f"Blender worker not found at {wpath}; the worker is not shipped in the wheel. "
            "Set RADIA_BLENDER_WORKER to tools/blender/field_animation_worker.py of a source checkout.")
    with tempfile.TemporaryDirectory(prefix="radia_blender_") as wd:
        probe = Path(wd) / "probe.py"
        probe.write_text("import bpy, numpy\nprint('RADIA-BLENDER', bpy.app.version_string)\n", encoding="utf-8")
        try:
            p = run_blender(exe, probe, [], cwd=wd, timeout=600)  # a cold first start can take minutes
        except OSError as exc:
            raise BlenderExecutableError("RADIA_BLENDER_EXE could not be launched") from exc
        except subprocess.TimeoutExpired as exc:
            raise BlenderExecutableError("RADIA_BLENDER_EXE did not start within 600 s") from exc
    found = [v for v in p.stdout.splitlines() if v.startswith("RADIA-BLENDER ")]
    if p.returncode != 0 or not found:
        raise BlenderExecutableError(
            f"RADIA_BLENDER_EXE is not a working Blender: rc={p.returncode} {p.stderr.strip()[-400:]}")
    return exe, wpath, found[0].split(None, 1)[1].strip()


def run_blender(exe, script, args, *, cwd, timeout):
    """Run a script in headless Blender with factory settings and no PYTHON* variables."""
    env = {k: v for k, v in os.environ.items() if not k.startswith("PYTHON")}
    return subprocess.run([str(exe), "--background", "--factory-startup", "--python-exit-code", "1",
                           "--python", str(script), "--", *args], capture_output=True, text=True,
                          encoding="utf-8", errors="replace", timeout=timeout, env=env, cwd=cwd,
                          stdin=subprocess.DEVNULL)  # never inherit the MCP stdio pipe


def load_dataset(path):
    """Read and check a field-animation dataset; return a JSON-able payload."""
    import h5py
    with h5py.File(path, "r") as f:
        schema = f.attrs.get("schema")
        if isinstance(schema, bytes):
            schema = schema.decode()
        if schema != SCHEMA:
            raise ValueError(f"dataset schema {schema!r} is not {SCHEMA!r}")
        present = [k for k in FIELDS if f"field/{k}" in f]
        if len(present) != 1:
            raise ValueError(f"dataset must hold exactly one of {['field/' + k for k in FIELDS]}, "
                             f"found {present}")
        key = present[0]
        sym, unit, region, rname = FIELDS[key]
        t = f["time_s"][()]
        V = f[f"field/{key}"][()]
        ids = f["samples/id"][()]
        pts = f["samples/point_m"][()]
        n, m = len(t), len(ids)
        checks = [(V.shape == (n, m, 3), f"{sym} shape {V.shape} != ({n}, {m}, 3)"),
                  (pts.shape == (m, 3), f"sample points {pts.shape}"),
                  (f"{region}/box_min_m" in f and f"{region}/box_max_m" in f,
                   f"field {key} needs /{region}/box_min_m and box_max_m"),
                  (len(np.unique(ids)) == m, "sample ids are not unique"),
                  (n >= 2 and np.all(np.diff(t) > 0), "time_s must increase"),
                  (np.all(np.isfinite(V)), f"{sym} contains non-finite values")]
        has_magnet = "magnet" in f
        if has_magnet:
            center = f["magnet/center_m"][()]
            rot = f["magnet/rotation"][()]
            checks += [(center.shape == (n, 3), f"magnet centre {center.shape}"),
                       (rot.shape == (n, 3, 3), f"magnet rotation {rot.shape}")]
        for ok, msg in checks:
            if not ok:
                raise ValueError(f"invalid dataset: {msg}")
        magnet = None
        if has_magnet:
            orth = np.abs(np.einsum("nji,njk->nik", rot, rot) - np.eye(3)).max()
            if orth > 1e-9:
                raise ValueError(f"magnet rotation is not orthonormal (max error {orth:.2e})")
            magnet = {"center_m": center.tolist(), "rotation": rot.tolist(),
                      "size_m": f["magnet/size_m"][()].tolist(),
                      "magnetization_A_per_m": f["magnet/magnetization_A_per_m"][()].tolist()}
        shape = f[region].attrs.get("shape", "box")
        shape = shape.decode() if isinstance(shape, bytes) else str(shape)
        if shape not in ("box", "sphere"):
            raise ValueError(f"invalid dataset: /{region} shape {shape!r} is not box or sphere")
        prov = {k: (v.decode() if isinstance(v, bytes) else
                    v.item() if hasattr(v, "item") else v) for k, v in f.attrs.items()}
        return {
            "schema": SCHEMA, "provenance": prov, "time_s": t.tolist(),
            "field": {"key": key, "symbol": sym, "unit": unit},
            "magnet": magnet,
            "region": {"name": rname, "shape": shape,
                       "box_min_m": f[f"{region}/box_min_m"][()].tolist(),
                       "box_max_m": f[f"{region}/box_max_m"][()].tolist()},
            "samples": {"id": ids.tolist(), "point_m": pts.tolist()},
            "vectors": V.tolist(),
        }


def _run(exe, worker, mode, req, workdir, timeout, host="local"):
    """Run one worker mode; rendering modes go to `host` when it is a declared remote host."""
    rq = Path(workdir) / f"{mode}_request.json"
    req["result_path"] = str(Path(workdir) / f"{mode}_result.json")
    rq.write_text(json.dumps(req), encoding="utf-8")
    try:
        if host != "local" and mode in remote.RENDER_MODES:
            p = remote.run_mode(host, worker, mode, req, workdir, timeout)
        else:
            p = run_blender(exe, worker, [mode, str(rq)], cwd=workdir, timeout=timeout)
    except subprocess.TimeoutExpired as exc:
        raise BlenderWorkerError(f"worker {mode} exceeded {timeout} s") from exc
    if p.returncode != 0:
        raise BlenderWorkerError(f"worker {mode} failed rc={p.returncode}: {p.stderr.strip()[-1500:]}")
    return json.loads(Path(req["result_path"]).read_text(encoding="utf-8"))


def field_animation(dataset_path, out_dir, spec=None, timeout_s=3600):
    """Write, reopen and verify one animation; return the result record."""
    dataset_path = Path(dataset_path).resolve()
    out = Path(out_dir).resolve()
    out.mkdir(parents=True, exist_ok=True)
    s = dict(DEFAULT_SPEC)
    unknown = set(spec or {}) - set(DEFAULT_SPEC)
    if unknown:
        raise ValueError(f"unknown spec keys: {sorted(unknown)}")
    s.update(spec or {})
    for opt, allowed in (("style", STYLES), ("camera", CAMERAS), ("colormap", tuple(COLORMAPS)),
                         ("device", DEVICES)):
        if s[opt] not in allowed:
            raise ValueError(f"unknown {opt} {s[opt]!r}; expected one of {allowed}")
    remote.check_hosts(s["hosts"])
    exe, worker, blender_version = resolve_worker()
    pay = load_dataset(dataset_path)
    J = np.asarray(pay["vectors"])
    n = J.shape[0]
    mag = np.linalg.norm(J, axis=-1)
    if s["field_scale"] == "global":
        jmax = float(mag.max())
    else:
        jmax = float(s["field_scale"])
    if not jmax > 0:
        raise ValueError(f"|{pay['field']['symbol']}| scale must be positive, got {jmax}")
    pay["scale_max"] = jmax
    if s["title"] is None:
        s["title"] = (f"Solved {pay['field']['symbol']} ({pay['field']['unit']})"
                      + (" with the moving magnet" if pay["magnet"] else ""))
    stride = int(s["glyph_stride"])
    if stride > 1:
        keep = slice(None, None, stride)
        pay["samples"] = {k: v[keep] for k, v in pay["samples"].items()}
        pay["vectors"] = J[:, keep].tolist()
    lo = np.array(pay["region"]["box_min_m"]); hi = np.array(pay["region"]["box_max_m"])
    pitch = (hi[0] - lo[0]) / max(np.sqrt(len(pay["samples"]["id"])), 1.0)
    s["arrow_length_m"] = s["arrow_length_m"] or 1.5 * pitch
    s["arrow_width_m"] = s["arrow_width_m"] or 0.5 * pitch
    if s["preview_steps"] is None:
        s["preview_steps"] = sorted({1, n // 4, n // 2, (3 * n) // 4, n - 1})
    stem = dataset_path.stem
    with tempfile.TemporaryDirectory(prefix="radia_blender_") as wd:
        pp = Path(wd) / "payload.json"
        pp.write_text(json.dumps(pay), encoding="utf-8")
        wreq = {"payload_path": str(pp), "spec": s,
                "colormap_rgb": COLORMAPS[s["colormap"]],
                "blend_path": str(out / f"{stem}.blend"),
                "preview_pattern": str(out / f"{stem}_step{{step:04d}}.png"),
                "video_path": str(out / f"{stem}.mp4") if s["video"] else None}
        written = _run(exe, worker, "write", wreq, wd, timeout_s, s["hosts"][0])
        check = sorted(set([0] + list(s["preview_steps"])))
        back = _run(exe, worker, "inspect", {"blend_path": written["blend_path"], "steps": check},
                    wd, 600)
    verification = compare(pay, back, s, check)
    artifacts = {"blend": written["blend_path"], "previews": written["previews"],
                 "video": written["video_path"]}
    hashes = {p: _sha256(p) for p in [artifacts["blend"], *artifacts["previews"],
                                      *( [artifacts["video"]] if artifacts["video"] else [])]}
    return {
        "status": "ok" if verification["passed"] else "mismatch",
        "artifacts": artifacts, "sha256": hashes,
        "dataset": {"path": str(dataset_path), "sha256": _sha256(dataset_path),
                    "provenance": pay["provenance"], "steps": n,
                    "samples_drawn": len(pay["samples"]["id"])},
        "blender": blender_version, "worker_sha256": _sha256(worker),
        "spec": s, "field": pay["field"], "field_scale": [0.0, jmax],
        "scene": {k: back.get(k) for k in ("render", "length_unit", "bbox_m", "interpolations", "objects")},
        "timing": {"fps": s["fps"], "frame_start": back["frame_start"],
                   "frame_end": back["frame_end"],
                   "interpolation": "none: pose and field held constant between solver steps",
                   "camera": back["camera_motion"]},
        "readback": verification,
        "note": "Rendering readability is not numerical validation; the field values are the solver's.",
    }


def compare(pay, back, spec, steps):
    """Independent comparison of the reopened .blend with the dataset."""
    n = len(pay["time_s"])
    fails = []
    if back["frame_end"] - back["frame_start"] + 1 != n:
        fails.append(f"frame count {back['frame_end'] - back['frame_start'] + 1} != steps {n}")
    if back["fps"] != spec["fps"]:
        fails.append(f"fps {back['fps']} != {spec['fps']}")
    if back["schema"] != SCHEMA:
        fails.append(f"schema {back['schema']!r}")
    if back["camera_animated"] or back["camera_motion"] != "static":
        fails.append("camera is animated")
    for opt in ("style", "camera", "colormap"):
        want = spec.get(opt, DEFAULT_SPEC[opt])
        if back.get(opt) != want:
            fails.append(f"{opt} in file {back.get(opt)!r} != requested {want!r}")
    if back.get("interpolations") != ["CONSTANT"]:
        fails.append(f"keyframe interpolation {back.get('interpolations')} is not CONSTANT only")
    sym, key = pay["field"]["symbol"], pay["field"]["key"]
    if back.get("field_key") != key or back.get("field_unit") != pay["field"]["unit"]:
        fails.append(f"field {back.get('field_key')} [{back.get('field_unit')}] != dataset {key} "
                     f"[{pay['field']['unit']}]")
    rname = pay["region"]["name"]
    lo = np.array(pay["region"]["box_min_m"]); hi = np.array(pay["region"]["box_max_m"])
    cb = back.get("bbox_m", {}).get(rname)
    if cb is None or np.abs(np.array(cb) - np.array([lo, hi])).max() > 1e-8:
        fails.append(f"{rname} bounding box {cb} != dataset {[lo.tolist(), hi.tolist()]}")
    if bool(back.get("magnet_present")) != (pay["magnet"] is not None):
        fails.append(f"magnet object present={back.get('magnet_present')} but dataset magnet "
                     f"present={pay['magnet'] is not None}")
    if back["n_glyph_objects"] != n:
        fails.append(f"glyph objects {back['n_glyph_objects']} != {n}")
    dt = np.abs(np.array(back["physical_time_s"]) - np.array(pay["time_s"])).max()
    if dt > 1e-12:
        fails.append(f"physical time differs by {dt:.3e} s")
    fs = back.get("field_scale") or [0.0, float("nan")]
    if not abs(fs[1] - pay["scale_max"]) <= 1e-9 * pay["scale_max"]:
        fails.append(f"|{sym}| scale differs")
    per_step = {}
    ids_ref = np.asarray(pay["samples"]["id"])
    for k in steps:
        b = back["steps"][str(k)]
        ids = np.asarray(b["sample_id"])
        order = np.argsort(ids)
        if not np.array_equal(ids[order], np.sort(ids_ref)):
            fails.append(f"step {k}: sample identifiers differ")
            continue
        Jb = np.asarray(b["vectors"]).reshape(-1, 3)
        pos = {int(i): j for j, i in enumerate(ids_ref)}
        Jr = np.asarray(pay["vectors"][k])[[pos[int(i)] for i in ids]]
        scale = max(float(np.abs(Jr).max()), 1e-300)
        jerr = float(np.abs(Jb - Jr).max() / scale) if np.abs(Jr).max() > 0 else float(np.abs(Jb).max())
        if pay["magnet"] is not None:
            perr = float(np.abs(np.asarray(b["center_m"]) - np.asarray(pay["magnet"]["center_m"][k])).max())
            rerr = float(np.abs(np.asarray(b["rotation"]) - np.asarray(pay["magnet"]["rotation"][k])).max())
        else:
            perr = rerr = 0.0
        vis = [v for v in b["visible"] if v.startswith(f"{sym}_glyph_")]
        ok_vis = vis == [f"{sym}_glyph_{k:04d}"]
        label_ok = f"{pay['time_s'][k]:.3f} s" in b["time_label"]
        offset = back.get("glyph_display_offset_m")
        alen = back.get("arrow_length_m")
        if offset is None or alen is None or not (np.isfinite(offset) and offset >= 0.0 and alen > 0.0):
            fails.append(f"step {k}: display offset {offset} / arrow length {alen} missing or implausible")
            gworst = {}
        else:
            if abs(alen - spec["arrow_length_m"]) > 1e-12:
                fails.append(f"arrow length in file {alen} != requested {spec['arrow_length_m']}")
            gfails, gworst = check_glyphs(pay, b.get("glyphs", []), k, alen, offset,
                                          spec.get("colormap", DEFAULT_SPEC["colormap"]))
            fails.extend(gfails)
        per_step[str(k)] = {"rendered_arrows": gworst, "field_max_rel_err": jerr, "pose_center_max_err_m": perr,
                       "pose_rotation_max_err": rerr, "visible_glyphs": vis,
                       "time_label": b["time_label"]}
        if jerr > 1e-6:
            fails.append(f"step {k}: {sym} readback rel err {jerr:.2e}")
        if perr > 1e-8 or rerr > 1e-6:
            fails.append(f"step {k}: pose readback err {perr:.2e} m / {rerr:.2e}")
        if not ok_vis:
            fails.append(f"step {k}: visible glyph objects {vis}")
        if not label_ok:
            fails.append(f"step {k}: time label {b['time_label']!r}")
    return {"passed": not fails, "failures": fails, "steps": per_step,
            "tolerances": {"field_rel": 1e-6, "center_m": 1e-8, "rotation": 1e-6,
                           "note": "float32 mesh coordinates; field stored as float attribute"}}
