"""A clip of traced field lines: text-free frames, a Video Sequencer edit with text strips, an MP4, all checked.

Input is a ``radia.field-lines-video.v1`` manifest (JSON): fps, a list of ``radia.field-lines.v1``
HDF5 frames (one solver step each), the camera (one fixed view or a keyframe path) and the text strips.  Frames are rendered
without any text (policy: text is never burned into images); the text lives as strips in the
saved edit .blend, from which the MP4 is encoded, so wording changes need no re-render.
Sampled frames are saved as .blend and reopened in a separate process: tubes, colours, the
traced vector, bodies and surface maps are compared with the dataset of that frame.
"""
from __future__ import annotations

import json
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

from . import remote
from .field_animation import COLORMAPS, DEVICES, _run, _sha256, resolve_worker
from .field_lines import _diagonal, color_fraction, compare, load_dataset

MANIFEST_SCHEMA = "radia.field-lines-video.v1"
DEFAULT_SPEC = {
    "tube_radius_m": None, "tube_sides": 8, "colormap": "turbo", "color_scale": "log",
    "field_scale": "global", "log_decades": 3.0, "line_emission": 1.0, "body_alpha": 1.0,
    "surface_colormap": "inferno", "surface_scale": "global", "surface_emission": 1.0,
    "background_rgb": [0.004, 0.006, 0.012], "sun_energy": 3.0,
    "samples": 16, "threads": 8, "workers": 1, "resolution": [1280, 720], "device": "CPU",
    "hosts": ["local"],
    "check_frames": None, "font_path": None,
}
MAX_WORKERS, MAX_THREADS = 6, 8  # host rule: at most 6 jobs of 8 cores


def _positive_pair(v, what):
    if not (isinstance(v, list) and len(v) == 2 and all(isinstance(x, (int, float)) for x in v)
            and np.all(np.isfinite(v)) and 0 <= v[0] < v[1]):
        raise ValueError(f"{what} must be 'global' or [lo, hi] with 0 <= lo < hi")
    return float(v[0]), float(v[1])


_CAM_KEYS = {"location_m", "target_m", "up", "lens_mm"}


def _check_view(c, what):
    if not (isinstance(c, dict) and set(c) == _CAM_KEYS):
        raise ValueError(f"{what} must have exactly {sorted(_CAM_KEYS)}")
    for k in ("location_m", "target_m", "up"):
        if not (isinstance(c[k], list) and len(c[k]) == 3 and np.all(np.isfinite(c[k]))):
            raise ValueError(f"{what} {k} must be 3 finite numbers")
    if np.linalg.norm(np.subtract(c["target_m"], c["location_m"])) <= 0 or np.linalg.norm(c["up"]) <= 0:
        raise ValueError(f"{what}: target must differ from the location and up must be nonzero")
    if not (isinstance(c["lens_mm"], (int, float)) and 1 <= c["lens_mm"] <= 1000):
        raise ValueError(f"{what} lens_mm must be in 1..1000")
    return c


def _check_camera(cam, n):
    """One fixed view, or a path: a list of views with "frame", the first at 0 and the last at n - 1."""
    if isinstance(cam, dict):
        return _check_view(cam, "camera")
    if not (isinstance(cam, list) and len(cam) >= 2 and all(isinstance(c, dict) for c in cam)):
        raise ValueError("camera must be one view or a list of at least two keyframe views with 'frame'")
    keys = [c.get("frame") for c in cam]
    if not (all(isinstance(f, int) for f in keys) and keys[0] == 0 and keys[-1] == n - 1
            and all(b > a for a, b in zip(keys, keys[1:]))):
        raise ValueError(f"camera keyframes {keys} must be increasing integers from 0 to {n - 1}")
    for c in cam:
        _check_view({k: v for k, v in c.items() if k != "frame"}, f"camera keyframe {c['frame']}")
    return cam


def _slerp(a, b, t):
    a, b = a / np.linalg.norm(a), b / np.linalg.norm(b)
    w = np.arccos(np.clip(a @ b, -1.0, 1.0))
    if w < 1e-9:
        return a
    return (np.sin((1 - t) * w) * a + np.sin(t * w) * b) / np.sin(w)


def camera_views(cam, n):
    """One view per frame.  Between keyframes (smoothstep in time) the target and lens move linearly and
    the camera orbits the target: its direction is slerped and its distance interpolated geometrically."""
    if isinstance(cam, dict):
        return [cam] * n
    out = []
    for a, b in zip(cam, cam[1:]):
        pa, pb = np.array(a["target_m"], float), np.array(b["target_m"], float)
        da, db = np.array(a["location_m"], float) - pa, np.array(b["location_m"], float) - pb
        for f in range(a["frame"], b["frame"]):
            u = (f - a["frame"]) / (b["frame"] - a["frame"])
            t = u * u * (3 - 2 * u)
            target = pa + t * (pb - pa)
            r = np.linalg.norm(da) ** (1 - t) * np.linalg.norm(db) ** t
            out.append({"location_m": (target + r * _slerp(da, db, t)).tolist(), "target_m": target.tolist(),
                        "up": _slerp(np.array(a["up"], float), np.array(b["up"], float), t).tolist(),
                        "lens_mm": float(a["lens_mm"] + t * (b["lens_mm"] - a["lens_mm"]))})
    last = cam[-1]
    out.append({k: last[k] for k in _CAM_KEYS})
    return out


def camera_fails(back, want):
    """The camera stored in a reopened frame against the view planned for that frame."""
    if back is None:
        return ["no camera in the saved frame"]
    loc, tgt = np.array(want["location_m"], float), np.array(want["target_m"], float)
    d = np.linalg.norm(tgt - loc)
    fails = []
    if np.linalg.norm(np.array(back["location_m"]) - loc) > 1e-5 * d:
        fails.append(f"camera at {back['location_m']}, planned {want['location_m']}")
    f = np.array(back["forward"], float)
    if np.degrees(np.arccos(np.clip(f @ (tgt - loc) / (np.linalg.norm(f) * d), -1, 1))) > 0.01:
        fails.append(f"camera looks along {back['forward']}, planned toward {want['target_m']}")
    if abs(back["lens_mm"] - want["lens_mm"]) > 1e-4 * want["lens_mm"]:
        fails.append(f"camera lens {back['lens_mm']} mm, planned {want['lens_mm']}")
    return fails


def load_manifest(path):
    """Read and check the manifest; return it with absolute frame paths."""
    path = Path(path).resolve()
    m = json.loads(path.read_text(encoding="utf-8"))
    if m.get("schema") != MANIFEST_SCHEMA:
        raise ValueError(f"manifest schema {m.get('schema')!r} is not {MANIFEST_SCHEMA!r}")
    unknown = set(m) - {"schema", "fps", "frames", "time_s", "camera", "text", "title"}
    if unknown:
        raise ValueError(f"unknown manifest keys: {sorted(unknown)}")
    fps = m.get("fps")
    if not (isinstance(fps, int) and 1 <= fps <= 120):
        raise ValueError("fps must be an integer in 1..120")
    frames = m.get("frames")
    if not (isinstance(frames, list) and frames and all(isinstance(f, str) for f in frames)):
        raise ValueError("frames must be a non-empty list of dataset paths")
    frames = [(path.parent / f).resolve() for f in frames]
    missing = [str(f) for f in frames if not f.is_file()]
    if missing:
        raise ValueError(f"missing frame datasets: {missing[:3]}{' ...' if len(missing) > 3 else ''}")
    t = m.get("time_s")
    if t is not None and not (len(t) == len(frames) and np.all(np.diff(t) > 0)):
        raise ValueError("time_s must have one increasing value per frame")
    cam = _check_camera(m.get("camera"), len(frames))
    text = []
    for i, s in enumerate(m.get("text", [])):
        need = {"name", "body", "x", "y", "size"}
        if not (isinstance(s, dict) and need <= set(s) <= need | {"start", "end", "rgba"}):
            raise ValueError(f"text {i} must have {sorted(need)} and optional start, end, rgba")
        s = {"start": 0, "end": -1, "rgba": [1.0, 1.0, 1.0, 1.0], **s}
        end = len(frames) - 1 if s["end"] < 0 else s["end"]
        if not (0 <= s["start"] <= end < len(frames)):
            raise ValueError(f"text {s['name']!r}: frames {s['start']}..{s['end']} outside the clip of {len(frames)}")
        if not (0 <= s["x"] <= 1 and 0 <= s["y"] <= 1 and 0 < s["size"] <= 0.5 and len(s["rgba"]) == 4):
            raise ValueError(f"text {s['name']!r}: x, y in [0, 1], size in (0, 0.5] of the height, rgba 4 values")
        text.append(s)
    return {**m, "frames": frames, "text": text, "camera": cam}


def _spec(spec):
    s = dict(DEFAULT_SPEC)
    unknown = set(spec or {}) - set(DEFAULT_SPEC)
    if unknown:
        raise ValueError(f"unknown spec keys: {sorted(unknown)}")
    s.update(spec or {})
    for k in ("colormap", "surface_colormap"):
        if s[k] not in COLORMAPS:
            raise ValueError(f"unknown {k} {s[k]!r}; expected one of {tuple(COLORMAPS)}")
    if s["device"] not in DEVICES:
        raise ValueError(f"unknown device {s['device']!r}; expected one of {DEVICES}")
    remote.check_hosts(s["hosts"])
    if s["color_scale"] not in ("linear", "log"):
        raise ValueError("color_scale must be linear or log")
    if int(s["tube_sides"]) < 3:
        raise ValueError("tube_sides must be at least 3")
    if not (1 <= int(s["workers"]) <= MAX_WORKERS and 1 <= int(s["threads"]) <= MAX_THREADS):
        raise ValueError(f"workers must be 1..{MAX_WORKERS} and threads 1..{MAX_THREADS}")
    if not (s["log_decades"] > 0):
        raise ValueError("log_decades must be positive")
    if s["font_path"] is not None and not Path(s["font_path"]).is_file():
        raise ValueError(f"font_path {s['font_path']!r} does not exist")
    return s


def scales(datas, s):
    """Fixed colour scales for the whole clip: lines (lo, hi) and each surface quantity (lo, hi)."""
    mags = np.concatenate([np.linalg.norm(d["B"], axis=1) for d in datas])
    if s["field_scale"] == "global":
        hi = float(mags.max())
        lo = hi * 10.0 ** -s["log_decades"] if s["color_scale"] == "log" else 0.0
    else:
        lo, hi = _positive_pair(s["field_scale"], "field_scale")
    if not hi > 0 or (s["color_scale"] == "log" and not lo > 0):
        raise ValueError("line colour scale must be positive (log needs lo > 0)")
    surf = {}
    names = set().union(*(d["surfaces"] for d in datas))
    for name in sorted(names):
        if s["surface_scale"] == "global":
            surf[name] = (0.0, float(max(d["surfaces"][name]["values"].max() for d in datas if name in d["surfaces"])))
        else:
            surf[name] = _positive_pair(s["surface_scale"], "surface_scale")
        if not surf[name][1] > 0:
            raise ValueError(f"surface {name!r} is zero on every frame: no colour scale")
    return (lo, hi), surf


def _payload(d, s, line_scale, surf_scale):
    t = color_fraction(np.linalg.norm(d["B"], axis=1), s["color_scale"], *line_scale)
    return {"schema": "radia.field-lines.v1", "provenance": d["provenance"], "field": d["field"],
            "offset": d["offset"].tolist(), "closed": d["closed"].tolist(), "seed_index": d["seed_index"].tolist(),
            "xyz": d["xyz"].tolist(), "B": d["B"].tolist(), "color_t": t.tolist(), "scale_max": line_scale[1],
            "bodies": {k: {"vertices": v.tolist(), "triangles": tr.tolist()} for k, (v, tr) in d["bodies"].items()},
            "body_looks": d["body_looks"],
            "surfaces": {k: {"vertices": sf["vertices"].tolist(), "triangles": sf["triangles"].tolist(),
                             "t": color_fraction(sf["values"], "linear", *surf_scale[k]).tolist()}
                         for k, sf in d["surfaces"].items()}}


def compare_edit(manifest, back, n):
    """The reopened edit against the manifest: frames, fps, text strips; and the MP4 frame count."""
    fails = []
    if back["fps"] != manifest["fps"] or (back["frame_start"], back["frame_end"]) != (1, n):
        fails.append(f"edit timing fps {back['fps']} frames {back['frame_start']}..{back['frame_end']}")
    if len(back["images"]) != 1 or back["images"][0] != [f"{k:04d}.png" for k in range(n)]:
        fails.append("edit image strip does not hold the rendered frames in order")
    want = {t["name"]: t for t in manifest["text"]}
    got = {t["name"]: t for t in back["texts"]}
    if set(want) != set(got):
        fails.append(f"text strips {sorted(got)} differ from {sorted(want)}")
    else:
        for name, w in want.items():
            g, end = got[name], (n - 1 if w["end"] < 0 else w["end"])
            same = (g["body"] == w["body"] and (g["start"], g["end"]) == (w["start"], end)
                    and np.allclose([g["x"], g["y"], g["size"]], [w["x"], w["y"], w["size"]], atol=1e-5)
                    and np.allclose(g["rgba"], w["rgba"], atol=1e-6))
            if not same:
                fails.append(f"text strip {name!r} differs")
    if back["mp4_frames"] != n:
        fails.append(f"MP4 has {back['mp4_frames']} frames, expected {n}")
    return fails


def field_lines_video(manifest_path, out_dir, spec=None, timeout_s=6 * 3600):
    """Render, edit, encode and verify a field-line clip; return the result record."""
    man, s = load_manifest(manifest_path), _spec(spec)
    datas = [load_dataset(f) for f in man["frames"]]
    if len({d["field"]["key"] for d in datas}) != 1:
        raise ValueError("every frame must trace the same field (B or E)")
    n = len(datas)
    if s["tube_radius_m"] is None:
        s["tube_radius_m"] = 0.0025 * max(_diagonal(d) for d in datas)
    line_scale, surf_scale = scales(datas, s)
    checks = sorted(set(s["check_frames"] if s["check_frames"] is not None else [0, n // 2, n - 1]))
    if not all(isinstance(k, int) and 0 <= k < n for k in checks):
        raise ValueError(f"check_frames must be frame indices in 0..{n - 1}")
    exe, worker, version = resolve_worker()
    out = Path(out_dir).resolve()
    (out / "frames").mkdir(parents=True, exist_ok=True)
    stem = Path(manifest_path).stem
    maps = {s["colormap"]: COLORMAPS[s["colormap"]], s["surface_colormap"]: COLORMAPS[s["surface_colormap"]]}
    with tempfile.TemporaryDirectory(prefix="radia_blender_video_") as wd:
        wd = Path(wd)
        paths = []
        for k, d in enumerate(datas):
            p = wd / f"payload_{k:04d}.json"
            p.write_text(json.dumps(_payload(d, s, line_scale, surf_scale)), encoding="utf-8")
            paths.append(str(p))
        blends = {str(k): str(out / f"check_{k:04d}.blend") for k in checks}
        nw = min(int(s["workers"]), n)

        views = camera_views(man["camera"], n)

        def job(w):
            (wd / f"w{w}").mkdir()
            req = {"schema": "radia.field-lines.v1", "spec": s, "colormaps": maps,
                   "scale_max": line_scale[1], "frames": [[k, paths[k], views[k]] for k in range(w, n, nw)],
                   "frames_dir": str(out / "frames"),  # Path / "{:04d}.png" drops the folder: "{:" reads as a drive
                   "check_blends": {k: v for k, v in blends.items() if int(k) % nw == w}}
            return _run(exe, worker, "render_video", req, wd / f"w{w}", timeout_s, s["hosts"][w % len(s["hosts"])])

        with ThreadPoolExecutor(nw) as pool:
            list(pool.map(job, range(nw)))
        frame_files = [str(out / "frames" / f"{k:04d}.png") for k in range(n)]
        frame_check = {}
        for k in checks:
            back = _run(exe, worker, "inspect_lines", {"blend_path": blends[str(k)]}, wd, 600)
            d = datas[k]
            res = compare(d, back, {**s, "colormap": s["colormap"]}, line_scale[1],
                          color_t=color_fraction(np.linalg.norm(d["B"], axis=1), s["color_scale"], *line_scale),
                          surface_t={nm: color_fraction(sf["values"], "linear", *surf_scale[nm])
                                     for nm, sf in d["surfaces"].items()})
            if back.get("field_key") != d["field"]["key"]:
                res["failures"].append(f"stored field {back.get('field_key')!r} is not {d['field']['key']!r}")
            if back.get("text_objects"):
                res["failures"].append(f"text objects in the rendered scene: {back['text_objects']}")
            res["failures"] += camera_fails(back.get("camera"), views[k])
            res["passed"] = not res["failures"]
            frame_check[k] = res
        edit = str(out / f"{stem}_edit.blend")
        mp4 = str(out / f"{stem}.mp4")
        _run(exe, worker, "build_edit", {"frame_files": frame_files, "fps": man["fps"], "text": man["text"],
                                         "resolution": s["resolution"], "font_path": s["font_path"],
                                         "threads": s["threads"], "edit_path": edit, "mp4_path": mp4}, wd, timeout_s)
        back_edit = _run(exe, worker, "inspect_edit", {"edit_path": edit, "mp4_path": mp4}, wd, 600)
    edit_fails = compare_edit(man, back_edit, n)
    passed = all(r["passed"] for r in frame_check.values()) and not edit_fails
    files = [edit, mp4, *blends.values()]
    return {"status": "ok" if passed else "mismatch",
            "artifacts": {"frames_dir": str(out / "frames"), "edit_blend": edit, "mp4": mp4,
                          "check_blends": list(blends.values())},
            "sha256": {p: _sha256(p) for p in files},
            "frames_sha256": [_sha256(f) for f in frame_files],
            "frames": n, "fps": man["fps"], "field": datas[0]["field"],
            "color_scale": {"lines": [s["color_scale"], *line_scale],
                            "surfaces": {k: ["linear", *v] for k, v in surf_scale.items()}},
            "frame_checks": frame_check, "edit_check": {"passed": not edit_fails, "failures": edit_fails,
                                                         "readback": back_edit},
            "blender": version, "worker_sha256": _sha256(worker), "spec": s,
            "note": "Frames carry no text; text strips live in the edit .blend. Readability is not validation."}
