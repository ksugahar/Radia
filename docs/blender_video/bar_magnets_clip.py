"""B lines of two bar magnets, the right one turning once about the y axis: one dataset per frame.

B is the closed form of a uniformly magnetised block (surface charges on its +-z faces, B = mu0 (H + M)).
Lines are traced by radia.field_lines.trace_field_lines with the magnet surfaces as interfaces, so no step
mixes the inside and outside fields.  Seeds sit on each magnet's mid-plane and turn with it.

    python bar_magnets_clip.py OUT_DIR [--frames 120] [--seeds 6] [--workers 6]
    then: blender_field_lines_video(OUT_DIR/clip.json, OUT_DIR/video)

A reduced run (--frames 3 --seeds 2) checks that the datasets and the manifest are written.  The full clip
traces 72 lines per frame (about 2 min per frame and process); --workers runs frames in parallel processes
(at most 6, one thread each).
"""
import argparse
import os
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from radia.field_lines import trace_field_lines, WriteFieldLinesHierarchicalDataFormat5

from clip_data import body_look, box_mesh, write_manifest

W, L, X = 0.008, 0.020, 0.030            # half width, half length (along the magnetisation), centre offset [m]
BR = 1.2                                  # remanence [T]
HALF = np.array([W, W, L])
CENTRES = np.array([[-X, 0, 0], [X, 0, 0]])
BOX = 0.2


def rot_y(th):
    c, s = np.cos(th), np.sin(th)
    return np.array([[c, 0, s], [0, 1, 0], [-s, 0, c]])


def block(q):
    """B of one block in its own frame (magnetised along +z); q are local points (n, 3)."""
    B = np.zeros_like(q)
    for sz in (1, -1):
        z = q[:, 2] - sz * L
        for sx in (1, -1):
            for sy in (1, -1):
                x, y = q[:, 0] - sx * W, q[:, 1] - sy * W
                r = np.sqrt(x * x + y * y + z * z)
                s = sz * sx * sy * BR / (4 * np.pi)
                B[:, 0] -= s * np.log(np.maximum(r + y, 1e-300))
                B[:, 1] -= s * np.log(np.maximum(r + x, 1e-300))
                B[:, 2] += s * np.arctan(x * y / np.where(z == 0, 1e-300, z) / r)
    B[np.all(np.abs(q) < HALF, axis=1), 2] += BR
    return B


def sdf_of(c, R):
    def sdf(p):
        q = np.abs((np.asarray(p, float) - c) @ R) - HALF
        return np.linalg.norm(np.maximum(q, 0), axis=1) + np.minimum(q.max(1), 0)
    return sdf


def frame(path, th, n_seed):
    Rs = [np.eye(3), rot_y(th)]

    def field(p):
        p = np.asarray(p, float)
        return sum(block((p - c) @ R) @ R.T for c, R in zip(CENTRES, Rs))

    a = ((np.arange(n_seed) + 0.5) / n_seed * 2 - 1) * W * 0.95
    plane = np.array([[u, v, 0.0] for u in a for v in a])
    seeds = np.concatenate([plane @ R.T + c for c, R in zip(CENTRES, Rs)])
    lines, info = trace_field_lines(field, seeds, step_m=5e-4, max_steps=4000,
                                    extent_m={"min": [-BOX] * 3, "max": [BOX] * 3},
                                    interfaces=[sdf_of(c, R) for c, R in zip(CENTRES, Rs)], closure_tol_m=5e-6)
    bodies = {f"magnet{i}": box_mesh(HALF, c, R) for i, (c, R) in enumerate(zip(CENTRES, Rs))}
    WriteFieldLinesHierarchicalDataFormat5(path, lines, bodies=bodies,
                         provenance={"source": "docs/blender_video/bar_magnets_clip.py", "angle_rad": th})
    body_look(path, "magnet0", (0.75, 0.12, 0.10))
    body_look(path, "magnet1", (0.12, 0.25, 0.75))
    return len(lines)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("out")
    ap.add_argument("--frames", type=int, default=120)
    ap.add_argument("--seeds", type=int, default=6, help="seeds per side of each magnet's mid-plane")
    ap.add_argument("--workers", type=int, default=1)
    a = ap.parse_args()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    if not 1 <= a.workers <= 6:
        raise SystemExit("--workers must be 1..6")
    paths = [out / f"frame_{f:04d}.h5" for f in range(a.frames)]
    angles = [2 * np.pi * f / a.frames for f in range(a.frames)]
    with ProcessPoolExecutor(a.workers) as pool:
        for f, n in enumerate(pool.map(frame, paths, angles, [a.seeds] * a.frames)):
            print(f"frame {f}: {n} lines, angle {np.degrees(angles[f]):.1f} deg", flush=True)
    cam = {"location_m": [0.0, -0.42, 0.16], "target_m": [0.0, 0.0, 0.0], "up": [0, 0, 1], "lens_mm": 40}
    m = write_manifest(out, paths, fps=30, camera=cam,
                       text=[{"name": "title", "body": "Two bar magnets: B lines", "x": 0.04, "y": 0.9, "size": 0.05}])
    print("manifest", m)


if __name__ == "__main__":
    for v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS"):
        os.environ.setdefault(v, "1")
    main()
