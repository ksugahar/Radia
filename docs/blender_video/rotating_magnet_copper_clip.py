"""B lines of a magnet turning and moving over a copper plate, with the eddy current |J| on the plate mid-plane.

The eddy current is the A-phi FEM of docs/maglev/demos/rotating_magnet_eddy.py (same plate, magnet, path and
T = 2 s period, Rm about 0.016), stepped with one implicit Euler step per frame.  B = B_magnet + B_eddy:
B_magnet is the closed form of the uniformly magnetised cube (checked against radia.Field at start-up) and
B_eddy is Biot-Savart of the FEM J, lumped to one point per element (the element's order-2 quadrature
moment).  Seeds sit on the magnet's mid-plane with equal flux (radia.flux_seeding) and move with it.

    python rotating_magnet_copper_clip.py OUT_DIR [--frames 360] [--maxh 0.0005] [--seeds 6] [--workers 6]
    then: blender_field_lines_video(OUT_DIR/clip.json, OUT_DIR/video)

A reduced run (--frames 3 --maxh 0.001 --seeds 2) checks that the datasets and the manifest are written.
Frame k is solver step k + 1: step 0 is the start from rest, where dA/dt is not defined.
"""
import argparse
import os
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "maglev" / "demos"))
import rotating_magnet_eddy as rme  # noqa: E402

from clip_data import body_look, box_mesh, grid_triangles, surface_map, write_manifest  # noqa: E402

MU0, HALF, T = rme.MU0, rme.MAG_MM * 0.5e-3, 2.0
PLATE_Y = -0.00025                         # plate mid-plane [m]
EXTENT = {"min": [-0.013, -0.005, -0.008], "max": [0.011, 0.008, 0.008]}


def pose(s):
    """Magnet centre and axes (columns u, v, w) at nominal step s of the demo path."""
    p = rme._pose(s)
    return np.array(p["origin"]), np.column_stack([p["u_axis"], p["v_axis"], p["w_axis"]])


def _lnp(w, R, q):
    """ln(w + R) without cancellation for w < 0 (q = R^2 - w^2)."""
    return np.where(w >= 0, np.log(w + R), np.log(np.maximum(q, 1e-300)) - np.log(R - w))


def b_cube_local(p):
    """Closed form in the magnet frame: charges +-M on the +-v faces, B = mu0 (H + M)."""
    X, Y, Z = p[:, 0], p[:, 1], p[:, 2]
    B = np.zeros_like(p)
    for y0, sg in ((HALF, 1.0), (-HALF, -1.0)):
        d = Y - y0
        d = np.where(d == 0, 1e-30, d)
        for xs, a in ((-HALF, 1.0), (HALF, -1.0)):
            for zs, b in ((-HALF, 1.0), (HALF, -1.0)):
                u, w = X - xs, Z - zs
                R = np.sqrt(u * u + d * d + w * w)
                s = sg * a * b
                B[:, 0] -= s * _lnp(w, R, u * u + d * d)
                B[:, 1] += s * np.arctan(u * w / (d * R))
                B[:, 2] -= s * _lnp(u, R, w * w + d * d)
    B *= rme.BR / (4 * np.pi)
    B[np.all(np.abs(p) < HALF, axis=1), 1] += rme.BR
    return B


def check_closed_form():
    import ngsolve as ng
    import radia
    mag = radia.MagnetBox([0, 0, 0], [2 * HALF] * 3, [0, rme.BR / MU0, 0])
    P = np.random.default_rng(0).uniform(-4 * HALF, 4 * HALF, (40, 3))
    with ng.TaskManager():
        ref = np.asarray(radia.Field(mag, "b", P.tolist()), float).reshape(-1, 3)
    err = np.abs(b_cube_local(P) - ref).max() / np.abs(ref).max()
    if err > 1e-9:
        raise RuntimeError(f"closed-form cube differs from radia.Field by {err:.2e} (relative)")
    return err


def b_eddy(pts, Jw, pc, chunk=256):
    """Biot-Savart of point currents Jw (J times element volume) at pc."""
    out = np.zeros_like(pts)
    Jw = Jw * (MU0 / (4 * np.pi))
    for i in range(0, len(pts), chunk):
        q = pts[i:i + chunk]
        rx, ry, rz = (q[:, k:k + 1] - pc[None, :, k] for k in range(3))
        inv = (rx * rx + ry * ry + rz * rz) ** -1.5
        ax, ay, az = rx * inv, ry * inv, rz * inv
        out[i:i + chunk, 0] = az @ Jw[:, 1] - ay @ Jw[:, 2]
        out[i:i + chunk, 1] = ax @ Jw[:, 2] - az @ Jw[:, 0]
        out[i:i + chunk, 2] = ay @ Jw[:, 0] - ax @ Jw[:, 1]
    return out


def solve(frames, maxh, n_grid):
    """Implicit Euler over one period; returns per frame the lumped J moments, the mid-plane |J| grid and the pose."""
    import radia
    from ngsolve import (CF, BilinearForm, Det, GridFunction, InnerProduct, IntegrationRule, LinearForm,
                         TaskManager, TET, VOL, dx, grad, specialcf, x, y, z)
    mesh, fes, fesA, fesP, fesS, (A, phi, W, psi), Mbf, msig, Kterm = rme.build(maxh)
    nf = frames + 1
    S = np.arange(nf) * rme.NSTEP / nf
    dt = T / nf
    mag = radia.MagnetBox([0, 0, 0], [2 * HALF] * 3, [0, rme.BR / MU0, 0])
    As = []
    for s in S:
        g = GridFunction(fesS)
        g.Set(radia.FieldCoefficient(mag, "a", **rme._pose(s)))
        As.append(g)
    with TaskManager():
        Abf = BilinearForm(fes, symmetric=True)
        Abf += (msig + dt * Kterm) * dx
        Abf.Assemble()
        inv = Abf.mat.Inverse(fes.FreeDofs(), inverse="sparsecholesky")
    ir = IntegrationRule(TET, 2)
    mips = mesh.MapToAllElements(ir, VOL)
    pq = np.asarray(CF((x, y, z))(mips)).reshape(mesh.ne, len(ir.weights), 3)
    wq = (np.array(ir.weights)[None, :] * np.abs(np.asarray(Det(specialcf.JacobianMatrix(3))(mips)))
          .reshape(mesh.ne, -1))
    vol = wq.sum(1)
    pc = (pq * wq[..., None]).sum(1) / vol[:, None]
    xs = np.linspace(-0.00598, 0.00598, n_grid)
    grid = np.array([[a, PLATE_Y, b] for b in xs for a in xs])
    gp = mesh(grid[:, 0], grid[:, 1], grid[:, 2])
    free = np.array(list(fes.FreeDofs()), dtype=bool)
    u, out = GridFunction(fes), GridFunction(fes)
    rhs, chk, res_max, result = u.vec.CreateVector(), u.vec.CreateVector(), 0.0, []
    for n in range(1, nf):
        lf = LinearForm(fes)
        lf += rme.SIGMA * (InnerProduct(As[n] - As[n - 1], W) + InnerProduct(As[n] - As[n - 1], grad(psi))) * dx
        lf.Assemble()
        rhs.data = Mbf.mat * u.vec - lf.vec
        out.vec.data = inv * rhs
        chk.data = Abf.mat * out.vec - rhs
        r = chk.FV().NumPy()[free]
        res = np.linalg.norm(r) / np.linalg.norm(rhs.FV().NumPy()[free])
        if res > 1e-6:
            raise RuntimeError(f"step {n}: linear residual {res:.2e} > 1e-6")
        res_max = max(res_max, res)
        Ar, Ph = out.components
        Ar_o, Ph_o = u.components
        J = (-rme.SIGMA / dt) * ((As[n] - As[n - 1]) + (Ar - Ar_o) + (grad(Ph) - grad(Ph_o)))
        Jq = np.asarray(J(mips)).reshape(mesh.ne, -1, 3)
        Jw = (Jq * wq[..., None]).sum(1)                 # element moment: int J dV
        Jg = np.linalg.norm(np.asarray(J(gp)).reshape(-1, 3), axis=1)
        c, R = pose(S[n])
        result.append({"step": n, "time_s": n * dt, "Jw": Jw, "absJ_grid": Jg, "centre": c, "rot": R})
        u.vec.data = out.vec
    return result, pc, grid, {"ne": mesh.ne, "ndof": fes.ndof, "residual_max": res_max, "dt_s": dt}


def frame(path, fr, pc, n_seed):
    from radia.field_lines import TraceFieldLines, WriteFieldLinesHierarchicalDataFormat5
    from radia.flux_seeding import ComputeEqualFluxSeeds, BuildPlanarPatch
    c, R, Jw = fr["centre"], fr["rot"], fr["Jw"]

    def field(p):
        p = np.asarray(p, float)
        return b_cube_local((p - c) @ R) @ R.T + b_eddy(p, Jw, pc)

    def sdf(p):
        q = np.abs((np.asarray(p, float) - c) @ R) - HALF
        return np.linalg.norm(np.maximum(q, 0), axis=1) + np.minimum(q.max(1), 0)

    ch = BuildPlanarPatch(c + R @ np.array([-HALF, 0, -HALF]) * 0.98, R[:, 0] * 2 * HALF * 0.98, R[:, 2] * 2 * HALF * 0.98)

    def flux(xi, eta):
        P = ch.chart(xi, eta)
        sh = P.shape[:-1]
        return (field(P.reshape(-1, 3)) * ch.area_vector(xi, eta).reshape(-1, 3)).sum(1).reshape(sh)

    nodes = np.linspace(0, 1, 17)
    seeds = ComputeEqualFluxSeeds(flux, xi_nodes=nodes, eta_nodes=nodes, n_u=n_seed, n_v=n_seed, chart=ch.chart)
    lines, info = TraceFieldLines(field, seeds.points_m, step_m=5e-5, max_steps=6000, extent_m=EXTENT,
                                    interfaces=[sdf], closure_tol_m=5e-7)
    WriteFieldLinesHierarchicalDataFormat5(path, lines, bodies={"magnet": box_mesh([HALF] * 3, c, R)},
                         provenance={"source": "docs/blender_video/rotating_magnet_copper_clip.py",
                                     "solver_step": fr["step"], "time_s": fr["time_s"]})
    body_look(path, "magnet", (0.80, 0.80, 0.82))
    return len(lines)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("out")
    ap.add_argument("--frames", type=int, default=360)
    ap.add_argument("--maxh", type=float, default=0.0005)
    ap.add_argument("--seeds", type=int, default=6)
    ap.add_argument("--grid", type=int, default=121, help="vertices per side of the |J| map")
    ap.add_argument("--workers", type=int, default=1)
    a = ap.parse_args()
    if not 1 <= a.workers <= 6:
        raise SystemExit("--workers must be 1..6")
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    print(f"closed-form cube vs radia.Field: {check_closed_form():.1e}", flush=True)
    frames, pc, grid, rec = solve(a.frames, a.maxh, a.grid)
    print(rec, flush=True)
    paths = [out / f"frame_{k:04d}.h5" for k in range(a.frames)]
    with ProcessPoolExecutor(a.workers) as pool:
        counts = list(pool.map(frame, paths, frames, [pc] * a.frames, [a.seeds] * a.frames))
    tri = grid_triangles(a.grid, a.grid)
    for p, fr, n in zip(paths, frames, counts):
        surface_map(p, "plate_midplane", grid, tri, fr["absJ_grid"], "A/m^2", "abs J on the plate mid-plane")
        print(f"{p.name}: step {fr['step']}, {n} lines", flush=True)
    cam = {"location_m": [0.0, 0.020, -0.016], "target_m": [-0.001, 0.0005, 0.0], "up": [0, 1, 0], "lens_mm": 50}
    m = write_manifest(out, paths, fps=30, camera=cam, time_s=[fr["time_s"] for fr in frames],
                       text=[{"name": "title", "body": "Magnet over copper: B lines and eddy current",
                              "x": 0.04, "y": 0.9, "size": 0.045}])
    print("manifest", m)


if __name__ == "__main__":
    for v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS"):
        os.environ.setdefault(v, "1")
    main()
