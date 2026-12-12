"""E lines in a microwave oven cavity fed by four waveguide ports whose phases make the field turn.

Model (qualitative): a PEC box 0.30 x 0.30 x 0.20 m with a ceramic plate (eps_r 6, 6 mm) on the floor and a
water cup (r 35 mm, h 60 mm, eps_r 78 - 10j) off centre, at 2.45 GHz.  Four WR-340 stubs (one per side wall)
carry TE10 with an exact port condition, n x curl E - j beta E_t = -2 j beta E_inc (time convention e^{jwt}).
NGSolve HCurl, complex, one sparse Cholesky factorisation and one solve per port; a frame is the sum
w_k E_k of the unit solves with port k lagging port 0 by k psi, and the drawn field is Re(E e^{j phase}).
psi ramps from 0 to 90 deg, so the standing pattern starts to turn although nothing moves.
Each unit solve checks its linear residual and the power balance (port inflow = water loss).

Lines are traced by radia.field_lines.trace_field_lines in the air above the plate only: they stop at the
walls, the plate (extent box) and the water (E is set to zero inside it, so a line stops at its surface),
because the field inside the water is not resolved at this mesh size.

    python microwave_E_lines_clip.py OUT_DIR [--frames 360] [--maxh 0.02] [--order 2] [--workers 6]
    then: blender_field_lines_video(OUT_DIR/clip.json, OUT_DIR/video)

A reduced run (--frames 3 --maxh 0.05 --order 1 --seeds 2 2 2) checks that the datasets and the manifest
are written.  Order 2 at maxh 0.02 is not mesh-converged in the water: the clip is an illustration.
"""
import argparse
import os
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

from clip_data import as_electric, body_look, box_mesh, write_manifest

C0, MU0, EPS0, F = 299792458.0, 4e-7 * np.pi, 8.8541878128e-12, 2.45e9
W, H, PT = 0.30, 0.20, 0.006
CUP = (0.19, 0.17, 0.035, 0.060)                      # centre x, y, radius, height [m]
EPS = {"air": 1.0, "guide": 1.0, "plate": 6.0, "water": 78 - 10j}
GA, GB, GL, ZC = 0.08636, 0.04318, 0.10, 0.13          # WR-340 broad, narrow side; stub length; centre height
PIN = 250.0                                             # incident power per port [W]
w0 = 2 * np.pi * F
k0 = w0 / C0
BETA = np.sqrt(k0 ** 2 - (np.pi / GA) ** 2)
E0 = np.sqrt(4 * w0 * MU0 * PIN / (GA * GB * BETA))     # TE10 peak field for PIN
PORTS = [(W + GL, 0, +1), (W + GL, 1, +1), (-GL, 0, -1), (-GL, 1, -1)]   # outer face, wall normal axis, sign
PER = 120                                               # frames per field period (slowed down)
LO, HI = np.array([0.0, 0.0, PT]), np.array([W, W, H])


def psi(f):
    u = np.clip((f - 90) / 60, 0, 1)
    return np.pi / 2 * u * u * (3 - 2 * u)


def weights(f):
    return [np.exp(-1j * k * psi(f)) for k in range(4)]


def geometry():
    from netgen.occ import Axes, Box, Cylinder, Glue, OCCGeometry, Pnt, Z
    box = Box(Pnt(0, 0, 0), Pnt(W, W, H))
    plate = Box(Pnt(0, 0, 0), Pnt(W, W, PT))
    plate.mat("plate")
    cup = Cylinder(Axes((CUP[0], CUP[1], PT), Z), CUP[2], CUP[3])
    cup.mat("water")
    cup.maxh = 0.0045
    inner = box - plate - cup
    inner.mat("air")
    stubs = []
    for pos, ax, sg in PORTS:
        lo, hi = [0, 0, ZC - GB / 2], [0, 0, ZC + GB / 2]
        t = 1 - ax
        lo[t], hi[t] = W / 2 - GA / 2, W / 2 + GA / 2
        lo[ax], hi[ax] = (W, W + GL) if sg > 0 else (-GL, 0)
        s = Box(Pnt(*lo), Pnt(*hi))
        s.mat("guide")
        s.maxh = 0.012
        stubs.append(s)
    g = Glue([inner, plate, cup, *stubs])
    for f in g.faces:   # "wall" only on the outer metal: plate top, cup and apertures stay interior
        c = f.center
        p = (c.x, c.y, c.z)
        f.name = "inner"
        if p[0] > W + 1e-9 or p[0] < -1e-9 or p[1] > W + 1e-9 or p[1] < -1e-9:
            f.name = "wall"
        elif min(abs(p[0]), abs(p[0] - W), abs(p[1]), abs(p[1] - W), abs(p[2]), abs(p[2] - H)) < 1e-9:
            ap = [(W, W / 2, ZC), (W / 2, W, ZC), (0, W / 2, ZC), (W / 2, 0, ZC)]
            f.name = "aperture" if any(np.linalg.norm(np.subtract(p, q)) < 1e-6 for q in ap) else "wall"
        for k, (pos, ax, sg) in enumerate(PORTS):
            if abs(p[ax] - pos) < 1e-9:
                f.name = f"port{k}"
    return OCCGeometry(g)


def unit_solves(maxh, order):
    """Four unit-port solutions (one factorisation) as coefficient arrays, with residual and power checks."""
    from ngsolve import (BND, CF, BilinearForm, GridFunction, HCurl, InnerProduct, Integrate, LinearForm, Mesh,
                         Norm, TaskManager, curl, ds, dx, sin, x, y)
    mesh = Mesh(geometry().GenerateMesh(maxh=maxh))
    fes = HCurl(mesh, order=order, dirichlet="wall", complex=True)
    u, v = fes.TnT()
    a = BilinearForm(fes, symmetric=True)
    a += (curl(u) * curl(v) - k0 ** 2 * mesh.MaterialCF(EPS, default=1.0) * u * v) * dx
    a += 1j * BETA * u.Trace() * v.Trace() * ds("port.*")
    with TaskManager():
        a.Assemble()
        inv = a.mat.Inverse(fes.FreeDofs(), inverse="sparsecholesky")

    def einc(k):
        pos, ax, sg = PORTS[k]
        t = [x, y][1 - ax] - (W / 2 - GA / 2)
        return CF((0, 0, E0 * sin(np.pi * t / GA)))

    sols, checks = [], []
    o = 2 * order + 4
    for k in range(4):
        f = LinearForm(fes)
        f += 2j * BETA * einc(k) * v.Trace() * ds(f"port{k}", bonus_intorder=4)
        g = GridFunction(fes)
        with TaskManager():
            f.Assemble()
            g.vec.data = inv * f.vec
            r = f.vec.CreateVector()
            r.data = a.mat * g.vec - f.vec
        free = np.array(list(fes.FreeDofs()), dtype=bool)
        res = np.linalg.norm(r.FV().NumPy()[free]) / np.linalg.norm(f.vec.FV().NumPy()[free])
        if res > 1e-6:
            raise RuntimeError(f"port {k}: linear residual {res:.2e} > 1e-6")
        loss = 0.5 * w0 * EPS0 * 10.0 * Integrate(Norm(g) ** 2, mesh, definedon=mesh.Materials("water"), order=o)
        inflow = 0.0                         # net Poynting inflow summed over all four ports
        for j in range(4):
            nrm = [CF((1, 0, 0)), CF((0, 1, 0))][PORTS[j][1]]
            Et = g - (g * nrm) * nrm
            ei = einc(j) if j == k else CF((0, 0, 0))
            inflow += Integrate(BETA / (w0 * MU0) * (InnerProduct(Et, ei).real - 0.5 * Norm(Et) ** 2), mesh, BND,
                                definedon=mesh.Boundaries(f"port{j}"), order=o)
        bal = abs(inflow - loss) / max(abs(inflow), 1e-30)
        if bal > 1e-6:
            raise RuntimeError(f"port {k}: port inflow {inflow:.6g} W and water loss {loss:.6g} W differ by {bal:.2e}")
        checks.append({"port": k, "residual": float(res), "water_loss_W": float(loss), "port_inflow_W": float(inflow),
                       "balance_rel": float(bal)})
        sols.append(g.vec.FV().NumPy().copy())
    return mesh, fes, sols, checks


_STATE = {}


def _init(maxh, order, sols):
    from ngsolve import GridFunction, HCurl, Mesh
    mesh = Mesh(geometry().GenerateMesh(maxh=maxh))
    fes = HCurl(mesh, order=order, dirichlet="wall", complex=True)
    if fes.ndof != len(sols[0]):
        raise RuntimeError("worker mesh differs from the solved mesh")
    _STATE.update(mesh=mesh, fes=fes, gf=GridFunction(fes), sols=np.array(sols))


def water_sdf(p):
    r = np.hypot(p[:, 0] - CUP[0], p[:, 1] - CUP[1])
    return np.maximum(r - CUP[2], np.maximum(PT - p[:, 2], p[:, 2] - PT - CUP[3]))


def frame(path, f, n_seed):
    from radia.field_lines import trace_field_lines, WriteFieldLinesHierarchicalDataFormat5
    mesh, gf = _STATE["mesh"], _STATE["gf"]
    gf.vec.FV().NumPy()[:] = np.asarray(weights(f)) @ _STATE["sols"]
    ph = 2 * np.pi * f / PER
    c, s = np.cos(ph), np.sin(ph)

    def field(p):
        p = np.asarray(p, float)
        q = np.clip(p, LO + 1e-9, HI - 1e-9)
        E = np.asarray(gf(mesh(q[:, 0], q[:, 1], q[:, 2]))).reshape(-1, 3)
        out = E.real * c - E.imag * s
        out[water_sdf(p) < 0] = 0.0          # stop at the water: its field is not resolved here
        return out

    g = [(np.arange(m) + 0.5) / m for m in n_seed]
    seeds = np.array([[0.02 + 0.26 * a, 0.02 + 0.26 * b, PT + 0.005 + 0.18 * cc]
                      for a in g[0] for b in g[1] for cc in g[2]])
    seeds = seeds[water_sdf(seeds) > 2e-3]
    lines, info = trace_field_lines(field, seeds, step_m=1.5e-3, max_steps=600, extent_m={"min": LO, "max": HI},
                                    interfaces=[water_sdf], closure_tol_m=1.5e-5)
    th = np.linspace(0, 2 * np.pi, 33)[:-1]
    ring = np.column_stack([CUP[0] + CUP[2] * np.cos(th), CUP[1] + CUP[2] * np.sin(th)])
    verts = np.r_[np.column_stack([ring, np.full(32, PT)]), np.column_stack([ring, np.full(32, PT + CUP[3])]),
                  [[CUP[0], CUP[1], PT + CUP[3]]]]
    i = np.arange(32)
    j = (i + 1) % 32
    tri = np.r_[np.column_stack([i, j, j + 32]), np.column_stack([i, j + 32, i + 32]),
                np.column_stack([i + 32, j + 32, np.full(32, 64)])]
    bodies = {"plate": box_mesh([W / 2, W / 2, PT / 2], [W / 2, W / 2, PT / 2]), "water": (verts, tri)}
    WriteFieldLinesHierarchicalDataFormat5(path, lines, bodies=bodies,
                         provenance={"source": "docs/blender_video/microwave_E_lines_clip.py", "frame": f,
                                     "phase_rad": ph, "port_lag_rad": psi(f)})
    as_electric(path)
    body_look(path, "plate", (0.85, 0.85, 0.80))
    body_look(path, "water", (0.20, 0.45, 0.95), 0.6)
    return len(lines)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("out")
    ap.add_argument("--frames", type=int, default=360)
    ap.add_argument("--maxh", type=float, default=0.02)
    ap.add_argument("--order", type=int, default=2)
    ap.add_argument("--seeds", type=int, nargs=3, default=[6, 6, 5])
    ap.add_argument("--workers", type=int, default=1)
    a = ap.parse_args()
    if not 1 <= a.workers <= 6:
        raise SystemExit("--workers must be 1..6")
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    mesh, fes, sols, checks = unit_solves(a.maxh, a.order)
    print({"tets": mesh.ne, "ndof": fes.ndof}, *checks, sep="\n", flush=True)
    paths = [out / f"frame_{f:04d}.h5" for f in range(a.frames)]
    with ProcessPoolExecutor(a.workers, initializer=_init, initargs=(a.maxh, a.order, sols)) as pool:
        for p, n in zip(paths, pool.map(frame, paths, range(a.frames), [a.seeds] * a.frames)):
            print(f"{p.name}: {n} lines", flush=True)
    cam = {"location_m": [0.15, -0.32, 0.36], "target_m": [0.15, 0.15, 0.07], "up": [0, 0, 1], "lens_mm": 30}
    m = write_manifest(out, paths, fps=30, camera=cam,
                       text=[{"name": "title", "body": "Microwave oven, 2.45 GHz: E lines", "x": 0.04, "y": 0.9,
                              "size": 0.05}])
    print("manifest", m)


if __name__ == "__main__":
    for v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS"):
        os.environ.setdefault(v, "1")
    main()
