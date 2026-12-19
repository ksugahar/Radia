"""Profile the existing HEX charge-Gram setup routes on the pinned wheel."""

import argparse
import json
import os
from importlib.metadata import distribution, version
from itertools import product
from pathlib import Path

import ngsolve as ng
import numpy as np
from ngsolve.meshes import MakeStructured3DMesh
from radia import Solve
from radia.vim._vim import build_charge_gram

from analytic_sphere_ogrid import ogrid


def perturb(x, y, z):
    # Tilt each interior coordinate plane. Its intersections with the other
    # plane families keep all quad faces planar and preserve the cube surface.
    u = np.array((x, y, z)) - 0.5
    slope = 0.04 * np.cos(np.pi * u)
    slope[np.abs(u) == 0.5] = 0
    matrix = [[1, slope[0], 0], [0, 1, slope[1]], [slope[2], 0, 1]]
    return tuple(np.linalg.solve(matrix, u + 0.75 * slope))


def run(kind, n, geometry, order):
    if kind == "ogrid":
        mesh = ogrid(n, geometry)
    else:
        mesh = MakeStructured3DMesh(
            hexes=True, nx=n, ny=n, nz=n,
            mapping=perturb if kind == "planar_distortion" else lambda x, y, z: (x-.5, y-.5, z-.5),
        )
    field = ng.CF((0, 0, 10_000))
    with ng.TaskManager():
        result = Solve(mesh, mu_r=1000, H_ext=field, order=order, tol=1e-9,
                       curve_order=2 if geometry == 2 else None)
        gram = result["_charge_gram"]
        gf = result["gfM"]
        v = gf.vec.FV().NumPy().copy()
        load = ng.LinearForm(gf.space)
        load += field * gf.space.TestFunction() * ng.dx
        load.Assemble()
        rhs = load.vec.FV().NumPy()
        residual = np.linalg.norm(
            gram.apply_configured_demag(v, True) + gram.apply_configured_geometry_mass(v)/999 - rhs
        ) / np.linalg.norm(rhs)
    if not np.isfinite(residual) or residual > 1e-6:
        raise ArithmeticError(f"Linear true relative residual: {residual:.6g}")
    stats = result.get("hmat_stats") or dict(gram.stats())
    timings = {k: v for k, v in result.items() if k.endswith("_wall_s")}
    per_pair = {}
    for route in ("affine_near", "affine_far", "distorted_far", "general_near", "general_far"):
        count = stats.get("hex_blk_" + route, 0)
        if count:
            per_pair[route] = 1e6 * stats["hex_s_" + route] / count
    return dict(
        kind=kind, size=n, order=order, geometry_order=geometry, elements=mesh.ne,
        unknowns=result["ndof"], true_residual=float(residual), timings=timings,
        hmat_stats=stats, charge_gram_timings=build_charge_gram.last_timings,
        native_block_microseconds=per_pair,
    )


if __name__ == "__main__":
    ng.SetNumThreads(6)
    archive = json.loads(distribution("radia").read_text("direct_url.json"))
    digest = archive["archive_info"]["hashes"]["sha256"]
    if digest != "09c495519842a07a204258a472983247da2b9121d2a84227caacb90aec47a998":
        raise ValueError("Unexpected Radia wheel")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", nargs=4, metavar=("KIND", "SIZE", "GEOMETRY", "ORDER"))
    parser.add_argument("--output", type=Path, default=Path("mapped_hex_setup_profile.json"))
    args = parser.parse_args()
    output = args.output
    record = dict(
        source_sha="c41d76985b455eb69f042e8765cca4aac6e6ab2a", wheel_sha256=digest,
        affinity="processor group 0, logical CPUs 40-51", threads=6,
        versions={k: version(k) for k in ("radia", "ngsolve-radia", "netgen-mesher-radia", "mkl")},
        diagnostic_override={"RADIA_HDIV_BLOCK_CACHE_STATS": "1"}, cases=[],
        geometry_note="Tilted families of planes intersect at mesh vertices. Outer planes stay fixed; boundary vertices can slide within them.",
    )
    os.environ["RADIA_HDIV_BLOCK_CACHE_STATS"] = "1"
    cases = list(("ogrid", n, g, p) for n, g, p in product((2, 3), (1, 2), (1, 2)))
    cases += [(kind, n, 1, p) for kind, n, p in product(("affine", "planar_distortion"), (4, 6), (1, 2))]
    if args.case:
        kind, n, g, p = args.case
        chosen = (kind, int(n), int(g), int(p))
        if chosen not in cases:
            parser.error(f"Unknown profile case: {chosen}")
        cases = [chosen]
    for case in cases:
        print(case, flush=True)
        record["cases"].append(run(*case))
        output.write_text(json.dumps(record, indent=2, allow_nan=False) + "\n", encoding="utf-8", newline="\n")
