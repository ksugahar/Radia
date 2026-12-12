"""
Kelvin Benchmark: verify a Cubit-meshed Kelvin pipeline against a known
analytical solution.

Loads a `.vol` (with `magnetic`, `air`, `kelvin` materials and
`sphere`, `kelvin_int`, `kelvin_ext` sidesets), applies a uniform
external field along one of the principal axes, solves the
Omega-Reduced Omega + Kelvin scalar-potential equation and probes the
field at the probe point (default origin).  Compares to the analytical
interior field for a magnetic sphere in uniform field:

    H_inside = 3 / (mu_r + 2) * H0  along the field-axis direction

JSON output keys:
    Hi_origin       float   probed component along the field-axis
    Hi_analytical   float   3 / (mu_r + 2) * H0
    error_pct       float   100 * (Hi_origin - Hi_analytical) / Hi_analytical
    ne, ndof, slaved_dofs   FES diagnostics
    converged       bool
    n_iterations    int     (linear solve = 1)

Required sidesets / blocks in the .vol:
    blocks:    magnetic, air, kelvin
    sidesets:  sphere       (mag-air interface)
               kelvin_int   (air outer cap, paired with kelvin_ext)
               kelvin_ext   (kelvin outer cap)
    bbnodeset: GND          (Kelvin sphere centre, Dirichlet anchor)

Usage (called by the Electromagnet Simulink block / `EMDesignSpec` Kelvin Benchmark mode):
    python calc_kelvin_benchmark.py --vol model.vol --mu-r 100 \\
        --H0 1.0 --field-axis z --fes-order 2 --R-kelvin 0.20

Layer 4 contract (CLAUDE.md): NO `import cubit`, NO PySide6.
"""

import argparse
import json
import math
import os
import sys

_this_dir = os.path.dirname(os.path.abspath(__file__))
if _this_dir not in sys.path:
    sys.path.insert(0, _this_dir)

from calc_common import (
    SetupPaths, ReportProgress, ComputeMain,
    DetectKelvinOffset, AddPeriodicKelvin, ApplyFiniteElementInverse,
)


_AXIS_INDEX = {"x": 0, "y": 1, "z": 2}


def _log(msg):
    ReportProgress("KELVIN_BENCH", msg)


def SolveKelvinBenchmark(vol_path, mu_r=100.0, H0=1.0,
                            field_axis="z", fes_order=2,
                            R_kelvin=0.20,
                            probe=(1e-10, 1e-10, 1e-10),
                            output_msh=None):
    """Run Omega-Reduced Omega + Kelvin and return field probe vs analytical.

    Args:
        vol_path: Netgen .vol with magnetic / air / kelvin blocks and
            sphere / kelvin_int / kelvin_ext sidesets.
        mu_r: Magnetic sphere relative permeability.
        H0: Uniform external field amplitude [A/m].
        field_axis: "x" | "y" | "z" -- direction of H0.
        fes_order: H1 polynomial order.  Use >= 2 for Kelvin (curved
            geometry) per docs/kelvin/CONVENTION.md.
        R_kelvin: Kelvin sphere radius [m].  Must match the .vol mesh.
        probe: (x, y, z) probe point in the magnetic interior.
        output_msh: Optional path to write a GMSH .msh post-export.
    """
    if field_axis not in _AXIS_INDEX:
        raise ValueError(f"--field-axis must be x|y|z, got {field_axis!r}")
    field_idx = _AXIS_INDEX[field_axis]

    SetupPaths()

    import ngsolve
    from ngsolve import (Mesh, H1, Periodic, BilinearForm, LinearForm,
                         GridFunction, CoefficientFunction, BND, ds, dx,
                         specialcf, x, y, z, grad, sqrt, TaskManager)

    # Pull the Kelvin reluctivity helper from radia.kelvin_source.
    from radia.kelvin_source import (KelvinPermeabilityFactor, BuildMaterialCoefficientFunction)

    mu0 = 4.0 * math.pi * 1.0e-7

    # ---- Load mesh + Kelvin Periodic identification ----
    if not vol_path or not os.path.exists(vol_path):
        return {"error": f".vol not found: {vol_path}"}

    _log(f"loading {vol_path}")
    mesh = Mesh(vol_path)
    materials = mesh.GetMaterials()
    boundaries = mesh.GetBoundaries()
    _log(f"materials={list(materials)}, BNDs={sorted(set(boundaries))}")

    for required in ("magnetic", "air", "kelvin"):
        if required not in materials:
            return {"error": f"required material {required!r} missing; "
                             f"got {list(materials)}"}
    for required in ("sphere", "kelvin_int", "kelvin_ext"):
        if required not in boundaries:
            return {"error": f"required boundary {required!r} missing; "
                             f"got {sorted(set(boundaries))}"}

    offset = DetectKelvinOffset(mesh)
    _log(f"kelvin_offset = {offset}")
    if AddPeriodicKelvin(mesh, offset):
        mesh = ngsolve.Mesh(mesh.ngmesh)

    if fes_order >= 2:
        # Loading applied the stored curving; Mesh.Curve on a loaded mesh is
        # only safe against its own embedded CAD (see radia.mesh_curve).
        from radia.mesh_curve import CurveOrderError, EnsureCurveOrder
        try:
            with ngsolve.TaskManager():
                curve = EnsureCurveOrder(mesh, fes_order, vol_path=vol_path,
                                           what=str(vol_path))
        except CurveOrderError as exc:
            return {"error": str(exc)}
        _log(f"geometry order {curve['curve_order']} ({curve['action']})")

    # ---- Build Periodic FES with Dirichlet BCs ----
    #
    # Note (2026-04-26): `kelvin_far` is intentionally NOT included in
    # the Dirichlet set when it is present on a 1/8 reduction mesh.
    # For H1 + Kelvin transform, the "infinity" anchor only needs ONE
    # Dirichlet point -- the `GND` vertex/nodeset placed at the Kelvin
    # centre (= image of physical infinity).  Constraining the whole
    # kelvin_far face overconstrains the system; it doesn't match the
    # physical sym_bn=0 BC that the offset axis has in the un-mapped
    # domain, and it removes ~250 DOFs that should be free.  This fix
    # alone does NOT make the 1/8 sample produce the analytical
    # answer (a separate corner-discretisation / sym_ht=0_z issue
    # gives Hz ~ 0 there), but the change is theoretically correct
    # for any future 1/8 path that gets the corner right and is
    # transparent for 1/2 and 1/4 (they have no kelvin_far face).
    bnd = list(mesh.GetBoundaries())
    bbb = list(mesh.GetBBBoundaries()) if hasattr(mesh, "GetBBBoundaries") else []
    dir_parts = []
    for label in ("GND", "sym_ht=0_x", "sym_ht=0_y", "sym_ht=0_z"):
        if label in bnd or label in bbb:
            dir_parts.append(label)
    if "GND" not in dir_parts:
        return {"error": "GND vertex (Kelvin centre) Dirichlet missing -- "
                         "add a `GND` nodeset / vertex name in the .jou."}
    dirichlet = "|".join(dir_parts)
    _log(f"dirichlet = {dirichlet!r}")

    fes_plain = H1(mesh, order=fes_order, dirichlet=dirichlet)
    fes = Periodic(fes_plain)
    free_total = sum(1 for d in fes.FreeDofs() if d)
    free_plain = sum(1 for d in fes_plain.FreeDofs() if d)
    slaved = free_plain - free_total
    _log(f"FES: ndof={fes.ndof}, FreeDofs {free_plain}->{free_total}, "
         f"slaved={slaved}")

    # ---- Material reluctivity (Mu) ----
    mu_kelvin_factor = KelvinPermeabilityFactor(center=tuple(offset), radius=R_kelvin, coefficient=True)
    Mu = BuildMaterialCoefficientFunction(
        mesh, mu0, mu_kelvin_factor,
        outer_keyword="kelvin",
        overrides={"magnetic": mu_r * mu0},
    )

    # ---- Source (uniform H0 along field_axis) ----
    coords = (x, y, z)
    Omega_s = H0 * coords[field_idx]
    Bs_components = [0.0, 0.0, 0.0]
    Bs_components[field_idx] = mu0 * H0
    Bs = CoefficientFunction(tuple(Bs_components))

    # ---- Bilinear form: Mu * grad(u) * grad(v) over all materials ----
    u = fes.TrialFunction()
    v = fes.TestFunction()
    a = BilinearForm(fes, symmetric=True)
    a += Mu * grad(u) * grad(v) * dx

    # ---- Linear form: source lift in air + Neumann correction on sphere ----
    # Source lift g: Omega_s on the sphere boundary, zero at every other
    # DOF. Continuity of the total potential across the sphere makes the
    # air-side reduced potential u - g, so g also enters the exported
    # air field below.
    gfLift = GridFunction(fes)
    gfLift.vec[:] = 0.0
    gfLift.Set(Omega_s, BND, mesh.Boundaries("sphere"))
    gfOmega = GridFunction(fes)

    f = LinearForm(fes)
    f += Mu * grad(gfLift) * grad(v) * dx("air")
    f.Assemble()

    # Remove Dirichlet components from f.vec (matches the archived
    # classic Omega_ReducedOmega.py pattern).
    import numpy as _np
    fcut = _np.array(f.vec.FV())[fes.FreeDofs()]
    _np.array(f.vec.FV(), copy=False)[fes.FreeDofs()] = fcut

    # Cubit-meshed FaceDescriptor for "sphere" sideset has the
    # (domin=air, domout=mag) orientation; the Neumann correction
    # therefore uses -specialcf.normal (verified 2026-04-25 against
    # Cubit_1_4_p_convergence at p=2 -> +0.71% error).
    normal = -specialcf.normal(mesh.dim)
    f += (normal * Bs) * v * ds("sphere")
    f.Assemble()

    # ---- Solve ----
    _log("assembling + solving (sparsecholesky)")
    with TaskManager():
        a.Assemble()
        inverse = a.mat.Inverse(fes.FreeDofs(), inverse="sparsecholesky")
        # The source lift only builds the load; the solved potential has
        # homogeneous essential data, as in the original direct solve.
        gfOmega.vec[:] = 0.0
        linear_residual = ApplyFiniteElementInverse(
            a.mat, inverse, f.vec, gfOmega.vec, fes.FreeDofs())

    # ---- Probe field at probe point (in magnetic region: H = grad(Omega)) ----
    grad_Omega = grad(gfOmega)
    mip = mesh(probe[0], probe[1], probe[2])
    Hi_num = float(grad_Omega[field_idx](mip))
    Hi_ana = 3.0 / (mu_r + 2.0) * H0
    err_pct = (Hi_num - Hi_ana) / Hi_ana * 100.0 if Hi_ana != 0 else 0.0
    _log(f"H{field_axis}_origin = {Hi_num:.6e} (analytical {Hi_ana:.6e}, "
         f"err {err_pct:+.2f}%)")

    # ---- Optional GMSH post-export ----
    # Physical fields only. Magnetic region: total potential, H = grad u.
    # Air: reduced potential u - g plus the source, H = grad(u - g) + H0.
    # The Kelvin region is a mapped image of the exterior, so it is left
    # out. ElementNodeData keeps both traces at the magnetic/air interface.
    msh_file = ""
    if output_msh:
        from radia.gmsh_post_export import GmshPostExport
        Hs = [0.0, 0.0, 0.0]
        Hs[field_idx] = H0
        in_air = mesh.MaterialCF({"air": 1.0}, default=0.0)
        H_total = grad_Omega + in_air * (
            CoefficientFunction(tuple(Hs)) - grad(gfLift))
        physical = ("magnetic", "air")
        post = GmshPostExport(mesh)
        post.AddVectorField("B", Mu * H_total, material=physical,
                              element_nodes=True)
        post.AddVectorField("H", H_total, material=physical,
                              element_nodes=True)
        post.Write(output_msh)
        msh_file = output_msh
        _log(f"wrote {output_msh}")

    return {
        "vol_path": vol_path,
        "field_axis": field_axis,
        "mu_r": mu_r,
        "H0": H0,
        "fes_order": fes_order,
        "R_kelvin": R_kelvin,
        "probe": list(probe),
        "Hi_origin": Hi_num,
        "Hi_analytical": Hi_ana,
        "error_pct": err_pct,
        "ne": mesh.ne,
        "ndof": fes.ndof,
        "slaved_dofs": slaved,
        "kelvin_offset": list(offset),
        "dirichlet": dirichlet,
        "converged": True,
        "linear_solver": "sparsecholesky",
        "linear_relative_residual": linear_residual,
        "iterations": 1,
        "msh_file": msh_file,
    }


def BuildArgumentParser():
    """argparse factory shared by main() and notebook DesignSpec callers."""
    parser = argparse.ArgumentParser(
        description="Kelvin Benchmark: verify Cubit-Kelvin pipeline "
                    "against analytical magnetic-sphere-in-uniform-field.")
    parser.add_argument("--vol", required=True,
                        help="Netgen .vol mesh file (must have "
                             "magnetic/air/kelvin blocks and "
                             "sphere/kelvin_int/kelvin_ext sidesets)")
    parser.add_argument("--fes-order", type=int, default=2,
                        help="FES polynomial order (>=2 recommended for "
                             "Kelvin; default 2)")
    parser.add_argument("--mu-r", type=float, default=100.0,
                        help="Magnetic sphere relative permeability (default 100)")
    parser.add_argument("--H0", type=float, default=1.0,
                        help="Uniform external field amplitude [A/m] (default 1)")
    parser.add_argument("--field-axis", choices=("x", "y", "z"), default="z",
                        help="External field direction (default z)")
    parser.add_argument("--R-kelvin", type=float, default=0.20,
                        help="Kelvin sphere radius [m] (default 0.20)")
    parser.add_argument("--probe-x", type=float, default=1e-10)
    parser.add_argument("--probe-y", type=float, default=1e-10)
    parser.add_argument("--probe-z", type=float, default=1e-10)
    parser.add_argument("--msh-output", default=None,
                        help="Optional GMSH .msh post-export path")
    # ComputeMain auto-adds --output at runtime when missing; declare it
    # here too so the panel generator (which only sees this factory)
    # knows the calc accepts it (kubota 2026-05-30).
    parser.add_argument("--output", default="",
                        help="JSON output file (optional)")
    return parser


def Main():
    parser = BuildArgumentParser()

    def run(args):
        return SolveKelvinBenchmark(
            vol_path=args.vol,
            mu_r=args.mu_r,
            H0=args.H0,
            field_axis=args.field_axis,
            fes_order=args.fes_order,
            R_kelvin=args.R_kelvin,
            probe=(args.probe_x, args.probe_y, args.probe_z),
            output_msh=args.msh_output,
        )

    ComputeMain(run, parser)


if __name__ == "__main__":
    Main()
