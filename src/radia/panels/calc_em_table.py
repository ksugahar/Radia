"""
Offline builder for the 2D EM table (|H_t|, T) -> Z_s.

Replaces the outer Karl FEM iteration in calc_fem_kelvin.py
(``--impedance esim``) for the engineering use case where the EM
problem is quasi-static at the heat timescale.  Pre-computes the
effective surface impedance Z_s on a 2D grid spanned by the tangential
field magnitude H_t [A/m] and the workpiece temperature T [degC].  The
runtime heat solver (``calc_heat.py``) bilinearly
interpolates this table per surface DOF, per timestep, instead of
re-solving the EM problem.

CLI
---
    python calc_em_table.py \
        --material steel --frequency 50e3 \
        --H-grid-min 1e2  --H-grid-max 1e5 --n-H 20 \
        --T-grid-min 20   --T-grid-max 800 --n-T 20 \
        --sigma-T-curve sigma_T_steel.csv \
        --em-table-output em_table_steel_50kHz.npz

``--sigma-T-curve`` is a 2-column CSV (``T_celsius, sigma_S_per_m``)
that overrides the constant ``EMMaterial.sigma``.  Outside the
tabulated T range the curve is clamped (no extrapolation).  When
omitted, the material's preset constant sigma is used at all
temperatures (table is then "1D in H, replicated across T") -- useful
for sanity checks against the existing 1D Karl path at fixed T.

``sigma(T)`` is the dominant T-dependence in IH steel BELOW the Curie
point and is captured exactly by ``--sigma-T-curve``.  Approaching the
Curie point the permeability collapses; ``--curie-temp <Tc_celsius>``
opts into a ``mu(T)`` model that scales the BH curve's MAGNETIC part by
``f(T) = (1 - T/Tc)^beta`` (``beta = --curie-exp``, default 0.5),
clamped to [0, 1], so ``mu_r -> 1`` (paramagnetic) at and above Tc.
Default (``--curie-temp 0``) leaves BH T-invariant.  The ``mu(T)``
collapse is an OPT-IN approximation: T-dependent material data is
inherently uncertain, so it is supplied as a user-chosen functional
form ``(Tc, beta)`` -- never hardcoded false certainty (see CLAUDE.md
"T-dependence: functionalize as T-functions + honest uncertainty").

Output ``.npz`` schema
----------------------
    H_grid    (n_H,)        float, A/m, log-spaced
    T_grid    (n_T,)        float, degC, strictly increasing
    Zs_re     (n_H, n_T)    float, Ohm
    Zs_im     (n_H, n_T)    float, Ohm
    q_surf    (n_H, n_T)    float, W/m^2   (= 0.5 * Re(Z_s) * H^2)
    meta      0-d str       JSON: material, frequency, sigma_T_curve,
                                  curie_temp, curie_exp, n_nodes,
                                  num_skin_depths, schema, build_time_s
"""

from __future__ import annotations

import argparse
import json
import os
import sys
import time

from radia.esim_depth import _add_depth_arguments, _depth_controls

import numpy as np

_panels_dir = os.path.dirname(os.path.abspath(__file__))
if _panels_dir not in sys.path:
    sys.path.insert(0, _panels_dir)

from calc_common import SetupPaths, ReportProgress, ComputeMain  # noqa: E402

SetupPaths()
from em_material import EMMaterial  # noqa: E402
from em_table import EM_TABLE_SCHEMA_VERSION  # noqa: E402
from esim_cell_problem import (  # noqa: E402
    ESIMCellProblemSolver, ESIMFiniteSlabSolver, RequireESIMConverged,
)
from radia.runtime_provenance import WithRuntimeProvenance  # noqa: E402
from scipy.special import ive  # noqa: E402


def _log(msg):
    ReportProgress("EM_TABLE", msg)


def _load_sigma_T_csv(path):
    """Load a 2-column ``T_celsius, sigma_S_per_m`` CSV.

    Returns a callable ``sigma_at(T_celsius)`` that linearly
    interpolates and CLAMPS outside the tabulated range (no
    extrapolation -- pinning sigma at the endpoints is the only
    physically defensible behaviour past the data).
    """
    data = np.loadtxt(path, delimiter=",", comments="#")
    if data.ndim != 2 or data.shape[1] < 2:
        raise ValueError(
            f"--sigma-T-curve must be 2-col CSV (T_celsius, sigma_S_per_m), "
            f"got shape {data.shape} from {path}")
    T_arr = data[:, 0].astype(float)
    s_arr = data[:, 1].astype(float)
    order = np.argsort(T_arr)
    T_arr = T_arr[order]
    s_arr = s_arr[order]
    if np.any(s_arr <= 0):
        raise ValueError(
            f"--sigma-T-curve contains non-positive sigma values: {s_arr}")

    def sigma_at(T_c):
        return float(np.interp(T_c, T_arr, s_arr,
                               left=s_arr[0], right=s_arr[-1]))

    sigma_at.T_min = float(T_arr[0])
    sigma_at.T_max = float(T_arr[-1])
    return sigma_at


def _load_numeric_table(path, *, ndmin):
    if os.path.splitext(path)[1].lower() == ".json":
        with open(path, encoding="utf-8") as stream:
            return np.asarray(json.load(stream), dtype=float)
    return np.loadtxt(path, delimiter=",", comments="#", ndmin=ndmin)


def _temperature_grid(args):
    if args.T_grid_file:
        grid = _load_numeric_table(args.T_grid_file, ndmin=2)
        if os.path.splitext(args.T_grid_file)[1].lower() != ".json":
            if grid.shape[1] != 1:
                raise ValueError("--T-grid-file CSV requires one temperature per row")
            grid = grid[:, 0]
    elif args.T_grid is not None:
        grid = np.asarray(args.T_grid)
    else:
        grid = np.linspace(args.T_grid_min, args.T_grid_max, args.n_T)
    if (grid.ndim != 1 or grid.size < 2 or not np.all(np.isfinite(grid))
            or np.any(np.diff(grid) <= 0)):
        raise ValueError("Temperature grid must contain at least two finite, "
                         "strictly increasing temperatures")
    return grid


def _tabulated_factors(path, grid):
    data = _load_numeric_table(path, ndmin=2)
    if (data.ndim != 2 or data.shape[1] != 2 or len(data) < 2
            or not np.all(np.isfinite(data))):
        raise ValueError("--f-T-curve requires at least two finite [T_celsius, f] rows")
    temperatures, factors = data.T
    if np.any(np.diff(temperatures) <= 0) or np.any(factors < 0):
        raise ValueError("--f-T-curve requires increasing temperatures and non-negative factors")
    if grid[0] < temperatures[0] or grid[-1] > temperatures[-1]:
        raise ValueError(f"Temperature grid outside --f-T-curve range "
                         f"[{temperatures[0]:g}, {temperatures[-1]:g}] degC")
    return np.interp(grid, temperatures, factors)


def _cylinder_impedance(radius, sigma, frequency, mu_r):
    """Axial-field surface impedance from the scaled Bessel ratio."""
    gamma = np.sqrt(2j * np.pi * frequency * _MU_0 * mu_r * sigma)
    return gamma / sigma * ive(1, gamma * radius) / ive(0, gamma * radius)


# Approximate Curie-collapse permeability model: mu_r -> 1 as T -> Tc.
_MU_0 = 4.0e-7 * np.pi


def CurieFactor(T_c, T_curie, exp=0.5):
    """Curie-collapse scale f(T) in [0, 1] applied to the MAGNETIC part
    of the BH curve.  f = 1 below ~0 C, decreasing to 0 at/above the
    Curie temperature ``T_curie`` (ferromagnetic -> paramagnetic).

    Deliberately SIMPLE, documented approximation
    (``f = (1 - T/Tc)^exp`` clamped to [0, 1]); the user OPTS IN by
    supplying --curie-temp (default disabled = constant BH).  No Curie
    temperature is ever assumed implicitly.  For a material's MEASURED
    temperature-dependent BH curves, supply those directly rather than
    this model.  The emitted Z_s(H, T) table is the auditable record of
    whatever mu(T) was assumed.
    """
    if T_curie <= 0.0:
        return 1.0
    x = 1.0 - float(T_c) / float(T_curie)
    if x <= 0.0:
        return 0.0
    if x > 1.0:
        x = 1.0
    return x ** float(exp)


def CurieScaledBH(bh_curve, f):
    """Scale the magnetic part of a ``[[H, B], ...]`` BH curve by ``f``:
    ``B_T(H) = mu_0*H + f*(B0(H) - mu_0*H)``.  f = 1 leaves it unchanged;
    f = 0 collapses to the paramagnetic line B = mu_0*H (mu_r = 1).  A
    nonnegative scale preserves monotonicity of the magnetization law."""
    return [[float(H), _MU_0 * float(H) + f * (float(B) - _MU_0 * float(H))]
            for H, B in bh_curve]


def _build_table(material, frequency, H_grid, T_grid, sigma_at,
                n_nodes=100, num_skin_depths=10,
                curie_temp=0.0, curie_exp=0.5, esim_cell_controls=None,
                cell_radius=None, factors=None):
    """Sweep (H, T) and return (Zs_re, Zs_im, q_surf) arrays.

    Each temperature column shares conductivity and a cell solver across
    field amplitudes. The tabulated or analytic f(T) scales magnetization
    before the cell solve.
    """
    n_H = len(H_grid)
    n_T = len(T_grid)
    Zs_re = np.zeros((n_H, n_T), dtype=float)
    Zs_im = np.zeros((n_H, n_T), dtype=float)

    bh0 = material.bh_curve
    if factors is None and curie_temp > 0:
        factors = [CurieFactor(T, curie_temp, curie_exp) for T in T_grid]
    controls = esim_cell_controls or {}
    t0 = time.perf_counter()
    for j, T_c in enumerate(T_grid):
        sigma_T = sigma_at(T_c)
        f = float(factors[j]) if factors is not None else 1.0
        bh = CurieScaledBH(bh0, f) if factors is not None else bh0
        if cell_radius is not None and (bh is None or f == 0.0):
            Z = _cylinder_impedance(cell_radius, sigma_T, frequency,
                                    material.mu_r if bh is None else 1.0)
            Zs_re[:, j], Zs_im[:, j] = Z.real, Z.imag
        elif bh is None:
            # Exact planar finite-depth cell with H=0 at the far boundary.
            Z = (1 + 1j) * np.sqrt(np.pi * frequency * _MU_0 * material.mu_r / sigma_T)
            Z /= np.tanh((1 + 1j) * num_skin_depths)
            Zs_re[:, j], Zs_im[:, j] = Z.real, Z.imag
        else:
            if cell_radius is None:
                solver = ESIMCellProblemSolver(
                    bh_curve=bh, sigma=sigma_T, frequency=frequency,
                    n_nodes=n_nodes, num_skin_depths=num_skin_depths, **controls)
            else:
                solver = ESIMFiniteSlabSolver(
                    cell_radius, bh_curve=bh, sigma=sigma_T, frequency=frequency,
                    n_nodes=n_nodes, geometry="cylinder", **controls)
            for i, H in enumerate(H_grid):
                res = RequireESIMConverged(
                    solver.Solve(float(H)), f"EM table cell at H={H:g} A/m, T={T_c:g} degC")
                Z = complex(res["Z"])
                Zs_re[i, j], Zs_im[i, j] = Z.real, Z.imag
        _log(f"col {j+1}/{n_T} T={T_c:.1f}C sigma={sigma_T:.3e}"
             + (f" mu_scale={f:.3f}" if factors is not None else "")
             + f" done t={time.perf_counter() - t0:.1f}s")

    q_surf = 0.5 * Zs_re * (H_grid[:, None] ** 2)
    return Zs_re, Zs_im, q_surf


def Run(args):
    SetupPaths()
    if args.H_grid_min <= 0:
        raise ValueError("--H-grid-min must be positive (log spacing)")
    if args.H_grid_max <= args.H_grid_min:
        raise ValueError("--H-grid-max must exceed --H-grid-min")
    if args.n_H < 2:
        raise ValueError("--n-H must be >= 2")
    if not np.isfinite(args.frequency) or args.frequency <= 0:
        raise ValueError("--frequency must be finite and positive")
    if args.cell_radius_m is not None and (
            not np.isfinite(args.cell_radius_m) or args.cell_radius_m <= 0):
        raise ValueError("--cell-radius-m must be finite and positive")
    T_grid = _temperature_grid(args)
    if args.f_T_curve and args.curie_temp:
        raise ValueError("--f-T-curve and --curie-temp are mutually exclusive")
    factors = _tabulated_factors(args.f_T_curve, T_grid) if args.f_T_curve else None

    material = EMMaterial.FromArguments(args)
    _log(f"material={material.name} sigma_default={material.sigma:.3e} "
         f"mu_r={material.mu_r:g} bh={'yes' if material.bh_curve else 'no'}")

    if args.sigma_T_curve:
        sigma_at = _load_sigma_T_csv(args.sigma_T_curve)
        _log(f"sigma(T) CSV: {args.sigma_T_curve} "
             f"range T=[{sigma_at.T_min:.1f},{sigma_at.T_max:.1f}]C")
        sigma_T_path = os.path.abspath(args.sigma_T_curve)
    else:
        sigma_const = material.sigma
        sigma_at = lambda T_c: sigma_const  # noqa: E731
        sigma_at.T_min = float("-inf")
        sigma_at.T_max = float("+inf")
        _log(f"sigma(T) = constant {sigma_const:.3e} "
             f"(no --sigma-T-curve given; table T axis is redundant)")
        sigma_T_path = ""

    H_grid = np.logspace(np.log10(args.H_grid_min),
                         np.log10(args.H_grid_max), args.n_H)
    _log(f"H_grid: {args.n_H} pts [{H_grid[0]:.2e}, {H_grid[-1]:.2e}] A/m")
    _log(f"T_grid: {len(T_grid)} pts [{T_grid[0]:.1f}, {T_grid[-1]:.1f}] C")

    if factors is not None and material.bh_curve is None:
        raise ValueError("--f-T-curve requires a B-H curve")
    if args.curie_temp > 0:
        if material.bh_curve is None:
            raise ValueError(
                "--curie-temp requires a magnetic material with a BH "
                "curve (e.g. --material steel or --bh-file); the Curie "
                "collapse scales the BH magnetic part toward mu_r=1.")
        _log(f"mu(T): Curie collapse Tc={args.curie_temp:.1f}C "
             f"exp={args.curie_exp:g} (approx opt-in model)")
    t0 = time.perf_counter()
    Zs_re, Zs_im, q_surf = _build_table(
        material, args.frequency, H_grid, T_grid, sigma_at,
        n_nodes=args.n_nodes, num_skin_depths=args.num_skin_depths,
        curie_temp=args.curie_temp, curie_exp=args.curie_exp,
        esim_cell_controls=_depth_controls(args),
        cell_radius=args.cell_radius_m, factors=factors)
    build_time_s = time.perf_counter() - t0

    out_path = args.em_table_output
    if not out_path:
        raise ValueError("--em-table-output is required")
    out_path = os.path.abspath(out_path)
    os.makedirs(os.path.dirname(out_path) or ".", exist_ok=True)

    meta = {
        "material": material.name,
        "frequency": args.frequency,
        "sigma_T_curve": sigma_T_path,
        "sigma_default": material.sigma,
        "mu_r": material.mu_r,
        "curie_temp": float(args.curie_temp),
        "cell_radius_m": args.cell_radius_m,
        "f_T_curve": os.path.abspath(args.f_T_curve) if args.f_T_curve else None,
        "f_T_grid": factors.tolist() if factors is not None else None,
        "curie_exp": float(args.curie_exp),
        "n_nodes": args.n_nodes,
        "esim_cell_controls": _depth_controls(args),
        "num_skin_depths": args.num_skin_depths,
        "build_time_s": build_time_s,
        "schema_version": EM_TABLE_SCHEMA_VERSION,
    }
    np.savez(out_path,
             H_grid=H_grid, T_grid=T_grid,
             Zs_re=Zs_re, Zs_im=Zs_im, q_surf=q_surf,
             meta=np.asarray(json.dumps(meta)))
    _log(f"saved {out_path} ({os.path.getsize(out_path)/1024:.1f} KB)")

    return {
        "em_table": out_path,
        "n_H": int(args.n_H),
        "n_T": len(T_grid),
        "frequency": args.frequency,
        "material": material.name,
        "Zs_re_min": float(Zs_re.min()),
        "Zs_re_max": float(Zs_re.max()),
        "q_surf_min": float(q_surf.min()),
        "q_surf_max": float(q_surf.max()),
        "build_time_s": build_time_s,
    }


def Main():
    parser = argparse.ArgumentParser(
        description="Build (|H_t|, T) -> Z_s table for the engineering "
                    "heat-only IH workflow.")
    # Material (shared --material / --sigma / --mu-r / --bh-file).
    from em_material import AddMaterialArguments
    AddMaterialArguments(parser, default_material="steel")

    parser.add_argument("--frequency", type=float, required=True,
                        help="Operating frequency [Hz]")
    parser.add_argument("--H-grid-min", type=float, default=1e2,
                        help="Min |H_t| [A/m] (must be > 0)")
    parser.add_argument("--H-grid-max", type=float, default=1e5,
                        help="Max |H_t| [A/m]")
    parser.add_argument("--n-H", type=int, default=20,
                        help="Number of H points (log-spaced)")
    parser.add_argument("--T-grid-min", type=float, default=20.0,
                        help="Min temperature [degC]")
    parser.add_argument("--T-grid-max", type=float, default=800.0,
                        help="Max temperature [degC]")
    parser.add_argument("--n-T", type=int, default=20,
                        help="Number of T points (linear)")
    explicit_grid = parser.add_mutually_exclusive_group()
    explicit_grid.add_argument("--T-grid", nargs="+", type=float,
                               help="Explicit increasing temperatures [degC]; overrides linear grid.")
    explicit_grid.add_argument("--T-grid-file",
                               help="One-column CSV or JSON array [degC]; overrides linear grid.")
    parser.add_argument("--cell-radius-m", type=float,
                        help="Solid cylinder radius [m] for an axial surface field.")
    parser.add_argument("--f-T-curve",
                        help="CSV or JSON [T_celsius, f] pairs. Linear interpolation, "
                             "no extrapolation. Normalize f(T) to 1 at the B-H "
                             "curve's measurement temperature.")
    parser.add_argument("--sigma-T-curve", default="",
                        help="2-col CSV (T_celsius, sigma_S_per_m).  "
                             "When given, overrides EMMaterial.sigma at "
                             "each grid T (linear interp, clamped).")
    parser.add_argument("--curie-temp", type=float, default=0.0,
                        help="Curie temperature [degC] for the mu(T) "
                             "collapse (0 = disabled = constant BH).  "
                             "OPT-IN: scales the BH magnetic part by "
                             "f(T)=(1-T/Tc)^exp clamped to [0,1] so "
                             "mu_r -> 1 at/above Tc.  Approximate model; "
                             "supply measured T-dependent BH for real data.")
    parser.add_argument("--curie-exp", type=float, default=0.5,
                        help="Exponent in the Curie factor (1-T/Tc)^exp "
                             "(default 0.5, mean-field-ish).")
    _add_depth_arguments(parser)
    parser.add_argument("--n-nodes", type=int, default=100,
                        help="ESIM cell-problem 1D mesh nodes")
    parser.add_argument("--num-skin-depths", type=float, default=10.0,
                        help="ESIM domain depth in skin depths")
    parser.add_argument("--em-table-output", default="",
                        help=".npz output path (required)")
    ComputeMain(WithRuntimeProvenance(Run), parser)


if __name__ == "__main__":
    Main()
