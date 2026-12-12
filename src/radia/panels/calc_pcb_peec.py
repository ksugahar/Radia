"""
PCB impedance extraction via PEEC (Partial Element Equivalent Circuit).

Called as subprocess from Cubit panel (PCBPEECDialog):
    python calc_pcb_peec.py --inp circuit.inp --output result.json

Pipeline:
  FastHenry .inp -> FastHenryParser -> PEECBuilder -> PEECCircuitSolver
  -> frequency sweep -> Z(f), L(f), R(f)

Supports:
  - conductor PEEC extraction; magnetic-material coupling is application-specific
  - Multi-filament (nwinc/nhinc) for skin/proximity effect
  - Multi-port Z-parameter extraction
  
IMPORTANT: NGSolve import not needed for basic PEEC (only for BEM shield).
"""

import argparse
import math
import os
import sys
import time

import numpy as np

_this_dir = os.path.dirname(os.path.abspath(__file__))
if _this_dir not in sys.path:
    sys.path.insert(0, _this_dir)

from calc_common import SetupPaths, ReportProgress, ComputeMain


def _log(msg):
    ReportProgress("PEEC", msg)


def SolvePEEC(inp_file="", inp_text="",
               freq_min=1e3, freq_max=1e9, n_freq=50,
               solver_method=0, solver_prec=1e-4, solver_maxiter=1000):
    """PEEC solver: FastHenry .inp -> impedance extraction.

    Args:
        inp_file: Path to FastHenry .inp file
        inp_text: Inline .inp text (alternative to inp_file)
        freq_min: Minimum frequency [Hz]
        freq_max: Maximum frequency [Hz]
        n_freq: Number of frequency points (log-spaced)
        solver_method: retained CLI slot; magnetic-material coupling is handled
            by HDiv-VIM / reduced-FEM workflows, not this PEEC panel.
        solver_prec: Solver precision
        solver_maxiter: Max solver iterations

    Returns:
        dict with freqs, Z, L, R, topology info, etc.
    """
    SetupPaths()
    from fasthenry_parser import FastHenryParser
    from radia.peec_topology import PEECCircuitSolver

    t_total_start = time.perf_counter()

    # ============================================================
    # Step 1: Parse input
    # ============================================================
    _log("PARSE:loading .inp")
    parser = FastHenryParser()

    if inp_file and os.path.exists(inp_file):
        parser.ParseFile(inp_file)
    elif inp_text:
        parser.ParseString(inp_text)
    else:
        return {"error": "No .inp file or text provided"}

    summary = parser.GetSummary()
    _log(f"PARSE:{summary.get('n_nodes', 0)} nodes, "
         f"{summary.get('n_segments', 0)} segments, "
         f"{summary.get('n_ports', 0)} ports")

    n_ports = summary.get('n_ports', 0)
    if n_ports == 0:
        return {"error": "No .external ports defined in .inp file"}

    # Use .freq from file if available
    freq_spec = parser.GetFrequencies()
    if freq_spec is not None and len(freq_spec) > 0:
        freqs = freq_spec
        _log(f"FREQ:from .inp: {len(freqs)} points, "
             f"{freqs[0]:.1e}-{freqs[-1]:.1e} Hz")
    else:
        freqs = np.logspace(np.log10(freq_min), np.log10(freq_max), n_freq)
        _log(f"FREQ:generated: {n_freq} points, {freq_min:.1e}-{freq_max:.1e} Hz")

    # ============================================================
    # Step 2: Build topology
    # ============================================================
    _log("BUILD:topology")
    t0 = time.perf_counter()

    has_magnetic = bool(parser.magnetic_blocks)

    if has_magnetic:
        return {
            "error": (
                ".magnetic blocks are outside the PEEC panel. Use this panel "
                "for conductor/shield PEEC and HDiv-VIM / reduced FEM for "
                "magnetic cores."
            ),
            "has_magnetic": True,
        }

    else:
        # Standard PEEC (no magnetic coupling)
        builder = parser.ToPEECBuilder()
        topo = builder.build_topology()
        n_loops = topo['n_loop']
        _log(f"BUILD:{n_loops} loops, {topo['n_nodes']} nodes")

        solver = PEECCircuitSolver(topo)
        t_build = time.perf_counter() - t0
        _log(f"BUILD:done in {t_build:.2f}s")

        # Frequency sweep
        _log(f"SOLVE:sweep {len(freqs)} frequencies")
        t0 = time.perf_counter()

        if n_ports == 1:
            Z_port = solver.frequency_sweep(freqs)
            R_arr = np.real(Z_port)
            L_arr = np.imag(Z_port) / (2 * np.pi * np.maximum(freqs, 1e-30))
        else:
            # Multi-port
            sweep = solver.FrequencySweepMultiport(freqs)
            Z_port = sweep.get('Z_matrix', np.zeros((len(freqs), n_ports, n_ports),
                                                      dtype=complex))
            # Extract diagonal for summary
            R_arr = np.real(Z_port[:, 0, 0]) if Z_port.ndim == 3 else np.real(Z_port)
            L_arr = (np.imag(Z_port[:, 0, 0]) / (2 * np.pi * np.maximum(freqs, 1e-30))
                     if Z_port.ndim == 3 else
                     np.imag(Z_port) / (2 * np.pi * np.maximum(freqs, 1e-30)))

        t_solve = time.perf_counter() - t0

    _log(f"SOLVE:done in {t_solve:.2f}s")

    # DC values
    L_dc = float(L_arr[0]) if len(L_arr) > 0 else 0
    R_dc = float(R_arr[0]) if len(R_arr) > 0 else 0
    _log(f"RESULT:L_DC={L_dc*1e9:.4f} nH, R_DC={R_dc*1e3:.4f} mOhm")

    t_total = time.perf_counter() - t_total_start

    # Build result (JSON-serializable)
    result_dict = {
        "freqs": freqs.tolist(),
        "Z_real": np.real(Z_port).tolist() if np.ndim(Z_port) <= 1 else None,
        "Z_imag": np.imag(Z_port).tolist() if np.ndim(Z_port) <= 1 else None,
        "R": R_arr.tolist(),
        "L": L_arr.tolist(),
        "L_dc_nH": L_dc * 1e9,
        "R_dc_mOhm": R_dc * 1e3,
        "n_nodes": summary.get('n_nodes', 0),
        "n_segments": summary.get('n_segments', 0),
        "n_loops": n_loops,
        "n_ports": n_ports,
        "has_magnetic": has_magnetic,
        "t_solve": t_solve,
        "t_total": t_total,
    }

    return result_dict


def BuildArgumentParser():
    """argparse factory shared by main() and notebook DesignSpec callers.

    Adding/removing/renaming an option here must be reflected by
    PCBDesignSpec.BuildCommand() and the Simulink application-runner tests.
    """
    parser = argparse.ArgumentParser(
        description="PCB impedance extraction via PEEC")
    parser.add_argument("--inp", default="",
                        help="FastHenry .inp file")
    parser.add_argument("--freq-min", type=float, default=1e3,
                        help="Min frequency [Hz]")
    parser.add_argument("--freq-max", type=float, default=1e9,
                        help="Max frequency [Hz]")
    parser.add_argument("--n-freq", type=int, default=50,
                        help="Number of frequency points")
    parser.add_argument("--solver-method", type=int, default=0,
                        choices=[0, 1, 2],
                        help="Retained option; magnetic-material PEEC coupling is retired")
    parser.add_argument("--output", default="",
                        help="JSON output file")
    return parser


def Main():
    parser = BuildArgumentParser()

    def run(args):
        return SolvePEEC(
            inp_file=args.inp,
            freq_min=args.freq_min,
            freq_max=args.freq_max,
            n_freq=args.n_freq,
            solver_method=args.solver_method,
        )

    ComputeMain(run, parser)


if __name__ == "__main__":
    Main()
