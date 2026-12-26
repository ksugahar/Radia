"""
Induction Heating MCP Server (radia_mcp.induction_heating)

The main IH knowledge is the PEEC and ESIM routes; the NGSolve FEM recipes
in this pack serve mainly as their independent validation.

Provides tools for:
- PEEC coil routes (PEEC + BEM-SIBC, PEEC + FEM workpiece + Kelvin)
- ESIM nonlinear surface impedance documentation
- SIBC method selection (BEM Scalar BIE vs FEM coilmesh)
- Biot-Savart coil field computation
- Screening physics and Karl iteration
- IH simulation workflow (EM -> thermal)

Usage:
    ih              # Start MCP server (stdio transport)
    ih --selftest   # Run self-test

Promoted from legacy private source tree to public radia-mcp on
2026-04-24 (single Radia monorepo).  General knowledge lives in
radia_mcp.radia_ngsolve.*; this subpackage holds IH-only topics
(induction heating workflow, ESIM cell problem, workpiece SIBC,
Karl iteration, screening physics).
"""

import os
import sys
from pathlib import Path
from typing import Literal

from radia_mcp.common.mcp_sdk import preserve_prompt_field_error
from radia_mcp.common.mcp_sdk import MCPServer

from .ih_knowledge import get_induction_heating_documentation
from .sibc_knowledge import get_ih_sibc_documentation
from .esim_knowledge import get_ih_esim_documentation
from .peec_knowledge import get_ih_peec_documentation
from radia_mcp.common.lazy_call import lazy_callable
evaluate_team36_json = lazy_callable(".team36_gate", "evaluate_team36_json", __package__)
team36_contract = lazy_callable(".team36_gate", "team36_contract", __package__)
from radia_mcp.common import register_status_tool
from radia_mcp.guide.catalog import CATALOG

mcp = MCPServer("induction-heating")


# ============================================================
# MCP Tools
# ============================================================

@mcp.tool()
def induction_heating(topic: str = "all") -> str:
    """
    Get induction heating simulation documentation.

    For a rotating workpiece of revolution, use the regular calc_ih workflow.
    Select --route 3d explicitly for a non-axisymmetric workpiece.

    Complete workflow for electromagnetic induction heating analysis:
    EM eddy current solve -> Joule heat computation -> transient
    thermal analysis, including mesh loading, rotating workpiece,
    checked GMSH output, and post-processing patterns.

    Args:
        topic: Documentation topic. Options:
            "all"           - Complete documentation
            "overview"      - Physics overview, parameters, skin depth
            "gmsh_mesh"     - Mesh loading (.vol), physical groups
            "eddy_current"  - A-Phi formulation
            "thermal"       - Transient heat equation
            "rotating"      - Rotating workpiece
            "postprocess"   - GMSH output, field evaluation
            "pitfalls"      - Common mistakes
            "esim_kelvin"   - ESIM + Kelvin for IH
            "av_coil_sigma" - Volume coil A-V with resolved skin (FEM truth
                              for checking PEEC)
            "workpiece_methods" - ESIM-T, axisymmetric FEM-BEM or 3D FEM-BEM:
                              which to use, material and calls
            "failed_approaches" - Approaches tried and rejected
            "memory"        - Solver capacity, slow or out-of-memory 3-D solves,
                              actual IH chain and diagnostic reporting
                              (aliases solvers, capacity, diagnostics, bddc)
    """
    return get_induction_heating_documentation(topic)


@mcp.tool()
def induction_heating_peec(topic: str = "all") -> str:
    """
    Get the PEEC coil routes of the induction heating workflow.

    PEEC and ESIM are the main Radia routes of this pack. Independent FEM
    cross-checks use `induction_heating(topic="av_coil_sigma")` and
    the IH NGSolve recipes (`induction_heating_sibc(topic="ngsolve_recipes")`); general PEEC formulation is in the
    `peec` pack.

    Args:
        topic: Options:
            "all"      - All sections
            "routes"   - PEEC couplings in IH, entry points, how to check them
            "bem_sibc" - PEEC coil + BEM-SIBC workpiece production path
                         (rotating workpiece, solver priorities, L and P_wp)
    """
    return get_ih_peec_documentation(topic)


@mcp.tool()
def induction_heating_sibc(topic: str = "all") -> str:
    """
    Get IH solver architecture and SIBC documentation.

    IH application solver families:
    - PEEC+BEM (weak coupling)   -> calc_inductance.py --backend cpu|gpu --coil-solver peec --vol <wp>  (Telegen ΔL + P_wp)
    - BEM-A+BEM (weak coupling)  -> calc_inductance.py --coil-solver bem-a --vol <wp> (n_peri-free coil)
    - PEEC + FEM wp + Kelvin     -> calc_fem_kelvin.py --formulation total --peec-step ...
    - Full FEM A-V + wp SIBC + Kelvin -> calc_fem_coilmesh.py    (L+P_wp+P_coil, exact)

    Surface Impedance Boundary Condition approaches:
    - SIBC: linear surface impedance (Cu, Al)
    - ESIM: nonlinear Z_s(H) for steel/ferrite (BH curve)

    Args:
        topic: Options:
            "all"                       - Complete documentation
            "peec_fem"                  - (historical, see ih_knowledge AV_COIL_SIGMA)
            "esim"                      - ESIM cell problem, Karl iteration
            "screening"                 - Screening physics, dimensionless parameter
            "mathematica_verification"  - Wolfram Language recipes
                                          (Leontovich Z_s derivation, Smythe
                                          sphere reference, per-panel Mitzner
                                          check) for symbolic side-by-side
                                          validation of BEM/FEM SIBC results.
            "ngsolve_recipes"           - Scalar BIE+SIBC and FEM+Kelvin recipes,
                                          port-driven A-V spanning-tree gauge,
                                          and FES verification checks.
    """
    return get_ih_sibc_documentation(topic)


@mcp.tool()
def induction_heating_esim(topic: str = "all") -> str:
    """
    Induction-heating ESIM (Effective Surface Impedance Method) usage.

    Practical how-to-use guide for the nonlinear ESIM cell-problem
    solver in the IH workflow.  Sibling to `induction_heating_sibc` (which covers
    linear SIBC + general IH-solver architecture).

    The regular rotating-workpiece CLI is calc_ih.py. The detailed 3D
    solver contracts cover calc_inductance.py, calc_fem_kelvin.py and
    calc_fem_coilmesh.py, including CLI flags,
    BH-curve file format, scalar-vs-per-element decision, Karl-
    iteration tuning, JSON output schema, and troubleshooting.

    For the underlying physics + formulation, see the canonical docs
    at repo:/docs/esim/ (especially MATHEMATICAL_ANALYSIS.md
    and IMPLEMENTATION.md) or the sibling tool `esim` in
    radia_ngsolve server (physics-side overview).

    Args:
        topic: Section to return.  Options:
            "all"                  - All sections concatenated
            "overview"             - When to use ESIM vs linear SIBC
                                     (decision table, cost vs benefit)
            "em_table_coupling"    - sigma(T)/mu(T) thermal-EM coupling
                                     via a precomputed Z_s(|H_t|,T) table
                                     (calc_em_table.py + calc_heat_with_
                                     em_table.py; kelvin vs biot ht-source)
            "bh_file"              - BH-curve file format spec
            "inductance_cli"       - calc_inductance.py CLI flags + example
            "fem_kelvin_cli"       - calc_fem_kelvin.py CLI flags + example
                                     (note inconsistent flag names!)
            "fem_coilmesh_cli"     - calc_fem_coilmesh.py CLI flags + example
            "per_element"          - --esim-per-panel: when it pays off,
                                     convergence caveats, backend restrictions
            "convergence"          - --esim-relax tuning, reading esim_history
            "JavaScriptObjectNotationOutput"          - Output JSON schema (esim_history, etc.)
            "troubleshooting"      - Common errors + sanity checks
            "scalar_vs_vector_bem" - Why scalar BIE-SIBC + curved Tri6 is
                                     the right combination (vs vector BEM-A
                                     / FEM-Kelvin / FEM-coilmesh).  Decision
                                     matrix, error-rate match, Karl per-iter
                                     cost comparison, reviewer Q&A.
                                     (IGTE 2026 paper marketing line.)
            "headline_numbers"     - Locked-in numerical results for paper
                                     citation: dense 108-case sweep,
                                     per-DOF vs uniform headline,
                                     three-path consistency table,
                                     Bessel cell validation table.
    """
    return get_ih_esim_documentation(topic)


@mcp.tool()
def induction_heating_team36_contract() -> dict:
    """Return the strict public TEAM 36 magneto-thermal benchmark contract."""

    return team36_contract()


@mcp.tool()
def induction_heating_team36_validate(artifact_json: str, reference_json: str = "") -> dict:
    """Validate a saved radia-ih TEAM 36 artifact and optional reference.

    Inputs are JSON objects, not local paths.  A complete 250 s radia-ih run can
    pass the solver-execution gate by itself.  Cross-validation and MCP learning
    remain false until an independent, identity-matched reference is supplied.
    """

    return evaluate_team36_json(artifact_json, reference_json)


# ============================================================
# MCP Prompts
# ============================================================

@mcp.prompt()
def new_ih_simulation(
    geometry: str, material: str = "steel", Backend: Literal["cpu", "gpu"] = "cpu",
) -> str:
    """Set up a new induction heating simulation with the regular meridian workflow."""
    if Backend not in ("cpu", "gpu"):
        raise ValueError("Backend must be cpu or gpu")
    return (
        f"Set up an induction heating simulation for: {geometry}\n"
        f"Material: {material}\n\n"
        "Use the induction_heating_peec, induction_heating_esim and induction_heating_sibc tools.\n"
        "For a rotating workpiece of revolution, the regular CPU path is:\n"
        "    python -m radia.panels.calc_ih case.json\n"
        "Use checked 3D and meridian .vol meshes, a PEEC coil, and esim_material (a solid uniform round bar).\n"
        "For a bored or stepped body of revolution use SolveIHESIMHeat(case, route=\"fem-bem\").\n"
        "See induction_heating(topic=\"workpiece_methods\").\n"
        "The coil field is evaluated once. The meridian solve updates the workpiece reaction and heat.\n"
        "For a non-axisymmetric workpiece, explicitly select:\n"
        "    python -m radia.panels.calc_ih case.json --route 3d\n"
        "Supply the equivalent coil_arguments for the explicit 3D solve:\n"
        f"    calc_inductance.py --backend {Backend} --coil-solver peec --coil-step <coil.step>\n"
        "    --vol <wp.vol> --impedance-model esim --bh-file <bh.txt>\n"
        "Validate every solver-bound .vol with check-vol before initialization.\n"
    )


# ============================================================
# Entry point
# ============================================================

register_status_tool(
    mcp,
    server_name="induction-heating",
    description=("Induction heating: regular meridian PEEC–ESIM and thermal workflow "
                  "(calc_ih.py), plus explicit 3D workpiece solvers. "
                  "calc_inductance.py / calc_fem_kelvin.py / calc_fem_coilmesh.py."),
    subpackage="radia_mcp.induction_heating",
    related_servers=CATALOG["induction-heating"]["related"],
    optional_deps=["radia", "ngsolve"],
)


preserve_prompt_field_error(mcp, "new_ih_simulation", "Backend")


def main():
    if "--selftest" in sys.argv:
        print("IH MCP server self-test:")
        sibc_text = induction_heating_sibc("peec_fem")
        if "BDDC_AMS_COARSE_CYCLES = 3" not in sibc_text:
            raise RuntimeError("IH SIBC production documentation is unavailable")
        print(f"  induction_heating_sibc('peec_fem'): {len(sibc_text)} chars")
        print(f"  induction_heating('overview'): "
              f"{len(induction_heating('overview'))} chars")
        print(f"  induction_heating_esim('overview'): "
              f"{len(induction_heating_esim('overview'))} chars")
        print("  PASSED")
        return

    mcp.run(transport="stdio")


if __name__ == "__main__":
    main()
