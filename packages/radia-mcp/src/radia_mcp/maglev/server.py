"""MCP Server: radia_mcp.maglev  (magnetic levitation)

Magnetic levitation knowledge -- UNIFIED.  Covers both the maglev
SYSTEMS (EMS/EDS trains, SCMaglev, Halbach/Inductrack, magnetic wheels,
PM/SC bearings) AND the levitation FORCE physics (induction/eddy-current
lift, EML melting, active magnetic bearings, superconducting
Meissner/pinning, diamagnetic, Earnshaw + loopholes, force computation).

Headline content is the lab's own Radia-based maglev research line
(CAE-AI Lab, Yano + Sugahara): Radia IEM <-> reduced-potential FEM weak
coupling for moving-magnet eddy-current force (topic radia_iem_fem) and
TEAM 28 reduced-order models for control-coupled maglev (Krylov/PRIMA,
Foster modal form; topic team28_dynamic_scope).  The former linear-drive material
(LIM/LSM, end effects) was removed; the former separate
radia_mcp.levitation server was consolidated into this one.

Cross-references:
- `radia_mcp.induction_heating` — induction heating (EML = levitation + IH together)
- `radia_mcp.fem` (potential_formulations) — A-phi / T-Omega / A-T gauges
- `radia_mcp.team_benchmark.force_motion.problem_28` — TEAM 28 levitation benchmark
- `radia_mcp.force` — shared force methods, sample integration, validation
- `radia_mcp.motor` — analogous rotary motor knowledge

Usage:
    maglev              # stdio
    maglev --selftest   # self-test
"""
import json
import sys

from mcp.server.fastmcp import FastMCP

from radia_mcp.common import register_status_tool, register_topics_tool
from radia_mcp.common.tool_group import CoarseToolRegistry
from .knowledge import TOPICS, get_knowledge
from radia_mcp.common.lazy_call import lazy_callable
_rotating_conductor_periodic_settling_gate = lazy_callable(".periodic_settling_gate", "rotating_conductor_periodic_settling_gate", __package__)
_team28_cycle_averaged_motion_gate = lazy_callable(".team28_dynamic_gate", "team28_cycle_averaged_motion_gate", __package__)

mcp = FastMCP("maglev")
_validation = CoarseToolRegistry(mcp, namespace="maglev")


@mcp.tool()
def maglev(topic: str = "overview") -> str:
    """
    Magnetic levitation knowledge -- maglev systems + levitation force physics.

    Args:
        topic: One of:
          maglev systems + the lab's Radia research --
            "overview"            - Unified maglev landscape (DEFAULT)
            "radia_iem_fem"       - Radia IEM <-> reduced-potential FEM weak coupling (Yano)
            "team28_dynamic_scope"- TEAM 28 reduced models + 50 Hz cycle-average motion scope
            "physical_tensor_rom" - Physical polarizability tensor alpha(s) as a passive LTI (AAA+NNLS fit of the per-frequency solve)
            "pm_maglev_zero_power"- Passive PM levitation, Maxwell-Earnshaw
            "eddy_current_maglev" - Eddy-current EDS, Kansai 2D model, Arago
            "sumitomo_heavy_industrial" - JP 7-327337 PM bearing + JP 2007-215264 mover
            "kansai_research"     - Saiki/Fujii magnetic-wheel lineage
            "scmaglev_eds"        - SCMaglev (Chuo Shinkansen) -- SC-EDS levitation
            "halbach_arrays"      - Halbach + Inductrack
          levitation FORCE physics --
            "induction_levitation"- Eddy-current (AC) lift; jumping/Thomson ring
            "eml_melting"         - Electromagnetic levitation melting (ties to IH)
            "magnetic_bearings"   - Active magnetic bearings (AMB), flywheels
            "superconducting"     - Meissner vs flux pinning, HTS bulk
            "diamagnetic"         - grad(B^2) levitation (graphite / water-frog)
            "earnshaw_stability"  - Earnshaw's theorem + its 5 loopholes
            "force_computation"   - Maxwell stress / virtual work / time-avg J x B
            "benchmarks"          - TEAM 28, jumping-ring analytic, EML lift coeff
            "all"                 - Everything
    """
    return get_knowledge(topic)


@_validation.tool()
def rotating_conductor_periodic_settling_gate(
    response: list[float],
    steps_per_period: int,
    angle_step_deg: float,
    reference_response: list[float] | None = None,
    maximum_final_period_relative_l2: float = 2.0e-3,
    maximum_contraction_factor: float = 0.35,
    reference_relative_l2_tolerance: float = 1.0e-8,
) -> str:
    """Gate full-turn convergence of a rotating-conductor eddy response."""

    try:
        result = _rotating_conductor_periodic_settling_gate(
            response,
            steps_per_period=steps_per_period,
            angle_step_deg=angle_step_deg,
            reference_response=reference_response,
            maximum_final_period_relative_l2=maximum_final_period_relative_l2,
            maximum_contraction_factor=maximum_contraction_factor,
            reference_relative_l2_tolerance=reference_relative_l2_tolerance,
        )
    except (TypeError, ValueError) as exc:
        result = {
            "policy": "rotating_conductor_periodic_settling_gate_v1",
            "status": "invalid_input",
            "error": str(exc),
        }
    return json.dumps(result, indent=2, sort_keys=True)


@_validation.tool()
def team28_cycle_averaged_motion_gate(
    summary: dict,
    claim_scope: str = "cycle_averaged_mechanical_motion",
    expected_frequency_hz: float = 50.0,
) -> str:
    """Gate TEAM 28 cycle-averaged motion evidence and reject transient overclaims."""

    try:
        result = _team28_cycle_averaged_motion_gate(
            summary,
            claim_scope=claim_scope,
            expected_frequency_hz=expected_frequency_hz,
        )
    except (TypeError, ValueError) as exc:
        result = {
            "policy": "team28_cycle_averaged_motion_gate_v1",
            "status": "invalid_input",
            "error": str(exc),
        }
    return json.dumps(result, indent=2, sort_keys=True)


@_validation.tool()
def maglev_force_torque_method_agreement_gate(
    primary: dict,
    independent: dict,
    maximum_force_relative_difference: float = 5.0e-2,
    maximum_torque_relative_difference: float = 5.0e-2,
) -> str:
    """Apply the shared Force agreement gate to MagLev force/torque results."""

    from ..force.gates import force_torque_method_agreement_gate

    try:
        result = force_torque_method_agreement_gate(
            primary,
            independent,
            maximum_force_relative_difference=maximum_force_relative_difference,
            maximum_torque_relative_difference=maximum_torque_relative_difference,
        )
    except (TypeError, ValueError) as exc:
        result = {
            "policy": "radia.force-torque-method-agreement/v1",
            "status": "invalid_input",
            "error": str(exc),
        }
    return json.dumps(result, indent=2, sort_keys=True)


@_validation.tool()
def maglev_force_weight_equilibrium_gate(
    force_n: list[float],
    mass_kg: float,
    lift_axis: int = 2,
    gravity_m_per_s2: float = 9.80665,
    maximum_relative_residual: float = 2.0e-2,
) -> str:
    """Gate MagLev lift against weight through the shared Force layer."""

    from ..force.gates import force_weight_equilibrium_gate

    try:
        result = force_weight_equilibrium_gate(
            force_n,
            mass_kg,
            lift_axis=lift_axis,
            gravity_m_per_s2=gravity_m_per_s2,
            maximum_relative_residual=maximum_relative_residual,
        )
    except (TypeError, ValueError) as exc:
        result = {
            "policy": "radia.force-weight-equilibrium/v1",
            "status": "invalid_input",
            "error": str(exc),
        }
    return json.dumps(result, indent=2, sort_keys=True)


@_validation.tool()
def maglev_cuboid_magnet_force_gate(
    polarization_1_t: float,
    size_1_m: list[float],
    polarization_2_t: float,
    size_2_m: list[float],
    center_offset_m: list[float],
    computed_force_n: list[float],
    maximum_relative_difference: float = 5.0e-2,
) -> str:
    """Compare a computed magnet-magnet force with the Akoun-Yonnet closed form.

    Two z-magnetised, axis-aligned, disjoint cuboids (polarisation J in tesla,
    negative = -z; full edge lengths and centre offset of magnet 2 relative to
    magnet 1 in metres).  computed_force_n is the force on magnet 2 [N] from the
    route under test (Radia, FEM, measurement).  The closed form assumes rigid
    uniform magnetisation (mu_r = 1); a softer magnet is a modelling difference,
    not a closed-form error.  Relative difference = |F - F_ref|_inf / |F_ref|_2.
    """
    import numpy as np
    from radia.analytical_formulas.cuboid_magnet_force import cuboid_magnet_force

    policy = "radia.maglev-cuboid-magnet-force/v1"
    try:
        ref = cuboid_magnet_force(polarization_1_t, size_1_m, polarization_2_t, size_2_m,
                                  center_offset_m)
        got = np.asarray(computed_force_n, float)
        if got.shape != (3,) or not np.all(np.isfinite(got)):
            raise ValueError("computed_force_n must be three finite numbers")
        if not (np.isfinite(maximum_relative_difference) and maximum_relative_difference > 0):
            raise ValueError("maximum_relative_difference must be finite and positive")
        scale = float(np.linalg.norm(ref))
        if scale == 0.0:
            raise ValueError("reference force is zero; a relative comparison is undefined")
        rel = float(np.abs(got - ref).max() / scale)
        result = {"policy": policy, "status": "ok" if rel <= maximum_relative_difference else "needs_attention",
                  "reference_force_n": ref.tolist(), "computed_force_n": got.tolist(),
                  "relative_difference": rel,
                  "maximum_relative_difference": maximum_relative_difference,
                  "reference": "Akoun & Yonnet, IEEE Trans. Magn. 20(5):1962-1964, 1984",
                  "assumptions": "rigid uniform magnetisation along z, axis-aligned disjoint cuboids"}
    except (TypeError, ValueError) as exc:
        result = {"policy": policy, "status": "invalid_input", "error": str(exc)}
    return json.dumps(result, indent=2, sort_keys=True)


_validation.install()

register_status_tool(
    mcp,
    server_name='maglev',
    description='Magnetic levitation, UNIFIED: maglev systems (EMS/EDS/PM/SC/Halbach) + levitation FORCE physics (induction/EML/AMB/superconducting/diamagnetic/Earnshaw/force-computation). Lab research line: Radia IEM<->FEM weak coupling + Krylov/Foster reduced models for control-coupled maglev (Yano, CAE-AI).',
    subpackage='radia_mcp.maglev',
    related_servers=["force", "mor", "motor", "induction-heating"],
)


register_topics_tool(
    mcp,
    server_name='maglev',
    topics=TOPICS,
)


def main():
    if "--selftest" in sys.argv:
        print("maglev MCP server self-test:")
        print(f"  knowledge: {len(get_knowledge('all'))} chars")
        print("OK")
        return
    mcp.run()


if __name__ == "__main__":
    main()
