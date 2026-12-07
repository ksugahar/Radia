"""Keep ambiguous NGSolve topic aliases deterministic and domain-specific."""

import re

from radia_mcp.radia_ngsolve.knowledge.ngsolve import get_ngsolve_documentation
from radia_mcp.radia_ngsolve.server import ngsolve_usage


def test_usage_defaults_to_bounded_unique_topic_index():
    index = ngsolve_usage()
    assert index == get_ngsolve_documentation("index")
    assert len(index) < 12_000
    assert index.count("- coax") == 1
    assert "transmission_line" in index
    assert "NGSolve documentation topics" in index


def test_explicit_topic_and_legacy_all_remain_available():
    assert ngsolve_usage("coax") == ngsolve_usage("transmission_line")
    assert len(ngsolve_usage("all")) > len(ngsolve_usage())


def test_machine_topic_aliases_select_their_specific_guidance():
    assert "rotor-sweep" in get_ngsolve_documentation("reluctance_torque")
    assert "back-EMF" in get_ngsolve_documentation("torque_constant")
    assert "MAGNETIZING (AIR-GAP) INDUCTANCE" in get_ngsolve_documentation(
        "magnetising_inductance"
    )


def test_generic_leakage_and_drum_aliases_keep_their_existing_public_meaning():
    assert "Slot-leakage inductance" in get_ngsolve_documentation(
        "leakage_inductance"
    )
    assert "vibro-acoustic teaching lane" in get_ngsolve_documentation("drum")
    assert "magnetic circuit" in get_ngsolve_documentation(
        "magnetic_circuit_leakage"
    ).lower()


def test_direct_solver_guidance_is_explicit_and_keeps_mkl_scope_separate():
    doc = get_ngsolve_documentation("solvers")
    assert 'inverse="sparsecholesky"' in doc
    assert 'inverse="pardiso"' not in doc
    assert 'inverse="umfpack"' not in doc
    assert "no automatic backend fallback" in doc
    assert "MATLAB MEX" in doc
    assert "BLAS/LAPACK and FFT" in doc
    assert "true-residual validation" in doc

def test_consolidated_fem_usage_and_inline_ih_recipe():
    from radia_mcp.fem.fem_reference_topics import GAUGING_TOPICS
    from radia_mcp.fem.fem_reference_topics import KELVIN_TOPICS
    from radia_mcp.fem.fem_reference_topics import WEAK_FORM_TOPICS
    from radia_mcp.fem.server import fem_gauge_open_boundary
    from radia_mcp.induction_heating.server import induction_heating_sibc
    from radia_mcp.radia_ngsolve.server import dtn_coarse_mesh, kelvin_transformation

    recipe = induction_heating_sibc("ngsolve_recipes")
    for topic in ("eddy_current", "sibc_robin", "ih_reference",
                  "magnetostatics_a", "symbolic_bfi", "hdiv_flux"):
        assert ngsolve_usage(topic) == WEAK_FORM_TOPICS[topic]
    for topic in ("eddy_current", "sibc_robin"):
        assert "###" + WEAK_FORM_TOPICS[topic] in recipe
    verify_first = kelvin_transformation("verify_first")
    assert verify_first == KELVIN_TOPICS["verify_first"]
    assert "##" + verify_first in recipe
    coil = fem_gauge_open_boundary("coil_av_tree")
    assert GAUGING_TOPICS["coil_av_tree"] in coil
    assert "###" + GAUGING_TOPICS["coil_av_tree"] in recipe
    assert "within 1%" in coil and "30% lower" in coil
    assert all(f"# Check {number}:" in recipe for number in (1, 2, 3, 4, 5))
    assert "Unknown topic" not in dtn_coarse_mesh("spherical_harmonics")
    assert "Unknown topic" not in ngsolve_usage("taskmanager")


def test_pm_machine_recipes_topic_is_routed_and_public_safe():
    doc = get_ngsolve_documentation("pm_machine")
    assert doc == get_ngsolve_documentation("pm_recipes")
    assert doc == get_ngsolve_documentation("pm_scalar_potential")
    assert "phi_mm = 1e3 * phi_SI" in doc
    assert "Frohlich-Kennelly" in doc
    assert "(mx * grad(v)[1] - my * grad(v)[0])" in doc
    assert "- pm_machine" in get_ngsolve_documentation("index")
    assert re.search(r"\b[A-Za-z]:[\\/]", doc) is None
