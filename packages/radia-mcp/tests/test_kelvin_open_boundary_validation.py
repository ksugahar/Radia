"""Fast policy and argument validation; no NGSolve solve is permitted."""
import builtins
import sys
from types import SimpleNamespace
import pytest
from radia_mcp.radia_ngsolve import kelvin_open_boundary_validation as validation


@pytest.mark.parametrize(
    "case, message",
    [
        ({"method": "pml"}, "kelvin_transform"),
        ({"pml": True}, "PML"),
        ({"physics_regime": "time_harmonic_wave"}, "static-only"),
        ({"wave_boundary_inference": "reuse_for_waves"}, "forbidden"),
        ({"inner_radius": 1.0, "outer_radius": 1.0}, "smaller"),
        ({"offset": 1.5}, "disjoint"),
        ({"formulation": "p1_newton"}, "formulation"),
        ({"formulation": "reduced_a_newton", "offset": 1.5}, "disjoint"),
        ({"formulation": "reduced_a_newton", "order_3d": 4}, "orders"),
        ({"formulation": "reduced_a_newton", "physics_regime": "static_poisson"},
         "requires magnetostatics"),
    ],
)
def test_invalid_static_policy_or_geometry_fails_before_any_solve(case, message, monkeypatch):
    real_import = builtins.__import__
    def guarded_import(name, *args, **kwargs):
        if name.rsplit(".", 1)[-1] in {"fem_bem_coupling", "ngsolve"}:
            pytest.fail("invalid request imported a numerical solver")
        return real_import(name, *args, **kwargs)
    monkeypatch.setattr(builtins, "__import__", guarded_import)
    with pytest.raises(ValueError, match=message):
        validation.run_kelvin_open_boundary_validation(case)


def test_reduced_a_newton_rejects_old_radia_before_mesh(monkeypatch):
    monkeypatch.setitem(sys.modules, "radia", SimpleNamespace(__version__="5.5.0"))
    monkeypatch.setitem(sys.modules, "ngsolve", None)
    with pytest.raises(ValueError, match=r"requires Radia >= 5\.5\.1"):
        validation.run_kelvin_open_boundary_validation({"formulation": "reduced_a_newton"})


def test_kelvin_knowledge_points_to_executable_newton_route():
    from radia_mcp.electromagnet.em_knowledge import get_electromagnet_documentation
    from radia_mcp.radia_ngsolve.knowledge.kelvin import get_kelvin_documentation
    from radia_mcp.radia_ngsolve.knowledge.radia import get_radia_documentation

    kelvin = get_kelvin_documentation("a_formulation")
    assert "fem_kelvin_open_boundary_validation" in kelvin
    assert "9e16dc212" in kelvin
    for guidance in (kelvin, get_electromagnet_documentation("kelvin_workflow"),
                     get_radia_documentation("vector_potential")):
        assert "solve_nonlinear_newton" in guidance
        assert "kelvin" in guidance
