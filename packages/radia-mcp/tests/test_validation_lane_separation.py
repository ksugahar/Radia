from __future__ import annotations

import ast
from pathlib import Path


# Relocated MCP contracts may use repository fixtures or the installed solver.
REPOSITORY_MCP_CONTRACTS = {
    "axifem/test_axisymmetric_boundary_operators.py",
    "axifem/test_p2_curved_magsta.py",
    "mcp_integration/test_annular_motor_dual_lane_artifact.py",
    "mcp_integration/test_hdiv_vim_h1_hodge_disk_evidence.py",
    "mcp_integration/test_hdiv_vim_magnetic_conductor_evidence.py",
    "mcp_integration/test_hdiv_vim_nonlinear_iron_esim_evidence.py",
    "mcp_integration/test_inverse_solver_contract.py",
    "mcp_integration/test_hddm_source_contract.py",
    "mcp_integration/test_matlab_source_contract.py",
    "mcp_integration/test_repo_msh_assets.py",
    "mcp_integration/test_solver_capacity_report_contract.py",
    "mcp_integration/test_team28_cycle_averaged_motion_gate.py",
    "mcp_server/test_gmsh_responses.py",
    "mcp_server/test_ngsolve_rules.py",
    "mcp_server/test_radia_ngsolve_responses.py",
    "mcp_server/test_radia_rules.py",
    "mcp_server/test_selftest.py",
    "mcp_server/test_topology_field_synthesis.py",
    "test_add_kelvin_sphere_faces.py",
    "test_cubit_smoke_test.py",
    "test_lamination_api.py",
    "test_maglev_force_result.py",
    "test_mcp_windows_stdio.py",
    "test_motor_hdiv_reduced.py",
    "test_root_test_package_boundary.py",
}


def _solver_imports(path: Path) -> set[str]:
    tree = ast.parse(path.read_text(encoding="utf-8", errors="ignore"))
    imports: set[str] = set()
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            imports.update(alias.name.split(".", 1)[0] for alias in node.names)
        elif isinstance(node, ast.ImportFrom) and node.module:
            imports.add(node.module.split(".", 1)[0])
        elif (
            isinstance(node, ast.Call)
            and isinstance(node.func, ast.Attribute)
            and node.func.attr == "importorskip"
            and node.args
            and isinstance(node.args[0], ast.Constant)
        ):
            imports.add(str(node.args[0].value).split(".", 1)[0])
    return imports & {"netgen", "ngsolve"}


def test_solver_backed_numerical_checks_use_validation_lane():
    test_root = Path(__file__).resolve().parent
    offenders = {}
    for path in test_root.rglob("test_*.py"):
        if path.relative_to(test_root).as_posix() in REPOSITORY_MCP_CONTRACTS:
            continue
        imports = _solver_imports(path)
        if imports:
            offenders[path.name] = sorted(imports)

    assert offenders == {}, (
        "Move solver-backed numerical checks to validation_test/radia_mcp; "
        f"package tests must remain fast API/MCP contracts: {offenders}"
    )
def test_package_tests_do_not_walk_above_the_package():
    """Only repository MCP contracts may traverse beyond the package."""
    violations = []
    test_root = Path(__file__).parent
    for path in test_root.rglob("test_*.py"):
        if path.relative_to(test_root).as_posix() in REPOSITORY_MCP_CONTRACTS:
            continue
        tree = ast.parse(path.read_text(encoding="utf-8"))
        for node in ast.walk(tree):
            if not isinstance(node, ast.Subscript):
                continue
            value = node.value
            if (isinstance(value, ast.Attribute) and value.attr == "parents"
                    and "__file__" in ast.unparse(value)
                    and isinstance(node.slice, ast.Constant)
                    and isinstance(node.slice.value, int) and node.slice.value >= 2):
                violations.append(f"{path.name}:{node.lineno}")
    assert not violations, f"Package tests escape their source tree: {violations}"
