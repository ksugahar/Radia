"""Changed consumed inputs must stay in the change-scoped CI plan.

Guards: Missing integration checks after foreign-input moves, and unrelated
foreign changes expanding the MCP lane.
Assumes: Source selection only; workflow/owner projections have separate audits.
"""

import importlib.util
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
SPEC = importlib.util.spec_from_file_location(
    "integration_selector", ROOT / "packages/radia-mcp/tools/select_ci_tests.py"
)
SELECTOR = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(SELECTOR)


@pytest.mark.parametrize("changed", [
    "packages/radia-mcp/tests/mcp_integration/test_matlab_source_contract.py",
    ".github/workflows/radia-mcp-matrix.yml",
    "validation_test/radia_mcp/artifacts/annular_motor_dual_lane_v1/manifest.json",
    "validation_test/vim_coupled/results_disk.json",
    "packages/radia-simulink/matlab/+radia/+acoustic/cqGrid.m",
    "packages/radia-mcp/tests/mcp_server/response_fixtures/bad_radia_script.py",
    "validation_test/radia_mcp/validation_vol_tet_quality.py",
    "packages/radia-mcp/src/radia_mcp/radia_ngsolve/netgen_vol.py",
    "packages/radia-mcp/src/radia_mcp/radia_ngsolve/force.py",
    "packages/radia-mcp/src/radia_mcp/radia_ngsolve/scalar_fem3d.py",
])
def test_repository_changes_keep_integration_lane(changed):
    assert SELECTOR.build_plan([changed])["integration_tests"] == ["tests/mcp_integration"]


@pytest.mark.parametrize("changed", [
    "validation_test/maglev/results.json",
    "packages/radia-simulink/matlab/+radia/contract.m",
    "docs/figure.png",
])
def test_unread_foreign_changes_do_not_run_the_integration_lane(changed):
    assert SELECTOR.build_plan([changed])["integration_tests"] == []


def test_copyable_examples_run_only_the_inverse_contract():
    plan = SELECTOR.build_plan(["docs/README.md"])
    assert plan["integration_tests"] == []
    assert SELECTOR.INVERSE_CONTRACT.removeprefix("packages/radia-mcp/") in plan["package_tests"]


def test_domain_changes_keep_moved_contracts():
    plan = SELECTOR.build_plan(["packages/radia-mcp/src/radia_mcp/matlab/server.py"])
    assert "tests/mcp_integration/test_matlab_source_contract.py" in plan["package_tests"]
    assert "tests/mcp_integration/test_cubit_golden.py" not in plan["integration_tests"]


def test_full_audit_includes_integration():
    assert SELECTOR.build_plan([], full=True)["integration_tests"] == ["tests/mcp_integration"]


def _manifest_repository_tests():
    import json
    paths = json.loads((ROOT / "tests/test_tier_manifest.json").read_text(encoding="utf-8"))
    return sorted(path for path in paths["profiles"]["mcp"]["paths"]
                  if not path.startswith(("tests/mcp_server/", "tests/mcp_integration/")))


def test_full_audit_runs_every_mcp_profile_test_outside_the_mcp_folders():
    expected = _manifest_repository_tests()
    assert SELECTOR.build_plan([], full=True)["repository_tests"] == expected


@pytest.mark.parametrize("changed, selected, unselected", [
    ("packages/radia-mcp/src/radia_mcp/force/gates.py",
     "packages/radia-mcp/tests/test_maglev_force_result.py", "packages/radia-mcp/tests/axifem/test_p2_curved_magsta.py"),
    ("src/radia/axifem/__init__.py",
     "packages/radia-mcp/tests/axifem/test_axisymmetric_boundary_operators.py", "packages/radia-mcp/tests/test_maglev_force_result.py"),
])
def test_repository_tests_follow_their_imports(changed, selected, unselected):
    plan = SELECTOR.build_plan([changed])["package_tests"]
    assert selected.removeprefix("packages/radia-mcp/") in plan
    assert unselected.removeprefix("packages/radia-mcp/") not in plan


def test_unrelated_changes_select_no_repository_tests():
    assert SELECTOR.build_plan(["docs/README.md"])["repository_tests"] == []
