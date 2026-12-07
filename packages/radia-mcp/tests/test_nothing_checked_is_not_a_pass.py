"""A verdict over nothing is not a pass.

Guards: verdict keys that were true on empty input (``all([])``, ``not []``):
the lint and .msh directory audits, the label audit, the .vol domain
ownership summary and the converted-model recovery summary.
Assumes: each entry is importable without a solver.
"""

from __future__ import annotations

from pathlib import Path

from radia_mcp.common.lint_report import lint_directory_summary
from radia_mcp.cubit.label_audit import audit_label_records
from radia_mcp.cubit.vol_inventory import _summarize_vol_boundary_domain_ownership
from radia_mcp.gmsh.msh_inspect import audit_msh_directory
from radia_mcp.radia_ngsolve.conversion_recovery import converted_model_recovery_summary


def test_an_empty_lint_directory_is_not_clean(tmp_path: Path):
    summary = lint_directory_summary(str(tmp_path), lint_file=lambda _: [], project_root=tmp_path,
                                     top_n=10, remediations={}, summary_tool="t")
    assert (summary["files_scanned"], summary["clean"]) == (0, False)


def test_a_directory_with_no_msh_is_not_clean(tmp_path: Path):
    report = audit_msh_directory(tmp_path)
    assert (report["files_scanned"], report["clean"]) == (0, False)


def test_a_partly_scanned_msh_directory_is_not_clean_and_says_what_was_left(tmp_path: Path):
    for name in ("a.msh", "b.msh"):
        (tmp_path / name).write_text("", encoding="utf-8")
    report = audit_msh_directory(tmp_path, limit=1)
    assert (report["files_scanned"], report["files_not_scanned"], report["clean"]) == (1, 1, False)
    assert "larger limit" in report["files_not_scanned_rest"]


def test_no_blocks_or_sidesets_does_not_pass_the_label_audit():
    assert audit_label_records([], [])["passed"] is False


def test_a_vol_without_domain_rows_does_not_pass_ownership():
    summary = _summarize_vol_boundary_domain_ownership([], [], {})
    assert (summary["status"], summary["passed"]) == ("needs_attention", False)


def test_no_conversion_records_is_not_all_passed():
    assert converted_model_recovery_summary([])["all_passed"] is False
