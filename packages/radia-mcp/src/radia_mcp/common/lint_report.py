"""Directory lint reports shared by the script-linting servers.

The Cubit and Gmsh servers lint Python scripts with their own rules but report
the same way; the reports live here once so both answer alike.
"""

from __future__ import annotations

from collections import Counter
from collections.abc import Callable
from pathlib import Path
from typing import Any

from radia_mcp.common.capped import capped

SEVERITIES = ("CRITICAL", "HIGH", "MODERATE", "LOW")

LintFile = Callable[[str], list[dict]]


def format_findings(filepath: str, findings: list[dict]) -> str:
    """Format one file's findings for display."""
    if not findings:
        return f"[OK] {filepath}: No issues found."
    lines = [f"[{len(findings)} issue(s)] {filepath}:"]
    for f in findings:
        lines.append(f"  L{f['line']:>4d} [{f['severity']}] {f['rule']}: {f['message']}")
    return "\n".join(lines)


def _resolve(directory: str, project_root: Path) -> Path:
    d = Path(directory)
    return d if d.is_absolute() else project_root / d


def _relative(path: Path, project_root: Path) -> str:
    try:
        return path.relative_to(project_root).as_posix()
    except ValueError:
        return str(path)


def lint_directory(directory: str, *, lint_file: LintFile, project_root: Path, title: str) -> str:
    """Lint every ``.py`` file under ``directory`` and report findings by file."""
    d = _resolve(directory, project_root)
    if not d.exists():
        return f"Error: Directory not found: {d}"
    py_files = sorted(d.rglob("*.py"))
    if not py_files:
        return f"No Python files found in {directory}; nothing was linted."
    total = 0
    file_results = []
    by_severity = Counter({name: 0 for name in SEVERITIES})
    for py_file in py_files:
        findings = lint_file(str(py_file))
        if findings:
            total += len(findings)
            file_results.append(format_findings(_relative(py_file, project_root), findings))
            by_severity.update(str(f.get("severity")) for f in findings)
    counts = ", ".join(f"{by_severity[name]} {name}" for name in SEVERITIES)
    parts = [f"{title}: {len(py_files)} files scanned, {total} issues found.", "", f"Summary: {counts}", ""]
    if file_results:
        parts += ["=" * 70, *file_results]
    else:
        parts.append(f"No rule reported anything in the {len(py_files)} files scanned.")
    return "\n".join(parts)


def lint_directory_summary(directory: str, *, lint_file: LintFile, project_root: Path,
                           top_n: int, remediations: dict[str, str], summary_tool: str) -> dict[str, Any]:
    """Machine-readable directory lint summary for loop/audit bookkeeping."""
    d = _resolve(directory, project_root)
    if not d.exists():
        return {"ok": False, "error": f"Directory not found: {d}", "directory": str(d)}
    py_files = sorted(d.rglob("*.py"))
    limit = max(0, min(int(top_n), 50))
    by_severity = Counter({name: 0 for name in SEVERITIES})
    by_rule: Counter[str] = Counter()
    files = []
    total = 0
    for py_file in py_files:
        findings = lint_file(str(py_file))
        if not findings:
            continue
        total += len(findings)
        files.append({"path": _relative(py_file, project_root), "findings": len(findings)})
        for finding in findings:
            by_severity[str(finding.get("severity", "UNKNOWN"))] += 1
            by_rule[str(finding.get("rule", "unknown"))] += 1
    rules = [
        {"rule": rule, "count": count,
         "action": remediations.get(rule, "Inspect representative findings and add a specific remediation note.")}
        for rule, count in sorted(by_rule.items(), key=lambda item: (-item[1], item[0]))
    ]
    larger = f"call {summary_tool} again with a larger top_n (at most 50)"
    top_rules = capped("top_rules", rules, limit, rest=larger)
    return {
        "ok": True,
        "directory": str(d),
        "files_scanned": len(py_files),
        "files_with_findings": len(files),
        "total_findings": total,
        # Nothing scanned is not clean: there was nothing to check.
        "clean": bool(py_files) and total == 0,
        "by_severity": dict(by_severity),
        **top_rules,
        "dominant_rule": rules[0] if rules else None,
        **capped("top_files", sorted(files, key=lambda item: (-item["findings"], item["path"])), limit,
                 rest=larger + ", or lint one file with the per-file lint tool"),
    }
