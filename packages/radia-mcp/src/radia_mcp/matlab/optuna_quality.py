"""Executable quality contracts for the radia-optuna MATLAB add-on.

The official MathWorks MATLAB MCP Server remains the execution owner.  These
helpers check the installed add-on against the pinned radia-optuna source and
its oracle evidence (see ``optuna_evidence``), construct commands for that
official server, and validate release evidence without proxying upstream
Optuna MCP tools.
"""

from __future__ import annotations

import hashlib
import json
import os
import re
from collections import Counter
from collections.abc import Mapping
from pathlib import Path
from typing import Any

from ..common.scratch import scratch_root
from .optuna_evidence import (
    PIN,
    UPSTREAM_OPTUNA,
    addon_tree_differences,
    checked_addon,
    checked_evidence,
    checked_source,
)

_NOTICE_TOKENS = (
    "Copyright (c) 2018 Preferred Networks, Inc.",
    "Copyright (c) 2025 Preferred Networks, Inc.",
    (
        "Optuna, the Optuna logo and any related marks are trademarks of "
        "Preferred Networks, Inc."
    ),
    "independent, unofficial project",
)
_TABLE_NAMES = {
    "TrialTable",
    "ObjectiveTable",
    "ParamTable",
    "IntermediateTable",
    "UserAttrTable",
    "ConstraintTable",
    "SamplerStateTable",
}
_ORACLE_SCOPE_FILES = {
    "all": ("test_optuna",),
    "shared": (
        "test_optuna_core_parity",
        "test_optuna_pruner_parity",
        "test_optuna_upstream_oracle",
    ),
    "upstream_mcp": ("test_optuna_mcp_oracle",),
    "matlab_integration": (
        "test_optuna_nsgaii_joint",
        "test_optuna_reliability",
        "test_optuna_sampler_wrappers",
        "test_optuna_simulink_block",
        "test_optuna_storage_bridge",
        "test_optuna_table",
    ),
    "samplers": (
        "test_optuna_nsgaii_joint",
        "test_optuna_sampler_wrappers",
        "test_optuna_upstream_oracle",
    ),
    "storage": (
        "test_optuna_reliability",
        "test_optuna_storage_bridge",
        "test_optuna_table",
        "test_optuna_upstream_oracle",
    ),
    "simulink": ("test_optuna_simulink_block", "test_optuna_table"),
}


def _sha256_lf(path: Path) -> str:
    """Hash generated text with the repository's platform-neutral LF form."""
    content = path.read_bytes().replace(b"\r\n", b"\n").replace(b"\r", b"\n")
    return hashlib.sha256(content).hexdigest().upper()


def _read_json(path: Path, errors: list[str], label: str) -> dict[str, Any]:
    if not path.is_file():
        errors.append(f"missing {label}: {path}")
        return {}
    try:
        value = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as error:
        errors.append(f"invalid {label}: {error}")
        return {}
    if not isinstance(value, dict):
        errors.append(f"invalid {label}: expected a JSON object")
        return {}
    return value


def _matlab_top_level_inventory(root: Path) -> tuple[list[str], list[str]]:
    files = sorted((root / "+radia" / "+optuna").glob("*.m"))
    classes = sorted(
        path.stem
        for path in files
        if "classdef" in path.read_text(encoding="utf-8", errors="ignore")
    )
    functions = sorted(path.stem for path in files if path.stem not in classes)
    return classes, functions


def _optuna_source_commands(source_path: Path) -> list[str]:
    """Read the command table from the independently owned Optuna gateway."""
    if not source_path.is_file():
        return []
    source = source_path.read_text(encoding="utf-8", errors="ignore")
    match = re.search(
        r"mxArray\*\s+Commands\(\)\s*\{\s*"
        r"static\s+const\s+char\*\s+names\[\]\s*=\s*\{(.*?)\};\s*"
        r"constexpr\s+std::size_t\s+count",
        source,
        flags=re.DOTALL,
    )
    if match is None:
        return []
    commands = re.findall(r'"([^"]+)"', match.group(1))
    if any(not command.startswith(("api.", "optuna.")) for command in commands):
        return []
    return commands


def _checked_inputs(addon_root: str = "", source_root: str = "") -> dict[str, Any]:
    """Bind the installed add-on and the pinned source; raise when either is wrong."""
    addon = checked_addon(addon_root or None)
    package = checked_source(source_root or None)
    return {"addon": addon, "addon_root": Path(addon["root"]), "package_root": package,
            "evidence": checked_evidence(package)}


def matlab_optuna_health(addon_root: str = "", source_root: str = "") -> dict[str, Any]:
    """Check the installed add-on against the pinned source and its evidence.

    Identity failures (add-on missing, stale, tampered or not the pinned
    build; source checkout or evidence ledger not the pinned one) raise.
    Defects of an identified add-on are reported in ``errors``.
    """
    errors: list[str] = []
    inputs = _checked_inputs(addon_root, source_root)
    addon = inputs["addon"]
    root = inputs["addon_root"]
    package = inputs["package_root"]
    evidence = inputs["evidence"]
    declarations_path = package / PIN["source"]["declarations"]
    gateway_source = package / PIN["source"]["native_gateway_source"]

    declarations = _read_json(declarations_path, errors, "source package declarations")
    coverage = _read_json(evidence["api_coverage"], errors, "API coverage")
    compatibility = _read_json(evidence["compatibility"], errors, "compatibility contract")

    tree = addon_tree_differences(root, package)
    for kind, names in tree.items():
        if names:
            errors.append(f"add-on tree {kind} relative to the pinned source: {names[:10]}")
    matlab_files = sorted((root / "+radia" / "+optuna").rglob("*.m"))
    source_matlab_files = sorted(
        (package / PIN["source"]["matlab_tree"] / "+radia" / "+optuna").rglob("*.m"))
    classes, functions = _matlab_top_level_inventory(root)

    entries = coverage.get("entries", [])
    if not isinstance(entries, list):
        entries = []
        errors.append("API coverage entries must be a list")
    public_api = {
        "entry_count": int(coverage.get("surface_entry_count", -1)),
        "present_count": int(coverage.get("surface_present_count", -1)),
        "missing_count": int(coverage.get("surface_missing_count", -1)),
        "verified_count": int(coverage.get("oracle_verified_count", -1)),
        "asserted_count": int(coverage.get("oracle_asserted_count", -1)),
        "partial_count": int(coverage.get("oracle_partial_count", -1)),
        "unmapped_count": int(coverage.get("oracle_unmapped_count", -1)),
        "required_count": int(coverage.get("required_entry_count", -1)),
        "required_present_count": int(
            coverage.get("required_present_count", -1)
        ),
        "required_verified_count": int(
            coverage.get("required_oracle_mapped_count", -1)
        ),
        "required_asserted_count": int(
            coverage.get("required_oracle_asserted_count", -1)
        ),
        "required_unmapped_count": int(
            coverage.get("required_oracle_unmapped_count", -1)
        ),
        "complete": bool(coverage.get("full_compatibility_complete", False)),
    }
    if public_api["entry_count"] != len(entries):
        errors.append("API coverage entry count differs from the entry list")
    if not (
        public_api["complete"]
        and public_api["present_count"] == public_api["entry_count"]
        and public_api["verified_count"] + public_api["asserted_count"]
        == public_api["entry_count"]
        and public_api["missing_count"] == 0
        and public_api["partial_count"] == 0
        and public_api["unmapped_count"] == 0
        and public_api["required_present_count"] == public_api["required_count"]
        and public_api["required_verified_count"] == public_api["required_count"]
        and public_api["required_asserted_count"] == 0
        and public_api["required_unmapped_count"] == 0
    ):
        errors.append(
            "required public API scope is not completely evidence-mapped"
        )
    closure = compatibility.get("complete_api_closure", {})
    declared_closure = isinstance(closure, dict) and closure.get("complete") is True
    if declared_closure != public_api["complete"]:
        errors.append(
            "compatibility contract API closure disagrees with the coverage ledger: "
            f"declared={declared_closure}, ledger={public_api['complete']}"
        )

    notice_files = [root / name for name in PIN["addon"]["notices"] if (root / name).is_file()]
    notice_text = "\n".join(
        path.read_text(encoding="utf-8", errors="ignore") for path in notice_files
    )
    missing_notices = [token for token in _NOTICE_TOKENS if token not in notice_text]
    if missing_notices:
        errors.append(
            "upstream license/trademark notices are incomplete in the add-on: "
            f"missing {missing_notices}"
        )

    simulink_entries = [
        str(item) for item in declarations.get("simulink_entry_points", [])
    ]
    missing_simulink = [
        relative for relative in simulink_entries if not (root / relative).is_file()
    ]
    if missing_simulink:
        errors.append("missing standalone Simulink entries: " + ", ".join(missing_simulink))
    if declarations.get("simulink_standalone") is not True:
        errors.append("pinned source does not declare standalone Simulink")
    if declarations.get("radia_runtime_required") is not False:
        errors.append("radia-optuna unexpectedly requires the Radia runtime")
    source_commands = _optuna_source_commands(gateway_source)
    declared_commands = int(declarations.get("native_command_count", -1))
    if not source_commands:
        errors.append(f"missing standalone Optuna MEX source contract: {gateway_source}")
    elif len(source_commands) != declared_commands:
        errors.append(
            "Optuna MEX source command inventory mismatch: "
            f"actual={len(source_commands)}, declared={declared_commands}"
        )

    oracle_path = evidence["python_oracle"]
    recorded_oracle_sha = str(coverage.get("upstream_oracle_sha256", "")).upper()
    actual_oracle_sha = _sha256_lf(oracle_path)
    if actual_oracle_sha != recorded_oracle_sha:
        errors.append("upstream oracle SHA256 differs from the coverage record")

    inventory_path = evidence["public_api_inventory"]
    recorded_inventory_sha = str(
        coverage.get("upstream_inventory_sha256", "")
    ).upper()
    actual_inventory_sha = _sha256_lf(inventory_path)
    if actual_inventory_sha != recorded_inventory_sha:
        errors.append("public API inventory SHA256 differs from the coverage record")

    test_manifest_path = evidence["test_manifest"]
    test_manifest = _read_json(test_manifest_path, errors, "test policy manifest")
    test_entries = test_manifest.get("entries", [])
    if not isinstance(test_entries, list):
        test_entries = []
        errors.append("test policy entries must be a list")
    classifications = Counter(
        str(entry.get("classification", ""))
        for entry in test_entries
        if isinstance(entry, dict)
    )

    return {
        "schema": "radia-mcp.matlab-optuna-health/v2",
        "ok": not errors,
        "status": "ready" if not errors else "error",
        "source_kind": "installed-addon",
        "root": str(root),
        "addon": addon,
        "source": {
            "repository": PIN["source"]["repository"],
            "sha": PIN["source"]["sha"],
            "package_root": str(package),
            "evidence_manifest": str(evidence["evidence_manifest"]),
            "evidence_manifest_sha256": _sha256_lf(evidence["evidence_manifest"]),
        },
        "distribution": {
            "name": "radia-optuna",
            "format": "MATLAB add-on (.mltbx)",
            "version": addon["version"],
            "upstream_version": addon["upstream_optuna"],
            "matlab_file_count": len(matlab_files),
            "expected_matlab_file_count": len(source_matlab_files),
            "tree_matches_source": not any(tree.values()),
            "tree_differences": tree,
            "top_level_class_count": len(classes),
            "top_level_function_count": len(functions),
            "top_level_classes": classes,
            "top_level_functions": functions,
            "radia_runtime_required": declarations.get("radia_runtime_required"),
        },
        "public_api": public_api,
        "oracle": {
            "coverage": str(evidence["api_coverage"]),
            "coverage_sha256": _sha256_lf(evidence["api_coverage"]),
            "fixture": str(oracle_path),
            "recorded_fixture_sha256": recorded_oracle_sha,
            "actual_fixture_sha256": actual_oracle_sha,
            "inventory": str(inventory_path),
            "recorded_inventory_sha256": recorded_inventory_sha,
            "actual_inventory_sha256": actual_inventory_sha,
        },
        "native": {
            "gateway": Path(PIN["addon"]["mex"]).stem,
            "command_count": len(source_commands),
            "declared_command_count": declared_commands,
            "path": addon["mex"]["path"],
            "present": True,
            "runtime_ready": True,
            "size_bytes": addon["mex"]["size_bytes"],
            "sha256": addon["mex"]["sha256"],
            "receipt": addon["receipt"],
            "source_contract": str(gateway_source),
            "source_commands": source_commands,
            "source_sha256": _sha256_lf(gateway_source) if source_commands else None,
        },
        "simulink": {
            "standalone": declarations.get("simulink_standalone"),
            "entry_count": len(simulink_entries),
            "entries": simulink_entries,
            "missing_entries": missing_simulink,
        },
        "test_policy": {
            "available": True,
            "manifest": str(test_manifest_path),
            "entry_count": len(test_entries),
            "classifications": dict(sorted(classifications.items())),
        },
        "stewardship": {
            "notices": [str(path) for path in notice_files],
            "complete": not missing_notices,
            "missing_tokens": missing_notices,
            "independent_unofficial": True,
        },
        "errors": errors,
    }


def _matlab_literal(value: str) -> str:
    return "'" + value.replace("'", "''").replace("\\", "/") + "'"


def _matlab_cellstr(values: tuple[str, ...]) -> str:
    return "{" + ",".join(_matlab_literal(value) for value in values) + "}"


def matlab_optuna_oracle_plan(
    scope: str = "all", addon_root: str = "", source_root: str = "", output_path: str = ""
) -> dict[str, Any]:
    """Build an official-MATLAB-MCP-ready differential test plan.

    The pinned source supplies the MATLAB tests and oracles; the installed
    add-on supplies the runtime (+radia tree and optuna_mex) on the path.
    """
    key = str(scope or "all").strip().lower().replace("-", "_")
    if key not in _ORACLE_SCOPE_FILES:
        raise ValueError(
            f"unknown scope {scope!r}; expected {sorted(_ORACLE_SCOPE_FILES)}"
        )
    health = matlab_optuna_health(addon_root, source_root)
    if not health.get("ok"):
        return {
            "schema": "radia-mcp.matlab-optuna-oracle-plan/v2",
            "ok": False,
            "status": "error",
            "scope": key,
            "errors": health.get("errors", []),
        }

    root = Path(str(health["source"]["package_root"]))
    addon = Path(str(health["addon"]["root"]))
    prefixes = _ORACLE_SCOPE_FILES[key]
    prefix_code = _matlab_cellstr(prefixes)
    root_code = _matlab_literal(str(root))
    optuna_matlab = _matlab_literal(str(addon))
    output = Path(output_path or scratch_root() / f"radia-optuna-{key}-summary.json")
    output_code = _matlab_literal(str(output))
    matlab_code = (
        f"repoRoot=string({root_code}); cd(repoRoot); "
        f"addpath({optuna_matlab}); "
        "suite=testsuite(fullfile(repoRoot,'tests','matlab'),"
        "'IncludeSubfolders',false); names=string({suite.Name}); "
        f"prefixes=string({prefix_code}); selected=false(size(names)); "
        "for prefix=prefixes, selected=selected|startsWith(names,prefix); end; "
        "suite=suite(selected); results=run(suite); "
        "summary=struct('schema','radia.optuna.oracle-test-summary.v1',"
        "'scope'," + _matlab_literal(key) + ","
        "'total',numel(results),'passed',sum([results.Passed]),"
        "'failed',sum([results.Failed]),"
        "'incomplete',sum([results.Incomplete])); "
        "encoded=jsonencode(summary,PrettyPrint=true); disp(encoded); "
        f"fileId=fopen({output_code},'w'); "
        "assert(fileId>=0,'radia:optuna:OracleSummaryOutput',"
        "'Could not open oracle summary output'); "
        "cleanupFile=onCleanup(@()fclose(fileId)); "
        "fprintf(fileId,'%s\\n',encoded); clear cleanupFile; "
        "assert(all([results.Passed]),"
        "'radia:optuna:OraclePlanFailed','Optuna oracle plan failed');"
    )

    fixture_commands: list[str] = []
    if key in {"all", "shared", "samplers", "storage"}:
        fixture_commands.extend(
            [
                "python oracles/generate_optuna_api_inventory.py",
                "python oracles/generate_optuna_oracle.py",
                "python tools/generate_optuna_api_coverage.py",
                "python tools/generate_optuna_test_manifest.py --test-directory tests/matlab --output oracles/optuna_test_manifest.json",
            ]
        )
    if key in {"all", "upstream_mcp"}:
        fixture_commands.append(
            "python oracles/generate_optuna_mcp_oracle.py"
        )

    return {
        "schema": "radia-mcp.matlab-optuna-oracle-plan/v2",
        "ok": True,
        "status": "ready",
        "scope": key,
        "runtime_owner": "MathWorks official MATLAB MCP Server",
        "execute_with": "evaluate_matlab_code",
        "repository_root": str(root),
        "addon_root": str(addon),
        "addon_mex_sha256": health["native"]["sha256"],
        "test_prefixes": list(prefixes),
        "expected_test_count": health["test_policy"]["entry_count"]
        if key == "all"
        else None,
        "matlab_code": matlab_code,
        "output": str(output),
        "fixture_regeneration": {
            "runtime": "pinned direct Python and official optuna-mcp stdio",
            "owner": "radia-optuna source repository; never generated by radia-mcp",
            "working_directory": str(root),
            "commands": fixture_commands,
            "byte_stability_rule": (
                "Run each selected generator twice and require unchanged SHA256."
            ),
        },
        "oracle": health["oracle"],
        "ownership": {
            "shared_study_trial_tools": "optuna/optuna-mcp",
            "seeded_numeric_oracle": f"direct optuna=={UPSTREAM_OPTUNA}",
            "matlab_execution": "MathWorks official MATLAB MCP Server",
            "matlab_difference_contract": "radia-mcp.matlab",
        },
    }


def _python_constant(source: str, name: str) -> float:
    match = re.search(rf"(?m)^{re.escape(name)}\s*=\s*([0-9.]+)$", source)
    if match is None:
        raise RuntimeError(f"benchmark constant {name} is missing")
    return float(match.group(1))


def matlab_optuna_benchmark_plan(
    addon_root: str = "", source_root: str = "", output_directory: str = ""
) -> dict[str, Any]:
    """Build a same-host cold/warm Python-versus-MATLAB benchmark plan."""
    health = matlab_optuna_health(addon_root, source_root)
    if not health.get("ok"):
        return {
            "schema": "radia-mcp.matlab-optuna-benchmark-plan/v2",
            "ok": False,
            "status": "error",
            "errors": health.get("errors", []),
        }
    addon = Path(str(health["addon"]["root"]))
    candidates = [Path(os.environ["RADIA_REPO_ROOT"])] if os.environ.get("RADIA_REPO_ROOT") else []
    candidates.extend(Path(__file__).resolve().parents)
    radia_root = next((path for path in candidates if (path / "src/lib/radia_pybind.cpp").is_file()), None)
    if radia_root is None:
        return {"schema": "radia-mcp.matlab-optuna-benchmark-plan/v2",
                "ok": False, "status": "error", "errors": ["Radia benchmark sources not found"]}
    benchmark_root = radia_root / "validation_test" / "optimization"
    python_script = benchmark_root / "benchmark_optuna50_python.py"
    matlab_script = benchmark_root / "benchmark_matlab_optuna50.m"
    cold_script = benchmark_root / "benchmark_optuna_mex_cold_start.ps1"
    missing = [str(path) for path in (python_script, matlab_script, cold_script) if not path.is_file()]
    if missing:
        return {
            "schema": "radia-mcp.matlab-optuna-benchmark-plan/v2",
            "ok": False,
            "status": "error",
            "errors": ["missing benchmark scripts: " + ", ".join(missing)],
        }

    source = python_script.read_text(encoding="utf-8")
    trials = int(_python_constant(source, "TRIALS"))
    repeats = int(_python_constant(source, "REPEATS"))
    warmups = int(_python_constant(source, "WARMUP_REPEATS"))
    sampler_seeds = [
        int(value)
        for value in re.findall(r"TPESampler\(\s*seed=(\d+)", source)
    ]
    if len(sampler_seeds) != 2:
        raise RuntimeError(
            "benchmark must define exactly the scalar and grouped TPE seeds"
        )
    scalar_seed, group_seed = sampler_seeds
    output = (Path(output_directory).expanduser() if output_directory
              else scratch_root() / "radia-optuna-benchmark")
    python_output = output / "optuna50_python.json"
    matlab_output = output / "optuna50_matlab.json"
    cold_output = output / "optuna_mex_cold.json"
    root_literal = _matlab_literal(str(radia_root))
    optuna_matlab = _matlab_literal(str(addon))
    matlab_output_literal = _matlab_literal(str(matlab_output))
    expected_native_commands = int(health["native"]["command_count"])
    matlab_code = (
        f"repoRoot=string({root_literal}); cd(repoRoot); "
        f"addpath({optuna_matlab}); "
        "addpath(fullfile(repoRoot,'validation_test','optimization')); "
        f"result=benchmark_matlab_optuna50(string({matlab_output_literal})); "
        "nativeStatus=radia.optuna.nativeStatus(); "
        "assert(nativeStatus.mex_available); "
        "assert(result.versions.optuna_mex_command_count=="
        f"{expected_native_commands});"
    )
    return {
        "schema": "radia-mcp.matlab-optuna-benchmark-plan/v2",
        "ok": True,
        "status": "ready",
        "addon_root": str(addon),
        "addon_mex_sha256": health["native"]["sha256"],
        "output_directory": str(output),
        "same_host_required": True,
        "idle_host_required": True,
        "settings": {
            "trials": trials,
            "total_repeats": repeats,
            "warmup_repeats": warmups,
            "reported_repeats": repeats - warmups,
            "scalar_seed": scalar_seed,
            "grouped_conditional_seed": group_seed,
        },
        "cold_start": {
            "scope": "first optuna_mex api.info call; MATLAB startup excluded",
            "powershell_command": (
                f"pwsh -File \"{cold_script}\" -AddonRoot \"{addon}\" "
                f"-ExpectedCommandCount {expected_native_commands} -Repeats 7 -Output \"{cold_output}\""
            ),
            "output": str(cold_output),
        },
        "python_warmed": {
            "runtime": f"direct optuna=={UPSTREAM_OPTUNA}",
            "command": f'python "{python_script}" --output "{python_output}"',
            "output": str(python_output),
        },
        "matlab_warmed": {
            "runtime_owner": "MathWorks official MATLAB MCP Server",
            "execute_with": "evaluate_matlab_code",
            "matlab_code": matlab_code,
            "output": str(matlab_output),
        },
        "acceptance": {
            "checksum_absolute_tolerance": 1e-12,
            "same_settings": True,
            "same_host": True,
            "max_matlab_to_python_warmed_time_ratio": 1.0,
            "workloads": ["scalar", "grouped_conditional", "trials_dataframe"],
            "startup_measured_separately": True,
        },
    }


def _mapping(value: Any, label: str, errors: list[str]) -> Mapping[str, Any]:
    if not isinstance(value, Mapping):
        errors.append(f"{label} must be an object")
        return {}
    return value


def _positive_float(value: Any) -> float | None:
    try:
        result = float(value)
    except (TypeError, ValueError):
        return None
    return result if result > 0 else None


def _integer(value: Any, default: int = -1) -> int:
    try:
        return int(value)
    except (TypeError, ValueError):
        return default


def matlab_optuna_release_gate(
    evidence_json: str | Mapping[str, Any],
    addon_root: str = "",
    source_root: str = "",
    max_warmed_time_ratio: float = 1.0,
    archive_sha256: str = "",
) -> dict[str, Any]:
    """Validate installed add-on identity, MATLAB, resume, and performance evidence.

    The add-on identity record (receipt, MEX hash, identifier) comes from the
    installed add-on itself. ``archive_sha256`` is the optional SHA-256 of the
    released .mltbx; when given it must equal the pinned archive hash.
    """
    if max_warmed_time_ratio <= 0:
        raise ValueError("max_warmed_time_ratio must be positive")
    if isinstance(evidence_json, str):
        evidence = json.loads(evidence_json)
    else:
        evidence = evidence_json
    if not isinstance(evidence, Mapping):
        raise TypeError("evidence_json must encode a JSON object")

    health = matlab_optuna_health(addon_root, source_root)
    errors = list(health.get("errors", []))
    expected_version = health["distribution"]["version"]
    expected_commands = health["native"]["command_count"]
    addon_mex_sha = str(health["native"]["sha256"]).casefold()

    archive = str(archive_sha256 or "").strip().casefold()
    pinned_archive = PIN["addon"]["archive_sha256"]
    if archive and archive != pinned_archive:
        errors.append(
            f"released add-on archive SHA-256 differs from the pin: actual={archive}, "
            f"expected={pinned_archive}"
        )
    addon_identity = {
        "version": expected_version,
        "identifier": health["addon"]["identifier"],
        "source_sha": health["addon"]["source_sha"],
        "mex_sha256": addon_mex_sha,
        "receipt": health["addon"]["receipt"],
        "archive_sha256": archive or None,
        "archive_sha256_pinned": pinned_archive,
        "archive_sha256_verified": bool(archive) and archive == pinned_archive,
    }

    required = {
        "matlab_tests",
        "simulink_e2e",
        "table_resume",
        "performance",
    }
    missing_sections = sorted(required.difference(evidence))
    if missing_sections:
        errors.append("missing evidence sections: " + ", ".join(missing_sections))

    tests = _mapping(evidence.get("matlab_tests"), "matlab_tests", errors)
    if tests:
        if tests.get("schema") != "radia.optuna.oracle-test-summary.v1":
            errors.append("MATLAB test summary has an invalid schema")
        expected_tests = _integer(
            health.get("test_policy", {}).get("entry_count"), default=0
        )
        total = _integer(tests.get("total"))
        if expected_tests and total != expected_tests:
            errors.append(f"MATLAB test count differs from policy: {total} != {expected_tests}")
        if _integer(tests.get("passed")) != total:
            errors.append("not every MATLAB Optuna test passed")
        if _integer(tests.get("failed")) != 0 or _integer(
            tests.get("incomplete")
        ) != 0:
            errors.append("MATLAB Optuna tests contain failed or incomplete results")

    simulink = _mapping(evidence.get("simulink_e2e"), "simulink_e2e", errors)
    if simulink:
        if simulink.get("schema") != "radia-optuna.standalone-simulink-test.v1" or simulink.get("ok") is not True:
            errors.append("standalone installed add-on Simulink E2E did not pass")
        if _integer(simulink.get("complete_trials"), default=0) < 1:
            errors.append("Simulink E2E has no completed trial")
        if _integer(simulink.get("failed_trials"), default=0) < 1:
            errors.append("Simulink E2E did not exercise typed failure telemetry")
        if _integer(simulink.get("simulink_block_trials"), default=0) < 1:
            errors.append("Simulink optimization block produced no persisted trials")

    resume = _mapping(evidence.get("table_resume"), "table_resume", errors)
    if resume:
        if resume.get("schema") != "radia-optuna.table-resume-test.v1" or resume.get("ok") is not True:
            errors.append("table/MAT resume evidence did not pass")
        source_trials = _integer(resume.get("source_trial_count"))
        restored_trials = _integer(resume.get("restored_trial_count"), default=-2)
        if source_trials < 1 or restored_trials != source_trials:
            errors.append("table/MAT resume did not restore every source trial")
        tables = {str(name) for name in resume.get("table_names", [])}
        missing_tables = sorted(_TABLE_NAMES.difference(tables))
        if missing_tables:
            errors.append("table/MAT resume is missing tables: " + ", ".join(missing_tables))

    performance = _mapping(evidence.get("performance"), "performance", errors)
    ratios: dict[str, float] = {}
    if performance:
        python_result = _mapping(performance.get("python"), "performance.python", errors)
        matlab_result = _mapping(performance.get("matlab"), "performance.matlab", errors)
        cold = _mapping(performance.get("mex_cold"), "performance.mex_cold", errors)
        for result, runtime in ((python_result, "python-upstream"), (matlab_result, "matlab")):
            if result and (
                result.get("schema") != "radia.validation.optuna50-performance-runtime.v1"
                or result.get("runtime") != runtime
            ):
                errors.append(f"invalid {runtime} performance evidence")
        if python_result and matlab_result:
            python_host = str(python_result.get("host", "")).casefold()
            matlab_host = str(matlab_result.get("host", "")).casefold()
            if not python_host or python_host != matlab_host:
                errors.append("Python and MATLAB performance evidence used different hosts")
            if python_result.get("settings") != matlab_result.get("settings"):
                errors.append("Python and MATLAB performance settings differ")
            python_versions = _mapping(
                python_result.get("versions"), "performance.python.versions", errors
            )
            matlab_versions = _mapping(
                matlab_result.get("versions"), "performance.matlab.versions", errors
            )
            if python_versions.get("optuna") != health.get("distribution", {}).get(
                "upstream_version"
            ):
                errors.append("Python performance evidence is not pinned to the oracle")
            if matlab_versions.get("optuna_mex_command_count") != expected_commands:
                errors.append("MATLAB performance MEX inventory differs from the source gateway")
            for workload in ("scalar", "grouped_conditional", "trials_dataframe"):
                py_work = _mapping(python_result.get(workload), f"python.{workload}", errors)
                ml_work = _mapping(matlab_result.get(workload), f"matlab.{workload}", errors)
                py_time = _positive_float(py_work.get("median_warmed_seconds"))
                ml_time = _positive_float(ml_work.get("median_warmed_seconds"))
                if py_time is None or ml_time is None:
                    errors.append(f"{workload} has invalid warmed timing")
                    continue
                ratio = ml_time / py_time
                ratios[workload] = ratio
                if ratio > max_warmed_time_ratio:
                    errors.append(
                        f"{workload} MATLAB/Python warmed time ratio {ratio:.6g} "
                        f"exceeds {max_warmed_time_ratio:.6g}"
                    )
                if workload != "trials_dataframe":
                    try:
                        checksum_error = abs(
                            float(py_work.get("checksum")) - float(ml_work.get("checksum"))
                        )
                    except (TypeError, ValueError):
                        errors.append(f"{workload} checksum is missing")
                    else:
                        if checksum_error > 1e-12:
                            errors.append(f"{workload} seeded checksum differs")
                else:
                    if py_work.get("rows") != ml_work.get("rows"):
                        errors.append("trials_dataframe row count differs")
                    if py_work.get("columns") != ml_work.get("columns"):
                        errors.append("trials_dataframe column count differs")
        if cold and (
            cold.get("schema") != "radia.validation.optuna-mex-first-call.v1"
            or _positive_float(cold.get("median_first_call_seconds")) is None
        ):
            errors.append("invalid optuna_mex cold-start evidence")
        if cold:
            cold_host = str(cold.get("host", "")).casefold()
            if python_result and cold_host != str(
                python_result.get("host", "")
            ).casefold():
                errors.append("cold MEX and warmed performance used different hosts")
            cold_sha = str(cold.get("binary_sha256", "")).casefold()
            if not cold_sha or cold_sha != addon_mex_sha:
                errors.append(
                    "cold-start MEX binary differs from the installed add-on: "
                    f"actual={cold_sha or None}, expected={addon_mex_sha}"
                )

    return {
        "schema": "radia-mcp.matlab-optuna-release-gate/v2",
        "ok": not errors,
        "status": "ready" if not errors else "error",
        "distribution_version": expected_version,
        "addon_identity": addon_identity,
        "upstream_version": health.get("distribution", {}).get("upstream_version"),
        "public_api": health.get("public_api"),
        "performance": {
            "max_warmed_time_ratio": max_warmed_time_ratio,
            "observed_matlab_to_python_ratios": ratios,
        },
        "ownership": {
            "execution": "MathWorks official MATLAB MCP Server",
            "shared_optuna_tools": "optuna/optuna-mcp",
            "release_gate": "radia-mcp.matlab",
        },
        "errors": errors,
    }


__all__ = [
    "matlab_optuna_benchmark_plan",
    "matlab_optuna_health",
    "matlab_optuna_oracle_plan",
    "matlab_optuna_release_gate",
]
