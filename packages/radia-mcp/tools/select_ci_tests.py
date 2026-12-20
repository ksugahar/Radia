"""Select impact-scoped radia-mcp tests and server selftests for CI.

The complete package suite remains available for explicit full audits. Normal
pull-request and main-push CI always runs a compact contract set, then adds
tests that reference the changed package family and selftests only the affected
servers. The emitted JSON is retained as CI evidence.
"""

from __future__ import annotations

import argparse
import ast
from functools import lru_cache
import json
from pathlib import Path
import re
import runpy
import subprocess
import sys
from typing import Iterable


PACKAGE_ROOT = Path(__file__).resolve().parents[1]
REPO_ROOT = PACKAGE_ROOT.parents[1]
TEST_ROOT = PACKAGE_ROOT / "tests"
SOURCE_PREFIX = "packages/radia-mcp/src/radia_mcp/"
TEST_PREFIX = "packages/radia-mcp/tests/"

ALWAYS_TESTS = (
    "tests/test_ci_selection.py",
    "tests/test_root_test_package_boundary.py",
    "tests/test_collection_dependency_gate.py",
    "tests/test_common_mcp_runtime_contract.py",
    "tests/test_mcp_naming_contract.py",
    "tests/test_mcp_sdk_dependency_contract.py",
    "tests/test_guide_health.py::test_meta_catalog_has_at_least_30_servers",
    "tests/test_guide_health.py::test_every_cataloged_server_has_register_status_tool",
    "tests/test_guide_health.py::test_meta_overview_returns_expected_shape",
)


def _test_file(selector: str) -> str:
    return selector.split("::", 1)[0]


def _normalize(path: str) -> str:
    normalized = path.strip().replace("\\", "/")
    while normalized.startswith("./"):
        normalized = normalized[2:]
    return normalized


@lru_cache(maxsize=1)
def _catalog() -> dict[str, dict]:
    # Keep selection independent of editable-install drift while allowing the
    # catalog to import its lightweight sibling capability manifest.
    sys.path.insert(0, str(PACKAGE_ROOT / "src"))
    try:
        namespace = runpy.run_path(
            str(PACKAGE_ROOT / "src" / "radia_mcp" / "guide" / "catalog.py"),
            run_name="radia_mcp.guide.catalog",
        )
    finally:
        sys.path.pop(0)
    return namespace["CATALOG"]


def _launchable(catalog: dict[str, dict]) -> set[str]:
    """Catalog keys that `radia-mcp serve <key>` can start."""
    return {short for short, info in catalog.items() if info.get("entry_point")}


def _family_to_server(catalog: dict[str, dict]) -> dict[str, str]:
    return {
        str(info["subpackage"]).removeprefix("radia_mcp."): short
        for short, info in catalog.items()
        if info.get("entry_point")
    }


def _packs_containing(catalog: dict[str, dict], family: str) -> set[str]:
    return {
        short for short, info in catalog.items()
        if info.get("kind") == "capability-pack" and family in info.get("members", [])
    }


@lru_cache(maxsize=1)
def _test_sources() -> frozenset[str]:
    return frozenset(
        path.relative_to(PACKAGE_ROOT).as_posix()
        for path in TEST_ROOT.rglob("test_*.py")
    )


@lru_cache(maxsize=1)
def _hot_reload_contract_sources() -> frozenset[str]:
    """Locate the shared reload implementation by its public contract.

    This deliberately avoids pinning CI coverage to ``_shared/hot_reload.py``;
    moving the implementation must not silently drop all-server selftests.
    """

    root = PACKAGE_ROOT / "src" / "radia_mcp"
    required = {"register_reload_tool", "reload_and_refresh", "refresh_tools"}
    matches: set[str] = set()
    for path in root.rglob("*.py"):
        try:
            tree = ast.parse(path.read_text(encoding="utf-8"))
        except (OSError, SyntaxError, UnicodeError):
            continue
        functions = {
            node.name
            for node in tree.body
            if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef))
        }
        if required <= functions:
            matches.add(path.relative_to(root).as_posix())
    return frozenset(matches)


@lru_cache(maxsize=None)
def _tests_containing(token: str) -> frozenset[str]:
    matches = set()
    for relative in _test_sources():
        path = PACKAGE_ROOT / relative
        try:
            source = path.read_text(encoding="utf-8")
        except (OSError, UnicodeError):
            continue
        if token in source:
            matches.add(relative)
    return frozenset(matches)


def _related_tests(
    sources: frozenset[str],
    *,
    family: str,
    module_parts: tuple[str, ...],
    changed_symbols: set[str] | None = None,
) -> set[str]:
    package_token = f"radia_mcp.{family}"
    stem = module_parts[-1] if module_parts else ""
    broad_family_change = not module_parts or stem == "__init__"
    if broad_family_change:
        search_token = package_token
        hints = {family, family.replace("_", "-")}
    else:
        search_token = ".".join((package_token, *module_parts))
        hints = {stem, stem.replace("_", "-")}
        if stem == "server":
            family_hint = family.replace("-", "_")
            hints = {f"{family_hint}_mcp", f"{family_hint}_server"}

    if changed_symbols and "*" not in changed_symbols and stem != "server":
        selected: set[str] = set()
        for symbol in changed_symbols:
            selected.update(_tests_containing(symbol))
        return selected

    # Server modules are registration/composition boundaries. Searching every
    # direct server import selects nearly the whole historical physics-gate
    # corpus (radia_ngsolve alone exceeded 100 files). Dedicated MCP contract
    # tests plus the affected server selftest own that boundary; numerical
    # behavior is selected when its implementation module changes.
    selected = set() if stem == "server" else set(_tests_containing(search_token))
    for relative in sources:
        filename = Path(relative).name
        if any(hint and hint in filename for hint in hints):
            selected.add(relative)
    return selected


def _symbols_for_line_ranges(
    text: str, line_ranges: list[tuple[int, int]]
) -> set[str]:
    tree = ast.parse(text)
    symbol_ranges = []
    for node in tree.body:
        if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)):
            start = min(
                [node.lineno, *(item.lineno for item in node.decorator_list)]
            )
            symbol_ranges.append((start, node.end_lineno, node.name))
    symbols: set[str] = set()
    for changed_start, changed_end in line_ranges:
        matches = {
            name
            for symbol_start, symbol_end, name in symbol_ranges
            if symbol_start <= changed_end and changed_start <= symbol_end
        }
        symbols.update(matches or {"*"})
    return symbols


def _changed_symbols_by_file(
    changed_files: Iterable[str], base: str, head: str | None = None
) -> dict[str, set[str]]:
    paths = sorted(
        {
            _normalize(path)
            for path in changed_files
            if _normalize(path).startswith(SOURCE_PREFIX)
            and _normalize(path).endswith(".py")
        }
    )
    if not paths:
        return {}
    completed = subprocess.run(
        [
            "git",
            "-C",
            str(REPO_ROOT),
            "diff",
            "--unified=0",
            "--no-color",
            base,
            *([head] if head else []),
            "--",
            *paths,
        ],
        check=False,
        capture_output=True,
        text=True,
        encoding="utf-8",
        errors="replace",
        timeout=60,
    )
    if completed.returncode != 0:
        return {}

    hunks: dict[str, list[tuple[int, int]]] = {}
    current_path = ""
    hunk_pattern = re.compile(r"^@@ -\d+(?:,\d+)? \+(\d+)(?:,(\d+))? @@")
    for line in completed.stdout.splitlines():
        if line.startswith("+++ "):
            value = line[4:].strip()
            current_path = "" if value == "/dev/null" else value.removeprefix("b/")
            continue
        match = hunk_pattern.match(line)
        if not current_path or match is None:
            continue
        start = int(match.group(1))
        count = int(match.group(2) or "1")
        if count == 0:
            hunks.setdefault(current_path, []).append((0, 0))
        else:
            hunks.setdefault(current_path, []).append((start, start + count - 1))

    result: dict[str, set[str]] = {}
    for path, line_ranges in hunks.items():
        if any(start == 0 for start, _ in line_ranges):
            result[path] = {"*"}
            continue
        current = REPO_ROOT / path
        try:
            if head is None:
                source = current.read_text(encoding="utf-8")
            else:
                source = subprocess.check_output(
                    ["git", "-C", str(REPO_ROOT), "show", f"{head}:{path}"],
                    encoding="utf-8", timeout=60,
                )
            result[path] = _symbols_for_line_ranges(source, line_ranges)
        except (OSError, SyntaxError, UnicodeError, subprocess.SubprocessError):
            result[path] = {"*"}
    return result


def build_plan(
    changed_files: Iterable[str],
    *,
    full: bool = False,
    changed_symbols_by_file: dict[str, set[str]] | None = None,
    include_always: bool = True,
) -> dict:
    """Return the deterministic package-test and server-selftest selection."""

    changed = sorted({_normalize(path) for path in changed_files if path.strip()})
    catalog = _catalog()
    if full:
        return {
            "schema": "radia-mcp.ci-selection.v1",
            "mode": "full",
            "changed_files": changed,
            "package_tests": ["tests"],
            "server_selftests": sorted(_launchable(catalog)),
            "run_mcp_response_tests": True,
            "integration_tests": ["tests/mcp_integration"],
            "repository_tests": _repository_tests(changed, full=True),
        }

    sources = _test_sources()
    selected = {path for path in ALWAYS_TESTS if _test_file(path) in sources} if include_always else set()
    servers: set[str] = set()
    launchable = _launchable(catalog)
    family_servers = _family_to_server(catalog)

    for path in changed:
        if not include_always and path in {
            "packages/radia-mcp/tools/select_ci_tests.py",
            ".github/workflows/radia-mcp-matrix.yml",
        }:
            selected.add("tests/test_ci_selection.py")

        if path == "packages/radia-mcp/tests/conftest.py":
            selected.add("tests/test_ci_collection_scope.py")
            continue

        if path.startswith(TEST_PREFIX) and path.endswith(".py"):
            relative = path.removeprefix("packages/radia-mcp/")
            if relative in sources:
                selected.add(relative)
                selected.add("tests/test_validation_lane_separation.py")
            continue

        if path == "packages/radia-mcp/pyproject.toml":
            selected.update(
                {
                    "tests/test_mcp_sdk_dependency_contract.py",
                    "tests/test_optional_dependency_imports.py",
                    "tests/test_guide_health.py::test_readme_mcp_entrypoints_are_cataloged_or_external",
                }
            )
            continue

        if path.endswith("packages/radia-mcp/tools/policy_lint.py"):
            selected.add("tests/test_policy_lint.py")
            continue

        if path.startswith(SOURCE_PREFIX):
            prefix = SOURCE_PREFIX
        else:
            continue

        relative = path.removeprefix(prefix)
        parts = tuple(part for part in relative.split("/") if part)
        if len(parts) < 2:
            servers.update(launchable)
            continue

        family = parts[0]
        # A composed domain has no server of its own: every pack that
        # contains it must pass its selftest.  The shared pack runtime
        # affects every pack.
        servers.update(_packs_containing(catalog, family))
        if family == "capability_packs":
            servers.update(short for short in launchable
                           if catalog[short].get("kind") == "capability-pack")
        module_parts = parts[1:]
        if module_parts and module_parts[-1].endswith(".py"):
            module_parts = (*module_parts[:-1], module_parts[-1][:-3])

        stem = module_parts[-1] if module_parts else ""
        is_hot_reload_contract = (
            relative in _hot_reload_contract_sources()
            or stem == "hot_reload"
        )
        if family == "common" or is_hot_reload_contract:
            servers.update(launchable)
            if is_hot_reload_contract:
                selected.add("tests/test_hot_reload.py")
        else:
            if family in family_servers:
                servers.add(family_servers[family])

        if family == "common" and stem == "__init__":
            selected.update(
                {
                    "tests/test_coarse_tool_registry.py",
                    "tests/test_optional_dependency_imports.py",
                }
            )
            continue

        selected.update(
            _related_tests(
                sources,
                family=family,
                module_parts=module_parts,
                changed_symbols=(changed_symbols_by_file or {}).get(path),
            )
        )

    integration = _integration_tests(changed, changed_symbols_by_file)
    legacy_package_paths = {
        path.removeprefix("packages/radia-mcp/")
        for path in integration
        if path.startswith(TEST_PREFIX)
    }
    selected.update(legacy_package_paths)
    if "tests/mcp_integration" in integration:
        selected.update(path for path in sources if path.startswith("tests/mcp_integration/"))
    if any(path.startswith(("src/radia/axifem/", TEST_PREFIX + "axifem/")) for path in changed):
        selected.update(path for path in sources if path.startswith("tests/axifem/"))
    native_families = {name for path in changed if (name := _radia_package(path))}
    if native_families:
        selected.update(test for test in sources if any(
            re.search(r"\b" + re.escape(name) + r"\b", (PACKAGE_ROOT / test).read_text(encoding="utf-8"))
            for name in native_families
        ))
    if "src/radia/lamination.py" in changed:
        selected.add("tests/test_lamination_api.py")

    whole_files = {selector for selector in selected if "::" not in selector}
    deduplicated = {
        selector
        for selector in selected
        if "::" not in selector or _test_file(selector) not in whole_files
    }

    return {
        "schema": "radia-mcp.ci-selection.v1",
        "mode": "targeted",
        "changed_files": changed,
        "package_tests": sorted(
            selector for selector in deduplicated if _test_file(selector) in sources
        ),
        "server_selftests": sorted(servers),
        "run_mcp_response_tests": any(
            path.startswith(("tests/mcp_server/", TEST_PREFIX + "mcp_server/")) for path in changed
        ),
        "integration_tests": [path for path in integration if not path.startswith(TEST_PREFIX)],
        "repository_tests": _repository_tests(changed),
    }


INVERSE_CONTRACT = "packages/radia-mcp/tests/mcp_integration/test_inverse_solver_contract.py"


def needs_inverse_contract(path: str) -> bool:
    """Whether a changed path can affect the copyable ``.Inverse(...)`` contract."""
    return (
        path.endswith(".md")
        or (
            path.startswith(("src/", SOURCE_PREFIX, "docs/", "samples/", "examples/"))
            and path.endswith((".py", ".ipynb"))
        )
        or path == "packages/radia-mcp/tests/mcp_integration/inverse_solver_allowlist.json"
    )


def _integration_tests(
    changed: list[str], changed_symbols_by_file: dict[str, set[str]] | None = None,
) -> list[str]:
    """Run repository contracts separately, without package collection filters.

    Evidence and cross-distribution changes run the small complete lane. MCP
    implementation changes select the domain's importing contracts; changes to
    the shared boundary infrastructure exercise the whole lane.
    """
    root = REPO_ROOT / "tests/mcp_integration"
    if not root.is_dir():
        # Explicit repository-relative example changes are enough to plan the
        # inverse contract. Only discovery of a checkout's test files needs
        # the integration directory.
        return [INVERSE_CONTRACT] if any(
            path.startswith(("docs/", "samples/", "examples/"))
            and path.endswith((".py", ".ipynb"))
            and needs_inverse_contract(path)
            for path in changed
        ) else []
    broad = (
        "tests/mcp_integration/", TEST_PREFIX + "mcp_integration/", TEST_PREFIX + "mcp_server/response_fixtures/", "matlab/",
        # Foreign inputs this lane genuinely reads (see the radia-mcp-matrix
        # integration rules in tools/ci_distribution_manifest.json).
        "validation_test/radia_mcp/", "validation_test/vim_coupled/results_",
        "validation_test/maglev/team28_coilbuilder_dynamic_simulink_results.json",
        "validation_test/optimization/benchmark_",
        "tests/matlab/test_optuna",
        "packages/radia-simulink/matlab/+radia/+simulink/makeCircuitFieldStateSpace.m",
        "packages/radia-simulink/matlab/+radia/+simulink/buildCircuitFieldStateSpaceModel.m",
        "packages/radia-simulink/matlab/+radia/+acoustic/",
        "packages/radia-simulink/native/radia_cuda_csr_pcg.cu",
        "src/lib/radia_pybind.cpp", "src/radia/panels/calc_fem_kelvin.py",
         ".github/workflows/radia-mcp-matrix.yml",
        "packages/radia-mcp/tools/select_ci_tests.py",
        "packages/radia-mcp/tools/check_package_test_boundary.py",
        "packages/radia-mcp/src/radia_mcp/radia_ngsolve/force.py",
        "packages/radia-mcp/src/radia_mcp/radia_ngsolve/netgen_vol.py",
        "packages/radia-mcp/src/radia_mcp/radia_ngsolve/scalar_fem3d.py",
    )
    if any(path.startswith(broad) or path in {"AGENTS.md", "CLAUDE.md", "README.md"}
           for path in changed):
        return ["tests/mcp_integration"]
    families = {
        path.removeprefix(SOURCE_PREFIX).split("/", 1)[0]
        for path in changed if path.startswith(SOURCE_PREFIX)
        and not (changed_symbols_by_file or {}).get(path)
    }
    if "common" in families:
        return ["tests/mcp_integration"]
    selected = {
        path.relative_to(REPO_ROOT).as_posix()
        for folder in (root, TEST_ROOT / "mcp_integration")
        for path in folder.glob("test_*.py")
        if any(f"radia_mcp.{family}" in path.read_text(encoding="utf-8")
               for family in families)
    }
    if any(needs_inverse_contract(path) for path in changed):
        selected.add(INVERSE_CONTRACT)
    if any(path.endswith(".msh") for path in changed):
        selected.add("packages/radia-mcp/tests/mcp_integration/test_repo_msh_assets.py")
    return sorted(selected)


TIER_MANIFEST = "tests/test_tier_manifest.json"
REPOSITORY_TEST_TRIGGERS = {
    TIER_MANIFEST,
    "tests/conftest.py",
    "tools/ci_precheck.py",
    "packages/radia-mcp/tools/select_ci_tests.py",
}


def _mcp_profile_repository_tests() -> list[str]:
    """Tier-manifest ``mcp`` tests that live outside the MCP test folders.

    The manifest is the single list: these files need radia-mcp, so the
    standalone CPU wheel lanes never run them and this lane must. The push
    checks run them on the host's installed radia wheel (rebuilt from main
    every 30 min), so a push that changes src/radia tests them against the
    radia of main before that push, not against the pushed source.
    """
    manifest = REPO_ROOT / TIER_MANIFEST
    if not manifest.is_file():
        return []
    paths = json.loads(manifest.read_text(encoding="utf-8"))["profiles"]["mcp"]["paths"]
    return sorted(
        path for path in paths
        if not path.startswith(("tests/mcp_server/", "tests/mcp_integration/"))
    )


def _radia_package(path: str) -> str | None:
    """``src/radia/axifem/x.py`` -> ``radia.axifem``; ``src/radia/maglev.py`` -> ``radia.maglev``."""
    if not (path.startswith("src/radia/") and path.endswith(".py")):
        return None
    head = path.removeprefix("src/radia/").split("/", 1)[0].removesuffix(".py")
    return None if head == "__init__" else f"radia.{head}"


def _repository_tests(changed: list[str], *, full: bool = False) -> list[str]:
    """Select the mcp-profile tests kept in the repository ``tests/`` tree.

    A test runs when it changed, when it imports a changed radia_mcp family or
    radia subpackage, or when the shared selection inputs changed.
    """
    tests = _mcp_profile_repository_tests()
    if full or any(path in REPOSITORY_TEST_TRIGGERS or path.startswith(".github/workflows/radia-mcp")
                   for path in changed):
        return tests
    families = {
        path.removeprefix(SOURCE_PREFIX).split("/", 1)[0]
        for path in changed if path.startswith(SOURCE_PREFIX)
    }
    if "common" in families:
        return tests
    markers = {f"radia_mcp.{family}" for family in families}
    markers |= {name for path in changed if (name := _radia_package(path))}
    numerical_inputs_changed = any(
        path.startswith((SOURCE_PREFIX, "src/radia/", "validation_test/radia_mcp/"))
        for path in changed
    )
    selected = set()
    for test in tests:
        if numerical_inputs_changed and test.startswith("validation_test/radia_mcp/"):
            selected.add(test)
            continue
        directory_conftest = str(Path(test).parent.as_posix()) + "/conftest.py"
        if test in changed or directory_conftest in changed:
            selected.add(test)
            continue
        source = REPO_ROOT / test
        if not source.is_file():
            # The manifest names it; a missing file must fail in pytest, not vanish here.
            selected.add(test)
            continue
        text = source.read_text(encoding="utf-8")
        if any(re.search(r"\b" + re.escape(marker) + r"\b", text) for marker in markers):
            selected.add(test)
    return sorted(selected)


def _git_changed_files(base: str, head: str) -> list[str]:
    completed = subprocess.run(
        ["git", "-C", str(REPO_ROOT), "diff", "--name-only", base, head],
        check=True,
        capture_output=True,
        text=True,
        timeout=60,
    )
    return completed.stdout.splitlines()


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--changed-files-json")
    parser.add_argument("--base")
    parser.add_argument("--head", default="HEAD")
    parser.add_argument("--full", action="store_true")
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()

    if args.changed_files_json is not None:
        encoded_files = (
            sys.stdin.read()
            if args.changed_files_json == "-"
            else args.changed_files_json
        )
        changed_files = json.loads(encoded_files)
        if not isinstance(changed_files, list) or not all(
            isinstance(path, str) for path in changed_files
        ):
            parser.error("--changed-files-json must encode a list of strings")
    elif args.base:
        changed_files = _git_changed_files(args.base, args.head)
    elif args.full:
        changed_files = []
    else:
        parser.error("provide --changed-files-json, --base, or --full")

    changed_symbols = (
        _changed_symbols_by_file(changed_files, args.base)
        if args.base and not args.full
        else None
    )
    plan = build_plan(
        changed_files,
        full=args.full,
        changed_symbols_by_file=changed_symbols,
    )
    text = json.dumps(plan, ensure_ascii=False, indent=2, sort_keys=True) + "\n"
    if args.output:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(text, encoding="utf-8")
    else:
        print(text, end="")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
