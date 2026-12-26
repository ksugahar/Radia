#!/usr/bin/env python3
"""Run one bounded Radia pytest tier from the checked manifest."""

from __future__ import annotations

import argparse
import json
import math
import os
import subprocess
import sys
import time
import xml.etree.ElementTree as ET
from contextlib import nullcontext
from pathlib import Path, PurePosixPath
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parents[1]
MANIFEST = ROOT / "tests" / "test_tier_manifest.json"
TIER_FILES_ENV = "RADIA_PYTEST_TIER_FILES"
CPU_RELEASE_TIERS = ("native-smoke", "solver-numerics", "native-field")


def check_release_skips(report: Path) -> int:
    allowed = json.loads((ROOT / "tests" / "release_allowed_skips.json").read_text(encoding="utf-8"))
    cases = list(ET.parse(report).iter("testcase"))
    if not cases:
        print("Release test report contains no cases", file=sys.stderr)
        return 1
    failed = False
    recovered = set()
    for case in cases:
        name = "::".join(filter(None, (case.get("classname"), case.get("name"))))
        skip = case.find("skipped")
        entry = allowed.get(name)
        if skip is None:
            if case.find("failure") is None and case.find("error") is None:
                if entry is not None:
                    recovered.add(name)
                classname = case.get("classname", "")
                if classname in allowed:
                    recovered.add(classname)
            continue
        if skip.get("type") == "pytest.xfail":
            reason = skip.get("message", "")
        else:
            reason = skip.text or skip.get("message", "")
        if entry is None or entry["reason"] not in reason:
            print(f"Unexpected release skip: {name}: {reason}", file=sys.stderr)
            failed = True
    for name in sorted(recovered):
        print(f"Release test passed; review skip allowance for {name}")
    return int(failed)


def pytest_addoption(parser):
    parser.addoption("--radia-release-inventory", type=Path)
    parser.addoption("--radia-core-phase", choices=("xdist", "serial"))


def pytest_configure(config):
    """Bind the exact manifest paths for one-pass directory collection."""
    paths = os.environ.get(TIER_FILES_ENV)
    if paths is None:
        return
    paths = json.loads(paths)
    config._radia_tier_order = {ROOT / path: index for index, path in enumerate(paths)}
    config._radia_tier_directories = {
        directory for path in config._radia_tier_order for directory in path.parents
    }


def pytest_ignore_collect(collection_path, config):
    if not hasattr(config, "_radia_tier_order"):
        return None
    if collection_path in config._radia_tier_order:
        # Preserve explicit file arguments' precedence over directory ignores.
        return False
    if collection_path not in config._radia_tier_directories:
        return True
    return None


def pytest_collection_modifyitems(config, items):
    """Partition selected tests and preserve manifest file order."""
    phase = config.getoption("--radia-core-phase")
    if phase:
        keep, deselected = [], []
        for item in items:
            marked = item.get_closest_marker("serial_cores") is not None
            (keep if marked == (phase == "serial") else deselected).append(item)
        if deselected:
            items[:] = keep
            config.hook.pytest_deselected(items=deselected)
    if hasattr(config, "_radia_tier_order"):
        items.sort(key=lambda item: config._radia_tier_order[item.path])


def pytest_collection_finish(session):
    output = session.config.getoption("--radia-release-inventory")
    if output is not None:
        output.write_text(json.dumps([item.nodeid for item in session.items]), encoding="utf-8")


# The expensive modules from the release timing sample are distributed by
# estimated cost. Use the sample mean for other modules, breaking ties
# in manifest order.
NUMERICS_COST = dict(zip(
    ("kelvin_mixed_omega", "mixed_omega_source_load", "isochronous_topopt",
     "curve_order_contract", "peec_tet", "ngsbem_eddy_direct"),
    (571, 347, 262, 252, 242, 228),
))


def numerics_partition(paths, part):
    def cost(path):
        return NUMERICS_COST.get(PurePosixPath(path).stem.removeprefix("test_"), 25)

    totals = [0, 0]
    groups = [set(), set()]
    for path in sorted(paths, key=cost, reverse=True):
        index = min(range(2), key=totals.__getitem__)
        totals[index] += cost(path)
        groups[index].add(path)
    return [path for path in paths if path in groups["ab".index(part)]]



def read_tier_data(path):
    """DATA is checked separately from executable sealing; duplicate keys fail."""
    def pairs(items):
        result = {}
        for key, value in items:
            if key in result:
                raise ValueError(f"{path}: duplicate key {key!r}")
            result[key] = value
        return result
    return json.loads(Path(path).read_text(encoding="utf-8"), object_pairs_hook=pairs)


def _safe_path(root, path):
    if (not isinstance(path, str) or not path or "\\" in path or ":" in path
            or "\0" in path or PurePosixPath(path).is_absolute()
            or ".." in PurePosixPath(path).parts or any(c in path for c in "*?[]!")):
        raise ValueError(f"unsafe manifest path: actual={path!r}; expected relative literal path")
    if not (root / path).resolve().is_relative_to(root.resolve()):
        raise ValueError(f"manifest path escapes repository: {path}")


def profile_paths(data, name, stack=()):
    if name in stack:
        raise ValueError(f"cyclic test-tier inheritance: {(*stack, name)}")
    if name not in data["profiles"]:
        raise ValueError(f"unknown test tier or parent {name!r}")
    profile = data["profiles"][name]
    paths = profile_paths(data, profile["extends"], (*stack, name)) if profile.get("extends") else []
    paths += profile["paths"]
    if len(set(paths)) != len(paths):
        raise ValueError(f"test-tier manifest repeats files: {name}")
    return paths


def validate_tier_data(root, data):
    """Validate inert selector DATA using the same resolver as the CLI."""
    if (not isinstance(data, dict) or set(data) != {"schema", "profiles", "impact_rules"}
            or data["schema"] != "radia.test-tier-manifest.v1"):
        raise ValueError("tier DATA: expected schema/profiles/impact_rules contract")
    if not isinstance(data["profiles"], dict) or not data["profiles"] or not isinstance(data["impact_rules"], dict):
        raise ValueError("tier DATA profiles/impact_rules: expected objects")
    for name, profile in data["profiles"].items():
        if (not name or not isinstance(profile, dict) or "paths" not in profile
                or set(profile) - {"paths", "description", "extends", "max_elapsed_seconds"}):
            raise ValueError(f"profile {name!r}: expected paths and supported metadata only")
        if "description" in profile and not isinstance(profile["description"], str):
            raise ValueError(f"profile {name}: description must be text")
        if "extends" in profile and (not isinstance(profile["extends"], str) or not profile["extends"]):
            raise ValueError(f"profile {name}: extends must name a parent")
        budget = profile.get("max_elapsed_seconds")
        if "max_elapsed_seconds" in profile:
            try:
                valid = type(budget) in (int, float) and math.isfinite(budget) and budget > 0
            except OverflowError:
                valid = False
            if not valid:
                raise ValueError(f"profile {name!r}: invalid max_elapsed_seconds budget {budget!r}")
        if not isinstance(profile["paths"], list):
            raise ValueError(f"profile {name}: expected path array")
        for path in profile["paths"]:
            _safe_path(root, path)
            if not (root / path).is_file():
                raise ValueError(f"test-tier manifest names missing file: {path}")
    for name in data["profiles"]:
        profile_paths(data, name)
    for source, paths in data["impact_rules"].items():
        _safe_path(root, source)
        if not isinstance(paths, list) or any(not isinstance(path, str) for path in paths) or len(set(paths)) != len(paths):
            raise ValueError(f"impact rule {source}: expected unique path array")
        for path in paths:
            _safe_path(root, path)
            if not (root / path).is_file():
                raise ValueError(f"impact rule names missing test: {path}")
    return data


def load_profile(name: str) -> tuple[list[str], float | None]:
    data = validate_tier_data(ROOT, read_tier_data(MANIFEST))
    paths = profile_paths(data, name)
    budget = data["profiles"][name].get("max_elapsed_seconds")
    return paths, float(budget) if budget is not None else None


def check_light_selection(paths):
    """A changed/retired manifest cannot admit code outside the sealed union."""
    base, _ = load_profile("fast-contracts")
    permitted = set(select_impact_tests(base, None, profile_name="fast-contracts"))
    if not set(paths) <= permitted:
        raise ValueError(f"selected light tests outside audited alternatives: {sorted(set(paths) - permitted)}")


def merge_junit(reports, output):
    root = ET.parse(reports[0]).getroot()
    suite = root.find("testsuite")
    # Import-time skips are reported during both collections, before pytest
    # can apply the marker filter. Count each skipped module once.
    skip_xpath = "./testcase/skipped[@message='collection skipped']/.."
    collected_skips = {case.attrib["name"] for case in suite.findall(skip_xpath)}
    for report in reports[1:]:
        other = ET.parse(report).getroot().find("testsuite")
        duplicates = [case for case in other.findall(skip_xpath)
                      if case.attrib["name"] in collected_skips]
        for case in duplicates:
            other.remove(case)
        suite.extend(other)
        for key in ("tests", "failures", "errors", "skipped"):
            total = int(suite.attrib[key]) + int(other.attrib[key])
            if key in ("tests", "skipped"):
                total -= len(duplicates)
            suite.set(key, str(total))
        suite.set("time", f"{float(suite.attrib['time']) + float(other.attrib['time']):.3f}")
    ET.ElementTree(root).write(output, encoding="utf-8", xml_declaration=True)


def run_parallel(command, environment, workers, distribution, junitxml):
    # Use the same manifest, exclusions and thread settings for both phases.
    # Only the pool may run unmarked tests, even if the serial phase is empty.
    phases = (
        ("xdist", ["-n", str(workers),
                   "--dist", distribution, "--no-loadscope-reorder"]),
        ("serial", ["-n", "0"]),
    )
    report_dir = TemporaryDirectory(dir=junitxml.parent) if junitxml else nullcontext()
    with report_dir as directory:
        codes = []
        reports = []
        for name, options in phases:
            phase_command = command + [f"--radia-core-phase={name}", *options]
            if directory:
                report = Path(directory) / f"{name}.xml"
                phase_command.append(f"--junitxml={report}")
            print(f"Radia test phase: {name}", flush=True)
            code = subprocess.run(phase_command, cwd=ROOT, env=environment).returncode
            codes.append(code)
            if directory and (report.is_file() or code in (0, 5)):
                reports.append(report)
            if code not in (0, 1, 5):
                break
        if reports:
            merge_junit(reports, junitxml)
    # Pytest returns 5 when a phase selects no tests. The whole tier still
    # fails if both phases were empty.
    return next((code for code in codes if code not in (0, 5)), min(codes))


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--profile", default="fast-contracts")
    parser.add_argument("--junitxml", type=Path)
    parser.add_argument("--check-release-skips", action="store_true")
    parser.add_argument("--verbose", action="store_true")
    parser.add_argument("--collect-only", action="store_true")
    parser.add_argument("--workers", type=int, choices=range(1, 9), default=1,
                        help="Number of pytest workers (1 runs in process)")
    parser.add_argument("--distribution", choices=("loadfile", "loadscope"),
                        default="loadfile", help="Scheduling for parallel tests")
    parser.add_argument("--since", help="Add affected lightweight contracts since this commit; empty means all registered impacts")
    parser.add_argument("--numerical-plan", type=Path, help="Recompute and verify exact-source per-case selection")
    parser.add_argument("--exclude-path", action="append", default=[])
    parser.add_argument("--numerics-part", choices=("a", "b"))
    parser.add_argument("--release-inventory", type=Path)
    args = parser.parse_args(argv)
    if args.check_release_skips and args.junitxml is None:
        parser.error("--check-release-skips requires --junitxml")
    if args.numerics_part and (args.profile != "solver-numerics" or args.numerical_plan
                               or args.since is not None or args.exclude_path):
        parser.error("numerics partition requires the full solver-numerics profile")
    if args.release_inventory and not args.collect_only:
        parser.error("release inventory requires collect-only")

    prune_solver_pr = False
    ignore_paths = []
    try:
        if args.profile == "full-cpu":
            if args.numerical_plan or args.since is not None or args.exclude_path:
                raise ValueError("full-cpu selects the tests directory without impact filters")
            paths, budget = ["tests"], None
            data = validate_tier_data(ROOT, read_tier_data(MANIFEST))
            ignore_paths = sorted(set(profile_paths(data, "gpu") + profile_paths(data, "mcp")))
        elif args.profile == "cpu-release":
            if args.numerical_plan or args.since is not None or args.exclude_path:
                raise ValueError("cpu-release selects all three release tiers")
            data = validate_tier_data(ROOT, read_tier_data(MANIFEST))
            paths = list(dict.fromkeys(
                path for name in CPU_RELEASE_TIERS for path in profile_paths(data, name)
            ))
            budget = None
        else:
            paths, budget = load_profile(args.profile)
        if args.numerical_plan:
            if args.since is not None:
                raise ValueError('numerical plan cannot be mixed with legacy --since selection')
            from ci_numerical_runtime import verified_plan, selected_paths
            plan = verified_plan(ROOT, args.numerical_plan)
            paths = selected_paths(plan, args.profile)
            prune_solver_pr = args.profile == 'solver-numerics' and plan['event'] == 'pull_request'
        if args.since is not None:
            changed = None
            previous_manifest = None
            if args.since:
                diff = subprocess.run(
                    ['git', '-c', f'safe.directory={ROOT}', 'diff', '--name-only', '-z',
                     args.since, 'HEAD', '--'], cwd=ROOT, capture_output=True)
                if diff.returncode == 0:
                    changed = diff.stdout.decode('utf-8').split('\0')
                    if 'tests/test_tier_manifest.json' in changed:
                        previous_manifest = read_previous_manifest(args.since)
            paths = select_impact_tests(paths, changed, previous_manifest=previous_manifest,
                                        profile_name=args.profile)
        if args.exclude_path:
            if args.profile not in {"solver-numerics", "solver-heavy"} or args.numerical_plan or args.since is not None:
                raise ValueError("Path exclusions require an explicit full solver profile")
            unknown = set(args.exclude_path) - set(paths)
            if unknown:
                raise ValueError(f"Unknown excluded test paths: {sorted(unknown)}")
            paths = [path for path in paths if path not in args.exclude_path]
            if not paths:
                raise ValueError("Test exclusions emptied the selected profile")
        if args.profile == "fast-contracts":
            check_light_selection(paths)
    except (OSError, ValueError, json.JSONDecodeError) as exc:
        print(f"test-tier configuration error: {exc}", file=sys.stderr)
        return 2

    if args.numerics_part:
        paths = numerics_partition(paths, args.numerics_part)
    parallel = args.workers > 1 and not args.collect_only
    discover = ((parallel or args.release_inventory) and args.profile in (*CPU_RELEASE_TIERS, "cpu-release")
                and all(PurePosixPath(path).match("test_*.py") for path in paths))
    if discover:
        # On Windows, pytest checks each explicit path against every sibling.
        # Traverse once and collect only the files named by the manifest.
        roots = sorted({PurePosixPath(path).parts[0] for path in paths})
        command = [sys.executable, "-m", "pytest", *roots, "-p", "run_test_tier"]
    else:
        command = [sys.executable, "-m", "pytest", *paths]
        if parallel:
            command.extend(("-p", "run_test_tier"))
    if args.release_inventory:
        if not discover:
            command.extend(("-p", "run_test_tier"))
        command.extend(("--radia-release-inventory", str(args.release_inventory)))
    command.extend(f"--ignore={path}" for path in ignore_paths)
    if args.profile == "repo-contracts":
        command.extend(("-p", "repository_contract_scratch"))
    if args.collect_only:
        command.append("--collect-only")
    if not args.verbose:
        command.append("-q")
    if args.junitxml:
        args.junitxml.parent.mkdir(parents=True, exist_ok=True)
        if not parallel:
            command.append(f"--junitxml={args.junitxml}")
    if not args.collect_only:
        command.extend(("--durations=10", "--durations-min=0.25"))

    print(f"Radia test tier {args.profile}: {len(paths)} files", flush=True)
    started = time.monotonic()
    environment = dict(os.environ)
    environment.pop(TIER_FILES_ENV, None)
    if parallel:
        # The manifest can start expensive files first, even when they have
        # few test cases. Keep xdist's file-level fixture grouping.
        # Set these before pytest imports any numerical libraries. Workers and
        # their subprocesses inherit the limits, including during collection.
        environment.update(OMP_NUM_THREADS="1", MKL_NUM_THREADS="1",
                           OPENBLAS_NUM_THREADS="1", NGS_NUM_THREADS="1",
                           RADIA_TEST_NGSOLVE_THREADS="1")
    if prune_solver_pr:
        command.extend(("-p", "solver_pr_selection"))
    if discover:
        environment[TIER_FILES_ENV] = json.dumps(paths, separators=(",", ":"))
    if parallel or args.release_inventory or prune_solver_pr or args.profile == "repo-contracts":
        environment["PYTHONPATH"] = str(ROOT / "tools") + os.pathsep + environment.get("PYTHONPATH", "")
    if parallel:
        returncode = run_parallel(command, environment, args.workers, args.distribution, args.junitxml)
    else:
        returncode = subprocess.run(command, cwd=ROOT, env=environment).returncode
    elapsed = time.monotonic() - started
    print(f"Radia test tier {args.profile}: elapsed={elapsed:.2f}s", flush=True)
    if returncode == 0 and not args.collect_only and budget is not None:
        if elapsed > budget:
            print(
                f"test-tier budget exceeded: {args.profile} took {elapsed:.2f}s "
                f"(budget {budget:.2f}s); move heavy evidence to validation_test/",
                file=sys.stderr,
            )
            return 1
    if returncode == 0 and args.check_release_skips and not args.collect_only:
        return check_release_skips(args.junitxml)
    return returncode


def read_previous_manifest(ref: str) -> dict | None:
    """Read the exact comparison tree; missing or invalid evidence stays unknown."""
    try:
        result = subprocess.run(
            ['git', '-c', f'safe.directory={ROOT}', 'show',
             f'{ref}:tests/test_tier_manifest.json'],
            cwd=ROOT, capture_output=True, timeout=30, check=False,
        )
        if result.returncode != 0:
            return None
        data = json.loads(result.stdout.decode('utf-8'))
        return data if isinstance(data, dict) else None
    except (OSError, ValueError, subprocess.TimeoutExpired):
        return None


def changed_impact_tests(
    current: dict, previous: dict | None, *, profile_name: str | None = None,
) -> set[str] | None:
    """Select rule/membership deltas; budgets, inheritance and unknowns stay broad."""
    if not isinstance(previous, dict):
        return None
    if profile_name is not None:
        def scoped(data):
            profiles = data.get('profiles')
            if not isinstance(profiles, dict):
                return None
            selected = {}
            name = profile_name
            while name:
                if not isinstance(name, str) or name in selected or not isinstance(profiles.get(name), dict):
                    return None
                selected[name] = profiles[name]
                name = profiles[name].get('extends')
            return {**data, 'profiles': selected}
        current, previous = scoped(current), scoped(previous)
        if current is None or previous is None:
            return None
    excluded = {'impact_rules', 'profiles'}
    if ({key: value for key, value in current.items() if key not in excluded}
            != {key: value for key, value in previous.items() if key not in excluded}):
        return None
    before_profiles, after_profiles = previous.get('profiles'), current.get('profiles')
    if (not isinstance(before_profiles, dict) or not isinstance(after_profiles, dict)
            or before_profiles.keys() != after_profiles.keys()):
        return None
    selected: set[str] = set()
    for name, after_profile in after_profiles.items():
        before_profile = before_profiles[name]
        if not isinstance(before_profile, dict) or not isinstance(after_profile, dict):
            return None
        if ({key: value for key, value in before_profile.items() if key != 'paths'}
                != {key: value for key, value in after_profile.items() if key != 'paths'}):
            return None
        old_paths, new_paths = before_profile.get('paths', []), after_profile.get('paths', [])
        for paths in (old_paths, new_paths):
            if (not isinstance(paths, list) or not all(isinstance(path, str) for path in paths)
                    or len(paths) != len(set(paths))):
                return None
        selected.update(set(old_paths) ^ set(new_paths))
    before = previous.get('impact_rules')
    after = current.get('impact_rules')
    if not isinstance(before, dict) or not isinstance(after, dict):
        return None
    for source in before.keys() | after.keys():
        old_tests = before.get(source, [])
        new_tests = after.get(source, [])
        if old_tests == new_tests:
            continue
        if not isinstance(old_tests, list) or not isinstance(new_tests, list):
            return None
        selected.update(old_tests)
        selected.update(new_tests)
    return selected


def impact_rule_matches(source, tests, path):
    return (source == path or (source.endswith('/') and path.startswith(source))
            or path in tests)


def select_impact_tests(
    paths: list[str], changed: list[str] | None, *, previous_manifest: dict | None = None,
    profile_name: str | None = None, manifest: dict | None = None,
) -> list[str]:
    """Match files exactly and trailing-slash directories recursively; unknown bases fail broad."""
    if manifest is None:
        manifest = json.loads(MANIFEST.read_text(encoding='utf-8'))
    rules = manifest.get('impact_rules', {})
    selected = list(paths)
    manifest_tests = set()
    if changed is not None and 'tests/test_tier_manifest.json' in changed:
        manifest_tests = changed_impact_tests(
            manifest, previous_manifest, profile_name=profile_name)
        if manifest_tests is None:
            changed = None
            manifest_tests = set()
        else:
            selected.extend(sorted(manifest_tests))
    for source, tests in rules.items():
        if changed is None or any(impact_rule_matches(source, tests, path) for path in changed):
            selected.extend(tests)
    selected = list(dict.fromkeys(selected))
    current_references = {test for tests in rules.values() for test in tests}
    current_references.update(test for profile in manifest.get('profiles', {}).values()
                              for test in profile.get('paths', []))
    repository_paths = set(manifest.get("profiles", {}).get("repo-contracts", {}).get("paths", []))
    policy_paths = {"tests/test_ams_ci_contract.py"}
    runnable = []
    numerical_paths = set(manifest.get('profiles', {}).get('solver-numerics', {}).get('paths', []))
    fast_candidates = (set(profile_paths(manifest, "fast-contracts"))
                       if profile_name == "fast-contracts" else set())
    fast_candidates.update(test for tests in rules.values() for test in tests)
    fast_candidates.difference_update(repository_paths | policy_paths | numerical_paths)
    for path in selected:
        if profile_name == "fast-contracts" and path in repository_paths | policy_paths:
            continue  # These exact tests run in the always-on repository lane.
        if not (ROOT / path).is_file():
            if path in manifest_tests and path not in current_references:
                print(f'Retired test removed from manifest and checkout: {path}')
                continue
            raise ValueError(f'impact rule names missing test: {path}')
        if profile_name == 'fast-contracts' and path in numerical_paths:
            if path in paths:
                raise ValueError(f'fast-contracts explicitly contains numerical test: {path}')
            print(f'Numerical contract belongs to solver-numerics: {path}')
            continue
        if (profile_name == "fast-contracts" and path in manifest_tests
                and path not in fast_candidates and path in current_references):
            print(f'Test no longer a current fast alternative; retained in another profile: {path}')
            continue
        runnable.append(path)
    return runnable


if __name__ == "__main__":
    raise SystemExit(main())
