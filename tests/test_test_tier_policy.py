"""Guard the physical split and bounded execution of Radia test evidence."""

from __future__ import annotations

import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]


def test_retired_examples_tier_is_not_restored():
    assert not (ROOT / "examples").exists()
    assert '"examples/*"' not in (ROOT / "pyproject.toml").read_text(
        encoding="utf-8"
    )
    ignore_lines = {
        line.strip()
        for line in (ROOT / ".gitignore").read_text(encoding="utf-8").splitlines()
        if line.strip() and not line.lstrip().startswith("#")
    }
    assert not any(line.lstrip("!").startswith("examples/") for line in ignore_lines)


def test_pytest_has_one_repository_configuration_source():
    assert not (ROOT / "pytest.ini").exists()
    assert "[tool.pytest.ini_options]" in (ROOT / "pyproject.toml").read_text(
        encoding="utf-8"
    )


def test_performance_scripts_live_in_the_validation_benchmark_lane():
    assert not list((ROOT / "tests").glob("benchmark_*.py"))
    assert not list((ROOT / "tests").glob("test_*performance*.py"))
    assert (
        ROOT / "validation_test" / "benchmarks" / "benchmark_field_parallel.py"
    ).is_file()


def test_fast_ci_profiles_have_explicit_paths_and_runtime_budgets():
    manifest = json.loads(
        (ROOT / "tests" / "test_tier_manifest.json").read_text(encoding="utf-8")
    )
    profiles = manifest["profiles"]
    assert profiles["fast-contracts"]["max_elapsed_seconds"] <= 120
    assert profiles["native-smoke"]["max_elapsed_seconds"] <= 120

    for name, profile in profiles.items():
        assert profile["paths"], name
        for path in profile["paths"]:
            assert (ROOT / path).is_file(), (name, path)

    fast = (ROOT / ".github" / "workflows" / "radia.yml").read_text(
        encoding="utf-8"
    )
    native = (ROOT / ".github" / "workflows" / "build-test.yml").read_text(
        encoding="utf-8"
    )
    assert "tools/run_test_tier.py" in fast
    assert "tools/run_test_tier.py --profile native-smoke" in native


def test_every_module_has_one_execution_tier():
    """Guards: new files cannot silently miss their distribution's suite.
    Assumes: Radia AMS also selects a focused subset of the smoke tests.
    """
    import re

    profiles = json.loads((ROOT / "tests/test_tier_manifest.json").read_text(
        encoding="utf-8"))["profiles"]
    workflows = ROOT / ".github/workflows"
    windows = (workflows / "build-test.yml").read_text(encoding="utf-8")
    linux = (ROOT / "tools/ci_linux_cpu_wheel.py").read_text(encoding="utf-8")
    policy = (workflows / "policy-lint.yml").read_text(encoding="utf-8")
    ams = (workflows / "ams.yml").read_text(encoding="utf-8")
    assert "--profile repo-contracts" in policy
    assert "tests/policy/ tests/test_ams_ci_contract.py" in policy
    assert "--profile native-build-contracts" in ams
    assert profiles["native-smoke"]["extends"] == "fast-contracts"
    for name in ("native-smoke", "solver-numerics", "native-field"):
        assert f"tools/run_test_tier.py --profile {name}" in windows, name
        assert f'"tools/run_test_tier.py", "--profile", "{name}"' in linux, name
    assert "tools/validation_source_gate.py --force" in windows
    assert '"tools/validation_source_gate.py", "--force"' in linux
    assert not re.findall(r"--exclude-path (tests/\S+)", windows)

    wheel = {"fast-contracts", "native-smoke", "solver-numerics", "native-field", "solver-heavy"}
    other = {"repo-contracts", "native-build-contracts", "policy", "gpu", "mcp"}
    assert set(profiles) == wheel | other | {"ams"}
    distribution = json.loads((ROOT / "tools/ci_distribution_manifest.json").read_text(
        encoding="utf-8"))
    owners = distribution["root_content_diff"]["attribution"]["tests/test_tier_manifest.json"]
    assert set(owners) == set(profiles)
    for name in profiles:
        owner = {"mcp": "radia-mcp", "policy": "repo", "repo-contracts": "repo"}.get(name, "radia")
        assert owners[name] == [owner], (name, owners[name])
    gate = (ROOT / "tools/validation_source_gate.py").read_text(encoding="utf-8")
    assert re.search(r"""^PROFILE\s*=\s*['"]solver-heavy['"]""", gate, re.MULTILINE)
    assert set(profiles["ams"]["paths"]) <= set(profiles["native-smoke"]["paths"])
    assignments = {}
    for name in wheel | other:
        for path in profiles[name]["paths"]:
            assignments.setdefault(path, []).append(name)
    for module in (ROOT / "tests").rglob("test_*.py"):
        if "fixtures" in module.relative_to(ROOT).parts:
            continue
        path = module.relative_to(ROOT).as_posix()
        tiers = assignments.get(path, [])
        assert len(tiers) == 1, (path, tiers)
        if tiers == ["policy"]:
            assert path.startswith("tests/policy/") or path == "tests/test_ams_ci_contract.py", path
        source = module.read_text(encoding="utf-8")
        if re.search(r"^(?:from|import) radia_mcp\b", source, re.MULTILINE):
            assert tiers == ["mcp"], (path, tiers)
        if re.search(r"RADIA_(?:HDIV_NATIVE_TEST_DIR|FEM_NATIVE_TEST_DIR|PEEC_FIN_GPU_TEST)", source):
            assert tiers == ["gpu"], (path, tiers)


def test_cpu_release_lane_references_resolve(monkeypatch):
    import ast
    import re

    monkeypatch.syspath_prepend(str(ROOT / "tools"))
    import ci_linux_cpu_wheel
    from run_test_tier import load_profile

    windows = (ROOT / ".github/workflows/build-test.yml").read_text(encoding="utf-8")
    # Join PowerShell continuation lines before inspecting the arguments.
    calls = re.findall(r"python tools/run_test_tier.py ([^\n]+)", windows.replace("`\n", ""))
    for call in calls:
        profile = re.search(r"--profile ([-\w]+)", call).group(1)
        assert set(re.findall(r"--exclude-path (\S+)", call)) <= set(load_profile(profile)[0])
    linux = ast.parse(Path(ci_linux_cpu_wheel.__file__).read_text(encoding="utf-8"))
    for call in ast.walk(linux):
        if not isinstance(call, ast.Call):
            continue
        args = [arg.value if isinstance(arg, ast.Constant) else None for arg in call.args]
        if args[:1] != ["tools/run_test_tier.py"]:
            continue
        profile = args[args.index("--profile") + 1]
        assert not any(isinstance(arg, ast.Starred) for arg in call.args)
        assert {args[i + 1] for i, arg in enumerate(args) if arg == "--exclude-path"} <= set(load_profile(profile)[0])
