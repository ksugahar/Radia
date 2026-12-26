"""Exercise the checked test-tier selector without running native solvers."""

from __future__ import annotations

import copy
import importlib.util
import json
import subprocess
import xml.etree.ElementTree as ET
from pathlib import Path
from types import SimpleNamespace

import pytest

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / "tools" / "run_test_tier.py"


def test_release_skip_gate_reports_recovered_and_rejects_unlisted(tmp_path, capsys):
    spec = importlib.util.spec_from_file_location("run_test_tier", SOURCE)
    runner = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(runner)
    report = tmp_path / "report.xml"
    suite = ET.Element("testsuite")
    skipped = ET.SubElement(suite, "testcase", classname="", name="tests.test_xsuite_bridge")
    skip = ET.SubElement(skipped, "skipped", message="collection skipped")
    skip.text = "could not import 'xtrack': No module named 'xtrack'"
    ET.SubElement(suite, "testcase", classname="tests.test_urn_y_admittance", name="test_example")
    ET.ElementTree(suite).write(report)
    assert runner.check_release_skips(report) == 0
    assert "review skip allowance for tests.test_urn_y_admittance" in capsys.readouterr().out

    skip.text = "could not import 'radia.peec_matrices'"
    ET.ElementTree(suite).write(report)
    assert runner.check_release_skips(report) == 1
    assert "Unexpected release skip: tests.test_xsuite_bridge" in capsys.readouterr().err


def test_solver_pr_deferrals_only_remove_exact_nodeids():
    spec = importlib.util.spec_from_file_location(
        "solver_pr_selection", ROOT / "tools/solver_pr_selection.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    manifest = json.loads((ROOT / "tests/solver_numerics_pr_deferrals.json").read_text(
        encoding="utf-8"))
    nodeid = manifest["deferred_nodeids"][0]
    removed = SimpleNamespace(nodeid=nodeid)
    survivor = SimpleNamespace(nodeid=nodeid + "_other")
    calls = []
    config = SimpleNamespace(hook=SimpleNamespace(pytest_deselected=lambda *, items: calls.extend(items)))
    items = [removed, survivor]
    module.pytest_collection_modifyitems(config, items)
    assert items == [survivor]
    assert calls == [removed]


def runner_module():
    spec = importlib.util.spec_from_file_location("run_test_tier", SOURCE)
    assert spec and spec.loader
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_native_smoke_extends_fast_contracts_without_duplicates():
    runner = runner_module()
    fast_paths, fast_budget = runner.load_profile("fast-contracts")
    native_paths, native_budget = runner.load_profile("native-smoke")

    assert set(fast_paths) <= set(native_paths)
    assert len(native_paths) == len(set(native_paths))
    assert fast_budget == 120
    assert native_budget == 120


def test_unknown_test_tier_fails_before_pytest_is_started():
    runner = runner_module()
    with pytest.raises(ValueError, match="unknown test tier"):
        runner.load_profile("does-not-exist")


@pytest.mark.parametrize("options, parallel", [
    ([], False),
    (["--workers", "4"], True),
    (["--workers", "4", "--collect-only"], False),
])
def test_worker_option_preserves_serial_and_collection_modes(monkeypatch, options, parallel):
    """Guards: parallel scheduling and worker environment through the tier CLI."""
    runner = runner_module()
    monkeypatch.setenv("OMP_NUM_THREADS", "8")
    invocations = []

    def run(command, **kwargs):
        invocations.append((command, kwargs["env"]))
        return SimpleNamespace(returncode=0)

    monkeypatch.setattr(runner.subprocess, "run", run)
    assert runner.main(["--profile", "native-field", *options]) == 0
    command, env = invocations[0]
    if parallel:
        assert len(invocations) == 2
        serial, serial_env = invocations[1]
        assert "--radia-core-phase=xdist" in command
        assert "--radia-core-phase=serial" in serial
        assert serial[serial.index("-n") + 1] == "0"
        assert serial_env == env
        assert command[command.index("-n"):][:5] == [
            "-n", "4", "--dist", "loadfile", "--no-loadscope-reorder"]
        assert command[3:6] == ["tests", "-p", "run_test_tier"]
        assert json.loads(env[runner.TIER_FILES_ENV]) == runner.load_profile("native-field")[0]
        for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
                     "NGS_NUM_THREADS", "RADIA_TEST_NGSOLVE_THREADS"):
            assert env[name] == "1", (name, env[name])
    else:
        assert len(invocations) == 1
        assert "-n" not in command
        assert not any(arg.startswith("--radia-core-phase=") for arg in command)
        assert env["OMP_NUM_THREADS"] == "8"


def test_tier_discovery_only_collects_manifest_files_in_declared_order(monkeypatch):
    """Guards: directory discovery preserves exact tier membership and ordering."""
    runner = runner_module()
    selected = ["tests/second.py", "tests/first.py"]
    monkeypatch.setenv(runner.TIER_FILES_ENV, json.dumps(selected))
    config = SimpleNamespace(getoption=lambda name: None)
    runner.pytest_configure(config)

    tests = ROOT / "tests"
    assert runner.pytest_ignore_collect(tests, config) is None
    assert runner.pytest_ignore_collect(tests / "first.py", config) is False
    assert runner.pytest_ignore_collect(tests / "unselected.py", config) is True
    items = [SimpleNamespace(path=ROOT / name) for name in reversed(selected)]
    runner.pytest_collection_modifyitems(config, items)
    assert [item.path for item in items] == [ROOT / name for name in selected]

    ordinary, marked = items
    ordinary.get_closest_marker = lambda name: None
    marked.get_closest_marker = {"serial_cores": object()}.get
    for phase, keep, remove in (("xdist", ordinary, marked), ("serial", marked, ordinary)):
        config.getoption = lambda name: phase
        deselected = []
        config.hook = SimpleNamespace(pytest_deselected=lambda *, items: deselected.extend(items))
        items = [ordinary, marked]
        runner.pytest_collection_modifyitems(config, items)
        assert items == [keep] and deselected == [remove]


def test_full_cpu_profile_uses_pytest_discovery_and_manifest_exclusions(monkeypatch):
    """Guards: full-suite discovery excludes the GPU and MCP profiles."""
    runner = runner_module()
    commands = []

    def run(command, **kwargs):
        commands.append(command)
        return SimpleNamespace(returncode=0)

    monkeypatch.setattr(runner.subprocess, "run", run)
    assert runner.main(["--profile", "full-cpu", "--collect-only"]) == 0
    command, = commands
    assert command[3] == "tests"
    expected = set(runner.load_profile("gpu")[0] + runner.load_profile("mcp")[0])
    actual = {arg.removeprefix("--ignore=") for arg in command if arg.startswith("--ignore=")}
    assert actual == expected, (actual - expected, expected - actual)


def test_cpu_release_profile_preserves_hosted_tier_membership(monkeypatch, tmp_path):
    """Guards: combined CPU selection, serial isolation and a single JUnit suite."""
    runner = runner_module()
    invocations = []

    def run(command, **kwargs):
        invocations.append((command, kwargs["env"]))
        report = next(arg for arg in command if arg.startswith("--junitxml="))
        pool = "--radia-core-phase=xdist" in command
        root = ET.Element("testsuites")
        suite = ET.SubElement(root, "testsuite", tests="2", failures=str(int(pool)),
                              errors="0", skipped="1", time="0.125")
        collection = ET.SubElement(suite, "testcase", classname="", name="tests.optional")
        ET.SubElement(collection, "skipped", message="collection skipped")
        case = ET.SubElement(suite, "testcase", name="pool" if pool else "serial")
        if pool:
            ET.SubElement(case, "failure")
        ET.ElementTree(root).write(report.split("=", 1)[1])
        return SimpleNamespace(returncode=int(pool))

    monkeypatch.setattr(runner.subprocess, "run", run)
    report = tmp_path / "combined.xml"
    assert runner.main(["--profile", "cpu-release", "--workers", "4",
                        "--junitxml", str(report)]) == 1
    assert len(invocations) == 2
    expected = {path for name in ("native-smoke", "solver-numerics", "native-field")
                for path in runner.load_profile(name)[0]}
    for command, env in invocations:
        assert set(json.loads(env[runner.TIER_FILES_ENV])) == expected
        assert not any(arg.startswith("--deselect=") for arg in command)
    suite = ET.parse(report).getroot().find("testsuite")
    assert suite.attrib["tests"] == "3"
    assert suite.attrib["failures"] == "1"
    assert suite.attrib["skipped"] == "1"
    assert [case.attrib["name"] for case in suite] == ["tests.optional", "pool", "serial"]


def test_changed_release_tool_selects_its_regressions():
    runner = runner_module()
    paths, _ = runner.load_profile('fast-contracts')
    selected = runner.select_impact_tests(paths, ['tools/release_quad.py'])
    assert 'tests/test_release_quad_state.py' in selected
    assert 'tests/test_release_quad_deploy.py' in selected
    assert len(selected) == len(set(selected))


def test_changed_ih_fin_checker_selects_its_verdict_contract():
    runner = runner_module()
    paths, _ = runner.load_profile('fast-contracts')
    checker = 'validation_test/induction_heating/fin_return_principle.py'
    selected = runner.select_impact_tests(paths, [checker], profile_name='fast-contracts')
    assert 'tests/test_ih_fin_physical_verdict.py' in selected, selected
    sibling = runner.select_impact_tests(paths, ['validation_test/induction_heating/volume_fin_validation.py'],
                                         profile_name='fast-contracts')
    assert 'tests/test_ih_fin_physical_verdict.py' not in sibling, sibling


def test_changed_test_selects_itself_but_not_unrelated_regressions():
    runner = runner_module()
    selected = runner.select_impact_tests([], ['tests/test_flux_seeding.py'])
    assert selected == ['tests/test_flux_seeding.py']
    assert runner.select_impact_tests([], ['docs/intro.md']) == []


def test_unknown_base_selects_all_registered_impacts():
    runner = runner_module()
    selected = runner.select_impact_tests([], None)
    assert 'tests/test_release_quad_state.py' in selected
    assert 'tests/test_pre_push_check.py' in selected


@pytest.mark.parametrize('changed', [None, ['src/radia/vim/_nonlinear.py'],
                                    ['src/radia/vim/_solve.py']])
def test_ngsolve_material_contract_stays_in_required_numerical_lane(changed):
    runner = runner_module()
    fast, _ = runner.load_profile('fast-contracts')
    numerical, _ = runner.load_profile('solver-numerics')
    path = 'tests/test_hdiv_energy_material_consistency.py'
    selected = runner.select_impact_tests(fast, changed, profile_name='fast-contracts')
    assert path not in selected
    assert path in numerical
    assert set(fast) <= set(selected)
    with pytest.raises(ValueError, match='explicitly contains numerical test'):
        runner.select_impact_tests([path], changed, profile_name='fast-contracts')


def test_manifest_change_without_comparison_checks_all_registered_impacts():
    runner = runner_module()
    assert runner.select_impact_tests([], ['tests/test_tier_manifest.json']) == runner.select_impact_tests([], None)


def test_additive_manifest_selects_new_rules_and_ordinary_impacts(monkeypatch, tmp_path):
    runner = runner_module()
    previous = json.loads(runner.MANIFEST.read_text(encoding='utf-8'))
    current = copy.deepcopy(previous)
    # Source need not change: adding a mapping must exercise its tests anyway.
    current['impact_rules']['src/new_gate.py'] = ['tests/test_ih_energy_audit_contract.py']
    manifest = tmp_path / 'manifest.json'
    manifest.write_text(json.dumps(current), encoding='utf-8')
    monkeypatch.setattr(runner, 'MANIFEST', manifest)
    selected = runner.select_impact_tests(
        ['tests/test_test_tier_policy.py'],
        ['tests/test_tier_manifest.json', 'tools/pre_push_check.py'],
        previous_manifest=previous,
    )
    assert set(selected) == {
        'tests/test_test_tier_policy.py', 'tests/test_ih_energy_audit_contract.py',
        'tests/test_pre_push_check.py',
    }


@pytest.mark.parametrize('change', ['remove_rule', 'replace_tests', 'append_test'])
def test_changed_manifest_rule_selects_only_old_and_new_tests(change, monkeypatch, tmp_path):
    runner = runner_module()
    current = json.loads(runner.MANIFEST.read_text(encoding='utf-8'))
    previous = copy.deepcopy(current)
    source = next(iter(current['impact_rules']))
    old_tests = list(previous['impact_rules'][source])
    if change == 'remove_rule':
        del current['impact_rules'][source]
        expected = set(old_tests)
    elif change == 'replace_tests':
        current['impact_rules'][source] = ['tests/test_ih_energy_audit_contract.py']
        expected = {*old_tests, 'tests/test_ih_energy_audit_contract.py'}
    else:
        current['impact_rules'][source].append('tests/test_ih_energy_audit_contract.py')
        expected = {*old_tests, 'tests/test_ih_energy_audit_contract.py'}
    manifest = tmp_path / 'manifest.json'
    manifest.write_text(json.dumps(current), encoding='utf-8')
    monkeypatch.setattr(runner, 'MANIFEST', manifest)
    assert set(runner.select_impact_tests(
        [], ['tests/test_tier_manifest.json'], previous_manifest=previous,
    )) == expected


@pytest.mark.parametrize('change', ['profile', 'schema', 'missing_rules', 'inheritance',
                                  'description', 'new_profile_key', 'profile_added',
                                  'invalid_paths', 'duplicate_paths'])
def test_structural_manifest_change_stays_broad(change, monkeypatch, tmp_path):
    runner = runner_module()
    current = json.loads(runner.MANIFEST.read_text(encoding='utf-8'))
    previous = copy.deepcopy(current)
    if change == 'profile':
        previous['profiles']['fast-contracts']['max_elapsed_seconds'] -= 1
    elif change == 'schema':
        previous['schema'] = 'other-schema'
    elif change == 'missing_rules':
        del previous['impact_rules']
    elif change == 'inheritance':
        previous['profiles']['native-smoke']['extends'] = 'other-profile'
    elif change == 'description':
        previous['profiles']['fast-contracts']['description'] = 'other-description'
    elif change == 'new_profile_key':
        previous['profiles']['native-smoke']['unknown_policy'] = True
    elif change == 'profile_added':
        previous['profiles']['another-profile'] = {'paths': []}
    elif change == 'invalid_paths':
        previous['profiles']['fast-contracts']['paths'] = 'not-a-list'
    else:
        previous['profiles']['fast-contracts']['paths'] *= 2
    manifest = tmp_path / 'manifest.json'
    manifest.write_text(json.dumps(current), encoding='utf-8')
    monkeypatch.setattr(runner, 'MANIFEST', manifest)
    assert runner.select_impact_tests(
        [], ['tests/test_tier_manifest.json'], previous_manifest=previous,
    ) == runner.select_impact_tests([], None)


@pytest.mark.parametrize('change', ['add', 'remove', 'replace', 'reorder'])
def test_profile_membership_only_selects_changed_tests(change, monkeypatch, tmp_path):
    runner = runner_module()
    current = json.loads(runner.MANIFEST.read_text(encoding='utf-8'))
    previous = copy.deepcopy(current)
    paths = current['profiles']['fast-contracts']['paths']
    before = set(paths)
    if change == 'add':
        paths.append('tests/test_version_consistency.py')
    elif change == 'remove':
        paths.remove('tests/test_ih_energy_audit_contract.py')
    elif change == 'replace':
        paths.remove('tests/test_ih_energy_audit_contract.py')
        paths.append('tests/test_version_consistency.py')
    else:
        paths.reverse()
    manifest = tmp_path / 'manifest.json'
    manifest.write_text(json.dumps(current), encoding='utf-8')
    monkeypatch.setattr(runner, 'MANIFEST', manifest)
    selected = runner.select_impact_tests([], ['tests/test_tier_manifest.json'], previous_manifest=previous)
    assert set(selected) == before ^ set(paths)


@pytest.mark.parametrize('renamed', [False, True])
def test_removed_test_is_not_passed_to_pytest(renamed, monkeypatch, tmp_path):
    runner = runner_module()
    previous = {'schema': 'v1', 'impact_rules': {}, 'profiles': {'fast': {'paths': ['old.py']}}}
    current = copy.deepcopy(previous)
    current['profiles']['fast']['paths'] = ['new.py'] if renamed else []
    if renamed:
        (tmp_path / 'new.py').write_text('')
    manifest = tmp_path / 'manifest.json'
    manifest.write_text(json.dumps(current), encoding='utf-8')
    monkeypatch.setattr(runner, 'MANIFEST', manifest)
    monkeypatch.setattr(runner, 'ROOT', tmp_path)
    selected = runner.select_impact_tests([], ['tests/test_tier_manifest.json'], previous_manifest=previous)
    assert selected == (['new.py'] if renamed else [])


def test_missing_test_still_referenced_by_current_manifest_fails(monkeypatch, tmp_path):
    runner = runner_module()
    previous = {'schema': 'v1', 'impact_rules': {}, 'profiles': {'fast': {'paths': ['old.py']}}}
    current = copy.deepcopy(previous)
    current['profiles']['fast']['paths'] = []
    current['impact_rules']['source.py'] = ['old.py']
    manifest = tmp_path / 'manifest.json'
    manifest.write_text(json.dumps(current), encoding='utf-8')
    monkeypatch.setattr(runner, 'MANIFEST', manifest)
    monkeypatch.setattr(runner, 'ROOT', tmp_path)
    with pytest.raises(ValueError, match='missing test: old.py'):
        runner.select_impact_tests([], ['tests/test_tier_manifest.json'], previous_manifest=previous)


def test_new_missing_profile_member_fails_before_pytest(monkeypatch, tmp_path):
    runner = runner_module()
    previous = {'schema': 'v1', 'impact_rules': {}, 'profiles': {'fast': {'paths': []}}}
    current = copy.deepcopy(previous)
    current['profiles']['fast']['paths'] = ['typo.py']
    manifest = tmp_path / 'manifest.json'
    manifest.write_text(json.dumps(current), encoding='utf-8')
    monkeypatch.setattr(runner, 'MANIFEST', manifest)
    monkeypatch.setattr(runner, 'ROOT', tmp_path)
    with pytest.raises(ValueError, match='missing test: typo.py'):
        runner.select_impact_tests([], ['tests/test_tier_manifest.json'], previous_manifest=previous)


@pytest.mark.parametrize('changed', [
    'src/radia/vim/_nonlinear.py', 'src/radia/panels/samples/em_sample_bh.txt',
    'validation_test/feec/bh_saturation_audit.py',
    'validation_test/feec/test_hdiv_vim_energy_newton.py',
    'validation_test/feec/run_energy_newton_audit.py',
    'validation_test/feec/results/bh_saturation_20260914/qualified/result.json',
    '.github/workflows/radia.yml', 'tests/test_hdiv_bh_table_saturation_contract.py',
])
def test_bh_dependency_changes_select_bh_contract(changed):
    runner = runner_module()
    base, _ = runner.load_profile('fast-contracts')
    contract = 'tests/test_hdiv_bh_table_saturation_contract.py'
    assert contract not in base
    assert contract in runner.select_impact_tests(base, [changed])
    native, _ = runner.load_profile('native-smoke')
    assert contract in native


def test_fast_workflow_checks_dependencies_without_unrelated_impacts():
    runner = runner_module()
    base, _ = runner.load_profile('fast-contracts')
    selected = runner.select_impact_tests(base, ['.github/workflows/radia.yml'])
    assert set(base) <= set(selected)
    assert 'tests/test_hdiv_bh_table_saturation_contract.py' in selected
    assert 'tests/test_simulink_release_package.py' not in selected
    assert 'tests/test_build_failure_propagation.py' not in selected
    assert 'tests/test_hdiv_bh_table_saturation_contract.py' not in runner.select_impact_tests(base, ['docs/intro.md'])


@pytest.mark.parametrize('payload,code', [(b'not json', 0), (b'[]', 0), (b'', 1),
                                         (b'\xff', 0)])
def test_unavailable_previous_manifest_remains_unknown(monkeypatch, payload, code):
    runner = runner_module()
    monkeypatch.setattr(runner.subprocess, 'run',
                        lambda *args, **kwargs: SimpleNamespace(stdout=payload, returncode=code))
    assert runner.read_previous_manifest('base') is None


def test_cli_passes_exact_base_manifest_to_selection(monkeypatch):
    runner = runner_module()
    previous = json.loads(runner.MANIFEST.read_text(encoding='utf-8'))
    calls = []

    def fake_run(command, **kwargs):
        calls.append(command)
        if 'diff' in command:
            return SimpleNamespace(returncode=0, stdout=b'tests/test_tier_manifest.json\0')
        if 'show' in command:
            assert command[-1] == 'exact-base:tests/test_tier_manifest.json'
            return SimpleNamespace(returncode=0, stdout=json.dumps(previous).encode())
        return SimpleNamespace(returncode=0)

    monkeypatch.setattr(runner.subprocess, 'run', fake_run)
    assert runner.main(['--since', 'exact-base', '--collect-only']) == 0
    selected = calls[-1]
    assert 'tests/test_run_test_tier.py' not in selected
    assert 'tests/test_run_test_tier.py' in runner.load_profile('repo-contracts')[0]


def test_previous_manifest_timeout_remains_unknown(monkeypatch):
    runner = runner_module()

    def timeout(*args, **kwargs):
        raise subprocess.TimeoutExpired('git', 30)

    monkeypatch.setattr(runner.subprocess, 'run', timeout)
    assert runner.read_previous_manifest('base') is None


@pytest.mark.parametrize('changed,expected', [
    ('packages/radia-simulink/matlab/+radia/+ams/AMS.m', 'tests/test_ams_matlab_contract.py'),
    ('packages/radia-simulink/matlab/+radia/+ams/private/setup.m', 'tests/test_ams_matlab_contract.py'),
    ('packages/radia-simulink/matlab/+radia/+python/ams.m', 'tests/test_matlab_python_parity_manifest.py'),
])
def test_directory_rules_select_descendant_changes(changed, expected):
    assert runner_module().select_impact_tests([], [changed]) == [expected]


@pytest.mark.parametrize('changed', [
    'packages/radia-simulink/matlab/+radia/+ams_extra/AMS.m',
    'packages/radia-simulink/matlab/+radia/+python_extra/ams.m',
    'tools/release_quad.py.bak',
])
def test_rules_do_not_select_similarly_named_siblings(changed):
    assert runner_module().select_impact_tests([], [changed]) == []


def test_adding_numerical_profile_does_not_expand_fast_lane(monkeypatch, tmp_path):
    runner = runner_module()
    current = json.loads(runner.MANIFEST.read_text(encoding='utf-8'))
    previous = copy.deepcopy(current)
    del previous['profiles']['solver-numerics']
    manifest = tmp_path / 'manifest.json'
    manifest.write_text(json.dumps(current), encoding='utf-8')
    monkeypatch.setattr(runner, 'MANIFEST', manifest)
    paths, _ = runner.load_profile('fast-contracts')
    assert runner.select_impact_tests(
        paths, ['tests/test_tier_manifest.json'], previous_manifest=previous,
        profile_name='fast-contracts') == paths


def test_scoped_native_lane_still_checks_changed_parent_profile():
    runner = runner_module()
    current = json.loads(runner.MANIFEST.read_text(encoding='utf-8'))
    previous = copy.deepcopy(current)
    previous['profiles']['fast-contracts']['paths'].remove('tests/test_ih_energy_audit_contract.py')
    assert runner.changed_impact_tests(
        current, previous, profile_name='native-smoke') == {'tests/test_ih_energy_audit_contract.py'}

def test_axisymmetric_mcp_checks_use_numerical_lane_and_trace_is_fast():
    runner = runner_module()
    changed = ['packages/radia-mcp/src/radia_mcp/radia_ngsolve/solve.py']
    numerical = {'validation_test/radia_mcp/test_axi_eddy_current_drive.py',
                 'validation_test/radia_mcp/test_eddy_driven_region.py',
                 'validation_test/radia_mcp/test_aphi_gauge_point.py'}
    fast, _ = runner.load_profile('fast-contracts')
    selected = runner.select_impact_tests(fast, changed, profile_name='fast-contracts')
    assert not numerical.intersection(selected)
    solver, _ = runner.load_profile('solver-numerics')
    mcp, _ = runner.load_profile('mcp')
    assert numerical.issubset(mcp)
    assert numerical.isdisjoint(solver)
    assert len(solver) == len(set(solver))
    assert 'tests/test_trace_reuse_evidence_contract.py' in fast


def test_strong_cli_required_lane_has_no_optional_demo_cases():
    import ast
    runner = runner_module()
    required = 'validation_test/panels/test_strong_coupling_cli_contract.py'
    numerical, _ = runner.load_profile('solver-numerics')
    assert required in numerical
    tree = ast.parse((runner.ROOT / required).read_text(encoding='utf-8'))
    cases = [n for n in tree.body if isinstance(n, ast.FunctionDef)
             and n.name.startswith('test_')]
    assert cases
    # Required cases may be parameterized; no skip/xfail escape is permitted.
    assert not any(isinstance(n, ast.Attribute) and
                   n.attr in ('skip', 'skipif', 'importorskip', 'xfail')
                   for n in ast.walk(tree))
    for name in ('coupling_strong', 'coupling_strong_peec'):
        assert not (runner.ROOT / f'validation_test/panels/test_{name}.py').exists()
        optional = f'validation_test/panels/optional_{name}.py'
        assert (runner.ROOT / optional).is_file() and optional not in numerical


def test_strong_cli_manifest_split_does_not_collect_native_in_fast_lane():
    runner = runner_module()
    current = json.loads(runner.MANIFEST.read_text(encoding='utf-8'))
    previous = copy.deepcopy(current)
    required = 'validation_test/panels/test_strong_coupling_cli_contract.py'
    old = ['validation_test/panels/test_coupling_strong.py',
           'validation_test/panels/test_coupling_strong_peec.py']
    previous['profiles']['solver-numerics']['paths'].remove(required)
    previous['profiles']['solver-numerics']['paths'].extend(old)
    for key, retired in zip(('src/radia/bem_coupled_solver.py',
                             'src/radia/peec_coupled_bem_solver.py'), old):
        previous['impact_rules'][key] = ['tests/test_bem_complete_reaction.py', retired]
    fast, _ = runner.load_profile('fast-contracts')
    selected = runner.select_impact_tests(fast, ['tests/test_tier_manifest.json'],
        previous_manifest=previous, profile_name='fast-contracts')
    assert required not in selected and not (set(old) & set(selected))
    assert set(fast) <= set(selected)


def test_fast_selection_hands_repository_contracts_to_the_always_on_lanes():
    runner = runner_module()
    cpu, _ = runner.load_profile("fast-contracts")
    repository, _ = runner.load_profile("repo-contracts")
    selected = runner.select_impact_tests(cpu, None, profile_name="fast-contracts")
    assert set(cpu) <= set(selected)
    assert not set(selected) & set(repository)
    assert "tests/test_ams_ci_contract.py" not in selected


@pytest.mark.parametrize("path,route", [
    ("tests/test_radia_promotion_gate.py", "fast"),
    ("tests/test_surface_rom_linear_gate_contract.py", "impact"),
])
def test_previous_manifest_delta_hands_current_heavy_tests_out_of_fast(monkeypatch, tmp_path, capsys, path, route):
    runner = runner_module()
    previous = json.loads(runner.MANIFEST.read_text(encoding="utf-8"))
    current = copy.deepcopy(previous)
    if route == "fast":
        current["profiles"]["fast-contracts"]["paths"].remove(path)
    else:
        for tests in current["impact_rules"].values():
            if path in tests:
                tests.remove(path)
    current["profiles"]["solver-heavy"]["paths"].append(path)
    manifest = tmp_path / "manifest.json"
    manifest.write_text(json.dumps(current), encoding="utf-8")
    monkeypatch.setattr(runner, "MANIFEST", manifest)
    fast, _ = runner.load_profile("fast-contracts")
    selected = runner.select_impact_tests(fast, ["tests/test_tier_manifest.json"],
        previous_manifest=previous, profile_name="fast-contracts")
    runner.check_light_selection(selected)
    assert path not in selected and set(fast) <= set(selected)
    assert path in capsys.readouterr().out


def test_previous_manifest_existing_but_unregistered_path_still_fails(monkeypatch, tmp_path):
    runner = runner_module()
    current = json.loads(runner.MANIFEST.read_text(encoding="utf-8"))
    previous = copy.deepcopy(current)
    path = "tests/test_ci_execution_policy.py"
    for profile in current["profiles"].values():
        profile["paths"] = [p for p in profile["paths"] if p != path]
    for tests in current["impact_rules"].values():
        tests[:] = [p for p in tests if p != path]
    previous["profiles"]["fast-contracts"]["paths"].append(path)
    manifest = tmp_path / "manifest.json"
    manifest.write_text(json.dumps(current), encoding="utf-8")
    monkeypatch.setattr(runner, "MANIFEST", manifest)
    fast, _ = runner.load_profile("fast-contracts")
    selected = runner.select_impact_tests(fast, ["tests/test_tier_manifest.json"],
        previous_manifest=previous, profile_name="fast-contracts")
    with pytest.raises(ValueError, match="outside audited alternatives"):
        runner.check_light_selection(selected)
