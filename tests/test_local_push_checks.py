import importlib.util
import re
from pathlib import Path
SPEC = importlib.util.spec_from_file_location('local_push_checks', Path(__file__).parents[1]/'tools/local_push_checks.py')
m = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(m)

def test_positive_conflict_not_negative_fixture():
    p = re.compile('forbidden')
    assert m.positive_literal_conflicts("assert 'forbidden' in source", p) == [1]
    assert m.positive_literal_conflicts("assert 'forbidden' not in source\nfixture = 'forbidden'", p) == []

def test_mcp_cpu_dependency_and_unresolved_dynamic_fail_closed():
    assert m.minimal_import_findings('from radia import api')
    assert m.minimal_import_findings('def test():\n import radia')
    assert m.minimal_import_findings('importlib.import_module(name)')
    assert m.minimal_import_findings("importlib.import_module('radia.api')")
    assert m.minimal_import_findings("fixture = 'import radia'\nimport numpy") == []

def test_compact_no_native_execution():
    assert m.COMPACT_TESTS == ['tests/policy', 'tests/test_ci_execution_policy.py', 'tests/test_ams_ci_contract.py']

    paths = [
        'tests/analytical_formulas/test_cuboid_magnet_force.py',
        'tests/test_hdiv_vim_coupled.py',
        'tests/test_hdiv_gpu_images_device.py',
    ]
    root = Path(__file__).resolve().parents[1]
    tier = m.load(root / 'tools/run_test_tier.py', 'native_api_push_tier')
    manifest = tier.read_tier_data(tier.MANIFEST)
    root_tests, _, _ = _select(paths)

    assert set(paths[:2]) <= set(tier.profile_paths(manifest, 'native-field'))
    assert paths[2] in tier.profile_paths(manifest, 'gpu')
    assert set(paths).isdisjoint(root_tests)


def test_exact_candidate_rejects_mutable_head(tmp_path, monkeypatch):
    monkeypatch.setattr(m, 'git', lambda *args: 'another-sha')
    import pytest
    with pytest.raises(ValueError, match='exact candidate'):
        m.plan(tmp_path, 'base', 'a'*40)


def test_unclassified_native_collection_stays_out_of_source_only_hook():
    paths = [
        'tests/test_eddy_cross_epsilon.py',
        'tests/test_hdiv_pyramid_material.py',
        'tests/test_panel_surface_impedance.py',
        'tests/test_periodic_h1_faces.py',
        'tests/test_partial_collection_is_refused.py',
        'tests/test_coverage_difference.py',
    ]
    selected, _, _ = _select(paths)
    assert set(paths) & set(selected) == {paths[-1]}

def test_existing_router_preserves_cpu_owner():
    import sys
    root = Path(__file__).parents[1]
    sys.path.insert(0, str(root/'tools'))
    try:
        impact = m.load(root/'tools/ams_ci_impact.py', 'test_local_impact')
        data = impact.manifest()
        required, _ = impact.lane_required('radia', ['src/radia/kelvin_solver.py'], lambda _: ('', ''), data)
        assert required
        required, _ = impact.lane_required('radia-mcp-matrix', ['src/radia/kelvin_solver.py'], lambda _: ('', ''), data)
        assert not required
    finally:
        sys.path.pop(0)

def test_rename_retains_old_lane_input(tmp_path):
    import subprocess
    import sys
    root = Path(__file__).parents[1]
    sys.path.insert(0, str(root/'tools'))
    try:
        impact = m.load(root/'tools/ams_ci_impact.py', 'rename_impact')
        subprocess.run(['git', 'init', '-q', str(tmp_path)], check=True)
        def git(*args):
            return subprocess.check_output(['git', '-c', 'user.name=Test', '-c', 'user.email=test@example.invalid', *args], cwd=tmp_path, text=True, encoding="utf-8").strip()
        old = tmp_path/'src/radia/solver.py'
        old.parent.mkdir(parents=True)
        old.write_text('unchanged numerical source\n')
        git('add', '.')
        git('commit', '-qm', 'base')
        base = git('rev-parse', 'HEAD')
        git('mv', 'src/radia/solver.py', 'retired.txt')
        git('commit', '-qm', 'rename')
        paths = impact.changed_paths(git('diff', '--name-status', '-z', '-M', f'{base}...HEAD'))
        assert paths == {'src/radia/solver.py', 'retired.txt'}
        assert impact.lane_required('radia', paths, lambda _: ('', ''), impact.manifest())[0]
    finally:
        sys.path.pop(0)

def test_conflict_line_scope_preserves_existing_assertions(monkeypatch):
    monkeypatch.setattr(m, 'git', lambda *args: '@@ -2 +2,2 @@\n+changed\n+assertion\n@@ -8 +9,0 @@')
    assert m.changed_lines(Path('.'), 'base', 'head', 'test.py') == {2, 3}

def test_multiline_conflict_edit_on_literal_line_is_detected():
    source = "assert (\n    'forbidden'\n    in source\n)\n"
    pattern = re.compile('forbidden')
    assert m.positive_literal_conflicts(source, pattern, {2}) == [1]
    assert m.positive_literal_conflicts(source, pattern, {8}) == []

def test_import_audit_scopes_static_imports_to_edited_lines():
    source = "import importlib\nfrom radia import api\nmod = importlib.import_module('radia.api')\n"
    assert sorted(f['line'] for f in m.minimal_import_findings(source)) == [2, 3]
    assert [f['line'] for f in m.minimal_import_findings(source, {2})] == [2]
    assert [f['line'] for f in m.minimal_import_findings(source, {3})] == [3]
    assert m.minimal_import_findings(source, {1}) == []

def test_unresolved_dynamic_import_stays_file_wide():
    # Only the assignment changes; the unchanged call now imports the CPU package.
    source = "import importlib\nname = 'radia'\nmod = importlib.import_module(name)\n"
    assert [f['line'] for f in m.minimal_import_findings(source, {2})] == [3]
    assert [f['line'] for f in m.minimal_import_findings("mod = importlib.import_module(f'pkg.{x}')\n", set())] == [1]


def _select(paths, *, symbols=None, removed_rule=None):
    root = Path(__file__).resolve().parents[1]
    tier = m.load(root / 'tools/run_test_tier.py', 'sample_push_tier')
    ownership = m.load(root / 'tools/ci_distribution_contract.py', 'sample_push_ownership')
    mcp = m.load(root / 'packages/radia-mcp/tools/select_ci_tests.py', 'sample_push_mcp')
    owners = ownership.load(root)
    data = tier.read_tier_data(tier.MANIFEST)
    if removed_rule:
        del data['impact_rules'][removed_rule]
    return m.select_tests(
        root, paths, tier, data, lambda path: ownership.owner_rule(owners, path),
        mcp, symbols or {},
    )


def test_skill_push_runs_only_copyable_example_contract():
    root_tests, package_tests, unmapped = _select(['.agents/skills/build/SKILL.md'])
    assert root_tests == ['packages/radia-mcp/tests/mcp_integration/test_inverse_solver_contract.py']
    assert package_tests == []
    assert unmapped == {}


def test_inverse_allowlist_push_runs_its_contract():
    root_tests, _, _ = _select(['packages/radia-mcp/tests/mcp_integration/inverse_solver_allowlist.json'])
    assert 'packages/radia-mcp/tests/mcp_integration/test_inverse_solver_contract.py' in root_tests


def test_mcp_module_push_selects_symbol_contract_without_compact_suite():
    path = 'packages/radia-mcp/src/radia_mcp/radia_ngsolve/solve.py'
    root_tests, package_tests, unmapped = _select([path], symbols={path: {'LaminatedEffectivePermeability'}})
    assert root_tests == ['packages/radia-mcp/tests/mcp_integration/test_inverse_solver_contract.py']
    assert 'tests/test_lamination_adapter.py' in package_tests
    assert 'tests/test_guide_health.py::test_meta_catalog_has_at_least_30_servers' not in package_tests
    assert unmapped == {}


def test_core_push_selects_only_static_contracts():
    path = 'packages/radia-gpu/native/csr_pcg_python.cpp'
    assert _select([path]) == (
        ['tests/test_gpu_sparse_entry.py', 'tests/test_radia_gpu_contract.py'], [], {},
    )


def test_workflow_push_selects_its_simulink_and_ownership_contracts():
    assert _select(['.github/workflows/radia-simulink.yml']) == (
        ['tests/policy/test_workflow_owner_scope.py',
         'tests/test_matlab_python_parity_manifest.py',
         'tests/test_simulink_release_package.py'], [], {},
    )


def test_unmapped_sources_fall_back_in_their_own_lanes():
    paths = ['src/core/new_kernel.cpp', 'packages/radia-mcp/unmapped.cfg',
             'packages/radia-simulink/unmapped.cfg']
    root_tests, package_tests, unmapped = _select(paths)
    assert set(root_tests) == set(m.COMPACT_TESTS) | set(m.SIMULINK_COMPACT)
    assert 'tests/test_ci_selection.py' in package_tests
    assert unmapped == dict(zip(('radia', 'radia-mcp', 'radia-simulink'),
                                ([path] for path in paths)))


def test_removing_core_mapping_runs_compact_fallback():
    path = 'packages/radia-gpu/native/csr_pcg_python.cpp'
    assert _select([path], removed_rule=path) == (
        sorted(set(m.GPU_COMPACT) | set(m.SIMULINK_COMPACT)), [],
        {'radia-gpu': [path], 'radia-simulink': [path]},
    )


def test_metadata_push_selects_only_version_and_packaging_contracts():
    assert _select(['pyproject.toml']) == (
        ['tests/test_version_consistency.py', 'tests/test_wheel_package_policy.py'], [], {},
    )


def test_full_policy_has_separate_lint_budget(monkeypatch):
    from types import SimpleNamespace

    from pytest import approx

    root = Path(__file__).resolve().parents[1]
    precheck = m.load(root / "tools/ci_precheck.py", "budget_precheck")
    commands = precheck.POLICY_COMMANDS + precheck.REPOSITORY_COMMANDS
    durations = dict(zip((tuple(args) for _, args in commands), (314.8, 503.3, 682.2)))
    monkeypatch.setattr(m, "plan", lambda *args: dict(
        static_findings=[], unmapped_paths={}, changed_paths=["tools/example.py"],
        local_tests=[], mcp_tests=[], lanes={"radia-mcp-matrix": {"required": False}},
    ))
    monkeypatch.setattr(m, "git", lambda root, command, *args:
                        "candidate" if command == "rev-parse" else "")
    clock = 0.0
    budgets = []

    def run(command, *, timeout, **kwargs):
        nonlocal clock
        duration = durations.get(tuple(command[1:]), 0.0)
        budgets.append(timeout)
        clock += min(duration, timeout)
        if duration > timeout:
            raise m.subprocess.TimeoutExpired(command, timeout)
        return SimpleNamespace(returncode=0)

    monkeypatch.setattr(m, "time", SimpleNamespace(monotonic=lambda: clock))
    monkeypatch.setattr(m, "run_process_tree", run)
    assert m.run(root, "base", "candidate") == 0
    assert budgets == approx([3600, 900, 3600, 3096.7, *([2414.5] * (len(commands) - 3))])


def test_mcp_import_scan_distinguishes_renamed_and_new_lines(tmp_path):
    def git(*args):
        return m.git(tmp_path, '-c', 'user.name=Test', '-c',
                     'user.email=test@example.invalid', *args)

    git('init', '-q')
    baseline = 'import radia\n' + '\n'.join(f'value_{i} = {i}' for i in range(20)) + '\n'
    for path in ('pure.py', 'edited.py'):
        (tmp_path / path).write_text(baseline.replace('value_', path[:-3] + '_'), encoding='utf-8')
    git('add', '.')
    git('commit', '-qm', 'base')
    base = git('rev-parse', 'HEAD')

    destination = 'packages/radia-mcp/tests'
    (tmp_path / destination).mkdir(parents=True)
    pure, edited, new = (f'{destination}/{name}.py' for name in ('pure', 'edited', 'new'))
    git('mv', 'pure.py', pure)
    git('mv', 'edited.py', edited)
    with (tmp_path / edited).open('a', encoding='utf-8') as stream:
        stream.write('import radia as backend\n')
    (tmp_path / new).write_text('import radia\n', encoding='utf-8')
    git('add', '.')
    git('commit', '-qm', 'candidate')
    candidate = git('rev-parse', 'HEAD')

    sources = m.renamed_sources(git('diff', '--name-status', '-z', '-M', base, candidate))
    assert sources == {pure: 'pure.py', edited: 'edited.py'}
    for path, expected in ((pure, []), (edited, [22]), (new, [1])):
        lines = m.changed_lines(tmp_path, base, candidate, path, sources.get(path))
        findings = m.minimal_import_findings((tmp_path / path).read_text(encoding='utf-8'), lines)
        assert [finding['line'] for finding in findings] == expected


def test_native_mcp_validations_do_not_enter_source_only_checks():
    root = Path(__file__).resolve().parents[1]
    mcp = m.load(root / 'packages/radia-mcp/tools/select_ci_tests.py', 'native_validation_selector')
    paths = [
        'validation_test/radia_mcp/test_aphi_gauge_point.py',
        'validation_test/radia_mcp/test_axi_force.py',
    ]
    selected, _, unmapped = _select([*paths, 'tests/test_tier_manifest.json'])
    native = mcp.build_plan(paths)['repository_tests']
    assert set(paths) <= set(native)
    assert set(native).isdisjoint(selected)
    assert unmapped == {}
