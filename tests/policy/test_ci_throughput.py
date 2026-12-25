"""Guards: CI reuse/selection preserves numerical routes and full release gates.

Assumes: source-only contracts, synthetic API receipts, and the reviewed historical
route ledger; additions are allowed, removals require explicit retirement review.
No solver, credentials or network are used. Numerical thresholds are unchanged.
"""
import importlib.util
import io
import json
from pathlib import Path
import zipfile

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[2]
spec = importlib.util.spec_from_file_location('tree_receipt', ROOT / 'tools/ci_tree_receipt.py')
receipt = importlib.util.module_from_spec(spec)
spec.loader.exec_module(receipt)
spec = importlib.util.spec_from_file_location('impact', ROOT / 'tools/ams_ci_impact.py')
impact = importlib.util.module_from_spec(spec)
spec.loader.exec_module(impact)


def fixture():
    current = dict(schema='radia.ci-tree.v1', lane='ams', repository='owner/repo', commit='main', tree='tree', run_id=22)
    current['test_set'] = receipt.numerical_test_set(ROOT)
    prior = dict(current, commit='merge-ref', run_id=11, impact_required=True, qualification_scope='full-lane')
    data = {
        'commits/main/pulls': [dict(number=7, merged_at='today', merge_commit_sha='main',
            base=dict(ref='main', repo=dict(full_name='owner/repo')),
            head=dict(sha='head', repo=dict(full_name='owner/repo')))],
        'branches/main/protection/required_status_checks': dict(contexts=['ams-regression'], checks=[]),
        'rules/branches/main': [],
        'actions/workflows/ams.yml/runs?event=pull_request&head_sha=head': [dict(id=11, status='completed', conclusion='success', event='pull_request', head_sha='head', path='.github/workflows/ams.yml', head_repository=dict(full_name='owner/repo'), pull_requests=[dict(number=7)])],
        'actions/runs/11/artifacts': [dict(id=33, name='ams-tree-identity', expired=False)],
        'git/commits/merge-ref': dict(tree=dict(sha='tree'), parents=[dict(sha='base'), dict(sha='head')]),
        'commits/head/check-runs?filter=latest': [dict(name='ams-regression', status='completed', conclusion='success', details_url='https://github.com/owner/repo/actions/runs/11/job/12')],
        'commits/head/statuses': [],
        'actions/runs/11/jobs?filter=latest': [dict(name='ams-regression', conclusion='success')],
    }
    return current, prior, data


def evaluate(current, prior, data):
    def get(path, binary=False):
        if binary:
            stream = io.BytesIO()
            with zipfile.ZipFile(stream, 'w') as archive:
                archive.writestr('ci-tree-receipt.json', json.dumps(prior))
            return stream.getvalue()
        return data[path]
    return receipt.reuse('ams', {}, current, get, lambda path, key=None: data[path])


def test_exact_tree_receipt_records_pr_and_run_provenance():
    current, prior, data = fixture()
    result = evaluate(current, prior, data)
    assert result['mode'] == 'tree already validated'
    assert (result['tree'], result['pr'], result['run_ids'], result['artifact_id']) == ('tree', 7, [11], 33)


def test_rulesets_and_pinned_check_applications_are_required():
    current, prior, data = fixture()
    data['rules/branches/main'] = [dict(type='required_status_checks', parameters=dict(
        required_status_checks=[dict(context='ams-regression', integration_id=123)]))]
    assert evaluate(current, prior, data) is None
    data['commits/head/check-runs?filter=latest'][0]['app'] = dict(id=123)
    assert evaluate(current, prior, data)


def test_unprotected_branch_still_requires_successful_observed_checks_and_lane():
    current, prior, data = fixture()
    data['branches/main/protection/required_status_checks'] = dict(contexts=[], checks=[])
    assert evaluate(current, prior, data)
    data['commits/head/check-runs?filter=latest'][0]['conclusion'] = 'failure'
    assert evaluate(current, prior, data) is None


def test_skipped_pr_cannot_certify_full_postmerge_lane():
    current, prior, data = fixture()
    prior['impact_required'] = False
    assert evaluate(current, prior, data) is None


def test_solver_pr_only_receipt_cannot_certify_main():
    current, prior, data = fixture()
    prior['test_set'] = {'solver-pr': ['tests/test_ih_thermal.py']}
    assert evaluate(current, prior, data) is None
    prior['test_set'] = {**current['test_set'], 'solver-numerics': []}
    assert evaluate(current, prior, data) is None
    del prior['test_set']
    assert evaluate(current, prior, data) is None


@pytest.mark.parametrize('change', ['tree', 'direct', 'head', 'failed', 'expired', 'required', 'job', 'foreign', 'parent', 'run', 'pending'])
def test_unproven_tree_never_reuses(change):
    current, prior, data = fixture()
    if change == 'tree': prior['tree'] = 'other'
    if change == 'direct': data['commits/main/pulls'] = []
    if change == 'head': data['commits/main/pulls'][0]['merge_commit_sha'] = 'other'
    if change == 'failed': data['actions/workflows/ams.yml/runs?event=pull_request&head_sha=head'][0]['conclusion'] = 'failure'
    if change == 'expired': data['actions/runs/11/artifacts'][0]['expired'] = True
    if change == 'required': data['branches/main/protection/required_status_checks']['contexts'].append('missing')
    if change == 'job': data['actions/runs/11/jobs?filter=latest'][0]['conclusion'] = 'skipped'
    if change == 'foreign': prior['repository'] = 'foreign/repo'
    if change == 'parent': data['git/commits/merge-ref']['parents'][1]['sha'] = 'other'
    if change == 'run': prior['run_id'] = 99
    if change == 'pending': data['commits/head/check-runs?filter=latest'][0]['status'] = 'in_progress'
    assert evaluate(current, prior, data) is None


@pytest.mark.parametrize('lane', receipt.LANES)
def test_unrelated_package_never_selects_heavy_lane(lane):
    for path in ('packages/radia-mcp/src/radia_mcp/guide/server.py', 'docs/guide.md'):
        assert not impact.lane_required(lane, {path}, None, impact.manifest())[0]


@pytest.mark.parametrize('lane', receipt.LANES)
def test_every_declared_existing_input_selects_its_lane(lane):
    data = impact.manifest()
    definition = data['lanes'][lane]
    if lane == 'radia-simulink':
        assert set(definition['events']) == {'workflow_dispatch'}
        tracked = set(impact.CONTRACT.tracked(ROOT))
        for path in definition['required_paths']:
            assert path in tracked, path
            assert set(impact.CONTRACT.owner_rule(data, path)['owners']) & set(definition['owners']), path
        assert impact.required_for_event(lane, 'workflow_dispatch', {}, None, data)[0]
        return
    projection = definition['local_events']['pull_request']
    for path in impact.CONTRACT.tracked(ROOT):
        if path not in impact.CONTRACT.ROOT_CONFIGS and impact.CONTRACT.selected(path, projection):
            assert impact.lane_required(lane, {path}, None, data)[0], path
    for path in impact.CONTRACT.ROOT_CONFIGS:
        assert impact.lane_required(lane, {path}, lambda _: (None, None), data)[0]


def assert_retained_routes(ledger, current):
    """The frozen inventory never shrinks; reviewed retirement is an exception."""
    assert ledger['schema'] == 'radia.numerical-route-retention.v1'
    original = ledger['baseline_paths']
    assert original == sorted(set(original))
    import hashlib
    assert hashlib.sha256(('\n'.join(original) + '\n').encode()).hexdigest() == '3ba98fa313ca9a84f602937c48374f9d90c952672480e3dda4950060b7868359'
    required = set(original)
    retired = set()
    for record in ledger['retirements']:
        assert set(record) == {'path', 'reason', 'review', 'consumer_evidence', 'oracle_preservation'}
        path = record['path']
        assert path in required and path not in retired
        assert path not in current, f'stale retirement: {path}'
        for field in ('reason', 'review', 'consumer_evidence', 'oracle_preservation'):
            assert isinstance(record[field], str) and record[field].strip(), (path, field)
        retired.add(path)
    assert required - retired <= current, f'unrecorded numerical route removal: {sorted(required - retired - current)}'


@pytest.mark.parametrize('change', ['addition', 'unrecorded_removal', 'recorded_retirement',
                                  'empty_review', 'unknown_retirement', 'duplicate_retirement',
                                  'stale_retirement', 'baseline_shrink'])
def test_route_retention_allows_growth_but_requires_reviewed_retirement(change):
    ledger = json.loads((ROOT / 'tests/policy/numerical_route_retention.json').read_text())
    already = {r['path'] for r in ledger['retirements']}
    current = set(ledger['baseline_paths']) - already
    path = next(p for p in ledger['baseline_paths'] if p not in already)
    record = dict(path=path, reason='Synthetic retirement', review='Synthetic independent review',
                  consumer_evidence='Synthetic consumer audit', oracle_preservation='Synthetic preserved oracle')
    if change == 'addition':
        current.add('tests/new_route.py')
    elif change == 'baseline_shrink':
        ledger['baseline_paths'].pop(0)
        current.remove(path)
    else:
        current.remove(path)
        if change != 'unrecorded_removal':
            ledger['retirements'].append(record)
        if change == 'empty_review': record['review'] = ''
        if change == 'unknown_retirement': record['path'] = 'tests/unknown.py'
        if change == 'duplicate_retirement': ledger['retirements'].append(dict(record))
        if change == 'stale_retirement': current.add(path)
    if change in {'addition', 'recorded_retirement'}:
        assert_retained_routes(ledger, current)
    else:
        with pytest.raises(AssertionError):
            assert_retained_routes(ledger, current)


def test_numerical_tests_are_retained_and_full_release_is_mandatory():
    tiers = json.loads((ROOT / 'tests/test_tier_manifest.json').read_text())['profiles']
    ledger = json.loads((ROOT / 'tests/policy/numerical_route_retention.json').read_text())
    assert_retained_routes(ledger, set(tiers['solver-numerics']['paths']))
    assert 'solver-pr' not in tiers
    workflow = yaml.load((ROOT / '.github/workflows/ams.yml').read_text(), Loader=yaml.BaseLoader)
    assert set(workflow['on']) == {'workflow_dispatch'}
    full = next(s for s in workflow['jobs']['ams-regression']['steps'] if s.get('name') == 'Run required NGSolve numerical contracts')
    assert "github.event_name" not in full['if']
    native = (ROOT / '.github/workflows/build-test.yml').read_text()
    assert '--profile solver-numerics' in native
    native_jobs = yaml.load(native, Loader=yaml.BaseLoader)['jobs']
    matrix = native_jobs['release-tests']['strategy']['matrix']['part']
    assert set(matrix) == {'numerics-a', 'numerics-b', 'native-field', 'smoke'}
    assert native_jobs['release-results']['needs'] == ['build-test', 'release-tests']


def test_evidence_changes_do_not_build_gpu_but_executable_helpers_do():
    data = impact.manifest()
    definition = data['lanes']['radia-simulink']
    workflow = yaml.load((ROOT / definition['workflow']).read_text(encoding='utf-8'),
                         Loader=yaml.BaseLoader)
    assert set(workflow['on']) == {'workflow_dispatch'}
    for path in ('validation_test/ams_cuda/run.py', 'validation_test/ams_cuda/setup_benchmark.py',
                 'validation_test/ams_cuda/input.json'):
        assert 'radia-simulink' in impact.CONTRACT.owner_rule(data, path)['owners'], path
    assert impact.gpu_required_for_event('workflow_dispatch', {}, None, data)[0]


@pytest.mark.parametrize('path,expected', [
    ('src/radia/ih_axisym_coupled.py', True),
    ('src/radia/ih_thermal.py', True),
    ('src/radia/vim/_nonlinear.py', True),
    ('src/core/rad_parallel.h', True),
    ('Build.ps1', True),
    ('packages/radia-simulink/matlab/change.m', False),
    ('validation_test/maglev/test_demo_evidence.py', True),
])
@pytest.mark.usefixtures("checkout_inputs")
def test_full_pr_dependency_closure(path, expected):
    def git(*args):
        if args[0] == 'merge-base': return 'base'
        if args[0] == 'diff': return 'M\0' + path + '\0'
        raise ValueError('missing blob selects root files conservatively')
    assert impact.required_for_event('ams', 'pull_request',
        {'pull_request': {'base': {'sha': 'base'}}}, git, impact.manifest())[0] is expected


def test_manual_and_api_failure_execute_instead_of_reusing(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    monkeypatch.setenv('GITHUB_REPOSITORY', 'owner/repo')
    monkeypatch.setenv('GITHUB_RUN_ID', '22')
    def unavailable(*args): raise OSError('offline')
    monkeypatch.setattr(receipt, 'reuse', unavailable)
    for event in ('workflow_dispatch', 'schedule', 'push'):
        assert not receipt.route('ams', event, {'ref': 'refs/heads/main'}, lambda *args: 'a' * 40)
        assert json.loads(Path('ci-tree-receipt.json').read_text())['mode'] == 'execute'


def test_python_closure_and_all_native_inputs_have_workflow_admission():
    spec = importlib.util.spec_from_file_location('ams_inputs', ROOT / 'tools/ci_ams_inputs.py')
    inputs = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(inputs)
    data = impact.manifest()
    lane = data['lanes']['ams']
    paths = inputs.python_inputs(ROOT)
    for pattern in lane['pr_heavy_inputs']:
        paths.update(p for p in impact.CONTRACT.tracked(ROOT) if not p.endswith('.md') and impact.CONTRACT.matches(p, pattern))
    for path in paths:
        assert impact.CONTRACT.selected(path, lane['local_events']['pull_request']), path


def test_full_profile_changes_cannot_be_exempted_as_unrelated():
    before = (ROOT / 'tests/test_tier_manifest.json').read_text()
    after = json.loads(before)
    after['profiles']['solver-numerics']['paths'].append('tests/new_numerical_contract.py')
    assert not impact.ams_tier_projection_unchanged(before, json.dumps(after))


@pytest.mark.parametrize('path', [
    'src/radia/p1_newton.py', 'src/radia/p1_linear.py',
    'src/radia/topology_optimization.py', 'src/radia/kelvin_solver.py',
    'pyproject.toml', 'packages/radia-mcp/pyproject.toml',
    'requirements-ci.txt', '.github/workflows/radia.yml',
    'tests/fixtures/input.h5',
])
@pytest.mark.usefixtures("checkout_inputs")
def test_full_numerics_pr_admission(path):
    def git(*args):
        if args[0] == 'merge-base': return 'base'
        if args[0] == 'diff': return 'M\0' + path + '\0'
        raise ValueError('missing blob')
    required, _ = impact.required_for_event('ams', 'pull_request',
        {'pull_request': {'base': {'sha': 'base'}}}, git, impact.manifest())
    assert required
    workflow = yaml.load((ROOT / '.github/workflows/ams.yml').read_text(), Loader=yaml.BaseLoader)
    steps = workflow['jobs']['ams-regression']['steps']
    full = next(s for s in steps if s.get('name') == 'Run required NGSolve numerical contracts')
    assert 'github.event_name' not in full['if']
    assert '--profile solver-numerics' in full['run']
    assert all('--profile solver-pr' not in s.get('run', '') for s in steps)


def test_nightly_is_independent_and_reports_failures():
    workflow = yaml.load((ROOT / '.github/workflows/ams.yml').read_text(), Loader=yaml.BaseLoader)
    assert 'github.event_name' in workflow['concurrency']['group']
    job = workflow['jobs']['nightly-failure']
    assert "github.event_name == 'schedule'" in job['if']
    assert 'issues.create' in job['steps'][0]['with']['script']


def test_closure_follows_cli_loaders_and_non_python_fixture(tmp_path):
    spec = importlib.util.spec_from_file_location('fixture_inputs', ROOT / 'tools/ci_ams_inputs.py')
    inputs = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(inputs)
    files = {
        'tests/test_tier_manifest.json': json.dumps({'profiles': {
            'ams': {'paths': []}, 'solver-heavy': {'paths': []},
            'native-build-contracts': {'paths': []},
            'solver-numerics': {'extends': 'base', 'paths': []},
            'base': {'paths': ['tests/test_entry.py']}}}),
        'tests/test_entry.py': "import tests.helper\nimport subprocess\nsubprocess.run(['python', 'tools/child.py'])\n",
        'tests/helper.py': 'VALUE = 1\n',
        'tools/child.py': "from pathlib import Path\nPath('tests/fixtures/model.custom').read_bytes()\n",
        'tests/fixtures/model.custom': 'fixture',
    }
    for path, content in files.items():
        target = tmp_path / path
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_text(content)
    closure = inputs.python_inputs(tmp_path)
    assert {'tests/test_entry.py', 'tests/helper.py', 'tools/child.py', 'tests/fixtures/model.custom'} <= closure



def test_partial_plan_job_cannot_replace_full_main_qualification(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    monkeypatch.setenv('GITHUB_REPOSITORY', 'owner/repo')
    monkeypatch.setenv('GITHUB_RUN_ID', '22')
    def must_not_reuse(*args):
        pytest.fail('a partial PR job success is not full main evidence')
    monkeypatch.setattr(receipt, 'reuse', must_not_reuse)
    assert not receipt.route('ams', 'push', {'ref': 'refs/heads/main'}, lambda *args: 'a' * 40)
    value = json.loads(Path('ci-tree-receipt.json').read_text(encoding='utf-8'))
    assert value['mode'] == 'execute' and value['qualification_scope'] == 'case-plan-not-full-lane'
    current, prior, _ = fixture()
    prior['qualification_scope'] = 'case-plan-not-full-lane'
    assert not receipt.profile_matches('ams', prior, current)
    prior.pop('qualification_scope')
    assert not receipt.profile_matches('ams', prior, current)
