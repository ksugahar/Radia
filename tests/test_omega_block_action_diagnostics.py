"""Check diagnostic arithmetic with explicit matrices, without native imports."""
import ast
import sys
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest


def function(name, filename='diagnostics.py'):
    path = Path(__file__).resolve().parents[1] / 'validation_test/omega_quadrature' / filename
    tree = ast.parse(path.read_text(encoding='utf-8'))
    nodes = [n for n in tree.body if isinstance(n, ast.FunctionDef)
             and n.name in (name, 'validate_identity')]
    namespace = {'np': np}
    exec(compile(ast.Module(body=nodes, type_ignores=[]), str(path), 'exec'), namespace)
    return namespace[name]


class Vector:
    def __init__(self, values):
        self.values = np.array(values, dtype=float)

    def CreateVector(self):
        return Vector(np.zeros_like(self.values))

    def FV(self):
        return self

    def NumPy(self):
        return self.values

    def __setitem__(self, key, value):
        self.values[key] = value

    @property
    def data(self):
        return self.values

    @data.setter
    def data(self, value):
        self.values[:] = value

    def __sub__(self, other):
        return self.values - other


def result(matrix, x, rhs, free=(True, True, True)):
    class Matrix:
        def __mul__(self, vector):
            return np.array(matrix) @ vector.values

        def solve_dense(self, mask, inverse):
            assert inverse == 'sparsecholesky'

            class Inverse:
                def __mul__(self, vector):
                    value = np.zeros(len(mask))
                    selected = np.array(mask, dtype=bool)
                    value[selected] = np.linalg.solve(np.array(matrix)[np.ix_(selected, selected)],
                                                      vector.values[selected])
                    return value
            return Inverse()

    fes = SimpleNamespace(ndof=3, components=[SimpleNamespace(globalorder=2)], FreeDofs=lambda: free,
                          Range=lambda i: SimpleNamespace(start=i, stop=i+1))
    return {'fes': fes, 'solution': SimpleNamespace(vec=Vector(x), components=(0, 1, 2)),
            'system': {'bilinear_form': SimpleNamespace(mat=Matrix()),
                       'linear_form': SimpleNamespace(vec=Vector(rhs))}}


def test_cancellation_is_reported_without_granting_acceptance():
    report = function('block_action_residual')(result(
        [[1, 0, 0], [0, 1, -1], [0, 0, 1]], [1, 1, 1], [1, 1e-15, 1]))
    row = report['blocks']['phi_total']
    assert row['residual_l2'] == 1e-15
    assert row['rhs_l2'] == 1e-15
    assert row['column_action_l2']['phi_total'] == 1
    assert row['column_action_l2']['interface_constraint'] == 1
    assert row['action_relative'] == pytest.approx(5e-16)
    assert report['acceptance_evidence'] is False


def test_bad_solution_remains_visible():
    report = function('block_action_residual')(result(np.eye(3), [1, 2, 1], [1, 1, 1]))
    assert report['blocks']['phi_total']['action_relative'] == pytest.approx(1/3)


def test_nonfree_rows_are_excluded_but_columns_are_retained():
    report = function('block_action_residual')(result(
        [[1, 0, 0], [3, 1, 0], [0, 0, 1]], [1, 1, 1], [10, 4, 1], (False, True, True)))
    assert report['blocks']['phi_reduced']['action_relative'] is None
    assert report['blocks']['phi_total']['column_action_l2']['phi_reduced'] == 3
    assert report['blocks']['phi_total']['residual_l2'] == 0


@pytest.mark.parametrize('bad', [np.nan, np.inf])
def test_nonfinite_is_rejected(bad):
    with pytest.raises(ValueError, match='nonfinite'):
        function('block_action_residual')(result(np.eye(3), [bad, 1, 1], [1, 1, 1]))


def test_zero_scale_is_undecidable():
    report = function('block_action_residual')(result(np.zeros((3, 3)), [0, 0, 0], [0, 0, 0]))
    assert all(row['action_relative'] is None for row in report['blocks'].values())


def test_shared_volume_average_and_nonfinite_field():
    observe = function('field_observations')
    case = {'observation_samples': np.zeros((8, 3)), 'observation_centres': [[0, 0, 0]]}
    value = observe({'B_cf': lambda point: (1, 2, 3)}, lambda *point: point, case)
    assert value['B_average_T'] == [[1, 2, 3]]
    assert value['acceptance_evidence'] is False
    with pytest.raises(ValueError, match='invalid magnetic'):
        observe({'B_cf': lambda point: (1, np.nan, 3)}, lambda *point: point, case)


@pytest.mark.parametrize('scenario', ['algebraic', 'energy', 'first_gate_fails',
                                      'middle_gate_fails', 'second_audit_raises'])
def test_cli_preserves_hold_and_partial_energy_evidence(tmp_path, monkeypatch, scenario):
    import argparse
    import copy
    from contextlib import nullcontext
    import json
    import platform
    import sys
    import time

    energy_sweep = scenario != 'algebraic'
    failed_q = {'first_gate_fails': 16, 'middle_gate_fails': 22}.get(scenario)

    path = Path(__file__).resolve().parents[1] / 'validation_test/omega_quadrature/run.py'
    tree = ast.parse(path.read_text(encoding='utf-8'))
    main_node = next(n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name == 'main')
    calls = []
    projection_calls = []
    audits = []

    def project_source(*args, **kwargs):
        projection_calls.append(kwargs)
        return {'potential': 0, 'relative_tangential_residual': 0,
                'bonus_intorder': kwargs['bonus_intorder']}

    solver = SimpleNamespace(
        ProjectSourceTotalHodge=project_source,
        SolveMagnetostaticMixedTotalReducedOmegaKelvin=lambda *a, **kw: (
            calls.append(kw) or {'fes': SimpleNamespace(ndof=3), 'linear_residual': {'raw': 'retained'}}))
    case = dict(mesh=SimpleNamespace(ne=1), H_s=0, H_ext=0, controls={}, radius=1, center=(0, 0, 0), mu_r=1)

    def forbidden(*args, **kwargs):
        raise AssertionError('algebraic mode must not run an energy or embedding audit')

    def audit_energy(result, *args):
        audits.append(args[-1])
        result.setdefault('assembled_energy', {})['fixed_rule_order'] = args[-1]
        if scenario == 'second_audit_raises' and args[-1] == 22:
            raise RuntimeError('second quadrature audit failed')

    namespace = dict(argparse=argparse, copy=copy, Path=Path, json=json, platform=platform, time=time,
                     check_runtime=lambda mode: {'mode': mode},
                     identity=lambda *a: {'source': 'fixed'}, digest=lambda p: 'hash',
                     load_module=lambda p, name: solver if 'solver' in name else SimpleNamespace(create_case=lambda p: case),
                     ng=SimpleNamespace(SetNumThreads=lambda n: None, TaskManager=nullcontext),
                     block_action_residual=lambda r: {'acceptance_evidence': False},
                     field_observations=lambda *a: None,
                     audit_energy=audit_energy if energy_sweep else forbidden,
                     gates=lambda result: {'synthetic_identity': result['assembled_energy']['fixed_rule_order'] != failed_q},
                     constraint_violation=(lambda *a: {}) if energy_sweep else forbidden)
    exec(compile(ast.Module(body=[main_node], type_ignores=[]), str(path), 'exec'), namespace)
    output = tmp_path / 'result.json'
    args = ['run.py', '--mode', 'research', '--research-solver', 'solver.py',
                                    '--factory', 'factory.py', '--mesh', 'mesh.vol', '--output', str(output),
                                    '--orders', '1', '--bonuses']
    expected_bonuses = [4, 8] if scenario == 'algebraic' else [4]
    args += [str(value) for value in expected_bonuses]
    args += ['--evaluation-orders', '16', '22', '28'] if energy_sweep else ['--algebraic-only']
    monkeypatch.setattr(sys, 'argv', args)
    if scenario == 'second_audit_raises':
        with pytest.raises(RuntimeError, match='second quadrature audit failed'):
            namespace['main']()
    else:
        assert namespace['main']() == (0 if scenario == 'energy' else 2)
    report = json.loads(output.read_text())
    assert len(calls) == len(expected_bonuses)
    assert all(call['return_system'] is True for call in calls)
    assert projection_calls == [
        {'order': 3, 'bonus_intorder': value, 'tangential_tolerance': 0.05} for value in expected_bonuses]
    assert report['source_hodge_by_bonus'] == {
        str(value): {'bonus_intorder': value, 'relative_tangential_residual': 0}
        for value in expected_bonuses}
    assert report['acceptance'].startswith('HOLD:')
    row = report['rows'][0]
    assert row['source_hodge'] == {'bonus_intorder': 4, 'relative_tangential_residual': 0}
    assert all(row['source_hodge']['bonus_intorder'] == row['bonus'] for row in report['rows'])
    assert row['linear_residual'] == {'raw': 'retained'}
    if scenario == 'second_audit_raises':
        assert report.get('completed') is not True
        assert audits == [16, 22]
        assert row['gates'] == {'energy_audit_completed': False}
        assert len(row['evaluation_audits']) == 1
        assert row['evaluation_audits'][0]['energy']['fixed_rule_order'] == 16
        assert row['evaluation_audits'][0]['gates'] == {'synthetic_identity': True}
        return
    assert report['completed']
    if energy_sweep:
        assert audits == [16, 22, 28]
        assert [a['energy']['fixed_rule_order'] for a in row['evaluation_audits']] == audits
        assert row['gates'] == {'synthetic_identity': failed_q is None}
        assert [a['gates']['synthetic_identity'] for a in row['evaluation_audits']] == [
            q != failed_q for q in audits]
        return
    assert report['nesting'] == []
    assert row['gates'] == {'energy_audit_completed': False, 'three_engine_acceptance': False}
    assert 'energy' not in row


def field_payload(bonus):
    identity = {key: 'a'*64 for key in ('solver_sha256', 'factory_sha256', 'runner_sha256', 'diagnostics_sha256')}
    identity.update(native={'test.pyd': 'b'*64}, python_files={'test.py': 'c'*64},
                    version='test', ngsolve='test', module='fixture', solver_file='fixture.py')
    return dict(schema='radia.validation.omega-quadrature.v1',
                completed=True, source_unchanged=True, mesh_unchanged=True,
                implementation=identity, mesh_sha256='d'*64,
                case=dict(case='esrf6', mu_r=1000, radius=.16, coil_source_sha256='e'*64,
                          kelvin_center=[1, 0, 0], physical_center=[0, 0, 0]), runtime={'mode': 'wheel'},
                controls=dict(source_order=3, threads=8, evaluation_order=16, algebraic_only=True),
                rows=[dict(order=1, ndof=3, bonus=bonus, field_observations={
                    'centres_m': [[0, 0, 0]], 'samples_m': [[0, 0, 0]]*8,
                    'B_samples_T': [[1, 2, 3]]*8, 'B_average_T': [[1, 2, 3]],
                    'observable': 'shared eight-point volume average'})])


def test_field_delta_is_not_a_convergence_certificate():
    a, b = field_payload(4), field_payload(8)
    observe = b['rows'][0]['field_observations']
    observe['B_samples_T'] = [[2, 2, 3]]*8
    observe['B_average_T'] = [[2, 2, 3]]
    report = function('compare_fields', 'compare_fields.py')(a, b)
    assert report['difference_rms_T'] == 1
    assert report['difference_relative_rms'] == pytest.approx(1/np.sqrt(17))
    assert report['acceptance'].startswith('HOLD:')


@pytest.mark.parametrize('damage', ['identity', 'unfinished', 'average', 'points', 'order', 'nan'])
def test_field_delta_rejects_incomparable_inputs(damage):
    a, b = field_payload(4), field_payload(8)
    row = b['rows'][0]
    if damage == 'identity':
        b['implementation']['native'] = {'test.pyd': 'different'}
    elif damage == 'unfinished':
        b['completed'] = False
    elif damage == 'average':
        row['field_observations']['B_average_T'] = [[3, 2, 1]]
    elif damage == 'points':
        row['field_observations']['samples_m'] = [[1, 0, 0]]*8
    elif damage == 'order':
        row['order'] = 2
    else:
        row['field_observations']['B_samples_T'][0] = [np.nan, 0, 0]
    with pytest.raises(ValueError):
        function('compare_fields', 'compare_fields.py')(a, b)


@pytest.mark.parametrize('field', ['schema', 'mesh_sha256', 'runtime', 'case', 'implementation'])
def test_matching_missing_provenance_is_rejected(field):
    a, b = field_payload(4), field_payload(8)
    a.pop(field)
    b.pop(field)
    with pytest.raises(ValueError):
        function('compare_fields', 'compare_fields.py')(a, b)


@pytest.mark.parametrize('field', ['native', 'python_files', 'factory_sha256', 'solver_sha256',
                                 'runner_sha256', 'diagnostics_sha256'])
def test_matching_partial_identity_is_rejected(field):
    a, b = field_payload(4), field_payload(8)
    a['implementation'].pop(field)
    b['implementation'].pop(field)
    with pytest.raises(ValueError):
        function('compare_fields', 'compare_fields.py')(a, b)


@pytest.mark.parametrize('fail_after_update', [False, True])
def test_residual_correction_measures_and_restores_original(fail_after_update, monkeypatch):
    def inverse(matrix, fes, *, order):
        assert order == 2
        return matrix.solve_dense(fes.FreeDofs(), inverse="sparsecholesky")
    monkeypatch.setitem(sys.modules, "radia.kelvin_solver",
                        SimpleNamespace(_matching_trace_direct_inverse=inverse))
    data = result(np.eye(3), [1, 2, 1], [1, 1, 1])
    original = data['solution'].vec.values.copy()
    corrected = function('residual_correction_observation')
    count = []

    def fields(*args):
        count.append(1)
        if len(count) == 2 and fail_after_update:
            raise ValueError('field probe failure')
        return data['solution'].vec.values.tolist()

    corrected.__globals__.update(field_observations=fields,
                                 block_action_residual=function('block_action_residual'))
    if fail_after_update:
        with pytest.raises(ValueError, match='field probe failure'):
            corrected(data, None, {'observation_samples': [1]})
    else:
        report = corrected(data, None, {'observation_samples': [1]})
        assert report['field_before'] == [1, 2, 1]
        assert report['field_after'] == [1, 1, 1]
        assert report['correction_coefficient_l2'] == 1
        assert report['corrected_block_residual']['blocks']['phi_total']['residual_l2'] == 0
        assert report['acceptance_evidence'] is False
    np.testing.assert_array_equal(data['solution'].vec.values, original)
