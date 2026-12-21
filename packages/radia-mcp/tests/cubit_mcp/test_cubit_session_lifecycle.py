"""Owned headless official-RPC server: discovery, fail-closed startup, no silent restart.

Guards: radia_mcp.cubit.session without a Cubit install (fake server and client).
"""
import concurrent.futures
import subprocess
import sys
import time
from types import SimpleNamespace

import pytest

from radia_mcp.cubit import session


def test_install_directory_environment_is_honored(tmp_path, monkeypatch):
    pytest.importorskip("radia.cubit_locator")
    bin_dir = tmp_path / 'bin'
    bin_dir.mkdir()
    (bin_dir / 'cubit.py').touch()
    monkeypatch.delenv('CUBIT_BIN_DIR', raising=False)
    monkeypatch.setenv('CUBIT_INSTALL_DIR', str(tmp_path))
    assert session.find_cubit_install() == bin_dir.resolve()


@pytest.mark.parametrize('mode', ['gui', 'auto', 'existing'])
def test_constructor_rejects_non_headless_modes(mode):
    with pytest.raises(session.CubitSessionError, match='headless'):
        session.CubitSession(mode=mode)


def test_install_without_official_rpc_fails_loudly(tmp_path):
    with pytest.raises(session.CubitSessionError, match='2026.8 or newer'):
        session.official_client(tmp_path)


def test_dead_server_reports_state_loss_instead_of_restarting(monkeypatch):
    sess = session.CubitSession()
    sess._proc = SimpleNamespace(poll=lambda: 1, pid=1)
    sess._ready_info = {'pid': 1}
    monkeypatch.setattr(sess, '_start_locked', lambda: pytest.fail('silent restart'))
    with pytest.raises(session.CubitSessionError, match='geometry state was lost'):
        sess.ensure_started()
    assert sess._proc is None


def test_concurrent_startup_creates_one_server(monkeypatch):
    sess = session.CubitSession()
    starts = []

    def start():
        starts.append(1)
        time.sleep(0.01)
        sess._proc = SimpleNamespace(poll=lambda: None)
        sess._ready_info = {'ready': True}
        return sess._ready_info
    monkeypatch.setattr(sess, '_start_locked', start)
    with concurrent.futures.ThreadPoolExecutor(max_workers=8) as pool:
        assert all(pool.map(lambda _: sess.ensure_started()['ready'], range(16)))
    assert len(starts) == 1


def _fake_cubitc(stdout, stderr='', rc=0):
    return lambda args, **kw: subprocess.CompletedProcess(args, rc, stdout, stderr)


def test_failed_command_carries_cubit_error_not_client_summary(monkeypatch):
    sess = session.CubitSession()
    monkeypatch.setattr(sess, 'ensure_started', lambda: {})
    out = session._RESULT_MARK + '[{"line": "mesh volume 99", "ok": false, "error": "Parse Error"}]'
    err = ('ERROR: No volume with ID 99 was found\n'
           'ERROR: Cubit reported 1 error(s) while running the command\n')
    monkeypatch.setattr(sess, '_cubitc', _fake_cubitc(out, err, 1))
    reply = sess.call('cmd', ['mesh volume 99'])
    assert reply['ok'] is False
    assert reply['result'][-1]['error'] == 'No volume with ID 99 was found'
    assert sess._command_history == reply['result']


def test_command_stops_at_first_failure_and_counts_lines(monkeypatch):
    sess = session.CubitSession()
    monkeypatch.setattr(sess, 'ensure_started', lambda: {})
    out = session._RESULT_MARK + '[{"line": "brick x 1", "ok": true, "rc": 1}]'
    monkeypatch.setattr(sess, '_cubitc', _fake_cubitc(out))
    # One reported step for two requested lines is not success.
    assert sess.call('cmd', ['brick x 1', 'mesh volume 1'])['ok'] is False


@pytest.mark.parametrize('stdout', ['', 'not json', '{"jsonrpc":"2.0","id":1,"error":{"code":-32601}}'])
def test_rpc_without_result_fails_closed(monkeypatch, stdout):
    sess = session.CubitSession()
    monkeypatch.setattr(sess, '_cubitc', _fake_cubitc(stdout, rc=1))
    with pytest.raises(session.CubitSessionError):
        sess.rpc('cubit.get_version')


def test_missing_result_marker_fails_closed(monkeypatch):
    sess = session.CubitSession()
    monkeypatch.setattr(sess, 'ensure_started', lambda: {})
    monkeypatch.setattr(sess, '_cubitc', _fake_cubitc('Traceback ...', rc=1))
    with pytest.raises(session.CubitSessionError, match='no result'):
        sess.call('probe', ['summary'])


def test_server_that_never_answers_is_reaped(tmp_path, monkeypatch):
    server = tmp_path / 'clarox.exe'
    monkeypatch.setattr(session, 'find_cubit_install', lambda: tmp_path)
    monkeypatch.setattr(session, 'official_client', lambda b: (server, tmp_path / 'cubitc'))
    monkeypatch.setattr(session, '_cubit_temp_root', lambda: tmp_path)
    monkeypatch.setattr(session, 'CUBIT_READY_TIMEOUT_S', 0.5)
    real_popen = subprocess.Popen
    children = []

    def fake_server(argv, **kwargs):
        assert argv[1:3] == ['-nographics', '-nojournal'] and '-rpcport' in argv
        proc = real_popen([sys.executable, '-c', 'import time; time.sleep(60)'], **kwargs)
        children.append(proc)
        return proc
    monkeypatch.setattr(session.subprocess, 'Popen', fake_server)
    sess = session.CubitSession()
    monkeypatch.setattr(sess, 'rpc', lambda *a, **k: (_ for _ in ()).throw(
        session.CubitSessionError('connection refused')))
    try:
        with pytest.raises(session.CubitSessionError, match='did not answer'):
            sess.ensure_started()
        assert sess._proc is None
        assert children[0].poll() is not None
    finally:
        for child in children:
            if child.poll() is None:
                child.kill()
                child.wait(timeout=5)
