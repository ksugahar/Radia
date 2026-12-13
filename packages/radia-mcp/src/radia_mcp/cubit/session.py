"""Headless Cubit session on Coreform's official GUI RPC.

The MCP process starts its own ``clarox -nographics -rpcport PORT`` with a
fresh auth key and drives it with Coreform's ``bin/cubitc`` client.  No
window opens and no other Cubit session is attached.  This module only
launches, addresses and stops that server; Cubit's own RPC, command
language and Python API do the work.
"""

from __future__ import annotations

import json
import os
import secrets
import socket
import subprocess
import sys
import tempfile
import threading
import time
from pathlib import Path
from typing import Any

# License checkout may take tens of seconds on a cold start.
CUBIT_READY_TIMEOUT_S = 90.0
DEFAULT_COMMAND_TIMEOUT_S = 900.0
# cubitc reads the key from here when --auth is absent; the server reads it too.
AUTH_KEY_ENV = "CUBIT_GUI_SERVER_AUTH_KEY"
_RESULT_MARK = "@@radia_mcp_result@@"
# cubitc's own closing lines, not Cubit's reason for the failure.
_CLIENT_SUMMARY = ("Cubit reported", "unexpected cubit.cmd result", "Traceback", "SyntaxError")
_HERE = Path(__file__).resolve().parent

_SESSION_LOCK = threading.Lock()
_SINGLETON: "CubitSession | None" = None


def _cubit_temp_root() -> Path:
    """Honor the caller's scratch root on every supported platform."""
    configured = os.environ.get("CUBIT_MCP_TEMP")
    if configured is not None:
        return Path(configured)
    return Path("C:/temp" if sys.platform == "win32" else tempfile.gettempdir())


def _assign_kill_on_close_job(pid: int):
    """Put ``pid`` into a Windows Job Object with KILL_ON_JOB_CLOSE.

    The process-owned daemon must die with its client. The returned job
    HANDLE must stay referenced for the client's lifetime; when this
    process exits (normally or not), the OS closes the handle and kills
    the job's processes.

    Returns the handle. Failure raises ``OSError``: the client must
    not continue after losing the cleanup guarantee it promises.
    """
    import ctypes
    from ctypes import wintypes

    kernel32 = ctypes.WinDLL("kernel32", use_last_error=True)
    JOB_OBJECT_LIMIT_KILL_ON_JOB_CLOSE = 0x2000
    JobObjectExtendedLimitInformation = 9
    PROCESS_SET_QUOTA = 0x0100
    PROCESS_TERMINATE = 0x0001

    class IO_COUNTERS(ctypes.Structure):
        _fields_ = [(n, ctypes.c_uint64) for n in (
            "ReadOperationCount", "WriteOperationCount",
            "OtherOperationCount", "ReadTransferCount",
            "WriteTransferCount", "OtherTransferCount")]

    class JOBOBJECT_BASIC_LIMIT_INFORMATION(ctypes.Structure):
        _fields_ = [
            ("PerProcessUserTimeLimit", ctypes.c_int64),
            ("PerJobUserTimeLimit", ctypes.c_int64),
            ("LimitFlags", wintypes.DWORD),
            ("MinimumWorkingSetSize", ctypes.c_size_t),
            ("MaximumWorkingSetSize", ctypes.c_size_t),
            ("ActiveProcessLimit", wintypes.DWORD),
            ("Affinity", ctypes.c_size_t),
            ("PriorityClass", wintypes.DWORD),
            ("SchedulingClass", wintypes.DWORD),
        ]

    class JOBOBJECT_EXTENDED_LIMIT_INFORMATION(ctypes.Structure):
        _fields_ = [
            ("BasicLimitInformation", JOBOBJECT_BASIC_LIMIT_INFORMATION),
            ("IoInfo", IO_COUNTERS),
            ("ProcessMemoryLimit", ctypes.c_size_t),
            ("JobMemoryLimit", ctypes.c_size_t),
            ("PeakProcessMemoryUsed", ctypes.c_size_t),
            ("PeakJobMemoryUsed", ctypes.c_size_t),
        ]

    kernel32.CreateJobObjectW.argtypes = [wintypes.LPVOID, wintypes.LPCWSTR]
    kernel32.CreateJobObjectW.restype = wintypes.HANDLE
    kernel32.SetInformationJobObject.argtypes = [
        wintypes.HANDLE, ctypes.c_int, wintypes.LPVOID, wintypes.DWORD]
    kernel32.SetInformationJobObject.restype = wintypes.BOOL
    kernel32.OpenProcess.argtypes = [
        wintypes.DWORD, wintypes.BOOL, wintypes.DWORD]
    kernel32.OpenProcess.restype = wintypes.HANDLE
    kernel32.AssignProcessToJobObject.argtypes = [
        wintypes.HANDLE, wintypes.HANDLE]
    kernel32.AssignProcessToJobObject.restype = wintypes.BOOL
    kernel32.CloseHandle.argtypes = [wintypes.HANDLE]
    kernel32.CloseHandle.restype = wintypes.BOOL

    job = None
    hproc = None
    try:
        job = kernel32.CreateJobObjectW(None, None)
        if not job:
            raise ctypes.WinError(ctypes.get_last_error())
        info = JOBOBJECT_EXTENDED_LIMIT_INFORMATION()
        info.BasicLimitInformation.LimitFlags = \
            JOB_OBJECT_LIMIT_KILL_ON_JOB_CLOSE
        if not kernel32.SetInformationJobObject(
                job, JobObjectExtendedLimitInformation,
                ctypes.byref(info), ctypes.sizeof(info)):
            raise ctypes.WinError(ctypes.get_last_error())
        hproc = kernel32.OpenProcess(
            PROCESS_SET_QUOTA | PROCESS_TERMINATE, False, pid)
        if not hproc:
            raise ctypes.WinError(ctypes.get_last_error())
        if not kernel32.AssignProcessToJobObject(job, hproc):
            raise ctypes.WinError(ctypes.get_last_error())
        kernel32.CloseHandle(hproc)
        hproc = None
        return job
    except Exception:
        if hproc:
            kernel32.CloseHandle(hproc)
        if job:
            kernel32.CloseHandle(job)
        raise


def _close_windows_handle(handle) -> None:
    """Close a checked Windows HANDLE or raise ``OSError``."""
    import ctypes
    from ctypes import wintypes

    kernel32 = ctypes.WinDLL("kernel32", use_last_error=True)
    kernel32.CloseHandle.argtypes = [wintypes.HANDLE]
    kernel32.CloseHandle.restype = wintypes.BOOL
    if not kernel32.CloseHandle(handle):
        raise ctypes.WinError(ctypes.get_last_error())


def find_cubit_install() -> Path | None:
    """Cubit ``bin`` directory: ``CUBIT_BIN_DIR``/``CUBIT_INSTALL_DIR``, else the newest install.

    Radia's locator owns the search, so the converter and this server agree.
    The locator file is loaded on its own: importing the ``radia`` package
    loads NGSolve's native DLLs, which deadlocks a Windows stdio server when it
    happens during a tool call.
    """
    found = _radia_cubit_locator().FindCubitBinary()
    return Path(found) if found else None


def _radia_cubit_locator():
    """``radia/cubit_locator.py`` loaded by path, without running ``radia/__init__``."""
    import importlib.util

    cached = sys.modules.get("radia.cubit_locator")
    if cached is not None:
        return cached
    spec = importlib.util.find_spec("radia")
    locations = list(spec.submodule_search_locations or []) if spec else []
    for folder in locations:
        path = Path(folder) / "cubit_locator.py"
        if path.is_file():
            loader_spec = importlib.util.spec_from_file_location("_radia_cubit_locator", path)
            module = importlib.util.module_from_spec(loader_spec)
            loader_spec.loader.exec_module(module)
            return module
    # No file on disk (e.g. radia provided by a custom finder): plain import.
    try:
        from radia import cubit_locator
    except ImportError as exc:
        raise CubitSessionError(
            f"radia.cubit_locator not found ({exc}): install radia>5.5.0 in this interpreter") from exc
    return cubit_locator


def official_client(bin_dir: Path) -> tuple[Path, Path]:
    """The official RPC server executable and ``cubitc`` client under ``bin_dir``."""
    server = bin_dir / ("clarox.exe" if sys.platform == "win32" else "clarox")
    client = bin_dir / "cubitc"
    missing = [str(p) for p in (server, client) if not p.is_file()]
    if missing:
        raise CubitSessionError(
            "This Cubit install has no official RPC server/client (Cubit 2026.8 or newer "
            f"needed): missing {missing}")
    return server, client


def _free_port() -> int:
    with socket.socket() as sock:
        sock.bind(("127.0.0.1", 0))
        return sock.getsockname()[1]


_CMD_SCRIPT = """
import json, traceback
lines = json.loads({payload!r})
def _last_error(default):
    getter = getattr(cubit, "get_last_error", None)
    try:
        return str(getter() or "") if getter else default
    except Exception:
        return default
def _errors():
    try:
        return int(cubit.get_error_count())
    except Exception:
        return 0
results = []
for line in lines:
    before = _errors()
    try:
        rc = cubit.cmd(line)
    except Exception:
        message = _last_error("") or traceback.format_exc(limit=1).strip().splitlines()[-1]
        results.append({{"line": line, "ok": False, "error": message, "error_count_delta": _errors() - before}})
        break
    delta = _errors() - before
    step = {{"line": line, "ok": bool(rc) and delta == 0, "rc": int(rc), "error_count_delta": int(delta)}}
    if delta > 0:
        step["error"] = _last_error("") or f"Cubit emitted {{delta}} ERROR line(s)"
    results.append(step)
    if not step["ok"]:
        break
print({mark!r} + json.dumps(results))
"""

_PROBE_SCRIPT = """
import json, types
_m = types.ModuleType("radia_mcp_probe_ops")
_m.__file__ = {path!r}
exec(compile(open({path!r}, encoding="utf-8").read(), {path!r}, "exec"), _m.__dict__)
print({mark!r} + json.dumps(_m.op_probe(cubit, json.loads({args!r})), default=str))
"""


class CubitSessionError(Exception):
    """The official RPC server could not be started, reached or used."""


class CubitSession:
    """One MCP-owned headless Cubit RPC server, addressed through ``cubitc``."""

    def __init__(self, mode: str = "batch"):
        if mode != "batch":
            raise CubitSessionError("Only the headless (-nographics) RPC server is supported")
        self._mode = mode
        self._owned = True
        self._lock = threading.RLock()
        self._proc: subprocess.Popen | None = None
        self._job = None
        self._port: int | None = None
        self._key: str | None = None
        self._bin: Path | None = None
        self._client: Path | None = None
        self._log_path: Path | None = None
        self._ready_info: dict | None = None
        self._command_history: list[dict] = []

    # ---- lifecycle ----

    def ensure_started(self) -> dict:
        with self._lock:
            if self.is_alive() and self._ready_info is not None:
                return self._ready_info
            if self._proc is not None:
                # Never start a fresh, empty model under commands meant for the old one.
                tail = self.log_tail()
                self._stop_locked()
                raise CubitSessionError(
                    "Cubit RPC server exited; its geometry state was lost. The next call "
                    f"starts a new, empty server. Log tail: {tail[-600:]}")
            return self._start_locked()

    def _start_locked(self) -> dict:
        self._stop_locked()
        bin_dir = find_cubit_install()
        if bin_dir is None:
            raise CubitSessionError("Could not locate Coreform Cubit; set CUBIT_BIN_DIR or CUBIT_INSTALL_DIR")
        server, client = official_client(bin_dir)
        self._bin, self._client = bin_dir, client
        self._port, self._key = _free_port(), secrets.token_hex(16)
        root = _cubit_temp_root() / "radia-mcp-cubit"
        root.mkdir(parents=True, exist_ok=True)
        self._log_path = root / f"server-{os.getpid()}-{self._port}.log"
        acis = bin_dir.parent / "acis" / "code" / "bin"
        env = dict(os.environ, **{AUTH_KEY_ENV: self._key})
        if acis.is_dir():
            env["PATH"] = str(acis) + os.pathsep + env.get("PATH", "")
        flags = 0
        if sys.platform == "win32":
            flags = subprocess.CREATE_NO_WINDOW | subprocess.BELOW_NORMAL_PRIORITY_CLASS
        with self._log_path.open("wb") as log:
            self._proc = subprocess.Popen(
                [str(server), "-nographics", "-nojournal", "-noinitfile", "-rpcport", str(self._port)],
                cwd=str(root), env=env, stdin=subprocess.DEVNULL, stdout=log,
                stderr=subprocess.STDOUT, creationflags=flags)
        if sys.platform == "win32":
            self._job = _assign_kill_on_close_job(self._proc.pid)
        deadline = time.monotonic() + CUBIT_READY_TIMEOUT_S
        last = ""
        while time.monotonic() < deadline:
            if self._proc.poll() is not None:
                tail = self.log_tail()
                self._stop_locked()
                raise CubitSessionError(f"Cubit RPC server exited during startup: {tail[-800:]}")
            try:
                version = self.rpc("cubit.get_version", timeout_s=10)
                self._ready_info = {"cubit_version": version, "port": self._port,
                                    "pid": self._proc.pid, "bin_dir": str(bin_dir),
                                    "server": "official clarox -nographics -rpcport"}
                return self._ready_info
            except CubitSessionError as exc:
                last = str(exc)
                time.sleep(1.0)
        self._stop_locked()
        raise CubitSessionError(f"Cubit RPC server did not answer within {CUBIT_READY_TIMEOUT_S:.0f} s: {last}")

    def is_alive(self) -> bool:
        return self._proc is not None and self._proc.poll() is None

    def log_tail(self, n: int = 2000) -> str:
        try:
            return self._log_path.read_bytes()[-n:].decode("utf-8", errors="replace") if self._log_path else ""
        except OSError:
            return ""

    def _stop_locked(self, timeout_s: float = 10.0) -> dict:
        report = {"stopped": False, "pid": self._proc.pid if self._proc else None}
        if self._proc is not None:
            if self._proc.poll() is None:
                self._proc.terminate()
                try:
                    self._proc.wait(timeout_s)
                except subprocess.TimeoutExpired:
                    self._proc.kill()
                    self._proc.wait(timeout_s)
            report["stopped"] = True
        if self._job is not None:
            _close_windows_handle(self._job)
        self._proc = self._job = None
        self._ready_info = None
        return report

    def shutdown(self, timeout_s: float = 10.0) -> dict:
        with self._lock:
            return self._stop_locked(timeout_s)

    def __del__(self):
        try:
            self._stop_locked(2.0)
        except Exception:
            pass

    # ---- official client ----

    def _cubitc(self, args: list[str], *, stdin: str | None = None,
                timeout_s: float = DEFAULT_COMMAND_TIMEOUT_S) -> subprocess.CompletedProcess:
        if self._client is None or self._port is None:
            raise CubitSessionError("Cubit RPC server is not started")
        env = dict(os.environ, **{AUTH_KEY_ENV: self._key})
        cmd = [sys.executable, "-I", str(self._client), "--port", str(self._port),
               "--command-timeout", str(timeout_s), *args]
        # Never let cubitc inherit this process's stdin: in a stdio MCP server
        # that is the protocol pipe, and a child Python touching it while the
        # server reads it hangs on Windows.
        feed = {"input": stdin} if stdin is not None else {"stdin": subprocess.DEVNULL}
        try:
            return subprocess.run(cmd, capture_output=True, text=True,
                                  encoding="utf-8", errors="replace", env=env,
                                  timeout=timeout_s + 30, **feed)
        except subprocess.TimeoutExpired as exc:
            raise CubitSessionError(f"cubitc response timed out after {timeout_s:.0f} s; "
                                    "command outcome unknown") from exc

    def rpc(self, method: str, params: dict | None = None, *,
            timeout_s: float = DEFAULT_COMMAND_TIMEOUT_S) -> Any:
        """One official JSON-RPC call; returns its ``result`` or raises."""
        request = {"jsonrpc": "2.0", "id": 1, "method": method}
        if params:
            request["params"] = params
        run = self._cubitc(["-j", json.dumps(request)], timeout_s=timeout_s)
        reply = None
        for line in run.stdout.splitlines():
            line = line.strip()
            if line.startswith("{"):
                try:
                    reply = json.loads(line)
                except ValueError:
                    continue
        if not isinstance(reply, dict):
            raise CubitSessionError(f"{method}: no JSON-RPC reply (rc {run.returncode}): "
                                    f"{(run.stdout + run.stderr).strip()[-600:]}")
        if "error" in reply:
            raise CubitSessionError(f"{method}: {reply['error']}")
        return reply.get("result")

    def python(self, code: str, *, timeout_s: float = DEFAULT_COMMAND_TIMEOUT_S) -> dict:
        """Run Python inside Cubit (``cubitc -P``); returns rc and printed output."""
        run = self._cubitc(["-P", "-c", "-"], stdin=code, timeout_s=timeout_s)
        return {"ok": run.returncode == 0, "rc": run.returncode,
                "stdout": run.stdout, "stderr": run.stderr}

    def _marked(self, code: str, timeout_s: float):
        out = self.python(code, timeout_s=timeout_s)
        for line in reversed(out["stdout"].splitlines()):
            if line.startswith(_RESULT_MARK):
                return json.loads(line[len(_RESULT_MARK):]), out["stdout"] + "\n" + out["stderr"]
        raise CubitSessionError("Cubit returned no result: "
                                f"{(out['stdout'] + out['stderr']).strip()[-800:]}")

    # ---- operations used by the MCP tools ----

    def call(self, op: str, args: list | None = None,
             timeout_s: float = DEFAULT_COMMAND_TIMEOUT_S) -> dict:
        """``cmd`` (per-line ok flags), ``probe`` (probe_ops query) or ``ping``."""
        with self._lock:
            self.ensure_started()
            if op == "ping":
                return {"ok": True, "result": self.rpc("cubit.get_version", timeout_s=timeout_s)}
            if op == "cmd":
                lines = [str(line) for line in (args or [])]
                result, printed = self._marked(
                    _CMD_SCRIPT.format(payload=json.dumps(lines), mark=_RESULT_MARK), timeout_s)
                if result and not result[-1].get("ok"):
                    # Cubit prints the reason; the Python API returns only a parse error.
                    messages = [line[6:].strip() for line in printed.splitlines()
                                if line.startswith("ERROR:") and line[6:].strip()
                                and not line[6:].strip().startswith(_CLIENT_SUMMARY)]
                    if messages:
                        result[-1]["error"] = "; ".join(messages[-3:])
                        result[-1]["cubit_errors"] = messages[-5:]
                self._command_history.extend(result)
                return {"ok": all(step.get("ok") for step in result) and len(result) == len(lines),
                        "result": result, "execution_mode": "batch", "gui_started": False}
            if op == "probe":
                result, _ = self._marked(_PROBE_SCRIPT.format(path=str(_HERE / "probe_ops.py"),
                                                           args=json.dumps(args or []), mark=_RESULT_MARK),
                                      timeout_s)
                return {"ok": not (isinstance(result, dict) and "error" in result),
                        "result": result, "execution_mode": "batch", "gui_started": False}
            raise CubitSessionError(f"unknown op: {op!r}")

    def ping(self, timeout_s: float = 5.0) -> bool:
        try:
            return bool(self.call("ping", timeout_s=timeout_s).get("ok"))
        except Exception:
            return False

    @classmethod
    def get(cls, mode: str = "batch") -> "CubitSession":
        """Process-wide singleton (one headless server per MCP process)."""
        global _SINGLETON
        if mode != "batch":
            raise CubitSessionError(f"refusing requested mode={mode!r}: only the headless "
                                    "(-nographics) RPC server is supported")
        with _SESSION_LOCK:
            if _SINGLETON is None:
                _SINGLETON = cls(mode=mode)
            return _SINGLETON

    @classmethod
    def reset(cls) -> dict:
        """Stop and drop the singleton; the next ``get()`` starts a new server."""
        global _SINGLETON
        report: dict = {}
        with _SESSION_LOCK:
            if _SINGLETON is not None:
                report = _SINGLETON.shutdown()
                _SINGLETON = None
        return report
