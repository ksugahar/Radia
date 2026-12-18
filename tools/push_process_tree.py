"""Run a bounded command and contain subprocesses that outlive it."""

import os
import signal
import subprocess
import time
from contextlib import contextmanager, suppress


@contextmanager
def _windows_job():
    import ctypes
    from ctypes import wintypes as win

    class BasicLimits(ctypes.Structure):
        _fields_ = [
            ("process_time", ctypes.c_longlong), ("job_time", ctypes.c_longlong),
            ("flags", win.DWORD), ("min_working_set", ctypes.c_size_t),
            ("max_working_set", ctypes.c_size_t), ("active_process_limit", win.DWORD),
            ("affinity", ctypes.c_size_t), ("priority", win.DWORD), ("scheduling", win.DWORD),
        ]

    class ExtendedLimits(ctypes.Structure):
        _fields_ = [
            ("basic", BasicLimits), ("io_counters", ctypes.c_ulonglong * 6),
            ("process_memory", ctypes.c_size_t), ("job_memory", ctypes.c_size_t),
            ("peak_process_memory", ctypes.c_size_t), ("peak_job_memory", ctypes.c_size_t),
        ]

    class Accounting(ctypes.Structure):
        _fields_ = [
            ("times", ctypes.c_longlong * 4), ("page_faults", win.DWORD),
            ("total", win.DWORD), ("active", win.DWORD), ("terminated", win.DWORD),
        ]

    kernel = ctypes.WinDLL("kernel32", use_last_error=True)

    def api(library, name, result, *arguments):
        function = getattr(library, name)
        function.restype = result
        function.argtypes = arguments
        return function

    create = api(kernel, "CreateJobObjectW", win.HANDLE, win.LPVOID, win.LPCWSTR)
    set_info = api(kernel, "SetInformationJobObject", win.BOOL,
                   win.HANDLE, ctypes.c_int, win.LPVOID, win.DWORD)
    query = api(kernel, "QueryInformationJobObject", win.BOOL,
                win.HANDLE, ctypes.c_int, win.LPVOID, win.DWORD, win.LPVOID)
    assign = api(kernel, "AssignProcessToJobObject", win.BOOL, win.HANDLE, win.HANDLE)
    terminate = api(kernel, "TerminateJobObject", win.BOOL, win.HANDLE, win.UINT)
    close = api(kernel, "CloseHandle", win.BOOL, win.HANDLE)
    resume = api(ctypes.WinDLL("ntdll"), "NtResumeProcess", ctypes.c_long, win.HANDLE)

    def checked(result):
        if not result:
            raise ctypes.WinError(ctypes.get_last_error())

    job = create(None, None)
    checked(job)
    try:
        limits = ExtendedLimits()
        limits.basic.flags = 0x2000  # JOB_OBJECT_LIMIT_KILL_ON_JOB_CLOSE
        checked(set_info(job, 9, ctypes.byref(limits), ctypes.sizeof(limits)))

        def start(process):
            # Popen closes the primary thread handle, but retains the process
            # handle. Resume only after assignment, before any descendant can start.
            handle = int(process._handle)
            checked(assign(job, handle))
            status = resume(handle)
            if status < 0:
                raise OSError(f"NtResumeProcess failed with NTSTATUS {status & 0xffffffff:#x}")

        def drain():
            checked(terminate(job, 1))
            accounting = Accounting()
            while True:
                checked(query(job, 1, ctypes.byref(accounting), ctypes.sizeof(accounting), None))
                if not accounting.active:
                    return
                time.sleep(0.01)

        yield start, drain
    finally:
        close(job)


def _communicate(process, command, input, timeout, stop):
    try:
        stdout, stderr = process.communicate(input, timeout=timeout)
    except BaseException as error:
        stop()
        stdout, stderr = process.communicate()
        if isinstance(error, subprocess.TimeoutExpired) and os.name == "nt":
            error.stdout, error.stderr = stdout, stderr
        raise
    stop()
    return subprocess.CompletedProcess(command, process.returncode, stdout, stderr)


def _wait_for_group_exit(group):
    while True:
        try:
            os.killpg(group, 0)
        except ProcessLookupError:
            return
        # Unreaped grandchildren can remain as zombies after their files have
        # been closed. Only their new parent can reap them.
        processes = subprocess.check_output(
            ["ps", "-A", "-o", "pgid=", "-o", "stat="], text=True)
        if not any(pgid == str(group) and not state.startswith("Z")
                   for pgid, state in map(str.split, processes.splitlines())):
            return
        time.sleep(0.01)


def _run_posix(command, input, timeout, cascade, options):
    process = None
    cancelled = False

    def send(signum):
        with suppress(ProcessLookupError):
            os.killpg(process.pid, signum)

    def forward(signum, frame):
        nonlocal cancelled
        cancelled = True
        if process is not None:
            send(signal.SIGKILL)

    # The candidate process receives SIGTERM from the outer runner. Forward it
    # to the active command's separate group before leaving the candidate.
    previous = signal.signal(signal.SIGTERM, forward)
    try:
        with subprocess.Popen(command, start_new_session=True, **options) as child:
            process = child
            if cancelled:
                send(signal.SIGKILL)

            def stop():
                if cascade and child.returncode is None:
                    send(signal.SIGTERM)
                    try:
                        child.wait(timeout=5)
                    except subprocess.TimeoutExpired:
                        pass
                send(signal.SIGKILL)
                child.wait()
                _wait_for_group_exit(child.pid)

            result = _communicate(child, command, input, timeout, stop)
            if cancelled:
                raise SystemExit(128 + signal.SIGTERM)
            return result
    finally:
        signal.signal(signal.SIGTERM, previous)


def run_process_tree(command, *, timeout, input=None, capture_output=False,
                     check=False, cascade=False, **options):
    """Run a command with subprocess.run-style options and owned-tree cleanup."""
    if input is not None:
        options["stdin"] = subprocess.PIPE
    if capture_output:
        options.update(stdout=subprocess.PIPE, stderr=subprocess.PIPE)

    if os.name == "nt":
        with _windows_job() as (start, drain):
            with subprocess.Popen(command, creationflags=0x00000004, **options) as process:
                try:
                    start(process)
                except BaseException:
                    process.kill()
                    drain()
                    raise
                result = _communicate(process, command, input, timeout, drain)
    else:
        result = _run_posix(command, input, timeout, cascade, options)
    if check:
        result.check_returncode()
    return result
