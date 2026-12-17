"""
pytest configuration and shared fixtures for Radia tests

Usage:
  pytest tests/                     # Run all tests
  pytest tests/ -m basic            # Run only basic tests
  pytest tests/                     # Short CI/debug suite
  pytest validation_test/           # Heavy validation / golden / GUI / Cubit checks
"""

import os
import sys
from pathlib import Path

import pytest

from tests._radia_test_imports import installed_wheel

# Bind repository maintenance tools before tests that prepend package paths.
import tools  # noqa: F401

_SOURCE_ONLY = os.environ.get("RADIA_SOURCE_ONLY_CONTRACTS") == "1"
if _SOURCE_ONLY:
    class _RejectNativeImports:
        def find_spec(self, fullname, path=None, target=None):
            if fullname.split(".")[0] in {"ngsolve", "netgen", "cubit", "matlab", "cupy", "_radia_pybind"}:
                raise RuntimeError(f"native dependency forbidden in source-only contracts: {fullname}")
            return None
    sys.meta_path.insert(0, _RejectNativeImports())


def setup_radia_path():
    """Add the repository's package roots without exposing package internals."""
    current = Path(__file__).resolve().parent
    while current.parent != current:
        if (current / 'CMakeLists.txt').exists():
            project_root = current
            break
        current = current.parent
    else:
        project_root = Path(__file__).resolve().parent.parent

    src_path = project_root / 'src'
    if src_path.exists() and not installed_wheel():
        sys.path.insert(0, str(src_path))

    # Note: `sys.path.insert(0, src/radia)` used to be added here so bare
    # imports like `from coil_from_cad import ...` worked.  Removed
    # because bare imports + canonical `radia.coil_from_cad` simul-
    # taneously load peec_matrices.pyd under two module keys, triggering
    # pybind11's "type X is already registered" error.  All tests now
    # use `from radia.X import Y` exclusively.

    mcp_src = project_root / 'packages' / 'radia-mcp' / 'src'
    if os.environ.get("RADIA_STANDALONE_TESTS") != "1" and mcp_src.exists():
        sys.path.insert(0, str(mcp_src))

    # Add MKL DLL directory for peec_matrices.pyd etc.
    mkl_bin = os.path.join(sys.prefix, 'Library', 'bin')
    if os.path.isdir(mkl_bin) and hasattr(os, 'add_dll_directory'):
        os.add_dll_directory(mkl_bin)

    return project_root


PROJECT_ROOT = setup_radia_path()


# ---------------------------------------------------------------
# collect_ignore: Skip test files that import unavailable packages.
# This runs BEFORE pytest tries to import test modules, preventing
# DLL load failures and access violations from crashing the process.
# ---------------------------------------------------------------
def _check_module(name):
    """Import a module, returning None on success or the reason it failed."""
    try:
        __import__(name)
        return None
    except BaseException as exc:  # a DLL load failure is not an ImportError
        return "%s: %s" % (type(exc).__name__, exc)

# Auto-detect Cubit through its owning distribution.  This probe is for an
# optional extra, so nothing it raises may end collection -- a broken netgen
# reaches this import first and used to kill the session with a raw traceback,
# ahead of the check below that can actually say what to fix.
try:
    if _SOURCE_ONLY:
        _cubit_path = None
    else:
        from radia.cubit_locator import FindCubitBinary
        _cubit_path = FindCubitBinary()
except BaseException:
    _cubit_path = None
if _cubit_path and _cubit_path not in sys.path:
    sys.path.append(_cubit_path)

# `ngsolve` and `netgen` are pinned, non-optional dependencies in
# pyproject.toml, so a failed import there means a broken environment, not an
# absent extra.  Treating them as optional silently shrank a 2026-09-20 run by
# 529 of 5313 tests -- ~10 % of the suite vanished and the summary was still
# green, which is indistinguishable from a full pass.  A partial run now has
# to be asked for by name.
_REQUIRED_MODULES = ("ngsolve", "netgen")
# radia_ngsolve is no longer a separate module; FieldCoefficient is in radia
_OPTIONAL_MODULES = ("magpylib", "cubit")
ALLOW_PARTIAL_ENV = "RADIA_TESTS_ALLOW_PARTIAL"

_IMPORT_FAILURES = {
    name: (None if _SOURCE_ONLY else _check_module(name))
    for name in _REQUIRED_MODULES + _OPTIONAL_MODULES
}
_OPTIONAL_DEPS = {
    name: reason is None for name, reason in _IMPORT_FAILURES.items()
}

# Build the exclusion list by scanning test files for top-level imports
_tests_dir = Path(__file__).parent
collect_ignore = []

for _tf in sorted(_tests_dir.glob("test_*.py")):
    try:
        _content = _tf.read_text(encoding="utf-8", errors="ignore")
    except Exception:
        continue

    _skip = False
    for _line in _content.split("\n"):
        _stripped = _line.lstrip()
        # Stop scanning at first function/class definition
        if _stripped.startswith("def ") or _stripped.startswith("class "):
            break
        # Check for imports of unavailable modules at any top-level indent
        # (including inside try/except, because DLL load can segfault)
        for _mod, _avail in _OPTIONAL_DEPS.items():
            # `from {_mod}.` catches submodule imports (e.g. `from netgen.occ
            # import ...`) that the trailing-space form `from {_mod} ` misses.
            if not _avail and (f"from {_mod} " in _stripped or
                               f"from {_mod}." in _stripped or
                               f"import {_mod}" in _stripped):
                _skip = True
                break
        if _skip:
            break
        # Check for sys.exit() at module level (crashes pytest collection)
        if "sys.exit(" in _stripped:
            _skip = True
            break

    if _skip:
        collect_ignore.append(str(_tf))


_MISSING_REQUIRED = {
    name: reason
    for name in _REQUIRED_MODULES
    if (reason := _IMPORT_FAILURES[name]) is not None
}
_ALLOW_PARTIAL = os.environ.get(ALLOW_PARTIAL_ENV, "") not in ("", "0")


def _requested_roots(config):
    """The paths this invocation asked for, absolute."""
    base = Path(config.invocation_params.dir)
    args = [a.split("::", 1)[0] for a in config.args]
    if not args:
        args = list(config.getini("testpaths")) or [str(config.rootpath)]
    return [(base / a).resolve() for a in args]


def _skipped_but_requested(config):
    """Ignored test files that lie under something this run asked for.

    A tier that names its files from the checked manifest cannot lose one
    this way -- the list is fixed and a missing entry already raises -- so
    only a directory-wide collection can silently shrink.
    """
    roots = _requested_roots(config)
    lost = []
    for ignored in collect_ignore:
        target = Path(ignored).resolve()
        if any(target == root or root in target.parents for root in roots):
            lost.append(target)
    return lost


def pytest_collection_finish(session):
    """State how many of the test files on disk this run actually collected.

    Report silent collection gaps even when the executed tests pass.
    """
    radia = sys.modules.get("radia")
    if installed_wheel() and radia is not None:
        origin = Path(radia.__file__).resolve()
        if not origin.is_relative_to(Path(sys.prefix).resolve()):
            raise pytest.UsageError(f"Radia resolved outside the wheel environment: {origin}")

    roots = [r for r in _requested_roots(session.config) if r.is_dir()]
    if not roots:
        return
    # `fixtures/` holds generated circuits named test_*.py that are data for
    # the converter tests, not tests themselves.
    on_disk = {f.resolve() for root in roots for f in root.rglob("test_*.py")
               if "fixtures" not in f.parts}
    on_disk -= {Path(i).resolve() for i in collect_ignore}
    collected = {Path(str(item.path)).resolve() for item in session.items
                 if getattr(item, "path", None) is not None}
    missing = sorted(on_disk - collected)
    reporter = session.config.pluginmanager.get_plugin("terminalreporter")
    if reporter is None:
        return
    reporter.write_line(
        "test files: %d collected of %d on disk under %s"
        % (len(on_disk) - len(missing), len(on_disk),
           ", ".join(str(r) for r in roots)))
    if missing:
        detail = ("%s%s" % (os.linesep, os.linesep.join(
            "    " + str(m) for m in missing[:20]))
            if session.config.option.verbose > 0 else " (-v lists them)")
        reporter.write_line(
            "  %d file(s) contributed no test:%s" % (len(missing), detail))


def pytest_report_header(config):
    """Say out loud how much of the suite this environment can collect."""
    del config
    lines = []
    if _MISSING_REQUIRED:
        lines.append(
            "PARTIAL RUN (%s=1): pinned %s unavailable"
            % (ALLOW_PARTIAL_ENV, ", ".join(sorted(_MISSING_REQUIRED))))
    absent = sorted(name for name in _OPTIONAL_MODULES
                    if _IMPORT_FAILURES[name] is not None)
    if absent:
        lines.append("optional modules unavailable: %s" % ", ".join(absent))
    if collect_ignore:
        lines.append("test files not collected: %d" % len(collect_ignore))
    return lines


# ---------------------------------------------------------------
# Markers
# ---------------------------------------------------------------
def pytest_configure(config):
    """Configure markers, and refuse a run that quietly lost test files."""
    if _MISSING_REQUIRED and not _ALLOW_PARTIAL:
        lost = _skipped_but_requested(config)
        if lost:
            raise pytest.UsageError(
                "pinned dependencies failed to import, so %d of the test "
                "files this run asked for would be skipped without the run "
                "looking any different from a full pass:%s%s%sFix the "
                "environment (both are pinned in pyproject.toml), or ask "
                "for the partial run by name with %s=1."
                % (len(lost), os.linesep,
                   os.linesep.join("  %s -> %s" % (name, reason)
                                   for name, reason
                                   in sorted(_MISSING_REQUIRED.items())),
                   os.linesep, ALLOW_PARTIAL_ENV))
    threads = os.environ.get("RADIA_TEST_NGSOLVE_THREADS")
    if threads is not None and not _SOURCE_ONLY and "ngsolve" not in _MISSING_REQUIRED:
        import ngsolve as ng
        ng.SetNumThreads(int(threads))
    config.addinivalue_line("markers", "basic: Basic functionality tests (fast)")
    config.addinivalue_line("markers", "comprehensive: Comprehensive test suite")
    config.addinivalue_line("markers", "advanced: Advanced features and edge cases")
    config.addinivalue_line("markers", "performance: Performance and scaling tests")
    config.addinivalue_line("markers", "serial_cores: Requires exclusive scheduling within its pytest tier")
    config.addinivalue_line("markers", "slow: Tests that take more than 10 seconds")
    config.addinivalue_line("markers", "golden: Golden/reference tests separated from the simple CI gate")
    config.addinivalue_line("markers", "benchmark: Performance benchmarks")
    config.addinivalue_line("markers", "ngsolve: Tests requiring NGSolve")
    config.addinivalue_line("markers", "gpu_device: Requires the Radia GPU artifact and device")
    config.addinivalue_line("markers", "validation: Heavy validation_test suite")


# ---------------------------------------------------------------
# Shared fixtures
# ---------------------------------------------------------------
@pytest.fixture(scope="session")
def radia_module():
    """Provides the radia module with clean state."""
    import radia
    radia._test_reset_registry()
    yield radia
    radia._test_reset_registry()


@pytest.fixture
def radia_clean():
    """Provides a clean radia state for each test."""
    import radia
    radia._test_reset_registry()
    yield radia
    radia._test_reset_registry()


@pytest.fixture(scope="session")
def project_root():
    """Provides the project root path."""
    return PROJECT_ROOT


# ---------------------------------------------------------------
# Auto-markers
# Enable device cases only in the explicit device lane.
def pytest_addoption(parser):
    # The validation conftest also exposes this hook. A combined tier shares
    # one parser, so it must register the switch only once.
    if not getattr(parser, "_radia_gpu_device_registered", False):
        parser.addoption("--radia-gpu-device", action="store_true",
                         help="include Radia GPU device cases")
        parser._radia_gpu_device_registered = True
# ---------------------------------------------------------------
def pytest_collection_modifyitems(config, items):
    """Add markers based on test location."""
    if not config.getoption("--radia-gpu-device"):
        device = [item for item in items if item.get_closest_marker("gpu_device")]
        if device:
            config.hook.pytest_deselected(items=device)
            items[:] = [item for item in items if not item.get_closest_marker("gpu_device")]
    for item in items:
        nodeid = item.nodeid.replace("\\", "/")
        if "golden" in nodeid.lower():
            item.add_marker(pytest.mark.golden)
        if "benchmarks" in str(item.fspath):
            item.add_marker(pytest.mark.benchmark)
            item.add_marker(pytest.mark.slow)
        if "ngsolve" in item.name.lower() or "ngsolve" in str(item.fspath).lower():
            item.add_marker(pytest.mark.ngsolve)


@pytest.fixture(scope="module")
def ngsolve_taskmanager():
    """Caller-owned context for a numerical test module and its fixtures."""
    import ngsolve as ng
    with ng.TaskManager():
        yield
