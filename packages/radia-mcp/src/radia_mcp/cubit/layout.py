"""Installed Cubit layout for the package-based 2026.8 runtime.

``daemon.py`` loads this file by path inside the external daemon interpreter, so it
must stay standard-library only and import nothing from ``radia_mcp``.
"""
from pathlib import Path
import os
import re


SUPPORTED_CUBIT_RELEASE = "2026.8"


def build_info_path(root: Path) -> Path:
    """The release manifest of a Cubit install root."""
    return Path(root) / "BUILD_INFO"


def cubit_release(root: Path) -> str | None:
    """The `short` field of BUILD_INFO under a Cubit install root, or None.

    This is the only reader of BUILD_INFO: the session and the daemon both go
    through it, so they cannot disagree on what a release is.  The directory
    name is never evidence.
    """
    try:
        text = build_info_path(root).read_text(encoding="utf-8")
    except FileNotFoundError:
        return None
    for line in text.splitlines():
        key, sep, value = line.partition("=")
        if sep and not line.lstrip().startswith("#") and key.strip() == "short":
            return value.strip() or None
    return None


def is_supported_cubit_root(root: Path) -> bool:
    """True only when BUILD_INFO records the supported release."""
    return cubit_release(root) == SUPPORTED_CUBIT_RELEASE


def has_python_binding(bin_dir: Path) -> bool:
    return any((bin_dir / name).is_file() for name in (
        'cubit.py', '_cubit3.pyd', '_cubit3.so')) or (
            (bin_dir / 'cubit/__init__.py').is_file()
            and (bin_dir / 'cubit/_cubit3.pyd').is_file())


def install_root(path: Path) -> Path:
    """The Cubit install root for either the root itself or its ``bin``."""
    root = Path(path)
    return root.parent if root.name.lower() == 'bin' else root


def console_executable(bin_dir: Path) -> Path | None:
    """Cubit's headless console executable under ``bin_dir``, or None."""
    for name in ('cubitx.exe', 'coreform_cubit.com', 'coreform_cubit', 'cubit'):
        candidate = Path(bin_dir) / name
        if candidate.is_file():
            return candidate
    return None


def bundled_python_version(bin_dir: str | Path) -> tuple[int, int]:
    '''Read the bundled interpreter ABI without launching it.'''
    bundled = Path(bin_dir) / "python3"
    versions = set()
    for pattern in ("python*.dll", "lib/libpython*.so*"):
        for library in bundled.glob(pattern):
            match = re.fullmatch(r"python([0-9])([0-9]+)\.dll|libpython([0-9]+)\.([0-9]+)\.so(?:\.[0-9.]+)?", library.name)
            if match:
                versions.add(tuple(int(part) for part in match.groups() if part))
    if len(versions) != 1:
        raise RuntimeError(f"Cannot determine a unique Cubit Python ABI under {bundled}: {sorted(versions)}")
    return versions.pop()


def runtime_environment(bin_dir: Path) -> dict[str, str]:
    """Process environment for the external Cubit daemon (ACIS DLLs on PATH)."""
    env = os.environ.copy()
    acis = Path(bin_dir).parent / 'acis/code/bin'
    env['PATH'] = os.pathsep.join((str(bin_dir), str(acis), env.get('PATH', '')))
    if os.name != "nt":
        env['LD_LIBRARY_PATH'] = os.pathsep.join(
            path for path in (str(bin_dir), str(acis), env.get('LD_LIBRARY_PATH')) if path
        )
    return env
