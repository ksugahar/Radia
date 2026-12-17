"""Select the Radia import root for test processes."""

import os
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
SOURCE_ROOT = REPO_ROOT / "src"


def installed_wheel():
    return os.environ.get("RADIA_TEST_INSTALLED_WHEEL") == "1"


def radia_package_dir():
    import radia

    return Path(radia.__file__).resolve().parent


def radia_subprocess_env():
    env = os.environ.copy()
    if installed_wheel():
        env.pop("PYTHONPATH", None)
    else:
        env["PYTHONPATH"] = str(SOURCE_ROOT)
    return env


def isolated_radia_script(script):
    """Add the dev source root explicitly for a child started with -I."""
    if installed_wheel():
        return script
    return f"import sys\nsys.path.insert(0, {str(SOURCE_ROOT)!r})\n" + script
