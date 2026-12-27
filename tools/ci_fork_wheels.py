"""Install and verify the locked CPU fork wheels in an isolated CI venv."""
import argparse
import hashlib
import importlib.metadata
import importlib.util
import json
from pathlib import Path
import platform
import shutil
import subprocess
import sys
import tempfile
import time
from http.client import HTTPException
from urllib.request import urlopen

LOCK = Path(__file__).with_name("ci_fork_wheels.json")


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def platform_lock(lock):
    machine = platform.machine().lower()
    if sys.platform == "win32" and machine in {"amd64", "x86_64"}:
        return lock
    if sys.platform == "linux" and machine == "x86_64":
        return {**lock, "wheels": lock["linux_x86_64_wheels"], "dlls": {}}
    raise RuntimeError(f"No accepted CPU wheel lock for {sys.platform}/{machine}")


def verify_installed(lock):
    site = Path(sys.prefix).resolve()
    for name in ("ngsolve", "netgen-mesher"):
        try:
            version = importlib.metadata.version(name)
        except importlib.metadata.PackageNotFoundError:
            continue
        raise RuntimeError(f"Upstream {name} {version} conflicts with the locked Radia SDK")
    for name, wheel in lock["wheels"].items():
        if importlib.metadata.version(name) != wheel["version"]:
            raise RuntimeError(f"Incorrect installed version: {name}")
    packages = {}
    for name in ("netgen", "ngsolve"):
        spec = importlib.util.find_spec(name)
        if spec is None or not spec.submodule_search_locations:
            raise RuntimeError(f"Missing package: {name}")
        directories = [Path(path).resolve() for path in spec.submodule_search_locations]
        if any(not path.is_relative_to(site) for path in directories):
            raise RuntimeError(f"{name} is outside the CI environment: {directories}")
        packages[name] = directories[0]
    for name, sha in lock["dlls"].items():
        if digest(packages["netgen"] / name) != sha:
            raise RuntimeError(f"Incorrect installed DLL: {name}")
    return lock["sources"]


def download(url, path, attempts=3):
    """Repeat a transfer that the network interrupted; the caller checks the hash."""
    for left in reversed(range(attempts)):
        try:
            with urlopen(url, timeout=60) as response, path.open("wb") as output:
                shutil.copyfileobj(response, output)
            return
        except (OSError, HTTPException) as error:
            if left == 0:
                raise
            print(f"Download interrupted ({error}); {left} attempts left", file=sys.stderr)
            time.sleep(5)


def install(lock):
    if sys.prefix == sys.base_prefix:
        raise RuntimeError("Install requires an isolated CI venv")
    with tempfile.TemporaryDirectory(prefix="radia-fork-wheels-") as tmp:
        paths = []
        for wheel in lock["wheels"].values():
            filename = wheel["filename"]
            path = Path(tmp) / filename
            download(wheel["url"], path)
            if digest(path) != wheel["sha256"]:
                raise RuntimeError(f"Incorrect wheel SHA-256: {filename}")
            paths.append(str(path))
        subprocess.run([sys.executable, "-I", "-m", "pip", "install", "--only-binary=:all:", *paths], check=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("install", "verify"))
    args = parser.parse_args()
    lock = platform_lock(json.loads(LOCK.read_text(encoding="utf-8")))
    if args.action == "install":
        install(lock)
    print(json.dumps(verify_installed(lock)))


if __name__ == "__main__":
    main()
