"""Verify wheel archive provenance and integrity of the CMake config files."""

import base64
import hashlib
import importlib.metadata
import json
from pathlib import Path
import re
import sys
import sysconfig


def verify(distribution_name, module, config_name, expected_hash):
    if not re.fullmatch(r"[0-9a-f]{64}", expected_hash):
        raise ValueError(f"{distribution_name} requires a recorded wheel SHA-256")
    site = Path(sysconfig.get_path("purelib")).resolve()
    distribution = importlib.metadata.distribution(distribution_name)
    if distribution.version != "6.2.2608.post2003":
        raise ValueError(f"{distribution_name} requires version 6.2.2608.post2003")
    if distribution.locate_file("").resolve() != site:
        raise ValueError(f"{distribution_name} must be installed in the selected venv")
    provenance = json.loads(distribution.read_text("direct_url.json") or "{}")
    installed_hash = provenance.get("archive_info", {}).get("hashes", {}).get("sha256")
    if installed_hash != expected_hash:
        raise ValueError(f"{distribution_name} wheel SHA-256 differs from the selected archive")
    relative_dir = f"{module}/cmake"
    configs = {
        entry.as_posix(): entry.hash
        for entry in distribution.files or ()
        if entry.as_posix().startswith(relative_dir + "/") and entry.suffix == ".cmake"
    }
    directory = site / relative_dir
    actual = {file.relative_to(site).as_posix() for file in directory.rglob("*.cmake")}
    if f"{relative_dir}/{config_name}" not in configs or actual != configs.keys():
        raise ValueError(f"{distribution_name} CMake config inventory differs from wheel RECORD")
    for relative, recorded in configs.items():
        file = site / relative
        digest = base64.urlsafe_b64encode(hashlib.sha256(file.read_bytes()).digest())
        if (not file.resolve().is_relative_to(directory) or recorded is None
                or recorded.mode != "sha256" or recorded.value != digest.decode().rstrip("=")):
            raise ValueError(f"Modified wheel CMake config: {relative}")


if __name__ == "__main__":
    if sys.prefix == sys.base_prefix:
        raise SystemExit("MATLAB wheel builds require an isolated Python venv")
    try:
        verify("ngsolve-radia", "ngsolve", "NGSolveConfig.cmake", sys.argv[1])
        verify("netgen-mesher-radia", "netgen", "NetgenConfig.cmake", sys.argv[2])
    except (OSError, ValueError) as exc:
        raise SystemExit(str(exc)) from exc
