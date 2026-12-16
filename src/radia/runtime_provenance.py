"""Provenance for a calculation produced by the imported Radia runtime."""

from hashlib import file_digest
from importlib import metadata
import json
from pathlib import Path
import re
from urllib.parse import urlsplit


def RuntimeProvenance():
    """Identify the installed wheel when recorded by pip, else the native module."""
    import radia
    from radia import _radia_pybind

    package = Path(radia.__file__).resolve()
    direct = {}
    try:
        dist = metadata.distribution("radia")
        # A source tree can shadow an unrelated installed distribution.
        if dist.locate_file("radia/__init__.py").resolve() == package:
            direct = json.loads(dist.read_text("direct_url.json") or "{}")
    except (metadata.PackageNotFoundError, ValueError):
        pass

    wheel_sha = direct.get("archive_info", {}).get("hashes", {}).get("sha256", "")
    is_wheel = urlsplit(direct.get("url", "")).path.lower().endswith(".whl")
    if is_wheel and re.fullmatch(r"[0-9a-f]{64}", wheel_sha):
        artifact_sha = wheel_sha
        artifact_kind = "wheel"
    else:
        with Path(_radia_pybind.__file__).open("rb") as stream:
            artifact_sha = file_digest(stream, "sha256").hexdigest()
        artifact_kind = "extension"

    vcs = direct.get("vcs_info", {})
    source_sha = vcs.get("commit_id") if vcs.get("vcs") == "git" else None
    return {
        "radia_version": radia.__version__,
        "radia_file": str(package),
        "radia_artifact_sha256": artifact_sha,
        "radia_artifact_kind": artifact_kind,
        "radia_source_sha": source_sha,
    }


def WithRuntimeProvenance(solve):
    """Stamp successful panel results inside the panel's error boundary."""
    def run(args):
        result = solve(args)
        if "error" not in result and result.get("status") != "error":
            result.update(RuntimeProvenance())
        return result

    return run
