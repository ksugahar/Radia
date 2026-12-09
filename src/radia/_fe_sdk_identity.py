"""Distribution identities for the Radia Netgen/NGSolve SDK."""
from importlib import metadata
import platform
import sys

FORK_VERSIONS = {
    "netgen-mesher-radia": "6.2.2608.post2003",
    "ngsolve-radia": "6.2.2608.post2003",
}
UPSTREAM_DISTRIBUTIONS = ("netgen-mesher", "ngsolve")


def installed_version(name):
    try:
        return metadata.version(name)
    except metadata.PackageNotFoundError:
        return None


def verify_fork_distributions():
    """Check metadata before either native runtime is loaded."""
    architecture = platform.machine().lower()
    x86_64 = architecture in {"amd64", "x86_64"}
    supported_platform = (x86_64 and sys.platform == "win32") or (
        sys.platform == "linux" and (x86_64 or architecture == "aarch64")
    )
    upstream_absent = dict.fromkeys(UPSTREAM_DISTRIBUTIONS)
    observed = {name: installed_version(name) for name in (*upstream_absent, *FORK_VERSIONS)}
    expected = upstream_absent | FORK_VERSIONS
    if not supported_platform or observed != expected:
        def versions(values):
            return ", ".join(f"{name}={version or 'absent'}" for name, version in values.items())

        supported = versions(expected) if supported_platform else "no qualified SDK"
        raise ImportError(
            f"Radia requires its exact Netgen/NGSolve fork SDK on {sys.platform}/{architecture}. "
            f"Expected {supported}; found {versions(observed)}."
        )
    return observed
