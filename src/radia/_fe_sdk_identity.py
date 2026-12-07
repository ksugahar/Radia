"""Distribution identities for the Radia Netgen/NGSolve SDK."""
from importlib import metadata
import platform
import sys

FORK_VERSIONS = {
    "netgen-mesher-radia": "6.2.2608.post2000",
    "ngsolve-radia": "6.2.2608.post2000",
}
# Pre-release wheel pair for native compatibility checks. Distribution pins
# remain with the released pair until the dependency release is adopted.
SERIES_VERSIONS = {
    "netgen-mesher-radia": "6.2.2608.post140.dev0",
    "ngsolve-radia": "6.2.2608.post523.dev0",
}
FLOW2_INTEL_VERSIONS = {
    "netgen-mesher-radia": "6.2.2608.post2001",
    "ngsolve-radia": "6.2.2608.post2001",
}
FLOW2_NETGEN_VERSION = "6.2.2608+radia.e7309812"
FLOW2_NGSOLVE_VERSION = "6.2.2608+radia.0e9c9710e"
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
    accepted = []
    if (x86_64 and sys.platform in {"win32", "linux"}) or (
        sys.platform == "linux" and architecture == "aarch64"
    ):
        accepted.append(FORK_VERSIONS)
    if x86_64 and sys.platform in {"win32", "linux"}:
        accepted.append(SERIES_VERSIONS)
    if sys.platform == "linux" and x86_64:
        accepted.append(FLOW2_INTEL_VERSIONS)
    if sys.platform == "linux" and (x86_64 or architecture == "aarch64"):
        accepted.append({
            "netgen-mesher-radia": FLOW2_NETGEN_VERSION,
            "ngsolve-radia": FLOW2_NGSOLVE_VERSION + (".cpu" if x86_64 else ".cuda"),
        })

    upstream_absent = dict.fromkeys(UPSTREAM_DISTRIBUTIONS)
    observed = {name: installed_version(name) for name in (*upstream_absent, *FORK_VERSIONS)}
    expected = [upstream_absent | pair for pair in accepted]
    if observed not in expected:
        def versions(values):
            return ", ".join(f"{name}={version or 'absent'}" for name, version in values.items())

        supported = " or ".join(map(versions, expected)) or "no qualified SDK"
        raise ImportError(
            f"Radia requires its exact Netgen/NGSolve fork SDK on {sys.platform}/{architecture}. "
            f"Expected {supported}; found {versions(observed)}."
        )
    return observed
