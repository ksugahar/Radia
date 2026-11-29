"""Distribution identities for the Radia Netgen/NGSolve SDK."""
from importlib import metadata

FORK_VERSIONS = {
    "netgen-mesher-radia": "6.2.2608.post137",
    "ngsolve-radia": "6.2.2608.post493",
}
UPSTREAM_DISTRIBUTIONS = ("netgen-mesher", "ngsolve")


def installed_version(name):
    try:
        return metadata.version(name)
    except metadata.PackageNotFoundError:
        return None


def verify_fork_distributions():
    """Check metadata before either native runtime is loaded."""
    expected = dict.fromkeys(UPSTREAM_DISTRIBUTIONS)
    expected.update(FORK_VERSIONS)
    observed = {name: installed_version(name) for name in expected}
    if observed != expected:
        def versions(values):
            return ", ".join(f"{name}={version or 'absent'}" for name, version in values.items())

        raise ImportError(
            f"Radia requires its exact Netgen/NGSolve fork SDK. "
            f"Expected {versions(expected)}; found {versions(observed)}."
        )
    return observed
