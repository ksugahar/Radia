"""Guards: MATLAB gateway command literals resolve to native dispatch entries."""

import re
from collections import defaultdict
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
NATIVE = ROOT / "packages/radia-simulink/native/cpu_mex"
MATLAB_ROOTS = (
    "packages/radia-simulink/matlab",
    "tests/matlab",
    "validation_test/ngsolve_matlab_parity",
)
COMMAND = r"[A-Za-z][\w]*(?:\.[A-Za-z_]\w*)+"
CALL = re.compile(
    rf"""\b(?:callMex|radia_mex)\s*\(\s*(?:\.\.\.[^\n]*\n\s*)*
    (?P<quote>['"])(?P<name>{COMMAND})(?P=quote)\s*(?:,|\))""",
    re.VERBOSE,
)
ROUTE = re.compile(rf'(?:\bcommand\s*==\s*|\{{\s*)"({COMMAND})"')


def dispatch_names(read_source):
    names = set()
    for filename in ("gateway.cpp", "ngsolve_adapter.cpp"):
        names.update(ROUTE.findall(read_source(filename)))
    return names


def matlab_calls():
    callers = defaultdict(set)
    for directory in MATLAB_ROOTS:
        for path in (ROOT / directory).rglob("*.m"):
            source = path.read_text(encoding="utf-8-sig")
            for match in CALL.finditer(source):
                line = source.count("\n", 0, match.start()) + 1
                callers[match["name"]].add(f"{path.relative_to(ROOT).as_posix()}:{line}")
    return callers


def test_matlab_ngsolve_commands_have_native_routes():
    callers = {
        name: locations for name, locations in matlab_calls().items()
        if name.startswith(("ngsolve.", "sparsesolv."))
    }
    dispatched = dispatch_names(lambda name: (NATIVE / name).read_text(encoding="utf-8"))
    assert callers, "Expected NGSolve and SparseSolv MATLAB call sites"
    missing = {name: sorted(callers[name]) for name in sorted(callers.keys() - dispatched)}
    assert not missing, "\n".join(
        [f"Actual dispatch names: {sorted(dispatched)}",
         f"Expected MATLAB command names: {sorted(callers)}",
         "Missing commands and callers:"]
        + [f"{name}: {', '.join(paths)}" for name, paths in missing.items()]
    )
