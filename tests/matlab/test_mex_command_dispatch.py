"""Guards: MATLAB gateway command literals resolve to native dispatch entries."""

import json
import re
from collections import defaultdict
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
NATIVE = ROOT / "packages/radia-simulink/native/cpu_mex"
MATLAB_ROOTS = (
    "packages/radia-simulink",
    "tests/matlab",
    "validation_test",
)
COMMAND = r"[A-Za-z][\w]*(?:\.[A-Za-z_]\w*)+"
CALL = re.compile(
    rf"""\b(?:callMex|radia_mex)\s*\(\s*(?:\.\.\.[^\n]*\n\s*)*
    (?P<quote>['"])(?P<name>{COMMAND})(?P=quote)\s*(?:,|\))""",
    re.VERBOSE,
)
ROUTE = re.compile(rf'(?:\bcommand\s*==\s*|\{{\s*)"({COMMAND})"')


MANIFEST = ROOT / "packages/radia-simulink/mex_command_manifest.json"
NATIVE_STATUSES = {"gateway_diagnostic", "implemented_unverified", "validated_development"}
DEFERRED_STATUSES = {"pending_decision", "waiting_core_fix", "waiting_r5_build_route"}


def manifest_commands():
    manifest = json.loads(MANIFEST.read_text(encoding="utf-8"))
    assert manifest["schema_version"] == 2
    commands = {}
    for row in manifest["commands"]:
        name = row["native_command"]
        assert re.fullmatch(COMMAND, name), name
        assert name not in commands, f"Duplicate manifest command: {name}"
        assert row["status"] in NATIVE_STATUSES | DEFERRED_STATUSES, row
        commands[name] = row
    return commands


def dispatch_names(read_source):
    names = set()
    for filename in ("gateway.cpp", "ngsolve_route_tables.inc"):
        names.update(ROUTE.findall(read_source(filename)))
    return names


def matlab_calls(commands):
    callers = defaultdict(set)
    for directory in MATLAB_ROOTS:
        for path in (ROOT / directory).rglob("*.m"):
            source = path.read_text(encoding="utf-8-sig")
            for match in CALL.finditer(source):
                line = source.count("\n", 0, match.start()) + 1
                callers[match["name"]].add(f"{path.relative_to(ROOT).as_posix()}:{line}")
    for name, row in commands.items():
        if path := row.get("constructed_by"):
            assert (ROOT / path).is_file(), path
            callers[name].add(path)
    return callers


def test_matlab_commands_have_native_routes():
    commands = manifest_commands()
    callers = matlab_calls(commands)
    dispatched = dispatch_names(lambda name: (NATIVE / name).read_text(encoding="utf-8"))
    inventory = callers.keys() | dispatched
    assert commands.keys() == inventory, (
        f"Undeclared commands: {sorted(inventory - commands.keys())}; "
        f"Stale commands: {sorted(commands.keys() - inventory)}"
    )
    expected = {name for name, row in commands.items() if row["status"] in NATIVE_STATUSES}
    missing = expected - dispatched
    unexpected = dispatched - expected
    assert not (missing or unexpected), "\n".join(
        [f"Deferred commands with routes: {sorted(unexpected)}", "Missing commands and callers:"]
        + [f"{name}: {', '.join(sorted(callers[name]))}" for name in sorted(missing)]
    )
