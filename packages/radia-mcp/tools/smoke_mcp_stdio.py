"""Exercise a radia-mcp server through the real stdio MCP transport.

This is intentionally a protocol probe, not an import test.  It verifies the
same initialize -> tools/list -> status tools/call path used by an MCP client,
including annotations, structured status output, and loaded-source provenance.
"""

from __future__ import annotations

import argparse
import asyncio
import json
import os
from pathlib import Path
import subprocess
import sys
from typing import Any

from mcp import ClientSession, StdioServerParameters
from mcp.client.stdio import stdio_client
from mcp.types import Implementation

from radia_mcp.guide.catalog import CATALOG


_PROBE_CLIENT = {
    "name": "cae-lab-radia-contract-probe",
    "title": "CAE-AI Lab Runtime Contract Probe",
    "version": "1.0",
}


def _probe_artifact() -> dict[str, Any]:
    return {
        "schema": "cae-ai-lab.solver-artifact-identity.v1",
        "artifact_id": "protocol-probe-001",
        "created_at_utc": "2026-09-03T00:00:00Z",
        "producer": {"name": "protocol-probe", "version": "1.0"},
        "solver": {"name": "analytical-fixture", "version": "1.0"},
        "status": "complete",
        "coordinate_system": "cartesian-right-handed",
        "unit_system": "SI",
        "input_sha256": "a" * 64,
        "result_sha256": "b" * 64,
        "total_compute_seconds": 0.01,
        "timing_breakdown_s": {"verify": 0.01},
    }


def _status_payload(result: Any) -> dict[str, Any]:
    structured = result.model_dump(by_alias=True).get("structuredContent")
    if isinstance(structured, dict):
        return structured
    for item in getattr(result, "content", ()):
        text = getattr(item, "text", None)
        if not text:
            continue
        try:
            parsed = json.loads(text)
        except (TypeError, ValueError):
            continue
        if isinstance(parsed, dict):
            return parsed
    raise AssertionError("status tools/call returned no structured JSON object")


async def _probe_server(short_name: str, installed_wheel: bool = False) -> dict[str, Any]:
    info = CATALOG[short_name]
    subpackage = str(info["subpackage"])
    conventional_status_name = (
        subpackage.removeprefix("radia_mcp.") + "_status"
    )
    environment = os.environ.copy()
    environment["RADIA_MCP_CALL_LOG"] = "0"
    if installed_wheel:
        environment.pop("RADIA_MCP_HOT_RELOAD", None)
    else:
        # The development lane must probe THIS checkout. Without this the
        # probe imports whatever radia_mcp the interpreter has installed,
        # so a tool added here reads as "missing" from the server. The
        # wheel lane is unaffected: it runs with -I, which ignores
        # PYTHONPATH and must resolve under the installation root.
        local_src = str(Path(__file__).resolve().parents[1] / "src")
        inherited = environment.get("PYTHONPATH", "")
        environment["PYTHONPATH"] = os.pathsep.join(
            part for part in (local_src, inherited) if part
        )
    parameters = StdioServerParameters(
        command=sys.executable,
        args=[
            "-I" if installed_wheel else "-s", "-m", "radia_mcp.maintenance", "serve", short_name,
        ],
        env=environment,
    )
    artifact_gate = None
    async with stdio_client(parameters) as (read_stream, write_stream):
        async with ClientSession(
            read_stream,
            write_stream,
            client_info=Implementation(**_PROBE_CLIENT),
        ) as session:
            initialized = (await session.initialize()).model_dump(by_alias=True)
            listed = await session.list_tools()
            by_name = {tool.name: tool for tool in listed.tools}
            status_tools = [
                tool.name
                for tool in listed.tools
                if (tool.meta or {}).get("caeai.control_plane") == "status"
            ]
            if info.get("kind") == "capability-pack" and "capability_pack_status" in by_name:
                status_name = "capability_pack_status"
            elif len(status_tools) == 1:
                status_name = status_tools[0]
            elif conventional_status_name in by_name:
                status_name = conventional_status_name
            else:
                raise AssertionError(
                    f"{short_name}: could not identify one status tool; "
                    f"marked={status_tools}, conventional="
                    f"{conventional_status_name}"
                )
            incomplete = []
            for name, tool in by_name.items():
                annotations = tool.annotations
                wire_annotations = annotations.model_dump(by_alias=True) if annotations is not None else {}
                if any(wire_annotations.get(key) is None for key in (
                    "readOnlyHint", "destructiveHint", "idempotentHint", "openWorldHint",
                )):
                    incomplete.append(name)
            if incomplete:
                raise AssertionError(
                    f"{short_name}: incomplete tool annotations: {incomplete}"
                )
            called = await session.call_tool(status_name, {})
            if called.model_dump(by_alias=True).get("isError"):
                raise AssertionError(f"{short_name}: status tools/call failed")
            payload = _status_payload(called)
            called_again = await session.call_tool(status_name, {})
            if called_again.model_dump(by_alias=True).get("isError"):
                raise AssertionError(
                    f"{short_name}: second status tools/call failed"
                )
            payload_again = _status_payload(called_again)
            if short_name == "radia-mcp.guide":
                gate_name = "radia_mcp_validate_solver_artifact"
                if gate_name not in by_name:
                    raise AssertionError(f"{short_name}: artifact gate missing")
                accepted = await session.call_tool(
                    gate_name, {"artifact": _probe_artifact()}
                )
                stale = _probe_artifact()
                stale["result_sha256"] = "stale"
                rejected = await session.call_tool(
                    gate_name, {"artifact": stale}
                )
                accepted_payload = _status_payload(accepted)
                prefix, _, report = rejected.content[0].text.partition("\n")
                if not rejected.is_error or not prefix.startswith("radia:validation:failed "):
                    raise AssertionError("meta: stale artifact did not return a validation tool error")
                rejected_payload = json.loads(report)
                if not accepted_payload.get("accepted"):
                    raise AssertionError("meta: complete artifact was rejected")
                if rejected_payload.get("accepted"):
                    raise AssertionError("meta: stale artifact was accepted")
                artifact_gate = {
                    "positive": accepted_payload.get("status"),
                    "negative": rejected_payload.get("status"),
                }

    if payload.get("schema") != "radia-mcp.server-status.v2":
        raise AssertionError(f"{short_name}: unexpected status schema")
    contract = payload.get("runtime_contract", {})
    if not contract.get("complete"):
        raise AssertionError(f"{short_name}: incomplete runtime contract")
    maturity = contract.get("capability_maturity", {})
    if sum(int(value) for value in maturity.values()) != len(by_name):
        raise AssertionError(f"{short_name}: incomplete maturity metadata")
    if contract.get("invalid_maturity"):
        raise AssertionError(f"{short_name}: invalid maturity metadata")
    if contract.get("artifact_identity_contract", {}).get(
        "canonical_container"
    ) != ".hdf5":
        raise AssertionError(f"{short_name}: artifact contract missing")
    connection = payload_again.get("client_connection", {})
    if connection.get("connection_count") != 1:
        raise AssertionError(
            f"{short_name}: client identity was not captured exactly once"
        )
    if connection.get("latest") != _PROBE_CLIENT:
        raise AssertionError(
            f"{short_name}: client identity differs from initialize payload"
        )
    provenance = payload.get("runtime_provenance", {})
    module_file = provenance.get("module_file")
    if not module_file:
        raise AssertionError(f"{short_name}: status omitted module_file")
    if not provenance.get("module_sha256_at_registration"):
        raise AssertionError(
            f"{short_name}: status omitted registration-time module hash"
        )
    if not provenance.get("module_file_sha256"):
        raise AssertionError(f"{short_name}: status omitted current module hash")
    if provenance.get("source_changed_since_registration"):
        raise AssertionError(
            f"{short_name}: server.py changed after this process registered"
        )
    if contract.get("n_tools") != len(by_name):
        raise AssertionError(
            f"{short_name}: status/list tool-count mismatch "
            f"({contract.get('n_tools')} != {len(by_name)})"
        )
    distribution = provenance.get("distribution", {})
    distribution_version = distribution.get("version")
    if (
        distribution_version
        and distribution_version != "unknown"
        and initialized['serverInfo']['version'] != distribution_version
    ):
        raise AssertionError(
            f"{short_name}: server version {initialized['serverInfo']['version']} "
            f"does not match distribution {distribution_version}"
        )
    if initialized['serverInfo']['name'] != short_name:
        raise AssertionError(
            f"{short_name}: serverInfo.name {initialized['serverInfo']['name']!r} "
            f"differs from its catalog key"
        )
    return {
        "server": short_name,
        "server_name": initialized['serverInfo']['name'],
        "server_version": initialized['serverInfo']['version'],
        "protocol_version": initialized.get("protocolVersion"),
        "n_tools": len(by_name),
        "status_tool": status_name,
        "module_file": module_file,
        "module_sha256_at_registration": provenance.get(
            "module_sha256_at_registration"
        ),
        "module_file_sha256": provenance.get("module_file_sha256"),
        "source_changed_since_registration": provenance.get(
            "source_changed_since_registration"
        ),
        "distribution": distribution,
        "reload_tools": sorted(name for name in by_name if name.endswith("_reload_code")),
        "mcp_sdk_version": provenance.get("mcp_sdk_version"),
        "structured_status": bool(
            by_name[status_name].model_dump(by_alias=True).get("outputSchema")
        ),
        "client_connection": connection,
        "capability_maturity": maturity,
        "artifact_gate": artifact_gate,
    }


def probe_server(short_name: str, timeout: float = 60.0, *, installed_wheel: bool = False) -> dict[str, Any]:
    """Synchronously probe one catalog server through stdio."""
    if short_name not in CATALOG:
        raise KeyError(f"unknown server {short_name!r}")
    if "entry_point" not in CATALOG[short_name]:
        raise KeyError(f"{short_name!r} is a composed domain, not a launchable server")
    return asyncio.run(asyncio.wait_for(_probe_server(short_name, installed_wheel), timeout))


def run_selftest(short_name: str, timeout: float, *, installed_wheel: bool = False) -> None:
    """Use the existing maintenance launcher; failure/timeout never becomes a skip."""
    result = subprocess.run(
        [sys.executable, "-I" if installed_wheel else "-s", "-m",
         "radia_mcp.maintenance", "serve", short_name, "--selftest"],
        capture_output=True, text=True, encoding="utf-8", errors="replace",
        timeout=timeout, check=False,
    )
    if result.returncode:
        raise AssertionError(f"{short_name}: selftest failed ({result.returncode}): "
                             f"{result.stdout[-2000:]}\n{result.stderr[-2000:]}")


def check_wheel_result(result: dict[str, Any], root: str) -> None:
    if not _is_below(result["module_file"], root):
        raise AssertionError(f"{result['server']}: module outside installed wheel root")
    if result.get("distribution", {}).get("editable") is not False:
        raise AssertionError(f"{result['server']}: wheel registration is not verified noneditable")
    if result.get("reload_tools"):
        raise AssertionError(f"{result['server']}: installed wheel exposes reload tools")


def _is_below(path: str, root: str) -> bool:
    try:
        Path(path).resolve().relative_to(Path(root).resolve())
        return True
    except (OSError, ValueError):
        return False


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser()
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--server", choices=sorted(CATALOG))
    group.add_argument("--all", action="store_true")
    parser.add_argument("--timeout", type=float, default=60.0)
    parser.add_argument("--selftest", action="store_true", help="Also run every selected server's --selftest.")
    parser.add_argument("--installed-wheel", action="store_true", help="Use isolated Python and require noneditable provenance and no reload tools.")
    parser.add_argument(
        "--expect-module-root",
        help="Fail unless each loaded server module is below this directory.",
    )
    args = parser.parse_args(argv)
    if args.installed_wheel:
        import radia_mcp

        if not args.expect_module_root:
            parser.error("--installed-wheel requires --expect-module-root")
        if not _is_below(radia_mcp.__file__, args.expect_module_root):
            raise AssertionError("probe itself imported radia_mcp outside the installed wheel root")

    selected = (sorted(k for k, v in CATALOG.items() if v.get("entry_point"))
                if args.all else [args.server])
    results = []
    for name in selected:
        result = probe_server(name, timeout=args.timeout, installed_wheel=args.installed_wheel)
        if args.expect_module_root and not _is_below(
            result["module_file"], args.expect_module_root
        ):
            raise AssertionError(
                f"{name}: loaded {result['module_file']}, expected below "
                f"{args.expect_module_root}"
            )
        if args.installed_wheel:
            check_wheel_result(result, args.expect_module_root)
        if args.selftest:
            run_selftest(name, args.timeout, installed_wheel=args.installed_wheel)
            result["selftest"] = "passed"
        results.append(result)
        print(
            f"OK {name}: {result['n_tools']} tools, "
            f"MCP {result['protocol_version']}",
            file=sys.stderr,
        )
    print(json.dumps(results, ensure_ascii=False, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
