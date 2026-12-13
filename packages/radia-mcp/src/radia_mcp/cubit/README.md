# `radia_mcp.cubit` — Cubit mesh scripting MCP server

Netgen `.vol` is the only mesh output; the checked `.vol` and its contract are the solver label/topology authority.

The production `core` profile exposes the operating workflows directly and
groups fine-grained scenario/identity checks behind `cubit_validation_catalog`
and `cubit_validation_run`. The underlying Python checks remain independently
testable.
Production-grade workflow for Coreform Cubit hex/tet meshing via
Python (`cubit.cmd`), STEP import, NGSolve `.vol` export with the
canonical `check-vol` gate, a headless Cubit driven through Coreform's
official RPC (`clarox -nographics -rpcport` + `cubitc`), and
the Sugahara lab's curated Cubit knowledge corpus.

The live `tools/list` response is authoritative. Use `cubit_status` for runtime
identity and `cubit_docs(topic="all")` for documentation discovery; no Radia
catalog or installation is required. For an
offline local snapshot only, run `scripts/gen_tools_doc.py`; its output is not
version-controlled.

## Quick start

```bash
pip install radia-mcp
radia-mcp serve cubit-mcp              # stdio server
radia-mcp serve cubit-mcp --selftest   # lightweight self-test
```

This server and the curved `.vol` worker
belong to `radia_mcp.cubit`; the server does not import `radia`. Curved
`.vol` export: `cubit_export_vol` plays the journal in an isolated external Python
(`-I -B`) that loads the matched Netgen/NGSolve runtime and headless Cubit.
It calls `radia.cubit_to_netgen` from the Radia wheel and saves the result
with Netgen's `Mesh.Save`.
`check-vol` is the `radia` console script (`radia.vol_check`).

Cubit failure logs and documentation caches use `CUBIT_MCP_STATE_DIR`, or the
platform's radia-mcp state directory by default.
Existing Radia state is not deleted or migrated automatically.

Electromagnetic modeling helpers use neutral domain names and explicit
Cubit or build123d backends. Reference commercial-solver brands do not belong
in repository API names, docs, tests, or commit messages. Existing STEP exchange
and named-solid/history checks are interoperability, not vendor API compatibility.
Any adapter must
declare supported operations and test their Cubit meaning; unsupported
operations fail explicitly, without substituting an unrelated CAD backend.
LLM execution is headless: the server starts its own `clarox -nographics`
RPC server and never opens a window or attaches to a user's Cubit. Radia topology workflows may consume this package in the other direction.

Client setup (stdio transport; the server needs no network port):

```bash
# Claude Code
claude mcp add cubit -- radia-mcp serve cubit-mcp
# remove again with: claude mcp remove cubit
```

```json
// Claude Desktop / VS Code (mcp.json style)
{ "mcpServers": { "cubit": { "command": "radia-mcp", "args": ["serve", "cubit-mcp"] } } }
```

Environment knobs:

| Variable | Effect |
|---|---|
| `CUBIT_BIN_DIR` / `CUBIT_INSTALL_DIR` | Override Coreform Cubit install discovery |
| `CUBIT_MCP_TOOL_PROFILE=full` | Expose individual validation tools for debugging; production defaults to `core` |
| `CUBIT_MCP_CUBIT_GATES=0` | In the `full` profile, additionally hide direct `*_gate` tools |
| `CUBIT_MCP_EAGER=1` | Start the Cubit session in the background at server startup (hides the 30+ s first-call cost) |
| `CUBIT_MCP_CUBIT_CALL_LOG=0` | Disable the all-calls JSONL log (`<state_dir>/logs/cubit_tool_calls.jsonl`) |

One-shot environment preparation (license warmup + full doctor report,
exit 1 when problems are found):

```bash
radia-mcp serve cubit-mcp --setup
```

First stop when anything misbehaves: `cubit_doctor()` — a read-only
one-shot diagnosis of install discovery, license cache, export-worker
readiness (ngsolve/netgen importable), the official RPC server and client in the
install, this process's server and its log tail, and check-vol dependencies.

Then in a session:

```
> cubit_status()                            # live capability list
> cubit_exec(['import step "coil.step" heal'])        # headless RPC server
> cubit_python('print(cubit.get_entities("volume"))')  # probe, don't guess
> cubit_api_help("bounding box")                      # official RPC API reference
> cubit_mesh_auto(step_path="coil.step")    # scheme-ladder auto mesh
> cubit_check_vol(vol_path="coil.vol")      # canonical check-vol gate
```

## Tool families

| Family | Examples |
|---|---|
| **Headless RPC server** | `cubit_exec`, `cubit_exec_safely`, `cubit_python`, `cubit_rpc`, `cubit_api_help`, `cubit_session_status`, `cubit_session_shutdown` |
| **Environment** | `cubit_doctor` (one-shot install/license/RPC/worker diagnosis) |
| **Headless batch** | `cubit_batch_try`, `cubit_mesh_auto` |
| **Mesh race (variant exploration)** | `cubit_mesh_race`, `cubit_mesh_race_smart[_async]`, `cubit_mesh_race_review[_async]`, `cubit_mesh_race_status`, `cubit_mesh_apply_choice`, `cubit_curate_learned_recipes` |
| **Export / .vol gates** | `cubit_export_vol` (`radia.cubit_to_netgen`, isolated worker), `cubit_check_vol` (canonical check-vol), `cubit_vol_inventory`, `cubit_mixed_order_series_gate`, and focused scenario gates (`*_gate`) |
| **Diagnostics** | `cubit_mesh_diagnose`, `cubit_suggest_next`, `cubit_recent_failures`, `cubit_diagnostics_guide` |
| **Lint** | `lint_cubit_script`, `lint_cubit_directory`, `cubit_audit_summary`, `get_lint_rules`, `generate_cubit_script` |
| **Knowledge** | `cubit_ask`, `cubit_lookup`, `cubit_docs`, `cubit_forum_tips`, `cubit_web_docs`, `cubit_examples[_refresh]`, `netgen_workflow_guide`, `netgen_code_example` |
| **Status / meta** | `cubit_status` |

Run `cubit_status()` for the live, definitive list.

MCP unit tests live under `tests/cubit_mcp` and require `pytest` and `psutil`.
Their session teardown checks for surviving test-owned `clarox -nographics -rpcport` servers without
terminating any process; pre-existing and unrelated runners are excluded.
Missing process-inspection support fails rather than reporting a clean session.

## Headless RPC architecture

```
Claude Code (MCP client)
    → cubit-mcp (system Python 3.12)
        → bin/cubitc (Coreform's official client, run with -I)
            → clarox -nographics -nojournal -noinitfile -rpcport N
              (started by this process, fresh CUBIT_GUI_SERVER_AUTH_KEY)
                → cubit.cmd(...) / probe_ops.py / official cubit.* RPC methods
```

Coreform's official route (Cubit 2026.8 or newer) owns the transport;
`session.py` only starts, addresses and stops one server per MCP process.
The install is found by `radia.cubit_locator` (newest install unless
`CUBIT_BIN_DIR`/`CUBIT_INSTALL_DIR` say otherwise). `cubit_batch_try` /
`cubit_mesh_auto` start fresh disposable servers for dry-runs.
`cubit_check_vol` needs **no Cubit at all** — it runs the
`radia.vol_check` engine (NGSolve) in the server's Python 3.12.

- **Process-owned**: never attaches to a user's Cubit or a GUI RPC server.
  On Windows a kill-on-close Job Object binds the server to its client.
- **No transparent replay**: a lost reply leaves the command outcome unknown;
  a server that exited reports lost geometry instead of restarting silently.
  Save `.cub5` files (`save as ... overwrite`, `open`) for explicit restoration.
- **Errors carry `kind`**, Cubit's own ERROR lines and the server log tail.
- **Every tool is annotation-classified** (read-only / read-only+web /
  file-writing / session-destructive presets) so MCP clients can gate
  permissions correctly.

## Lab-specific workflows

This server encodes the Sugahara lab's hard-won Cubit usage rules
(see `CLAUDE.md` "Cubit Block/Sideset Label Convention",
"Journal File Portability Policy", "AI-Driven Cubit: Probe, Don't
Guess", "Mesh Export Consistency Check Policy"):

1. **Never hardcode entity IDs** — `lint_cubit_script` flags them.
   Use `get_last_id()` + geometric predicates.
2. **Probe before classifying** — `cubit_python` with Cubit's getters
   (`get_entities`, `get_bounding_box`, `get_volume_volume`) returns the
   real centroids, extents and measures; derive classification predicates
   from the printed values, never from a-priori reasoning about the `.jou`.
3. **Separate blocks for material vs boundary** —
   the label audit (`label_audit.py`) checks the live session: mixed
   volume+surface blocks (label LOST on export), unnamed blocks,
   casefold collisions, non-snake-case names.
4. **Every solver-bound `.vol` passes check-vol** —
   `cubit_check_vol(vol_path, contract=..., strict_labels=True,
   report_json=...)` before any solver / Simulink initialization.

## Knowledge corpus shipped

- **Coreform Cubit official help** (curated index + `cubit_web_docs`)
- **Cubit Discourse forum tips** (`cubit_forum_tips`)
- **Coreform webinars** (`knowledge/coreform_webinars.py`)
- **Cubit RPC API reference**: Coreform's own (`cubitc --help-api`, `cubit_api_help`)
- **Bundled solver-ready example** at `samples/solver_ready_sample.jou`

## Driving policy: LLM execution is always headless

Lab policy (revised 2026-09-10): agents drive Cubit through **APREPRO + Python on
the headless/batch route** — `.jou` playback, `cubit_batch_try`,
`cubit_mesh_auto`, the headless official RPC server. That is the primary path for
mesh generation, exports, gates, and validation, and it must never
require a GUI window. MCP tools never launch or attach to the Cubit GUI.
Visual inspection uses exported artifacts, not a hidden GUI transport.
Human GUI use and the single explicitly scoped toolbar/rendering release test
are separate workflows outside this server.

## When to use this vs Cubit GUI

| Task | This server | Cubit GUI |
|---|---|---|
| Reproducible mesh from STEP | ✅ | (manual) |
| Mesh-quality probing | ✅ | (manual) |
| Cross-version `.jou` | ✅ (lint) | (no help) |
| `.vol` gate before solver | ✅ (`cubit_check_vol`) | ❌ |
| Single-shot mesh you'll never re-do | ❌ overkill | ✅ |
| Visual debugging | Inspect the exported `.vol` | ✅ |
| License-saving batch runs | ✅ (`-batch -nographics`) | ❌ |

## Licensing boundary and data collection

- This server drives **your own licensed Coreform Cubit install**: it
  ships no Cubit binaries and no license/credentials, and must not be
  used to share one Cubit license between users (Coreform RLM licensing
  is per-user; each user activates their own seat).
- The persistent session and headless batch runs each consume a license
  seat while alive.
- **This server sends no usage data anywhere.** The only records are
  current-process diagnostics and Cubit-owned local failure/call logs.

## Cross-server API compatibility (cubit ↔ build123d ↔ external CAD)

`cubit-mcp` owns its private hardening implementation
(`radia_mcp.common.server_hardening`: annotation presets, error-kind
contract, gate hiding, all-calls JSONL log). Cross-server interoperability uses
an explicit **probe contract**, not a shared runtime dependency:

| Concept | build123d (CAD side) | Cubit (mesh side) | History-based CAD |
|---|---|---|---|
| Replayable history | the Python script | Cubit-native `.jou` (`record "file"`, APREPRO retained) | history list |
| Named bodies | `part.label` → STEP names | entity names → blocks | component/solid names |

Both `entities` probes emit the SAME core keys per body —
`{id, centroid, bbox_min, bbox_max, extent, volume}` (faces:
`{id, center, bbox_min, bbox_max, extent, area}`) — locked by
`PROBE_SOLID_CORE_KEYS` / `PROBE_FACE_CORE_KEYS` in
`radia_mcp.common.server_hardening` and the
`test_b3d_cubit_probe_compat.py` contract test, so an agent can author a
labeled STEP, mesh it, and compare per-body volumes/centroids directly
(verified end-to-end: identical to 2e-16 relative on a 2-solid
assembly). External-CAD evidence rows connect through the
build123d volume-crosscheck tools with mandatory units.

## Cross-references

- `mcp-server-build123d` — Pythonic OCCT front-end → STEP → Cubit
- `mcp-server-fem` — FEM formulations consuming the resulting `.vol`
- `check-vol` (Radia console script) - strict `.vol` label and runtime gate

## Source

- `server.py` - tool registration, instructions, annotation presets
- `session.py` - starts/addresses/stops the official headless RPC server
- `export_runner.py` + `vol_export.py` - isolated export worker; `kelvin.py` - Kelvin sphere
- `vol_mesh.py` - in-memory mesh through `radia.cubit_to_netgen` (Radia source `src/cubit_to_netgen`)
- `probe_ops.py` - shared probe queries (summary/quality/per_volume/entities/labels)
- `label_audit.py` - Cubit-free block/sideset convention audit
- `knowledge/` - sub-modules (export, netgen_workflow, scripting, ...)
- `vol_inventory.py`, `*_gate.py`
  — export gates
