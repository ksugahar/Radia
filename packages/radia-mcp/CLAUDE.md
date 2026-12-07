# Claude Code - radia-mcp Package Policy

Package rules for `packages/radia-mcp` (radia-mcp distribution). They extend the repository root policy (`AGENTS.md`/`CLAUDE.md`), which still applies in full.

## Architecture
- `radia-mcp`: Radia-method routes (PEEC, pure BEM, HDiv-MMM/VIM, SIBC/ESIM, stream functions, their motors, periodic step reuse, AMS core) and FEM/FEM-BEM guidance (Kelvin/DtN, A-phi, T-Omega, mixed Omega, gauging, AGE, AMS MCP).
- Build thin Python/MATLAB/MCP adapters around tested domain workflows; do not duplicate solver logic or expose every helper (contracts per `packages/radia-mcp/CONTRIBUTING.md`). Keep two genuinely independent analysis routes for important models when feasible.
- Application workflows live in `radia-mcp` application packs; `radia` holds the general library and validated solvers. MCP workflows compute only through validated `radia` entries (except AGE without a `radia` import), stay importable as Python functions, and move a component into `radia` once it becomes general and needs validation.

## Shared MCP Runtime Ownership
- radia-mcp releases independently of Radia (deployment below), never to private reference solver or retired targets; isolated CI is not deployment.
- Routine editable MCP: edit in place, run scoped checks, reconnect and verify live source and one harmless affected tool. Skip CI, precheck, full suite, wheel and version bump. Reinstall on relocation or dependency/metadata changes. Solver/native, shared-interface, packaging and release gates apply.
- MCP updates are forward-only: fix forward, never revert/reinstall/redistribute an old version or keep rollback copies; remove obsolete copies after consumer and unique-work checks.
- MCP is experimental tooling, not a solver release. Developers may edit live MCP source and change its editable source (`pip install -e`); routine experiments need no dedicated branch, frozen snapshot or separate deployment approval.
- Coordinate overlapping edits and environment changes; preserve others' WIP and active CAD/MATLAB jobs. Never mass-kill processes to refresh MCP.
- Verify the interpreter and actual import path after repointing. Report each client's live loaded source separately; reconnect as needed. Unknown or mixed evidence must stay unverified.
- Keep solver release tests isolated from development. See [Shared MCP runtime policy](packages/radia-mcp/docs/operations/mcp-runtime-policy.md).

## CI
CI scope begins at the independently released distribution boundary. The checked `radia_mcp.guide` catalog and each server's live `tools/list` response are the tool-discovery source of truth. Generated tool inventory snapshots are local diagnostics, not committed artifacts or CI oracles. the pre-push check runs a stable compact contract set, tests selected from the changed source/test paths, and only the affected server selftests. The complete package pytest suite, all-server selftests, and live-catalog audit belong to an explicit full-audit workflow.
