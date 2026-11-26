# Contributing to radia-mcp

`radia-mcp` is the Sugawara Lab (菅原研究室) MCP suite for the Radia
CAE ecosystem. Contributions are welcome — particularly in the
directions outlined below — but the lab maintains the architectural
conventions described in [README.md](README.md), so please skim that
first.

## Quick orientation

- **Python ≥ 3.10**, pure-Python except for OCCT (via build123d),
  gmsh, and the optional Radia core wheel.
- Source layout:
  ```
  packages/radia-mcp/
    src/radia_mcp/
      build123d/      — build123d-mcp
      gmsh/           — gmsh-mcp
    pyproject.toml    — entry points + extras
    CHANGELOG.md      — append a release entry
  ```
- `radia_mcp.cubit` owns the Cubit MCP server, the curved `.vol` worker
  (`radia_mcp.cubit.vol_export`) and `check-vol`. `radia_mcp.common` owns shared MCP support.
- Primary workflows are `@mcp.tool()` functions with docstrings. Fine-grained
  validation/identity helpers use a server-local `CoarseToolRegistry` and
  `@_validation.tool()` so production clients see one searchable catalog and
  one runner instead of dozens of near-identical schemas. Keep the underlying
  function directly importable for focused tests.
- Do not import optional numerical, RAG/Chroma, or validation-only modules at
  server import time. Use `common.lazy_call.lazy_callable` for call-only helper
  dependencies and add a cold-import validation result when changing a large
  server's dependency graph.
- Cubit execution and its tests belong to `radia_mcp.cubit` and
  `tests/cubit_mcp`. Cubit runs batch/nographics only; curved export runs in the
  isolated worker subprocess (explicit interpreter, `-I -B`), never through the
  retired `export netgen` plugin. CI stays Cubit-free; tests needing Cubit skip
  visibly. Do not add a GUI/toolbar adapter.

## Consolidation before expansion

During the maintenance program, prioritize reducing duplicated implementation
over adding near-identical tools, gates or numbered test generations.

The two layers are thin MCP adapters (registration, SDK argument validation,
dispatch and serialization) and directly callable domain workflows (inspection,
document policy and CAE operations). Keep transport dependencies out of pure
domain helpers. Use the existing domain packages; this is not a new distribution
or an instruction to move all logic into a generic framework.

- Prove behavioral equivalence before sharing implementations. Japanese papers,
  English papers and grants may share primitives but keep distinct policies.
- Share equivalent parsing and schema rules. Case-specific field names and
  requirements may be declarative data; thresholds and failure semantics must
  remain visible. Never replace a physical check with metadata completeness.
- Move substantial knowledge prose and case data out of executable code only
  with installed-wheel resource tests and preserved lookup identifiers.
- Parameterize equivalent tests while retaining every distinct failure signal,
  boundary case and regression. Do not add another `generalization_vNN` file
  when the existing owning test can express the case.
- Preserve public tool names, signatures, result schemas and error behavior.
  Keep compatibility entry points thin and do not auto-publish private helpers.
- Review reductions by eliminated duplicate logic, dependency boundaries and
  retained coverage. Moving lines between files or compressing formatting is
  not consolidation. Report implementation and test line counts separately;
  do not set an arbitrary line-count quota.

`radia_ngsolve/slot_gates.py` is a legacy compatibility surface, not the owner
for new gates. The PR scope check rejects new named definitions there (including
nested helpers); put the implementation in a cohesive domain module and retain
the existing import path with a thin compatibility import when needed. Existing
definitions may still receive bug fixes. Shared metadata readers belong in
`_metadata_values.py`; keep distinct "None is absent" and "None or empty string
is absent" contracts explicit rather than silently broadening either one.

`radia_ngsolve/server.py` owns MCP registration, typed input, dispatch, and
serialization; domain gates and physical checks remain directly callable and
transport-independent. Do not add a new numbered gate merely because the
current one grew: state its independent evidence role, register its lifecycle
relationship, and test a distinct failure signal. Keep large knowledge prose
in the owning topic or packaged resource, not in the server adapter. Refactor
one cohesive family at a time with old/new result parity, affected SDK/server
contracts, and cold-import checks. Moving lines alone is not debt repayment,
and there is no arbitrary line-count quota.

After this metadata-reader slice, review cohesive gate families, copied writing
checks and embedded knowledge. Do not combine unrelated solver, runtime
installation or release changes.

## High-value contribution areas

### 1. New scrape sub-sources in `radia_mcp.common.examples`

Pattern: write `refresh_<source>(...) -> dict` that fetches, indexes
to `_examples_dir(<source>) / *.md`, and writes the index.json.
Then add to `REFRESH_FUNCS` and the appropriate `FAMILIES` list.
Examples already shipped: GitHub Issues / Discussions (REST + GraphQL),
Discourse forum search, GitLab issues, StackExchange API, YouTube
transcripts via `youtube-transcript-api`. Targets: mailing list
archives (mailman / Pipermail), more YouTube channels, blog posts via
RSS.

### 2. Cookbook KB topics

Both `radia_mcp.build123d.build123d_knowledge._TOPICS` and
`radia_mcp.gmsh.gmsh_knowledge.TOPICS` are dictionaries of markdown strings
keyed by topic name. Add an entry, register it in the dict, and the
unified retrieval picks it up automatically (`build123d_lookup` /
`gmsh_ask`). Topics that would help: more Plane/Axis recipes,
boundary-layer mesh recipes, sideset/nodeset conventions for specific
solvers (commercial analysis package / Sierra / OpenFOAM).

### 3. Lint rules

`radia_mcp.cubit.rules` (cubit) and `radia_mcp.build123d.rules`
(build123d) both follow the same shape: a function taking
`(filepath, lines: list[str]) -> list[dict]` that returns
`{line, severity, rule, message}` records. Add the function and
append it to `ALL_RULES`. Keep `severity` to one of
`CRITICAL | HIGH | MODERATE | LOW`.

### 4. New starter templates in `generate_build123d_script`

Add a key to `_B3D_TEMPLATES` (raw Python source string) and update
the docstring on `generate_build123d_script`. Lab-relevant patterns
particularly welcome: more Radia magnet topologies (Halbach 3D, ring
quadrupole, …), motor / generator components, accelerator devices.

## Common pitfalls

### Explicitly isolate child-process standard streams

When an MCP tool spawns a long-running external GUI process
(Gmsh GUI, FreeCAD, etc.) with `subprocess.Popen`, set
**all three** stdio streams explicitly. Specifically `stdin` —
omitting it inherits the MCP server's stdin, which is the
JSON-RPC pipe to Claude Code / the MCP host.

Symptom of the bug: the spawned GUI starts but is `Responding=False`
from the very first poll, threads decline (e.g. 23 → 15 → 12), and
the process never reaches an interactive state. The same binary
launched from PowerShell `Start-Process` works fine, masking the
issue during local manual testing.

```python
# BAD — the child inherits MCP stdin (the JSON-RPC pipe).
proc = subprocess.Popen(
    [exe, "-nojournal", "-input", str(wrapper)],
    stdout=subprocess.DEVNULL,
    stderr=subprocess.DEVNULL,
    creationflags=DETACHED_PROCESS | CREATE_NEW_PROCESS_GROUP,
)

# GOOD — stdin explicitly redirected.
proc = subprocess.Popen(
    [exe, "-nojournal", "-input", str(wrapper)],
    stdin=subprocess.DEVNULL,    # <-- crucial
    stdout=subprocess.DEVNULL,
    stderr=subprocess.DEVNULL,
    creationflags=DETACHED_PROCESS | CREATE_NEW_PROCESS_GROUP,
)
```

The framework cannot infer which child processes may inherit its transport.
Cubit launch implementation and regressions are maintained by its separate
distribution, not by retired paths in this package.

The same caution applies whenever a tool runs a long-lived child
that does **not** itself read from MCP stdin. For short-lived
`subprocess.run` of CLI tools that finish in milliseconds, stdin
inheritance usually does not matter, but explicit `stdin=DEVNULL`
is still recommended for clarity.

## Workflow

1. Open an issue first if the change is more than ~50 lines or
   touches the public tool surface — let's align on tool name /
   shape before you write the code.
2. Fork → branch → PR. Normal CI runs compact contracts, tests related to the
   changed package family, and affected server selftests. Use the explicit
   `radia-mcp` full-audit workflow before a release candidate; run only the
   relevant `validation_test/` lane when numerical or runtime evidence is
   needed, and retain its result JSON.
3. Bump the version in `pyproject.toml` and `radia_mcp/__init__.py`,
   add a CHANGELOG entry, and the maintainer will tag + publish.

## Releasing (maintainer notes)

The package's mandatory runtime dependency is the MCP SDK. Test dependencies
are a separate contract: the scoped test matrix installs pytest and NumPy for
CSV/array fixtures, while `minimum-sdk` exercises registration and dispatch
without adding NumPy. A NumPy-enabled test pass is not evidence that the bare
runtime requires NumPy or that numerical solver dependencies are installed.
Do not add test-only dependencies to mandatory runtime requirements.

Package tests must not traverse above the package to read monorepo files.
MATLAB implementation, repository policy, golden scripts and saved-artifact
contracts live in `tests/mcp_integration/` at the repository root. Run them with
`python -m pytest tests/mcp_integration --confcutdir=tests/mcp_integration`;
this avoids loading the unrelated native-solver root conftest. The MCP CI plan
selects this lane separately, including changes to its external evidence.
Missing repository inputs fail; they are not optional installed-wheel skips.

`python tools/check_package_test_boundary.py` copies only this package into
temporary storage and exercises the refactored unit contracts without monorepo
siblings. It verifies every selected module executes. This focused source-tree
probe is not whole-suite or installed-wheel acceptance. Native source/evidence
freshness stays under `validation_test/radia_mcp/`; moving that check does not
make stale native validation evidence current.

Before publishing, treat a green matrix as a release candidate, not as
operational completion.  The minimum pre-push health evidence is:

- current candidate's radia-mcp matrix and explicit full-audit evidence green
- package policy lint green
- package version consistency green
- live catalog and affected-server `tools/list` contracts green
- top-level pytest collection green

Publication belongs to the monorepo's `radia-mcp-matrix.yml` workflow.
Its `release-evidence` job refuses to publish unless a `workflow_dispatch`
(full-audit) run of that workflow succeeded on the exact tagged commit, so run
`gh workflow run radia-mcp-matrix.yml --ref main` on the candidate commit and
wait for it to pass before tagging.
An approved `radia-mcp-v<version>` tag runs its release checks, builds and
verifies the wheel, then publishes that same artifact through PyPI Trusted
Publishing in the `pypi` environment. Do not replace this lane with a local
Twine upload or treat an old test count as current release evidence.

After publication, verify the published wheel on validation host and update the maintained
editable source on 100 only. Radia MCP uses release-dual independently of the
Radia solver; do not run `tools/release_quad.py` or deploy to compute hosts for
this package. Confirm the loaded source and one harmless affected tool on validation host.
Existing 100 clients may adopt the update on their next normal restart; their
pending live checks do not block release completion. See the
[release completion contract](docs/operations/mcp-runtime-policy.md#release-completion).

Release installation tests stay isolated from live development. Do not reset
editable sources to an outdated shared checkout or terminate other users'
MCP/CAD/MATLAB sessions. Routine MCP source edits and editable-source changes
follow the [shared runtime policy](docs/operations/mcp-runtime-policy.md),
including verification of the actual import path and affected live clients.

## License

By contributing you agree your contribution is Apache-2.0 licensed
(matching the project license).

## Stance reminder

The lab uses **Coreform Cubit as the first-choice CAD and solver-mesh
backend**, normally through its headless/batch route. Use Cubit Sculpt for
suitable large, regular HEX domains. **build123d + Netgen** remains an
explicitly selected alternative, prototype, or independent validation route;
it is not a required automatic fallback for Cubit. CadQuery, OpenSCAD, and
FreeCAD adapters are welcome and maintained as **interop / compat** layers —
they are not first-class authoring targets. FreeCAD specifically is a
`friendly` source: the lab respects the FreeCAD community and maintains
first-class interop through `freecad_to_cubit_hex`.

## Commercial-solver interchange stays on the commercial side

A converter between a commercial solver and Radia/NGSolve, and any MCP server
exposing one, stays **non-public**. Converters live in independent repositories
separate from the tool's knowledge MCP server and use the neutral IR. This code is
not part of this repository, not part of the `radia-mcp` distribution, and is
advertised from neither.

What makes it non-public is the commercial format it reads and writes, not who
wrote it. "We wrote this parser ourselves" is not a licence to publish a reader
for somebody's product, and the same holds for an emitter that targets one.

Where the line falls, because it is easy to breach by accident:

- A neutral intermediate representation, and a Radia-side emitter that consumes
  it, may be public. The parser that reads a vendor format may not.
- A public module must not import, name, install or wire a commercial
  converter. `packages/radia-mcp/tools/policy_lint.py` already fails a build
  that wires one into a public entry point or ships it in the wheel.
- The public catalog lists no commercial-solver MCP server. The single
  carve-out is the documentation-only legacy reference solver server, which carries no solver, no
  converter and no vendor-derived numbers.
- A public artifact must not carry a vendor file path, project file, licence
  identifier, or a sentence saying a result was cross-validated against one.
  Citing a published paper is a different act and stays allowed.

`tools/policy_lint.py` Policy 10 checks public catalog entries; the package
policy guard checks imports and distribution contents.


Owner-authored code is licensed under Apache-2.0 from the next releases.
See LICENSE, NOTICE and THIRD_PARTY_NOTICES.md. Third-party code and assets
retain their original licenses; previously published artifacts are unchanged.
