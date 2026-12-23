# radia-mcp

Radia MCP provides engineering guidance and executable workflows for CAD,
meshing, electromagnetics, optimization, and post-processing.

## Install and discover

Requires Python 3.11 or newer and MCP SDK mcp>=2.4.0,<3.

```sh
pip install radia-mcp
radia-mcp serve radia-mcp.guide
```

Start with `radia_mcp_overview()` on `radia-mcp.guide` to find the server
or capability pack for your workflow. Use `radia_mcp_get(name)` for a
catalog entry and `capability_pack_status()` on a pack for its active tools.
Domain entries can point to a capability pack that serves their tools.

For native Gmsh post-processing, see the
[Gmsh runtime installation guide](docs/operations/gmsh-development-runtime.md).
For curved Kelvin artifacts, see the
[MCP discovery and evidence guide](docs/kelvin-periodic-geometry.md).

## Optional install extras

Add the extras you need when installing, for example `pip install radia-mcp[gmsh]`.

The `cad-mesh` extra supports CAD mesh folders and STEP name transfer.

Available extras are `blender`, `build123d`, `cad-mesh`, `cubit`, `full`, `gmsh`, `gpu`, `maintenance`, `modelir`, `numeric`, `radia`, `shape-regeneration`, `urn`, `youtube`.

## ModelIR

ModelIR supports circular loops and finite solenoids on Radia 5.6.0. Arc results report `arc_geometry` as `perturbed` on 5.6.0 or `exact` when Radia supports disabling perturbation. The measured relative error on 5.6.0 against the circular-loop reference was at most 1.7e-8. The ModelIR `nonlinear_bh` route and all `radia.ams` recipes require a Radia release after 5.6.0. Radia 5.6.0 does not provide `radia.ams`. See the [ModelIR v1 specification](docs/modelir/spec-v1.md).

## MCP servers

<!-- BEGIN SERVED CATALOG -->
| Server key | Description |
| --- | --- |
| `build123d-mcp` | lab CAE tools for build123d STEP parts (print checks, FEM prep, Cubit); modeling itself uses upstream pzfreo/build123d-mcp |
| `cubit-mcp` | Headless Coreform Cubit through its official RPC, mesh races, curved Netgen .vol export through the external-Python worker, and the check-vol gate |
| `matlab-mcp-lab` | Official MATLAB MCP composition, Radia/NGSolve MEX capability contract, MATLAB/Simulink difference support, and 43 generic ML/RL gates |
| `radia-mcp.acoustic` | Production and educational acoustic routes with explicit ownership |
| `radia-mcp.analysis` | Field formulations, numerical methods and independent verification |
| `radia-mcp.blender` | Solver-faithful 3-D model animation through an optional headless Blender worker (write + separate reopen check) |
| `radia-mcp.electromagnet` | Electromagnets and accelerator magnets |
| `radia-mcp.gmsh` | GMSH MSH v4.2 inspect/validate + post-display launch artifacts + visualization-only policy lint |
| `radia-mcp.guide` | ★ RECOMMENDED FIRST CALL. Cross-server catalog of all radia_mcp.* servers — answers "which tool covers concept X?" without trial-and-error. |
| `radia-mcp.ih` | Induction heating: SIBC, ESIM, Karl iteration and screening physics |
| `radia-mcp.learning` | Surrogate models, physics-informed learning and data assimilation |
| `radia-mcp.maglev` | Magnetic levitation and motion: guidance, propulsion and force workflows |
| `radia-mcp.mathematica` | Mathematica recipes: vector calc, Kelvin transform, symbolic Maxwell, evaluation pipeline |
| `radia-mcp.motor` | Electric machines: motor design, circuit coupling and materials |
| `radia-mcp.optimize` | Optimization: solver-neutral diagnostics, Bayesian/evolutionary search, topology and shape optimization, metamaterial design and stream-function coil design |
| `radia-mcp.pcb` | PCB coils, wireless power, PEEC and conductor losses |
| `radia-mcp.postprocess` | Post-processing: Blender 3-D model animation (Gmsh inspection and sections stay in radia-mcp.gmsh) |
| `radia-mcp.rna` | Reluctance network analysis / magnetic equivalent circuits and hysteresis modeling |
<!-- END SERVED CATALOG -->

The default `core` tool profile exposes validation catalog and runner tools.
For debugging, set `RADIA_MCP_TOOL_PROFILE=full` or pass `--tool-profile full`
to expose individual validation tools on servers that support this switch.
Capability packs select their own workflow profiles at startup.

## MCP client configuration

```json
{
  "mcpServers": {
    "radia-mcp.guide": {"command": "radia-mcp", "args": ["serve", "radia-mcp.guide"]},
    "radia-mcp.analysis": {"command": "radia-mcp", "args": ["serve", "radia-mcp.analysis"]}
  }
}
```

## Optuna

Install the external `optuna-mcp` separately for Study, Trial, visualization,
and dashboard operations. Use its `--storage` option for a user-owned
persistent SQLite database. Automated oracle tests must create a unique
database in the per-run temporary directory and delete it after the local
stdio server exits.

## Mathematica result as TeX

Use `radia-mcp.mathematica` for this workflow.

`mathematica_export_equation(expression, action="tex")` evaluates the Wolfram
expression once and returns the resulting `input_form` and `tex`. Each call
uses a fresh kernel; include required definitions in the expression rather
than referring to variables in an open notebook. `action="save",
output_path=".../result.tex"` also writes the TeX as UTF-8.

For example, `{{1/2,Sqrt[x]},{D[Sin[x],x],Integrate[x,{x,0,1}]}}` exports a
two-by-two matrix containing the evaluated derivative and integral. Centered
TeXForm arrays are converted to equivalent matrix syntax, with `wolfram_tex`
retaining the original. Other array alignments fail explicitly. A failed
calculation writes no file.

## Cubit execution contract

Start with `radia-mcp serve cubit-mcp`.

Cubit execution, journals, meshing and process lifetime are owned by
[`radia_mcp.cubit`](src/radia_mcp/cubit/README.md). Cubit runs headless
(batch/nographics); solver consumers take checked `.vol` artifacts.
The build123d analysis pipeline connects to Netgen and returns a checked
`.vol` with its versioned label contract and `check-vol` report. Its MSH 4.2
file is a derived post-processing result, never an analysis input. This path
uses `radia.vol_check.LoadCheckedMesh` without running or
licensing Cubit, and the current Radia `GmshPostExport` writer. A writer that
does not produce valid MSH 4.2 fails explicitly. Coordinates and mesh sizes
for analysis are supplied in meters; physical boundary conditions are not
inferred from neutral mesh groups.

## License

Apache-2.0. See [LICENSE](LICENSE).
