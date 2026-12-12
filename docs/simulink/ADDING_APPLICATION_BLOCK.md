# Adding a Radia Simulink Application Block

Radia's final human operating surface is a masked block in the single Radia
Simulink library. Python and MCP remain the AI surface, and result-bearing
notebooks under `docs/` explain and reproduce methods. A documentation notebook
is not an application GUI.

There is no notebook-workbench exception. Every application, including IH,
uses a masked Simulink block over the headless contract.

## Four Stages

```text
Stage 1  application variable inventory
Stage 2  src/radia/panels/calc_<topic>.py + src/radia/<topic>_design.py
Stage 3  executed docs/<topic>/*.ipynb demonstration
Stage 4  packages/radia-gpu/matlab/+radia/+simulink/* + packages/radia-gpu/matlab/radia_simulink_library.slx
```

Do not jump from a scratch script to a block. Use the
`panel-arg-selection` skill for Stage 1 even though the final surface is now
Simulink; it classifies user knobs, solver switches, derived values, geometry
inputs, and output paths.

## Stage 2: Headless Contract

The calculation remains an argparse CLI with an import-safe parser and a
`run(args) -> dict` implementation. A UI-neutral `DesignSpec` maps settings to
that exact CLI. The block must not build a second solver or configuration
language.

```python
from dataclasses import dataclass
import sys

from radia.panel_design import ComputeScript, JavaScriptObjectNotationOutput


@dataclass
class TopicDesignSpec:
    vol: str = ""
    frequency: str = "50"
    solver: str = "hdiv"

    def MissingRequiredInputs(self) -> list[str]:
        return [] if self.vol else ["Mesh .vol"]

    def BuildCommand(self, *, python: str | None = None) -> list[str]:
        if not self.vol:
            raise ValueError("Mesh .vol is required.")
        return [
            python or sys.executable,
            ComputeScript("calc_topic.py"),
            "--vol", self.vol,
            "--frequency", self.frequency,
            "--solver", self.solver,
            "--output", JavaScriptObjectNotationOutput(self.vol, "_topic"),
        ]
```

The CLI result includes element count, DoF, `t_*_s` timings, headline physical
quantities, and artifact paths. Unknown solver modes and missing dependencies
fail loudly. Heavy solver imports stay inside the execution function.

## Stage 3: Documentation

Create a result-bearing notebook only when it helps readers understand the
method, equations, inputs, and representative output. Execute it before commit
and save its useful outputs. It needs no adjacent JSON and carries no benchmark
runtime requirement; validated numerical evidence belongs under
`validation_test/` with result JSON. Do not add widgets or a
`CommandWorkbench` adapter.

## Stage 4: Simulink Block

Add the block to `radia.simulink.buildLibrary`. The standard batch-analysis
block uses:

- `radia_application_sfun` as the Level-2 MATLAB S-function entry point;
- a fixed application id and an evaluated mask for configuration JSON, run
  root, timeout, and Python executable;
- a boolean trigger input; execution occurs only on a rising edge;
- `int32 status`, `double primary`, and `double elapsed_s` outputs;
- `radia.simulink.runApplication` and `radia.simulink.application` for the
  versioned artifact contract.

Status values are `0` idle, `2` passed, and `-1` failed. Full results are in the
artifact directory rather than squeezed into a fixed-width signal.

The configuration file is versioned and maps directly to the application's
`DesignSpec`:

```json
{
  "schema": "radia.simulink.application_config.v1",
  "application": "em",
  "settings": {
    "coil_script": "C:/models/coil.py",
    "vol": "C:/models/magnet.vol",
    "method": "Omega Reduced"
  },
  "primary_key": "B_origin_mag_T",
  "working_directory": "C:/models"
}
```

Create it from MATLAB rather than hand-editing JSON:

```matlab
settings = struct("coil_script", "C:/models/coil.py", ...
    "vol", "C:/models/magnet.vol", "method", "Omega Reduced");
radia.simulink.writeApplicationConfig("em", settings, ...
    "C:/models/em_config.json", PrimaryKey="B_origin_mag_T");
```

The Simulink/MATLAB launch path writes:

```text
<run-root>/<application>/<UTC stamp>/
  launcher_command.txt
  command.txt          # after DesignSpec command construction
  run.log
  solver_result.json   # after solver output generation
  result.json
```

`result.json` is always required, including launcher failure. It uses
`radia.simulink.application_run.v1` and records the backend, status, command,
versions, platform, elapsed time, config hash, and selected primary scalar.

## Backend Policy

The validated Python/headless CLI is the initial application-block backend.
This is deliberate: a Simulink interface does not require an unproven MEX
implementation. Python is launched once on an explicit trigger, never once per
time step.

A MEX/ROM backend may later replace the internals without changing mask or port
contracts. Promotion requires independent numerical parity, checked error
propagation, handle/lifecycle tests, and long-run stability. Do not advertise a
MEX path merely because it compiles.

## Required Gates

- `python calc_<topic>.py --help` exits successfully and lists every user knob.
- Every supported solver switch passes its headless sample/golden.
- `python -m pytest tests/test_application_interface_manifest.py -q` passes.
- `tests/matlab/test_simulink_workflow.m` finds the masked block, updates a
  model containing it, and covers success and failure artifacts.
- The block and headless paths agree within the same documented golden band.
- Timeout, missing dependency, invalid config, and solver failure remain
  inspectable in `run.log` and `result.json`.

Long solver validation runs on the development/build host in an isolated job; preserve CI and user runtimes. The development/build host also permits isolated heavy numerical validation.

## Current References

- `packages/radia-gpu/src/radia_gpu/simulink/application.py`: shared Python artifact runner.
- `packages/radia-gpu/matlab/+radia/+simulink/runApplication.m`: MATLAB process adapter.
- `packages/radia-gpu/matlab/+radia/+simulink/applicationSFunction.m`: rising-edge block runtime.
- `packages/radia-gpu/matlab/+radia/+simulink/buildLibrary.m`: single-library builder.
- `packages/radia-gpu/application_interface_manifest.json`: retained legacy source inventory; not accepted CUDA runtime support.

## Anti-Patterns

| Anti-pattern | Required pattern |
|---|---|
| New notebook workbench for an application | Masked block over `DesignSpec` and the headless CLI |
| Solver code inside a mask callback or S-function | Delegate to tested Radia API/CLI/MEX backend |
| Python subprocess on every simulation step | Explicit update/rising trigger or prebuilt MEX/ROM state |
| MEX promoted because it builds | Promote only after parity, lifecycle, failure, and long-run tests |
| Silent fallback to another solver | Fail with a recorded diagnostic artifact |
| Results only in block labels or the MATLAB console | Versioned JSON plus verbatim `run.log` |

Last updated: 2026-07-20.
