# Radia Simulink 5.5.3

The Windows x64 toolbox supports MATLAB and Simulink R2026a and requires
`radia==5.5.3` in a MATLAB-compatible Python environment.

Verify the downloaded `radia-simulink-5.5.3.mltbx` against `SHA256SUMS`,
then install it in MATLAB. From a fresh MATLAB session, initialize the
Python runtime and open the library:

```matlab
startWheelMatlabRuntime("path-to-venv/Scripts/python.exe");
radia.setup();
open_system("radia_simulink_library");
```

| Capability | MATLAB entry |
| --- | --- |
| Exterior cuboid magnetic flux density | CPU Fld block and `radia.cuboidField` |
| Complex filament magnetic field | `radia.hFromSegmentsComplex` |

## Qualification

Hosted CI runs the Python ownership and toolbox contracts. The local
CPU qualification lane runs `tools/run_toolbox_preflight.py` with the
verified stage, exact-source Python wheel, shared-core receipt and fixed
Fld inputs. It produces an installed acceptance receipt and seals the
`.mltbx` and `SHA256SUMS` for release review.

The [MATLAB development inventory](matlab/README.md) includes additional
native routes. The [port plan](PORT_PLAN.md) records development contracts.

## Removed capabilities

Standalone circuit-simulator parsing, conversion, execution, measurement, and
verification moved to a standalone repository at commit `bc9cce259dfd96409587452b97930e7208877738`.
Its migration map lists destination paths for the Python and MATLAB
implementations, tests, and fixtures.

| Capability | Disposition |
| --- | --- |
| Simulink–circuit co-simulation block and interval and closed-loop runners | Intentionally dropped. The runners require Radia's Simulink coupling. |
| Hysteretic circuit coupling | Intentionally dropped. Its block and state updates require the Radia coupling implementation. |
| PID and Optuna example | Intentionally dropped. The model requires the removed co-simulation block and Radia Optuna integration. |
| RLC resonance and coil-shape optimization demo | Intentionally dropped. Its objective uses the removed circuit coupling and Radia optimization. |
| KiCad circuit block | Intentionally dropped. It targets the retired co-simulation interface. Generic KiCad SPICE netlist export remains available. |
| MATLAB circuit conversion and gate adapters | Intentionally dropped. They launched the former package-local Python circuit integration. |

## License

See LICENSE, NOTICE and THIRD_PARTY_NOTICES.md. Third-party code and
assets retain their original licenses.
