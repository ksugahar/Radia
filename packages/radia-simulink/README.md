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

## License

See LICENSE, NOTICE and THIRD_PARTY_NOTICES.md. Third-party code and
assets retain their original licenses.
