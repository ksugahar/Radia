# Cubit-to-Netgen

This optional module converts the current, meshed Cubit model into a
`netgen.meshing.Mesh`. It preserves Cubit block, sideset and nodeset labels.
The mesh retains the live CAD association for curving while the Cubit model
is unchanged.

Build it against the same Python and Netgen SDK used at runtime, with the
Coreform Cubit 2026.8 SDK available.

```sh
cmake -S src/cubit_to_netgen -B build-cubit \
  -DCUBIT_TO_NETGEN=ON -DCubit_DIR=/path/to/cubit/cmake \
  -DNetgen_DIR=/path/to/netgen/cmake
cmake --build build-cubit --config Release
```

Place the built extension on the Python module search path and the Cubit
shared libraries on the native loader search path.

For a Radia wheel build, set `RADIA_CUBIT_SDK_DIR` to the directory
containing `CubitConfig.cmake` before running `Build.ps1`. The selected
Netgen SDK must provide the fork's mutable curved coefficient views.
The build stages the converter as `radia.cubit_to_netgen`. Use the
qualified Netgen and NGSolve pair in the headless worker.

```python
import cubit

cubit.init(["cubit", "-nographics"])
cubit.cmd('open "meshed-model.cub5"')

import cubit_to_netgen

mesh = cubit_to_netgen.build(order=2)
mesh.Save("mesh.vol")
```

For an explicit translated periodic seam, pass a
`cubit_to_netgen.PeriodicIdentification` to `build`. Set its name, master
and slave labels, translation, matching distance in the model's units,
and the one-based boundary patch pairs. Curved periodic seams require
triangular boundary elements and support curving orders 1 through 5.
The converter transforms triangle face modes into the slave vertex ordering.

Periodic coefficient transfer requires disjoint source and destination ownership
for edges and faces. A chain that uses a destination as a source raises
`CopyPeriodicCoefficients: coefficient source and destination overlap`.
