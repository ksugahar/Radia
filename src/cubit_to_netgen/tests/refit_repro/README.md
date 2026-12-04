# Analytic sphere geometry refit reproduction

This reproducer compares Netgen's `Curve(p)` with `Curve(p)` followed by
`GeometricRefit`, for p=1–5 at two fixed mesh sizes. It includes a tetrahedral
sphere and a sphere with a prism boundary layer. It generates both meshes
locally. The volume reference is 4π/3 and the exact-field energy integral for
u=x²/2 is 4π/15.

Use one matching Netgen and NGSolve build with Python, CSG and OpenCASCADE.
Build the optional Netgen curving test extension from this checkout:

```sh
cmake -S src/cubit_to_netgen -B build-refit -G Ninja \
  -DCMAKE_BUILD_TYPE=Release -DCUBIT_TO_NETGEN=OFF \
  -DNETGEN_CURVING_PYMODULE=ON -DNetgen_DIR=/path/to/netgen/cmake \
  -DPython3_EXECUTABLE="$(command -v python)"
cmake --build build-refit
python src/cubit_to_netgen/tests/refit_repro/refit-sphere.py --extension build-refit \
  --scratch refit-results --report refit-results/tet.json
python src/cubit_to_netgen/tests/refit_repro/refit-mixed-sphere-rebound.py build-refit \
  refit-results refit-results/tet-prism.json
```

The detached mixed mesh binds its sole spherical boundary descriptor to the
native analytic sphere and its meridian seam before curving. This preserves the connectivity. Signed
Jacobians use the corresponding reference orientation for tets and prisms.
The reports contain relative errors and sampled mesh-quality measures.
