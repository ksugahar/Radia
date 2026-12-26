# Static Lie map validation

Build `test_rad_truncated_lie_map` and `validate_rad_truncated_lie_map` from a Radia CMake build with `BUILD_TESTING=ON`. The executables use the native core directly. The CTest regression checks coefficient parity with the fourth-order tensor kernel and an analytic impulse that requires the degree-seven generator.

Run the validation executable without arguments for the drift, sector, multipole, symplecticity and step-halving measurements. The output is JSON. The map errors use the same degree-six field for the three map orders and also report discrepancies against the degree-nine source field. The field errors compare direct solutions of the degree-four, degree-five and degree-six fields with the degree-nine solution. All direct solutions use the unexpanded Hamiltonian on the invariant midplane.

`reference.wls` independently derives selected degree-seven Hamiltonian and generator coefficients and degree-six map coefficients for a pure multipole. `general_reference.wls` solves the variational equations for a parity-respecting vector potential through degree seven. The respective C++ probes are `--oracle` and `--general-oracle`. Save the outputs as JSON and run:

```sh
python report.py validation.json oracle_probe.json --general-probe general_probe.json
```

Run `--benchmark` on one CPU core to measure jet construction and integration, factorization, and midpoint tracking for both orders on the same field and particle inputs. The benchmark emits JSON and runs independently of the accuracy measurements.

`verify3d.py` compares both map evaluation and generator tracking with
independent Cartesian Lorentz tracking through the exit plane. The synthetic
field has longitudinal variation, with a curved planar design orbit in the
`bend` case and on-axis symmetry in the `axis` case. Build `verify3d.cpp`
with `src/core/rad_truncated_lie_map.cpp` and the `src/core` include path.
Run `python verify3d.py /path/to/verify3d bend 60` and repeat with `axis`.
The output includes error slopes and a JSON report for orders 2, 4 and 6.
