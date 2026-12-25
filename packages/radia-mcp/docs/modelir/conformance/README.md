# ModelIR v1 conformance inputs

The static loop and solenoid layers in this directory have adjacent JSON
oracles. The other public cases use executable input builders in
[validation/modelir](../../../validation/modelir). The builders define the
mesh resolution, material data and excitation, then submit the ModelIR input
through the public solve entry or its legacy handoff. Use the same input
parameters when implementing another solver.

| Case | Input and oracle | Existing check |
|---|---|---|
| Circular loop and finite solenoid | Adjacent USDA and JSON files | Relative vector error at each point at most 1e-6. |
| Kelvin circular loop | [Refinement builder](../../../validation/modelir/validate_kelvin_refinement.py) | Analytic on-axis B, finite reported errors, positive energy, and true relative residual at most 1e-6. |
| Nonlinear uniform cube | [Cube builder](../../../validation/modelir/validate_nonlinear_bh.py) | Uniform analytic B and H, volume B error, convergence flag and capped-iteration failure. |
| Conducting cylinder | [Cylinder validation](../../../validation/modelir/validate_axisym_eddy_circuit.py) using the analytic cylindrical mesh and Bessel solution | Finite harmonic flux error and positive final transient magnetic energy. Static error is reported. |
| Voltage step and conducting cylinder | [Voltage builder](../../../validation/modelir/validate_axisym_voltage.py) | Air-core R–L current error at most 1% on the refined level. Conductor late-current deviation from V/R is reported. |
| TEAM 30a | [TEAM builder](../../../validation/modelir/validate_team30a.py) | Reports time-averaged torque error against the published reference. |
| Two-cell lattice | [Lattice builder](../../../validation/modelir/validate_lattice_topology.py) | Occupancy decreases from two cells to one, probe misfit decreases and shape identity survives verification. |
| Magnetic sphere | [Sphere builder](../../../validation/modelir/validate_hdiv_demag.py) | Reports error against demagnetizing factor 1/3 and checks the magnetization norm. |
| Cylindrical gradient winding | [Design fixture](../../../tests/test_modelir_stream_function_geometry.py) | Analytic linear field target, geometry and error gates defined by the test. |

A reported comparison has a numerical pass threshold only where the original
validation defines one.

## Recorded diagnostic comparisons

These values come from the solve-order validation runs. Relative errors below
are fractions. A case can have an accepted residual or invariant while its
comparison error remains diagnostic.

| Public case and observable | Measured relative error | Classification |
|---|---:|---|
| Kelvin loop, maximum on-axis B at mesh sizes 0.32 m and 0.16 m | 0.10333489482, 0.0140560595698 | diagnostic, no criterion |
| Nonlinear cube, uniform point B and H | 0, 0.01537326 | diagnostic, no criterion |
| Conducting cylinder, harmonic and static flux linkage | 0.0140971, 0.01432424 | diagnostic, no criterion |
| Voltage-driven conducting cylinder, late current against V/R | 0 | diagnostic, no criterion |
| TEAM 30a, mean torque at 192 angular cells | 0.0142225999838 | diagnostic, no criterion |
| Magnetic sphere, demagnetization factor | 0.001293946 | diagnostic, no criterion |

The refined 400-step air-core voltage run measured a maximum relative
current error of 0.00615997945736 against its existing 0.01 conformance limit.

## Field integration and coil load projection

The synthetic USD records in `tests/test_modelir_integration_rules.py` exercise
an accepted and a refused record for each 1.2.0 word. They also exercise the
legacy finding and version refusal for those same authored words.

## Optional thermal and inertia-relief choices

The synthetic [conformance tests](../../../tests/test_modelir_thermal_relief_options.py)
exercise thermal boundary quadrature, nodal plate coefficient evaluation,
the study radiation constant, and selected rigid accelerations. They also
check that the new words require ModelIR 1.2.0 and verify the plate flux and
structural resultants from small reference inputs.

The [integration-rule tests](../../../tests/test_modelir_integration_rules.py)
accept four-point stiffness quadrature on both thermal formulations in
ModelIR 1.2.0 and refuse its use on fluid fields or in a 1.1.0 record.

The [source time table tests](../../../tests/test_modelir_source_time_tables.py)
accept step means and step-end evaluation in transient thermal studies, and
refuse them in stationary, all-elastic, and ModelIR 1.1.0 records.

The [incremental magnetics tests](../../../tests/test_modelir_incremental_magnetics.py)
exercise static vector-potential centroid evaluation and cubic control-point
slopes, including refusal of incompatible formulations, ambiguous lookup,
and ModelIR 1.1.0 use.

## Coupling discretization

The synthetic USD round-trip records in `tests/test_modelir_couplings.py`
exercise these ModelIR 1.2.0 cases.

| Word | Token | Accepted record | Refused record |
|---|---|---|---|
| `coupling:heatQuadrature` | `four_point` | Electromagnetic loss with hysteresis | Electromagnetic loss with dielectric loss |
| `coupling:heatQuadrature` | `edge_midpoints` | Joule heating from an electric-current field | Joule heating from a magnetic field or on a volume support |
| `coupling:temperatureEvaluation` | `first_vertex_point` | Temperature targeting a magnetic field with one complete tetrahedral mesh binding per explicit support, or with no explicit supports | Electric-current target, missing or ambiguous binding, incomplete mesh identity, or non-tetrahedral volume binding |

Both words are refused in ModelIR 1.1.0. The solve entry points refuse
records that request either word before selecting a route.

The synthetic floating-conductor tests reopen USDA text and check face support,
field applicability, prescribed data, shared supports and the 1.2.0 validation gate.
