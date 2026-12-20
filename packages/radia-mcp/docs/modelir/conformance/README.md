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
