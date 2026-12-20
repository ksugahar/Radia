# Voltage-driven axisymmetric transient

Set the ModelIR axisymmetric circuit study operation to `transient` and
its nested `circuit.operation` to `branch_voltage`. Supply a uniform
`time_s` grid, one positive `circuit.branch_resistance_ohm` entry per
branch, and `circuit.branch_voltage_history_v` with one row per time
sample and one column per branch.

The initial field and branch current are zero. Implicit Euler uses the
right endpoint voltage for each interval. The route assembles the linear
Henrotte field and branch coupling, then uses one block factorization for
the time grid. Conductive mass contributes to the field equation, and
the time derivative of linked flux contributes to branch voltage.

The result includes the current, voltage, field state and flux-linkage
histories. Each advanced sample must pass the relative residual gate
for both field and circuit blocks.
