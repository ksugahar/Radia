# ModelIR circular coil sources

The Biot–Savart and Kelvin routes construct full annuli with Radia's
public `ArcCurrent` source. Each finite-solenoid station uses the same
annular cross section, weighted by its axial quadrature weight.

Exact geometry requires a Radia release containing the public per-source
`ArcCurrent(..., Perturb=False)` API from Radia main at or after
`449e2828`. The routes use this option for circular loops and solenoid
stations without changing the process-wide default.
