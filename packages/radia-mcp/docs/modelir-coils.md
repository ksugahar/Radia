# ModelIR circular coil sources

The Biot–Savart and Kelvin routes construct full annuli with Radia's
public `ArcCurrent` source. Each finite-solenoid station uses the same
annular cross section, weighted by its axial quadrature weight.

For a loop of radius 0.1 m, width 0.001 m, and height 0.002 m,
the maximum observed relative field error was 1.67e-8 against the
finite-section elliptic-integral reference. The public constructor's
default length perturbation limits the accuracy of the full arc.
The 1e-9 qualification awaits a source-local way to preserve the
supplied geometry.
