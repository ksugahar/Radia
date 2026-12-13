# Experimental planar transient eddy current

On a planar affine triangular mesh, call
`radia.vim._planar_transient_eddy.PreparePlanarTransientEddy` with the B–H
table, scalar conductivity in S/m, and fixed step in seconds. Build and advance
the solver inside the caller's NGSolve `TaskManager`. The initial state is at
rest. Supply consistent applied H and A_z coefficient functions at each step.
Set `InputJump=True` for discontinuous changes in the applied fields.

The solver returns a discontinuous J_z field in A/m², element-average
magnetization, and Joule power per length. A zero-net-current constraint
applies independently to each conducting component. This route builds dense
current blocks and targets small experiments.

The first-step convergence study uses an infinite cylinder excited by a
uniform transverse field step. For linear permeability μ, the BDF1 update
satisfies the modified Helmholtz equation inside the cylinder, with
`k² = μσ/Δt`. The regular angular mode is `I₁(kr) sin(θ)`. Continuity of
normal B and tangential H matches this mode to the exterior applied field and
decaying dipole. Inside, `J_z = −σ A_z/Δt`. The existing [axial cylinder
reference](../eddy_current_analytical_validation/test_eddy_cylinder_axial_field.py)
uses the same modified Bessel diffusion operator with angular order zero.

The nonlinear reference independently solves the A_z diffusion problem with
NGSolve and the same tabulated B–H curve. The reference uses two resolutions
and enlarges the exterior air domain to check sensitivity to its truncation.
The study compares J_z on a fixed interior stencil. Run
`python validation_test/planar_transient_eddy/run.py --output result.json`.
