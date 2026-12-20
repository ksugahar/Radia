# ModelIR periodic motor transient

The route reads a planar Netgen mesh from `geometry.mesh` and reads
`geometry.periodic_motor` for the time step, step angle, frequency,
step count, outer boundary label, material conductivities, and winding
current-density amplitudes and phases. Materials supply relative
permeability through the ordinary ModelIR material records. The winding
amplitude is a peak value in A/m².

The mesh must have a first-order nodal grid that maps uniquely onto itself
under the step angle. The conductor moves through the previous-state
pullback. Stiffness and conductivity mass are assembled once for a fixed
Eulerian mesh. This model covers concentric rotating conductors on the
fixed mesh. The result gives time and instantaneous electromagnetic torque per
unit depth. The setup count is diagnostic.

The TEAM 30a validation script builds the three-phase model and compares
the final period mean torque at 200 rad/s with Table I. The 96-angle
case gave 6.346067 N·m per metre against 6.505013, with a maximum true
relative linear residual of 2.25e-14.

- [TEAM Problem 30a, Figure 1 and Table I](https://www.compumag.org/jsite/images/stories/TEAM/problem30a.pdf)
- [Independent implementation and current-density convention](https://github.com/Wells-Group/TEAM30/blob/main/generate_team30_meshes.py)
