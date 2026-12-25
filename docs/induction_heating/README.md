# Induction heating: electromagnetic loss and thermal response

Radia computes electromagnetic workpiece loss and transient temperature fields.
The **Radia IH MCP tool family** owns current input contracts and operating
instructions. Human–AI collaboration uses Cubit for geometry/mesh and the Radia
Simulink library for application models.
These executed notebooks explain numerical evidence, not production controls.
Numerical evidence and its checked JSON remain under `validation_test/`.

The reusable solver development contract and publication boundary are recorded
in the [solver handoff](SOLVER_DEVELOPMENT_HANDOFF.md).

## Choose your next step

| Purpose | Entry point |
| --- | --- |
| Run ESIM and heat on a rotating workpiece of revolution | [Regular meridian workflow](PANEL_ESIM.md#rotating-workpieces-of-revolution) |
| Reproduce fin-volume PEEC and PRIMA on a finned conductor | [Fin PEEC and PRIMA](FIN_PEEC_PRIMA_REPRODUCE.md) |
| Inspect temperature and conservative source transfer | [Thermal feature notebook](axisymmetric_p2_thermal.ipynb) |
| Operate the supported analysis with AI | [MCP setup and tools](../../packages/radia-mcp/README.md) |
| Prepare geometry and labeled mesh | [Cubit workflow](../cubit_export/README.md) |
| Collaborate on an application model | [Radia Simulink library](../../packages/radia-gpu/matlab/README.md) |
| Read executable field-transfer examples | [Thermal transfer tests](../../tests/test_ih_thermal_transfer.py) |
| Inspect electromagnetic/thermal operator checks | [IH physics validation](../../validation_test/induction_heating/README.md#simulink-operator-physics-golden) |
| Analyse a workpiece with a through-hole | [Workpieces with a through-hole](workpiece_holes.md) and its [BEM/FEM validation](../../validation_test/induction_heating/bored_workpiece/README.md) |

The manufactured thermal transient, field-transfer contracts and real
electromagnetic operator check answer different questions. Use the validation
case matching your quantity; their presence alone does not qualify a complete
coupled application on a new geometry.

## Executed demonstrations

- [Axisymmetric P2/Q2 thermal verification](axisymmetric_p2_thermal.ipynb):
  an axis-touching cylinder, quadratic manufactured transient, conservative
  P1-source/Q2-temperature transfer, and saved mesh/temperature WebGUI scenes.
  Separately recorded native MEX and tracked Simulink comparisons are displayed.
- [`induction_heating_demo_showcase.ipynb`](induction_heating_demo_showcase.ipynb)
  covers the ESIM/Bessel comparison and historical nonlinear surface-impedance
  study, not nonlinear BH support in the native runtime.
- [Eddy–thermal architecture and acceptance](../IH_THERMAL_WORKFLOW.md).

## Verification boundary

Thermal order 2 uses standard NGSolve H1 (P2 on triangles, Q2 on quads) and
the physical `2*pi*r` measure, not the magnetic axis-reduced Henrotte basis.
It does not request post-load geometry curving. Higher-order state contains
FE coefficients; monitor extrema are sampled physical temperatures.

The declared independent IH workpiece FEM/BEM comparison meets its 2% bound.
That physical accuracy criterion is application-specific and distinct from
the much tighter native/reference arithmetic check. See the
[numerical report](../../validation_test/eddy_current_analytical_validation/IH_REACTION_POWER_2026-09-15.md).

P2/Q2 and tracked-model changes are on main through
[PR #280](https://github.com/ksugahar/Radia/pull/280). This is not release
completion: unmocked production CAD/VOL-to-EM-to-heat acceptance, full-window
UI inspection and the four-host exact-package gate remain separate requirements.

## Evidence ownership

`validation_test/induction_heating/` owns the native thermal records;
`validation_test/eddy_current_analytical_validation/` owns the independent
workpiece physical comparison; `validation_test/ih_esim_benchmark/` owns the
ESIM benchmark corpus. The notebooks show those claims and limits without
replacing the checked evidence or the IH MCP operating manual.

## Native Simulink boundary

IH Level-2 wrappers own checked native handles. LUTs, lumped plants and Python trajectory playback do not establish solver parity. Advance thermal state only in Update. Nonlinear parity requires constitutive iterations and conservative transfer between noncoincident meshes; linear wiring fixtures do not certify it.

## Surface models for the workpiece and the coil

A solid round bar in a coaxial coil needs no two-dimensional solve of its
cross-section. The coil conductor does. The difference is the direction of
the field relative to the cross-section, not only the round shape. The names
TE and TM differ between fields of study, so this section names the field
components instead.

| | Workpiece in a coaxial coil | Coil conductor |
|---|---|---|
| Component normal to the cross-section | Magnetic field Hz | Electric field Ez and current |
| Current | Circulates within the section | Flows along the conductor |
| Magnetic field on the perimeter | One value along the whole perimeter | Varies at corners and near other conductors |
| Relation needed on the perimeter | One interior solve for that value | Nonlocal operator between perimeter points |

These statements assume a field that does not vary along the axis. The air
around a solid workpiece section then carries no in-plane current, so Hz is
constant on its perimeter for any section shape. A noncircular section still
needs one two-dimensional interior solve. In a round section that solve
reduces to one radial equation from the surface to the axis. It is exact at
any ratio of skin depth to radius, including curvature and the far side of
the bar.

For a linear round bar of radius a and resistivity rho, with time dependence
exp(+j omega t), k = (1+j)/delta and modified Bessel functions I0 and I1:

| | Surface impedance | Thin skin | Thick skin |
|---|---|---|---|
| Workpiece, Hz on the surface | `rho k I1(ka)/I0(ka)` | `rho k` | tends to 0 |
| Isolated round conductor carrying current | `rho k I0(ka)/I1(ka)` | `rho k` | `2 rho/a`, the DC resistance |

The two agree only for a thin skin. Do not use a conductor impedance for the
workpiece or the reverse.

`method="esim-t"` solves the radial workpiece equation with B-H nonlinearity
and the radial temperature profile. Each axial panel has its own radial
solve, and the exterior boundary integral couples the panels. Axial diffusion
of field and current inside the steel is not included. Expect errors near bar
ends and corners, and where the field changes along the axis over a length
comparable to the skin depth or the radius. End faces use a slab of half the
bar length, not the cylindrical equation. Use `method="fem-bem"` when these
regions matter: it solves the meridian (r-z) plane.

## Experimental 3D volume FEM-BEM workpiece

Use `VolumeFEMBEMSource` from `radia.ih_fembem` for a conducting workpiece
with a closed surface and a prescribed incident field. The solver couples
an edge-element volume discretization to a dense exterior boundary operator.
The revolved path exploits periodic geometry while allowing a
non-axisymmetric incident field and temperature.

The general 3D solver defaults to a nonlinear tolerance of `1e-3`.
Tolerances far below this default may reach the Krylov iteration limit and
raise a linearized-solve error.

The 3D model solves steady harmonic excitation with one-way coil-to-workpiece
coupling. The incident coil field is prescribed. In the tested 7 kHz gap
comparison, neglecting workpiece feedback changed the loss by about 1% at
18 mm, 3% at 10 mm and 7% at 5 mm. Validation includes meshed-air finite-element
comparisons and exact solutions.

Pass frequency in hertz, incident H in A/m and incident vector potential A
in T m. Both fields must be evaluable anywhere on the workpiece boundary. Supply a real auxiliary H/A pair for each handle. For a revolved mesh
built with `RevolveLayeredMesh`, supply the plane count and its single
auxiliary pair. For a general mesh, use `planes=None` and supply the pairs with `loops`. Run
`Update(temperature)` inside the caller's NGSolve task manager.
`power` gives the integrated time-average Joule loss in watts, and
`heat_load(test)` builds the matching thermal source integrand.

`Reaction(points)` returns the workpiece contribution to A and H at an array
of exterior Cartesian points in metres. It uses Laplace multipoles for A
and a distance-scaled fourth-order finite difference for its curl. It
returns only the reaction contribution. In the order-three sphere checks,
the exterior H error at 3 mm was 0.044% for a conducting sphere and 0.121%
for a magnetization-dominated sphere. At 0.02 mm the errors were 11% and
239%. Small coil gaps need near-element quadrature and a convergence study
before two-way coupling can be qualified.

The exact finite-tube order-three examples met a 0.1% loss tolerance in
both tested angular modes. The order-three sphere had 0.0255% loss error and
relative exterior field errors of 0.0173% for A and 0.0151% for H in the
tested configuration. Against meshed-air FEM, total losses differed by
1.21% for the two-hole example and 0.70% for the two-body example. These
results apply to the documented cases and meshes. The general boundary
operator has quadratic storage in its surface degrees of freedom and
rejects allocations above its configured dense memory estimate.
