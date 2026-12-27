# ModelIR v1

Python readers import `radia_mcp.modelir.usd_io` before opening USD. Validation requires the ModelIR applied schemas to be registered in USD.
From ModelIR 1.1.0, law validation requires authored schema properties to have their defining API applied.

The `nonlinear_bh` route uses Radia 5.7.0 Picard diagnostics.

ModelIR defines the analysis problem in SI units. Use STEP for external
geometry and OpenUSD for scene composition, coordinate transforms and time
samples. The analysis record adds material assignments, excitation, boundary
conditions, study settings and output requests.

## Versioning

ModelIR versions use semantic versioning. Within v1, extensions may only add
optional fields or new allowed tokens. Readers reject unknown tokens without
substitution. Writers emit 1.2.0. New optional words raise the minor version.
In records from 1.2.0, ModelIR schema token attributes and version-gated
attributes are constant in USD time. Author these values without time samples.
A word is valid from the version that introduces it. Removing or renaming a field, or changing its meaning, requires
v2. A record declares its version in the string attribute `model:irVersion`.
Readers reject an unknown major version before interpreting the record. Schema
changes require review by the schema owner and an update to the field-set
contract in the same commit.

## Exterior geometry and conditions

Field defaults apply to exterior faces of field bodies or regions that no
boundary condition for that field claims. Author at most one of the default
token and the default condition relationship. Use the relationship for a
condition with values, such as inlet_outlet. The convection token retains
its existing meaning. OpenBoundaryAPI describes exterior-domain mappings.

For automatic regions, measure the tight bounds B of the exact reference
parts as modelled after any cuts. Use the authored region coordinate system
or model axes when absent. Measure the exact shapes because mesh chords
shorten round parts. L is the longest side of B. Choose its midpoint or an
explicit centre C. R is the distance from C to the farthest point on the
exact parts. Bounds corners do not determine R.

A centred cube has side s times L about C. A directional box starts with
that cube and moves the face on the positive side of the signed axis
outward by b times L. A centred sphere has radius s times R about C.
The scale s and directional extension b must be finite and positive.
Use an authored L or R directly. When the caller also supplies the exact
value, it must agree within 1e-6 relative to that exact value.

Provide the shape and a complete scale rule or complete computed geometry,
or both. Computed boxes require minimum and maximum bounds. Computed spheres
require a centre and radius. When both descriptions are present, each active
component must agree within 1e-6 times L for boxes or R for spheres.
Explicit extent forbids scale inputs.

Construct the full shape before applying any cutting planes. The authored
minimum, maximum, centre and radius describe that full shape in the region
frame. Cut boundaries target distinct BoundaryConditionAPI prims. Readers
verify planarity and keep the side containing the reference parts. Boundary
kind alone never specifies a cut.

Planar 2-D ignores z and uses squares and circles. In axisymmetry, only
the centred cube rule is supported. Use the revolved radial diameter
2 times r_max when determining L, centre the cube on the axis and return
the half section with radial bounds zero and s times L over two.

## Solve record profile

The default prim is `/Model`, a Scope with `ModelNameAPI`. Author `model:name`
and `model:irVersion`; set stage metres-per-unit to 1. Each top-level member
other than name and open boundary is a JSON value serialized into a USD string
attribute `model:record:<member>`. Numeric values must be finite. Absent
optional members use the model defaults. The open boundary is a separate
`/Model/OpenBoundary` prim.

| Block | Interpretation |
|---|---|
| Sources | A coil specifies current per turn in A and number of turns. Positive current circulates by the right-hand rule around the coil axis. Circular loops and finite solenoids specify centre, radius and section dimensions in m. Axis and radial reference are orthogonal unit vectors, defaulting to +Z and +X. |
| Materials | `domain` binds the material to a named region. Linear materials use dimensionless relative permeability. Nonlinear B–H uses an H-to-B table in A/m and T. Conductivity is in S/m. |
| Open boundary | The method token selects `kelvin` or `shell_transform`. The centre and inner and outer radii are in m. The current open-domain solve supports Kelvin and uses mesh labels to define the interface and gauge. |
| Geometry and mesh | Named regions bind material and excitation data to geometry. The geometry dictionary can supply a route-specific mesh reference. Resolve relative references against the input layer directory. Inline mesh blocks describe topology, region labels and zero-based point connectivity. |
| Symmetry | `mesh.symmetry_fraction` is the represented fraction of the full body. Current coil, Kelvin, nonlinear and HDiv solves require the full body (1). |
| Axisymmetric circuit | `axisymmetric_circuit` supplies domain, material and circuit objects. Static and harmonic studies use series or parallel connections. Harmonic frequency is in Hz. Transient studies accept current histories or a voltage history. Voltage feedback uses zero initial state and implicit Euler on a uniform time grid in s. |
| Periodic motor | The periodic motor geometry block supplies mesh and excitation settings for a pitch-matched planar rotating-conductor study. Motor profiles carry rotating and air-gap regions, axis, speed in rad/s, sector angle in rad, periodic or antiperiodic parity and phase-labelled windings. |
| Stream-function design | `design_problem` supplies a plane or cylinder winding chart, field target, conductor gap and optional bend radius in m, and surface current density limit in A/m. Use disjoint design and evaluation sample points. |
| Lattice design | The lattice topology geometry block selects `design` or `verify`; it carries the design domain and optimization inputs or the shape to verify. |
| HDiv demagnetization | The demagnetization geometry block specifies a body-only mesh and a finite nonzero applied field. The body has linear relative permeability above one. |
| Outputs | Point-field requests provide a name, a kind and either a single point or a list of points in m. Specialized routes return their own result blocks. |

## Result v1

The JSON object has schema identifier `radia-mcp.modelir-result.v1`. The
`case` object contains the SHA-256 of the input bytes and `prim_path`.
`requests` echoes the output requests. `fields` contains named point samples
with coordinates in m, flux density `B` in T and field strength `H` in A/m
when supplied. `integrals` holds named integral quantities. `provenance`
records implementation versions, route, solver, iterations, true relative
residual, residual gate applicability and status, symmetry fraction, threads
and wall time in s. A null residual represents an inapplicable measurement.
Optional route results are `design`, `axisymmetric_circuit`,
`periodic_motor`, `lattice_topology` and `hdiv_demag`.

## Analytic conformance

The [conformance directory](conformance/) pairs solve input layers with
expected on-axis fields for a circular loop and a finite solenoid. The
loop reference is the Biot–Savart expression for a circular filament.
The solenoid reference integrates that expression over an axial uniform
turn distribution. Use the stated relative Euclidean error limit at
each sample for each field vector. A **conformance check** applies the
criterion already stated by its validator or adopted validation record.
A comparison labeled **diagnostic, no criterion** records its measured
error without a numerical pass or fail decision. The [conformance index](conformance/README.md) lists the remaining public case builders and their existing checks.

## Route-specific record members

Required fields in this section are conditional on selecting the corresponding
route. Unqualified vectors use the world frame and all vector lengths below
refer to the number of components.

| Route and member | Type and SI unit | Presence and meaning |
|---|---|---|
| Coil and Kelvin `sources[].geometry.kind` | token | Required. `circular_loop`, `finite_solenoid` or `filaments` selects the winding geometry. Loops and solenoid stations are circular annuli. Results using arcs include optional `provenance.arc_geometry` with value `exact`. Filaments require `paths`, an array of point sequences in m. |
| Coil and Kelvin `sources[].geometry.radius`, `width`, `height` | numbers, m | Required. Mean radius and radial and axial section dimensions. |
| Coil and Kelvin `sources[].geometry.center` | three numbers, m | Optional. Centre defaults to the origin. |
| Coil and Kelvin `sources[].geometry.axis`, `radial_reference` | unit three-vectors | Optional. Axial and first in-plane directions of the right-handed winding frame. |
| Solenoid `sources[].geometry.length`, `quadrature_order` | number in m, integer | Required. Winding length and axial integration order. |
| Coil and finite-element routes `outputs[].kind`, `name` | tokens or strings | Required. `B_at_point` requests magnetic field samples. Kelvin also accepts `energy`, reported in J. |
| Point output `outputs[].point`, `points` | triple or array of triples, m | Supply one location or an array of locations. |
| Kelvin, nonlinear, motor, lattice verification and HDiv `geometry.mesh` | string | Required. Solver-readable mesh asset path; relative paths are resolved at the input layer. |
| Kelvin `geometry.kelvin.reduced_materials`, `total_materials`, `exterior_materials` | arrays of label strings | Required. Mesh regions for reduced potential, total potential and transformed exterior. |
| Kelvin `geometry.kelvin.interface_boundary`, `kelvin_interface_boundary`, `gauge` | label strings | Interface and transformed interface labels are required. The gauge label defaults to `GND`. |
| Kelvin `geometry.kelvin.offset`, `projection_relative_tolerance` | vector in m, dimensionless number | Required. Offset of the transformed domain and relative interface projection tolerance. |
| Nonlinear `geometry.nonlinear.background_field_t` | three numbers, T | Required without coils. Uniform imposed flux density. |
| Nonlinear `geometry.nonlinear.nonlinear_tolerance`, `maximum_iterations`, `anderson_depth` | dimensionless number, integers | Optional. Relative field convergence tolerance, iteration limit and acceleration history depth. |
| Axisymmetric `axisymmetric_circuit.domain`, `materials`, `circuit` | objects | Required. Meridional mesh and boundary settings, label-to-material mapping and excitation/time configuration. |
| Axisymmetric domain `vol_text`, `element_family`, `dirichlet_boundaries` | string, token, label array | Inline mesh and discrete domain settings. Coordinates are radial and axial in m. |
| Axisymmetric material `permeability_h_per_m`, `conductivity_s_per_m` | numbers in H/m and S/m | Absolute permeability and electrical conductivity by region. |
| Axisymmetric `circuit.operation` | token | Required. `magnetostatic`, `harmonic` or `transient`. |
| Axisymmetric `circuit.circuit.operation` | token | Coupled static or harmonic uses `series` or `parallel`; voltage-driven transient uses `branch_voltage`. |
| Axisymmetric `circuit.branches` | object array | Branch names, material region labels and turn counts. |
| Axisymmetric coupled `circuit.circuit.branch_impedance_ohm`, `circuit_current_a` | array in Ω, number in A | Branch impedances and imposed circuit current for the series example. |
| Axisymmetric `circuit.frequency_hz`, `branch_current_a` | number in Hz, array in A | Harmonic drive frequency and branch excitation. For the linear coupled circuit, returned complex amplitudes share the caller’s peak or RMS input convention. No loss is returned. The circuit’s `phase_convention` selects the time convention and defaults to `exp(+jwt)`. |
| Axisymmetric transient `circuit.time_s`, `branch_current_history_a`, `theta`, `initial_state` | number arrays in s and A, dimensionless number, token | Time grid, prescribed current where used, time integration weight and initial-state selection. |
| Axisymmetric voltage `circuit.circuit.branch_resistance_ohm`, `branch_voltage_history_v` | branch array in Ω, time-by-branch array in V | Required in voltage mode. Positive branch resistances and applied voltage at each time sample. |
| Axisymmetric `operation` | token | Required. `magnetostatic` permits prescribed sources or a circuit. `nonlinear_static` uses prescribed branch currents and a B–H curve. `harmonic` supports prescribed branches, driven regions, or an external vector potential. `transient` supports prescribed current or branch voltage histories. |
| Axisymmetric `current_density_a_per_m2`, `permanent_magnets` | material-label maps | Optional. Impressed azimuthal current density and magnet records with `coercive_field_a_per_m` and `angle_from_radial_deg`. |
| Axisymmetric `ring_currents`, `point_potentials`, `dof_constraints` | arrays of triplets | Optional. Ring position (r, z) and current in A, constrained point (r, z) and azimuthal potential in Wb/m, and signed master/slave DOF identifications. Point and DOF constraints require higher-order elements. |
| Axisymmetric `driven_region_excitation` | object | Optional harmonic excitation. Supply `material` and exactly one of `total_current_a` or `potential_v_per_radian`, each a real/imaginary pair with `exp(+jwt)` time dependence. Returned complex amplitudes share the caller’s peak or RMS input convention. No loss is returned. |
| Axisymmetric `applied_vector_potential_wb_per_m` | object | Optional harmonic excitation. `radial_gradient_t` supplies a peak real/imaginary pair with time dependence exp(+j omega t). The external potential is that gradient times r, in Wb/m. The induced electric field is -j omega times the total potential. |
| Axisymmetric `materials.*.bh_curve` | array of objects | Each point supplies `b_t` and `h_a_per_m`. Branch-current harmonic material response uses RMS inputs and peak B for the secant law. Applied-potential phasors are already peak values. |
| Motor `geometry.periodic_motor.time_step_s`, `frequency_hz`, `step_angle_rad`, `steps` | numbers in s, Hz and rad, integer | Required. Time increment, excitation frequency, signed pitch rotation and number of increments. |
| Motor `geometry.periodic_motor.outer_boundary`, `conductivity_s_per_m` | label string, label-to-number map in S/m | Required. Constrained boundary and conductor conductivity. |
| Motor `geometry.periodic_motor.machine_winding` | label-to-object map | Required. Each excited region gives `current_density_a_per_m2` and `phase_rad` in A/m² and rad. |
| Stream function `design_problem.winding_surface`, `target_field` | objects | Required. Surface chart and independent field objective. |
| Stream function chart `kind`, `radius`, `origin`, `u`, `v` | token, number, triple, arrays; coordinates in m | `plane` or `cylinder`; radius is required for a cylinder. Origin defaults to zero. Chart axes increase; the cylinder first coordinate is arc length. |
| Stream function chart `periodic`, `axisymmetric`, `basis_stride`, `cut_coordinate` | booleans, integer, number in m | Optional. Periodic seam, axial-only potential, basis subsampling and single-stroke cut location. |
| Stream function target `points`, `gradient_direction`, `field_direction`, `gradient_strength`, `relative_tolerance` | triples in m, unit vectors, T/m, dimensionless number | Required. Design locations, differentiation and measured component directions, target gradient and fit tolerance. |
| Stream function target `origin`, `K`, `reweight_steps`, `correction_steps` | triple in m, number, integers | Optional. Gradient origin and reweighting and correction controls. |
| Stream function `conductor_gap`, `jmax`, `bend_radius` | numbers in m, A/m, m | Gap and sheet current limit are required. Bend radius is optional. |
| Stream function `leads`, `evaluation_points`, `requested_outputs` | coordinate arrays in m, token array | Optional. Lead polylines, independent evaluation locations and selected outputs. |
| Lattice `geometry.lattice_topology.operation` | token | Required. `design` optimizes occupancy; `verify` uses a body-fitted mesh. |
| Lattice design `design_domain` | object | Required. `occupancy` is a 3D cell mask; `origin_m` and `pitch_m` locate it, `target_cells` sets final count, `bh_table` supplies constitutive data and `byte_limit` bounds allocation. |
| Lattice design `objective` | object | Required. `probes_m`, `applied_field_a_m` and `target_induced_field_t` define probe coordinates, applied H and target induced B. |
| Lattice verify `design`, `label_contract`, `shape_sha256` | objects and string | Required. Prior design, mesh labels and expected shape digest. |
| HDiv `geometry.hdiv_demag.applied_field_a_per_m`, `solver_tolerance` | triple in A/m, dimensionless number | Applied field is required and nonzero. Solver tolerance is optional. |

The open boundary requires a method, centre and positive inner radius when
present. The shell transform additionally requires an outer radius greater
than the inner radius. Air, shell and outer-boundary relationships identify the
mesh regions and boundary when authored.

## Unknown names

Starting with ModelIR 1.1.0, a reader must reject unknown applied API schemas
and unknown authored properties in ModelIR namespaces. Properties defined by
the prim's registered USD type or applied USD APIs, plus `xformOpOrder` and
`xformOp:*`, are recognized. Arbitrary primvars require an annotation declaration.

Other property names are allowed only if their first colon-separated component
is listed in the optional `string[] model:annotationPrefixes` on the default
prim. Annotations are reported and carry no model semantics. A prefix list
cannot include ModelIR prefixes, `xformOp`, empty strings, duplicates, or
strings containing colons. A model is invalid if a physical value is given
only in an annotation or in `customData`. Tools cannot detect this. Writers
must put physical values in spec fields and report any gaps in expressiveness.

From 1.1.0, authored ModelIR properties require the API that defines them.
Writer-owned record properties are exempt. Earlier records only report unapplied properties.

Readers must apply or reject non-identity local transforms, reset-stack
markers and time-sampled transform operations. An authored transform operation
omitted from `xformOpOrder` is rejected even if its value is identity or the
reader supports transforms, and an inverse entry counts as listing the operation. Known ModelIR fields without
their defining API and unregistered prim types are reported. For version
1.0.x and draft 0.8, all these findings are reported without rejecting the record.

## Asymptotic open boundaries

For three-dimensional electrostatics, `boundary:kind = asymptotic_open`
sets the potential to zero at infinity through the face condition
`dV/dn + ((n·r)/|r|²) V = 0`, where `r = x − origin` and `n` is the
outward unit normal of the computed region. Add
`∫ ε ((n·r)/|r|²) V v dS` to the weak form, with the permittivity of the
computed region at the face. The law is exact for a point charge at the
origin in a homogeneous medium on any closed surface enclosing it.
Otherwise it is approximate.

Author order 1, a finite origin in metres in the model coordinates of
the support faces, and exactly one electrostatic field. The model space
must specify `three_dimensional`. Author supports unless the condition is
the field's default through `field:defaultBoundaryCondition`. Such a default
covers the unclaimed exterior faces and requires omitting supports and the
default token. An explicit asymptotic boundary can coexist with a default
token or a different default condition for the unclaimed faces.
Other boundary kinds forbid the order and origin properties.
Explicit supports cannot overlap another condition for the same field, except
that a displacement condition may share supports with a prescribed shell
rotation or an edge moment.

For order 1, the origin must lie off the support faces, and `n·r` must be nonnegative
everywhere on them. Sampling does not prove this over a curved face.
The reader is responsible for checking each whole face.

`OpenBoundaryAPI` maps an exterior domain. The asymptotic condition acts on
faces. Choose one treatment for each outer boundary.


Order 2 applies to three-dimensional magnetostatics. Use the same origin,
single-field, default and support conventions, with one magnetostatic
field and homogeneous nonmagnetic medium of reluctivity $\nu_0$ at the
boundary. $R$ is the mean distance from boundary:asymptoticOrigin over
the distinct corner nodes of the entire boundary. A reader refuses any
corner node farther than $10^{-3}R$ from that sphere. Each other geometry
node must lie within $10^{-3}R$ of the sphere or of its position on the
straight-sided face, evaluated at the same reference-element node using
the first-order face map through its corners. A reader refuses a node
that meets neither tolerance. Straight-sided faces approximate the
sphere with decreasing geometric error under refinement.

The condition on $\mathbf n\times\nabla\times\mathbf A$ uses a surface
curl operator defined by its weak form. Add
$\frac{R}{2\mu_0}\int(\mathbf n\cdot\nabla\times\mathbf A)
(\mathbf n\cdot\nabla\times\mathbf A')\,dS$ to the curl-curl form.
The coefficient uses the one boundary-wide $R$. The normal and surface
measure are those of the meshed face. This term is gauge invariant.
For tangential multipole fields of degree
$l$, the equation is $d(r A_t)/dr=-[l(l+1)/2] A_t$. The ratio of returned
to outgoing magnetic scalar potential at the face is
$\frac{l+1}{l}\frac{l(l+1)/2-l}{l+1+l(l+1)/2}$.
The boundary is exact for a dipole at the origin.

## Phase and amplitude of frequency sources

In the Python record, `Source.phase_rad` sets the phase in radians of the real
excitation `I(t) = Ipeak cos(2 pi f t + phase_rad)`, with `f = Study.frequency`.
Positive phase leads and omitted phase means zero. The same rule applies to
`Source.j_density`. In frequency studies with nonzero current or any current
density, `Study.phasor_amplitude` declares whether the numeric amplitude is
`peak` or `rms`. The two fields apply only to frequency studies. Unset keys
are omitted. Version 1.0.x records can leave the convention unstated.

The corresponding typed fields are `coil:phase` and `study:phasorAmplitude`.
Use `study:phasorTimeConvention` when storing complex data and when a law
depends on the time convention, such as electric currents and electromagnetic
waves in frequency studies. The peak phasor
is `Ipeak exp(+j phase_rad)` under `exp(+jwt)` and its conjugate under
`exp(-jwt)`. Published token fields remain open to legacy spellings in 1.0.x records.
From 1.1.0, authored tokens with schema allowedTokens must use a listed value.

## Imported study results

Apply `ImportedStateAPI` to a separate prim for each imported state. Link its
receiving study and choose exactly one source, a values asset or another study
in the same stage. Only transient source studies require a physical source
time in seconds. Eigenfrequency and buckling results have undefined amplitudes.
Self-dependencies and study cycles are invalid. Heating from a harmonic study
is time averaged. Quantities with phase are outside this version.

| Quantity | Role | Targets | Values location | Components and SI unit |
|---|---|---|---|---|
| displacement | deformed_geometry | regions | node | 3, m |
| volumetric_heating | load | regions | node or element | 1, W/m³ |
| temperature | load for thermal strain | regions | node | 1, K |
| temperature | initial_value | regions | node | 1, K |
| pressure | load, normal into the body | supports | node | 1, Pa |
| velocity | initial_value | regions | node | 3, m/s |
| velocity | frozen_field | regions | stationary study only | m/s |
| pressure | initial_value | regions | node | 1, Pa |

Choose exactly one nonempty set of resolved targets, as listed above. Loads
and initial values require one receiving field. A geometry deformation applies
to every field in its study and forbids a field relationship. For displacement
and velocity, use two components when `space:kind` is planar or axisymmetric.
Deformed geometry requires isotropic materials on the affected regions because
material-axis rotation is undefined. The check is conservative. Every affected
region requires a resolved material. Its authored matrix tensors and applicable
override tensors must be exact scalar multiples of the identity. Elastic
stiffness tensors, temperature-dependent stiffness matrices, piezoelectric
materials and permanent magnets on the material or region are rejected.
Material axes alone are allowed.

A velocity initial value and pressure initial value must occur together, with
identical receiving study, field and regions. Both must refer to the same
source study and time, or both assets must refer to the same mesh hash.
Imported states with the same study, field, quantity and role must have
disjoint targets. An authored initial condition of the same quantity, field
and region conflicts with an import except for frozen flow.

A `frozen_field` velocity import holds one fluid field at the values of a
stationary source study for the entire receiving study. It takes no values
asset. If the source lists `study:fields`, that list must include the fluid
field. The receiving study must list its solved fields and exclude the
frozen field. It may solve passive scalar fields, thermal fields, or both,
linked to the fluid field through `field:advectingField`. For turbulent flow
the import holds eddy viscosity from the same solution with the velocity.
When the source solution includes turbulent kinetic energy, the import
also holds that solution's turbulent kinetic energy.
No pressure partner is required. The same receiving study and field cannot
also import a velocity initial value. An authored initial condition for the
flow can coexist with the frozen import.

A reader refuses a study solving a passive scalar or thermal field if any
region shared with its advecting field is missing velocity from both a
same-study solution and a frozen-field import.

A values asset is an HDF5 file containing an int64 vector `index` of zero-based
mesh indices and a float64 matrix `values` with one row per index and one
column per component. Use the mesh file order, including the mesh element
block order for element indices. Cover each node or element on the specified
regions or supports exactly once. Negative or repeated indices, incomplete
or extra coverage, and non-finite values are invalid. Use SI and global x, y, z
component order, planar x, y, or axisymmetric r, z. Supply both lowercase
SHA-256 digests. The caller compares the mesh hash and supplies the expected
indices and component count to `read_imported_values`. Asset location is
required for values and forbidden for a source study. Source studies imply no
mesh mapping. A reader that needs one must refuse the input or document its
mapping.

Study predecessor and restart fields, boundary result fields, and
`boundary:kind = referenced_field_load` depend on solver files and have no
neutral meaning. From 1.1.0 they require an imported state in the stage. The
imported state provides the source and the solver file fields record
provenance. Earlier records keep their existing behavior. Package model
readers refuse stages with ImportedStateAPI until they can apply it.

## Control-point interpolation and cylindrical remanence

For `cubic_bspline_control_points`, both coordinates of each row are control
points of the same clamped cubic B-spline. With n rows, the knots consist of
four zeros, interior knots i/(n−3) for i = 1 through n−4, and four ones.
The abscissas must increase strictly. Evaluate y(x) by finding the parameter
whose curve abscissa is x. Only the first and last rows are guaranteed to be
interpolated. The `cubic_spline` method passes through every row.
Two rows give a line, three are invalid, and four or more define the cubic curve.
A property table authored with `spline` requires the reader to state its interpolation rule.
For B–H data the coordinates are H and B. A side-specific extrapolation
token overrides the general token. Linear extrapolation uses the first two
rows below the table and the last two above it. An unspecified side policy
must be refused when extrapolation is needed.

The default magnet direction law is uniform. Cylindrical components use
a model-axis origin o and unit axis a. Project x−o perpendicular to a and
normalize it to obtain e_r, then take e_t = a × e_r. Multiply the remanence
norm by c_r e_r + c_t e_t + c_z a. The coefficients form a unit vector.
This law is incompatible with material and region coordinate systems.
Readers must refuse regions containing the axis, where the direction is
undefined.


For ModelIR 1.1.0, above the last B-H row, vacuum_permeability extends
the last point with slope μ₀ = 4π × 10⁻⁷ H/m and linear_last_two_rows
uses the last two rows' slope. The reject rule refuses evaluation there.
An omitted rule is unknown and the reader refuses evaluation there.
Below the first row, a table starting at H = 0 is odd, B(−H) = −B(H).
For other starting points the lower-end behavior is unstated.

### Akima B-H interpolation

Use bh:interpolation = akima for the Akima (1970) piecewise cubic.
Author bh:interpolationVariable only with akima. With flux_density the
curve gives $H$ as a function of $B$ through every row, and $B(H)$ is
its inverse. With field_strength the curve directly gives $B(H)$.
The two columns have equal length, at least three rows, and each column
is finite and strictly increasing. A reader refuses Akima interpolation
when the interpolation variable is missing.

Let $m_i$ be the slope of segment $i$ between consecutive rows. From
ModelIR 1.2.0, `bh:startSlopeRule` on an Akima B-H curve selects the
lower-end extension for either interpolation variable. With `extrapolated`
or with the rule omitted, use $m_{-1}=2m_0-m_1$ and $m_{-2}=3m_0-2m_1$.
With `odd_reflection`, the first row must have $B=H=0$. Use $m_{-1}=m_0$
and $m_{-2}=m_1$, the slopes from continuing the curve with odd symmetry.
The slope at row zero is then $m_0$, and only the first two intervals
can differ from the extrapolated rule. At the upper end, if $m_j$ is the
last segment slope, use
$m_{j+1}=2m_j-m_{j-1}$ and $m_{j+2}=3m_j-2m_{j-1}$. The node slope is
$t_i=(w_Lm_{i-1}+w_Rm_i)/(w_L+w_R)$, with
$w_L=|m_{i+1}-m_i|$ and $w_R=|m_{i-1}-m_{i-2}|$. When both weights
vanish, use the mean of $m_{i-1}$ and $m_i$. Interpolate between rows
with the cubic Hermite polynomial using these node slopes.

The curve applies to field magnitudes. Author only the magnitude rows.
Odd reflection supplies just the two lower-end slopes. A reader refuses any
curve whose derivative is nonpositive anywhere over the rows. The two columns
have no USD time samples when `bh:startSlopeRule` is stated. Validation
makes this check when `bh:startSlopeRule` and `bh:interpolationVariable` are
both stated. Beyond the last row, bh:extrapolation applies.

## Bilinear plasticity and inertia relief

Small-strain associative von Mises plasticity uses an additive strain split.
The yield function is sqrt(3 s:s/2) − (σ_y0 + H κ), where s is deviatoric
stress and κ is equivalent plastic strain. H = E E_t/(E − E_t) for a total
uniaxial strain tangent 0 ≤ E_t < E. Author the stress–strain measure and
both isotropic elastic constants. Tensor and temperature-dependent stiffness
are incompatible with this law.

A material with `elastic:stiffnessTemperatureValues` must not author
`elastic:stiffnessTensor`, `elastic:youngModulus` or `elastic:poissonRatio`,
in any ModelIR version. The constants are neither a fallback nor a reference
value, and a file with both is refused.

In a stationary elastic study, inertia relief adds three translational and
three rotational acceleration components whose body forces balance the applied
resultant force and moment. Supply density on every structural region and leave
rigid modes free. The flag defaults to false and an omitted body selection
covers all elastic bodies. Readers must check that the bodies form a single
connected set. Compare stress and strain, or remove arbitrary rigid motion
before comparing displacements.

A point load acts at supported vertices of elastic or piezoelectric fields.
Author both the force vector in model axes (N) and its basis.
With per_point, each vertex receives the vector. With total, each vertex
receives an equal share. Each support is a vertex with an authored centroid.
For planar models the force acts on the whole positive authored thickness.
Axisymmetric models and default boundaries cannot use point loads.
Point loads are compatible with inertia relief.

From ModelIR 1.2.0, `study:inertiaReliefAccelerations` selects a nonempty list of distinct rigid
accelerations in model axes and requires `study:inertiaRelief = true`.
An omitted list selects all rigid components. In planar space, a translation
axis must lie in the plane and a rotation axis must be parallel to
`space:planeNormal` (model z by default). In axisymmetric space only a model
translation axis parallel to `space:axisDirection` is available. An oblique
direction may therefore have no corresponding token.

Let c be the centre of mass of the selected bodies, m their mass, I their full
inertia tensor about c, and F and M_c the applied resultant force and moment
about c. For each listed translation, a_i = F_i / m. For the listed rotations L,
solve I_LL alpha_L = M_L with the principal submatrix of I, including its
products of inertia. Unlisted accelerations are zero. Apply the body force
density -rho (a + alpha × (x - c)). The residual has force F_U on the unlisted
translations and moment M_U - I_UL alpha_L on the unlisted rotations. With all
six components selected in three-dimensional space both residuals vanish,
equivalent to an omitted list.

With an authored list, `study:suppressRigidBodyMotion = true` and
`study:rigidModeRestraints` containing `nodal_mean_zero` may carry the residual.
A reader refuses a nonzero residual without this restraint, using a stated
tolerance. Boundary conditions that restrain rigid modes remain incompatible.

For N restrained nodes with centroid g and offsets r_i = x_i - g, the
transpose of the two mean constraints gives nodal reactions
f_i = -F_res / N + b × r_i. The factor 1/N in the rotational constraint is
absorbed into b. The moment equation about g is
(sum_i (|r_i|² Id - r_i r_i^T)) b = -[M_res,c + (c - g) × F_res].
The mesh determines these reactions. A zero residual gives zero reactions
and the restraint selects the rigid motion.

## Electric and thermal contact resistance

Author one resistance basis and its matching positive value for each active
channel, with disjoint primary and secondary supports. Positive transfer
points from primary to secondary. The potential or temperature difference
divided by areal resistance gives pointwise current or heat flux density.
The `total_uniform` basis spreads the resistance over the primary support.
For primary area S, use R_areal = R_total × S in the pointwise law.
A layer of thickness t and conductivity k has areal resistance t/k.

## Mechanical contact

From ModelIR 1.2.0, author `contact:discretization = node_to_flat_facet`
on a ContactAPI with disjoint `contact:primarySupport` and
`contact:secondarySupport` on elastic fields. Author
`contact:frictionCoefficient = 0`. The validator accepts an omitted
coefficient as unknown, and a reader requires it. Without the discretization
word, the reader states its own discretization.

Use three-node edges in planar models and six-node triangles in
three-dimensional models on both sides. Split the secondary edge into
(0, 2) and (2, 1), with midpoint 2. Split the secondary triangle into
(a, ab, ca), (ab, b, bc), (ca, bc, c), and (ab, bc, ca), with midside
nodes ab, bc and ca. Use current positions y = X + u even when geometric
nonlinearity is disabled. Test every primary face node once, including
midside nodes. Axisymmetric models and linear or quadrilateral faces
are outside this discretization.

For each primary node, take the nearest piece with outward unit normal n.
The perpendicular foot y_c = Σ_k w_k y_k uses linear weights that sum to
one. The gap g = n · (y_p − y_c) is positive when open. Each solved state
satisfies g ≥ 0, λ ≥ 0 and λg = 0. Apply λn to the primary node and
−w_k λn to each piece vertex k. The resultant and moment vanish because
the foot lies on the line of action. The multiplier λ is a nodal force
in newtons, integrated over the positive authored thickness in planar
models. The law uses neither area weights, penalties nor smoothed normals.

Use the authored initial positions. The solution removes initial overlap,
and an initial gap closes before force develops. An authored
`contact:penetrationTolerance` is a solver setting. The discrete solution
requires zero gap at nodes carrying force. The word does not define which
normal applies when the nearest point lies on the border of two pieces, or
what applies to a node beyond the outer edge of the whole secondary support.
The reader states its choice there, and results can differ between
implementations.
Impact and velocity conditions are unspecified. The discrete solution
depends on the mesh and the primary side. Stiffness integration is set
separately by `field:stiffnessQuadrature`.

From ModelIR 1.2.0, `contact:discretization = matched_face_penalty` uses
one primary and one disjoint secondary support on elastic fields in three
dimensions. The reader requires flat six-node triangular faces, matched
one to one by all six node coordinates within 1e-9 times the shortest
triangle edge. The two sides may number nodes separately. The initial gap
is zero. The two sides may share mesh nodes, meaning the same node index in
both connectivities. The gap at a shared node remains zero. In each
six-node row the corners 0, 1, 2 come first, followed by the midside nodes
of edges 0–1, 1–2 and 2–0.

The reader requires one positive finite `contact:normalStiffnessPerArea`
value k in N/m^3 per primary face, in the order of that support's required
`geometry:elementIndices`. The reader requires zero
`contact:frictionCoefficient`. Penetration tolerance is inapplicable.

Use the `seven_point` triangle rule with the local surface Jacobian.
Interpolate both displacements with quadratic shape functions. At each
point the gap is g = (u_secondary - u_primary) dot n, where n is the
undeformed unit normal from primary to secondary. With pressure
p = k max(-g, 0), apply +p n to the secondary and -p n to the primary.
There is no tangential traction. Penetration remains under compressive load.

The penalty energy is the integral of k min(g, 0)^2 / 2. It is convex and
path independent. The reader owns the solution strategy, including any
continuation in k. The reader requires stationary studies with geometric
nonlinearity disabled.

## Acoustic boundaries and electrode kinetics

Prescribed acoustic pressure is total, compression-positive pressure.
Explicit supports are faces (dimension 2) in three-dimensional space and
edges (dimension 1) in planar and axisymmetric spaces. With no authored
`space:kind`, explicit supports follow the face rule. Support kind and
dimension may be omitted.
The physical waveform is P_peak cos(ωt + phase), independent of the solver
phasor time convention. Author peak or RMS amplitude convention on every
frequency study using that acoustic field, and convert RMS to peak for the
waveform. For acoustic impedance, outward normal velocity gives pressure
p = (R + iX) v_n under exp(+iωt). Conjugate the impedance under exp(−iωt).
The imaginary part defaults to zero and positive X is mass-like. Author
the real part when supplying an imaginary part.

When `boundary:field` targets an elastic or piezoelectric field, an
`acoustic_impedance` condition on an exterior face applies traction
t = −(R + iX) vₙ n, with outward unit normal n and outward normal velocity
vₙ. Under exp(+iωt), velocity is iω times displacement. Tangential traction
is zero. The pressure-field sign and conjugation rules apply. Positive
R removes energy at a mean rate per area of ½R|vₙ|² for a peak amplitude.
This condition acts in frequency and eigenfrequency studies, using the complex
angular frequency in the latter, and gives zero traction in a stationary
study. A transient reader uses t = −R vₙ n and refuses a nonzero X.
A reader refuses the condition with geometric nonlinearity enabled.

On a shared face of two solid regions of the field with continuous
displacement, apply the force per area once per face. Reversing n also reverses
vₙ and gives the same force. The meaning is unspecified for discontinuous
displacement at a shared face, so a reader refuses it.

Electrode kinetics applies on the electrolyte's electrode surface in an
electric currents field. With η = φ_m − φ_e − E_eq, the anodic branch is
j = j₀ exp(η/b) and the cathodic branch is j = −j₀ exp(−η/b). Positive
current enters the electrolyte. Divide a slope per decade by ln 10 to
obtain b. Specify either the metal potential or the signed total current.
Under current control, the metal potential is one unknown shared across the
supports. A Tafel branch admits only nonzero current of the matching sign.

For the decadic form η = a₁ + a₂ log₁₀(|j|/(1 A/m²)) on the anodic
branch (use |η| on the cathodic branch), use b = a₂/ln(10) and
j₀ = 10^(−a₁/a₂) A/m². This j₀ is the extrapolated current density at η = 0.

The linear branches obey |η| = η₀ + R_c |j|. Both η and j have the sign
of the branch. Supply a nonnegative overpotential offset η₀ and a positive
areal resistance R_c for linear kinetics. Supply exchange current density
and slope only for Tafel kinetics. Readers must refuse linear branch
evaluation below the offset or with the opposite overpotential sign.
Pressure requires existing support faces or an exclusive field default.
Electrode kinetics requires existing electrode faces and cannot be a field default.

### Extruded electrode film

With `boundary:electrodeFilmModel = extruded_flat_facet`, use six-node
triangles bounding a three-dimensional electric currents field.
Supply a prescribed metal potential φ_m and a finite positive
`boundary:electrodeFilmThickness` h in m. All four electrode laws apply.
No other boundary condition of the same field may act on a face with a film,
and a reader refuses such an overlap.

Translate the face by h along the unit normal m of the plane through its
three corner nodes. Let n be the unit normal of the face at the integration
point. Both normals point out of the electrolyte and n · m > 0. The
potential varies linearly along m from the electrolyte potential u to φ_m.
Evaluate its gradient once through the thickness, at the midpoint.
With G and Gv the surface gradients of u and the test function v, use

```text
q(u) = G/2 + n ((φ_m − u)/h − (G · m)/2) / (n · m)
q0(v) = Gv/2 − n (v/h + (Gv · m)/2) / (n · m)
s = j h / (φ_m − u)
```

Evaluate j from the electrode law at the integration point. E_eq enters
only through j. At convergence, refuse φ_m = u or negative s. Readers
choose how to pass such states during iteration. At j = 0 with φ_m
different from u, s = 0 is allowed. Replace the usual electrode
face term with the integral of s h (n · m) q(u) · q0(v) over the face on
the left side of the weak equation. On a flat face with constant u the
integrand is the usual −j v. With varying u the layer also conducts along
the face. `field:boundaryMatrixQuadrature = edge_midpoints` applies with
the curved face geometry. When absent, the reader states its face rule.

`boundary:electrodeFilmReversedFaces` can target GeometryBindingAPI
prims with `geometry:meshAsset`, `geometry:meshSha256`,
`geometry:meshFormat`, `geometry:elementKind = tri6` and
`geometry:elementIndices`. The indices select triangles in the identified
mesh file. A reader refuses any selected triangle outside this record’s
electrode supports in the same mesh. Match faces by mesh identity and
face row, or by the same six-node connectivity when a support identifies
the face through a volume element. On selected triangles both n and m
point into the electrolyte.
All other triangles use outward normals. The choice changes the result
only on faces whose six nodes are not coplanar. A planar face with curved
edges has n = m, and both choices of side agree there. When the
relationship is absent and a face has six nodes that are not coplanar,
the reader states that it used outward normals on all triangles. An
authored empty relationship selects no triangles.

### Uniform electrolyte potential

With `boundary:electrodeSurfacePotential` = `uniform_electrolyte`, a
linear electrode shares one unknown electrolyte potential u_s on all its
supports. `boundary:current` gives the total current I entering the
electrolyte. I must be nonzero and have the sign of the electrode law.
The local current density follows from the field solution and may differ
from I/A or change sign, because only its integral is prescribed. Use
the [prescribed current electrode](#prescribed-current-electrode)
discrete equation for this common support value and total current.
Another condition must fix the potential level. Readers refuse the model
when that level is free.

Evaluate the kinetics at the signed mean current density I/A to obtain
φ_m = u_s + E_eq + sign (η₀ + R_c |I|/A), where A is the area of the actual,
possibly curved support faces and sign is +1 for the anodic law and −1 for the cathodic law.
The coefficients do not affect the electrolyte field. Without this word,
the current-controlled condition shares one unknown metal potential and
imposes the kinetics locally.

## Total heat power

`distributedSource:totalHeatPower` states heat input in W, uniform over the
volume of all supports together. Negative values remove heat. A reader that
works on a mesh divides by the integrated volume of that mesh, so the applied
power equals the authored value even where straight edges approximate a curve.
The total refers to the modelled supports, without a symmetry factor. The
volume is the revolved one in an axisymmetric model, and a planar model needs
a positive depth from `field:thickness` or `space:thickness`. A time function multiplies the power.

## Linear film convection

The linear_film law for a thermal field gives outward heat flux
q = h (T − ambientTemperature), where T is surface temperature.
The coefficient h may be scalar or reference one PropertyTableAPI via
boundary:heatTransferCoefficientTable. A table requires strictly increasing
temperatures in K, nonnegative coefficients in W/(m² K) and
table:temperatureMeaning set to surface. Author either a scalar or a table.
Table interpolation and lower and
upper end rules use the existing table properties. An omitted end rule
refuses evaluation beyond that end. When h is authored and the
model is omitted, the same linear film law applies.

## Electrostatic charges and applied magnetic fields

Uniform region charge enters the electrostatic equation as div D = rho.
A three-dimensional point charge adds Q v(x0) per vertex to the weak
right-hand side. The support centroid gives x0 in model axes. Isolated
vertices are valid and the reader requires a mesh node at each charge.
Potential is singular at the charge and its self-energy is undefined.

The applied field is the uniform field far from bodies and sources in the
exterior material. The total is applied plus reaction field. Author either
flux density in T or field strength in A/m in global axes. An optional
time function multiplies the value. Frequency studies interpret it as an
in-phase real amplitude with the declared peak or RMS convention.

In stationary and frequency studies, a `perfect_magnetic_conductor` boundary
record or default exterior condition of a field with an applied field imposes
zero tangential reaction field. The total field satisfies n × H = n × H₀.
H₀ is the applied field strength, or B₀ divided by exterior-material
permeability when the applied quantity is `magnetic_flux_density`. With no
applied field the condition is n × H = 0. A reader refuses the combination
with an applied field in a transient study. It also refuses an applied
field combined with `perfect_electric_conductor`.

## Flow boundaries and buoyancy

The standard_k_epsilon and sst_k_omega turbulence models describe turbulent
fluid fields. An omitted wall treatment is unknown and readers never assume one.

The two_layer_wolfshtein_wall_function treatment uses
$Re_y=\sqrt{k}y/\nu$. For $Re_y\le 200$, $\epsilon=C_\mu^{3/4}k^{3/2}/l$,
$l=\kappa y(1-\exp(-Re_y/A))$, and $A=2\kappa C_\mu^{-3/4}$.

In the first layer, $u_*=C_\mu^{1/4}\sqrt{k_1}$ and $y^+=u_*y_1/\nu$.
The wall shear is $\rho\nu(y^+/u^+)U_1/y_1$ and the first-layer eddy
viscosity is $\nu(y^+/u^+-1)$. Use $u^+=y^+$ for $y^+\le5$ and
$u^+=\ln(Ey^+)/\kappa$ for $y^+\ge30$. A reader refuses to solve if a wall
point has $5<y^+<30$. The placement of $y_1$ and $U_1$ at a node or cell
centre is unspecified.

Author positive dimensionless field:wallLogConstant ($E$) and
field:wallKarmanConstant ($\kappa$) only with this treatment. A reader
refuses to solve if either constant is missing.

For the two_layer_wolfshtein_wall_function treatment, field:wallBlending
may be power_mean with a positive field:wallBlendingExponent $n$.
Use $u^+=y^+$ for $y^+<1$. At every $y^+\ge 1$ use
$u^+ = [(y^+)^{-n}+(\ln(Ey^+)/\kappa)^{-n}]^{-1/n}$.
A reader refuses $E\le 1$ for this blend. When the blending word is
omitted, use the separate viscous and logarithmic branches defined above.

### Thermal wall functions

A thermal field with field:advectingField may declare
field:thermalWallTreatment = jayatilleke_wall_function. At positive
first-point distance $d_1$, use $u_* = 0.09^{1/4}\sqrt{k_1}$,
$y^+ = u_*d_1/\nu$ and wall-to-fluid flux
$q = \rho c u_* (T_w-T_1)/T^+$. Use $E$ and $\kappa$ from the
advecting flow's wall constants. The velocity blend does not enter $T^+$.

The viscous value is $T_v^+=Pr\,y^+$. The logarithmic value is
$T_\ell^+=Pr_t[\ln(Ey^+)/\kappa+P]$, where
$P=9.24[(Pr/Pr_t)^{3/4}-1][1+0.28\exp(-0.007 Pr/Pr_t)]$.
A reader requires field:turbulentPrandtlNumber for $Pr_t$.
Set $G=0.01(Pr\,y^+)^4/(1+5Pr^3y^+)$. With
field:thermalWallBlending = kader, use
$T^+=\exp(-G)T_v^++\exp(-1/G)T_\ell^+$ throughout, with $T^+=0$
at the wall. Without a blend, use the viscous value when
$\exp(-G)>0.99$ and the logarithmic value when $\exp(-1/G)>0.99$.
A reader refuses intermediate points without a blend.
In the viscous part the flux is $q=\rho c(\nu/Pr)(T_w-T_1)/d_1$.
This expression also supplies the limit at $k_1=0$.

The treatment uses turbulent kinetic energy $k_1$ from the advecting
flow solved in the same study, or from the source solution of a
frozen_field velocity import. A reader refuses laminar flow or a
turbulence model without $k$.

[Jayatilleke (1969), The Influence of Prandtl Number and Surface Roughness on the Resistance of the Laminar Sublayer to Momentum and Heat Transfer](https://cir.nii.ac.jp/crid/1573105975200800384).
[Kader (1981), International Journal of Heat and Mass Transfer 24, 1541–1544](https://doi.org/10.1016/0017-9310(81)90220-9).

A prescribed_normal_outlet_speed boundary requires positive
boundary:outletNormalSpeed in m/s, outward and uniform over the support.
A prescribed_volume_flow_rate boundary requires a nonzero
boundary:volumeFlowRate, with outward flow positive. Use
boundary:flowDistribution = uniform_normal_speed to prescribe a single
normal speed across the record. Its discrete integral over the faces is
the specified flow rate. No-slip edges may reduce the integral compared
with the normal speed multiplied by the area.

A fan_outlet boundary uses boundary:fanPressureFlowTable and
boundary:pressureFlowInterpolation with the same flow distribution.
The face-average static pressure is $p_0-\Delta p(Q)$, with $p_0$ from
boundary:pressure (zero by default) and $Q$ the outward volume flow
integrated over all faces of the record. The table contains at least two
rows. Flow in cubic metres per second is nonnegative and strictly
increasing. Pressure rise in pascals is nonnegative and nonincreasing.
A reader refuses flow outside the table and refuses to solve a fan outlet
or prescribed volume flow rate without boundary:flowDistribution.
An internal_fan boundary is a single incompressible-flow record.
Its explicit boundary:supports are the suction faces and its explicit
boundary:pairedSupport is the disjoint set of return faces. It specifies
either a positive boundary:volumeFlowRate or boundary:fanPressureFlowTable
with boundary:pressureFlowInterpolation. A reader refuses the record when
boundary:flowDistribution = uniform_normal_speed is missing. The same
outward-positive suction flow Q defined for prescribed_volume_flow_rate
enters on the return side. In planar and axisymmetric spaces these supports
are edges. Areas, flow and averages use the planar depth or the full swept
area in axisymmetry.

Each side has uniform normal speed and zero tangential velocity. A table
sets the rise in area-mean static pressure from suction to return at Q.
The fan adds no swirl or heat. On the return side the temperature, every
transported scalar and each turbulence quantity (k, epsilon or omega)
are uniform at their respective suction flow-weighted mean values.

The pressure reference for fan_inlet is undefined in this version,
so a reader refuses to solve it.

Each steady_rotating_frame has its own FrameMotionAPI prim and
frame:motionModel = steady_rotating_frame. It targets one fluid field
and its volume regions. A region belongs to at most one rotating frame.
A fluid frame with frame:angularVelocity requires the motion model.
The model requires frame:rotationOrigin and forbids frame:acceleration.
A frame may target one frame:parentFrame of the same field. The parent has
no parent of its own and its rate axis is parallel to the child's axis.

Geometry is held at its drawn position. For position r, child rate w
and origin c measured relative to the parent, and parent rate W about R,
the laboratory frame velocity is W × (r − R) + w × (r − c). A frame
without a parent has only the second term. With W + w = 0, the velocity
is the uniform W × (c − R). Rate components are in laboratory axes.

With laboratory velocity u, the steady momentum terms are
ρ (u − v_f) · ∇u + ρ (W + w) × u. Mass conservation is div u = 0.
Heat, scalars and turbulence quantities are carried by u − v_f.
Laboratory velocity and pressure are continuous across frame boundaries.
At a face between different frames or between a frame and a region at
rest, the normal component of the difference in frame velocities is
zero. A mesh reader evaluates the difference d at each facet centroid
and refuses when |d · n| > 0.1 |d| for its unit normal n. A zero
difference passes.

Stated wall velocities are laboratory velocities. A no_slip wall is
at rest in the laboratory. A wall turning with one frame uses
rotating_wall at its rate and origin. For a nested frame with R = 0,
a wall that follows the frame rotates at rate W + w about c w/(W + w),
using signed rates about the common axis. With zero total rate it uses
moving_wall at the uniform frame velocity.

These three new conditions apply to fluid fields. Among them, inflow
state is allowed only on prescribed_volume_flow_rate with a negative rate.

Moving and rotating walls and buoyancy apply to `fluid` fields. A
prescribed velocity potential on a `potential_flow` field uses
v = +grad phi. A moving no-slip wall translates in its plane. The reader
requires planar faces. A rotating no-slip wall uses v(x) = omega a cross
(x - x0), with right-hand rotation about the unit axis a. The reader
requires a surface of revolution about that axis. The tangency tolerance
is 1e-6 times the local speed.

The `inlet_outlet` boundary opens a `fluid` field to still ambient fluid
at ambient gauge pressure p0, which is zero when boundary:pressure is omitted.
On inflow, $p+\rho|V|^2/2=p_0-K\rho\bar U^2/2$, with $V$ the local full
velocity and $\bar U$ the volume flow rate through all faces of the
boundary record divided by their total area. Splitting an opening into
multiple records changes the averaging domain. The optional finite
dimensionless boundary:inflowLossCoefficient $K$ is nonnegative and
applies only to inlet_outlet. Its default is zero. With positive loss,
a reader refuses if fluid leaves anywhere on the record. With zero loss,
the static pressure where fluid leaves is p0. The direction is
decided locally from the sign of the normal velocity. Here p is the
pressure of the field, relative to `field:referencePressure` where that
is authored and to the reference hydrostatic pressure with buoyancy.

Buoyancy uses the linked frame acceleration a. Density difference gives
f = (rho - rho_ref) a. Boussinesq gives the sum of the enabled terms
-rho_ref beta (T - T_ref) a and (d rho/dc)(c - c_ref) a. At least
one term is required. For molar concentration in a gas, d rho/dc equals
the difference in transported and main gas molar masses, in kg/mol.
Beta is the volumetric coefficient, in 1/K. Pressure is measured
relative to p_ref(x) = rho_ref a dot (x - x0). With no model the
reader keeps rho a.

In density-difference flow, ideal-gas materials give rho = M p_ref/(R T)
at positive absolute reference pressure and temperature, using
R = 8.314462618 J/(mol K). The low-Mach model uses constant p_ref
and retains variable-density continuity d rho/dt + div(rho v) = 0.
Without a density model the material uses its authored density.

A natural_plate boundary may use prescribed or geometric values.
Omitted boundary:plateFactorModel and boundary:characteristicLengthModel
both mean prescribed. With boundary:plateFactorModel = linear_inclination,
supply positive boundary:plateFactorVertical, boundary:plateFactorUp and
boundary:plateFactorDown, and omit boundary:plateFactor. For inclination
magnitude a in degrees, the factor is Cv + (Cx − Cv) a/90. Use Cx = Up
when the normal points upward and Cx = Down when it points downward.

In three-dimensional models, boundary:characteristicLengthModel =
vertical_height_or_4a_over_p omits boundary:characteristicLength. When
the inclination magnitude is at most boundary:verticalAngleLimit in
degrees, use the face extent along up. Otherwise use four times its area
divided by its perimeter. Subtract holes from the area and count their
edges in the perimeter. The limit is in [0, 90]. A reader refuses an
omitted limit when this length model is used.

Either geometric model uses boundary:upDirection, a nonzero dimensionless
vector normalized by the reader. A reader refuses a missing direction.
An applicable frame:acceleration authored for a flow or structural field
on a region bounded by these faces must point opposite to up within
10⁻⁶ radians, or the reader refuses. Inclination is the angle between
the face normal and the horizontal plane. Use the area-weighted mean
outward unit normal. A reader refuses a mean of length less than 0.1.

Each explicit boundary:supports target represents one geometric face and
gets its own factor and length. One boundary may target several supports.
A reader refuses a default or empty condition, or a target covering
multiple geometric faces where that can be determined. Use geometric
area, perimeter, height and normal. A reader with only mesh geometry
states that these values are approximate.

By default the plate factor and characteristic length are evaluated per geometric
face. From ModelIR 1.2.0, on thermal fields `field:plateCoefficientEvaluation = nodal_maximum`
chooses a mesh-dependent discretization convention. At each node n, consider
all geometric support faces containing n with a natural_plate condition acting
on the field in the study. Resolve linear_inclination and
vertical_height_or_4a_over_p per face first. Take the maximum factor C(n) and
maximum length L(n) separately over those faces. The maxima can come from
different faces. Other convection models do not contribute.

This choice requires authored `field:boundaryMatrixQuadrature = edge_midpoints`
and six-node triangles. Evaluate each natural_plate face's flux using C(n),
L(n) and T(n) only at the mid-edge nodes, with that face's ambient temperature.
Without an applicable natural_plate condition the choice has no effect.

## Transported scalars

The `passive_scalar` field describes dc/dt + v dot grad c =
div((D + nu_t/Sc_t) grad c) + s for divergence-free v and
constant density. With no advecting field there is pure diffusion.
Molecular diffusivity D is nonnegative. For turbulent advection the
optional turbulent Schmidt number Sc_t is positive. If it is missing,
the reader refuses the record or documents its own value. Frozen flow carries its
source eddy viscosity into the same turbulent diffusivity law.

From version 1.1.0 every `passive_scalar` field declares its scalar quantity.
Tracer and fractions are dimensionless. Fractions range from zero to
one. Molar and mass concentrations are nonnegative, in mol/m^3 and
kg/m^3 respectively. Use these units directly, without percent or ppm.
Initial value, prescribed boundary value and ambient inflow value each
describe a distinct condition. The distributed source uses the scalar
unit per second. The existing passive scalar flux is outward positive,
and `no_diffusion` sets the normal diffusive flux to zero.

For thermal fields, `insulation` describes an impermeable surface with zero normal heat flux. For thermal and passive-scalar fields, `no_diffusion` sets the normal diffusive flux to zero (including turbulent conduction for heat) and leaves advective transport unrestricted. As a default boundary condition, `no_diffusion` can cover both flow openings and solid walls, where it gives an adiabatic thermal wall. Describe each face by one support prim and
refer to that same prim from the flow and the heat condition; supports are compared by prim.
A record is refused when `insulation` falls on a flow opening, named or left to the default
condition of the flow field, unless a heat condition covers that opening in every study that solves for heat there.
An explicit `insulation` on a face without a flow condition is refused when the default flow condition is an opening and the bodies or regions
of the thermal field are all listed in the flow field; otherwise the face may belong to a solid. The reader resolves flow openings when their supports cannot be compared from the record.

At each point of an `inflow_scalar` opening, let v.n be the velocity of the
advecting field dotted with the outward normal and D_eff = D + nu_t/Sc_t.
When v.n < 0, the outward total flux is
(v.n) c - D_eff dc/dn = (v.n) c_in, where c_in is `boundary:scalarValue`.
The scalar at the opening may differ from c_in. When v.n >= 0, the
diffusive flux is zero. Use `prescribed_scalar` to fix the value at the
opening. The inflow law also applies on open boundaries of the advecting
flow with no scalar condition, with `field:ambientScalarValue` supplying
c_in. An explicit scalar condition takes precedence on its supports,
followed by a value-bearing default from `field:defaultBoundaryCondition`,
then the ambient law on uncovered open flow boundaries. A reader refuses
entering flow on such a boundary when no ambient value is supplied.
An `inflow_scalar` condition requires an advecting field.

For steady one-dimensional transport with endpoint values c0 and cL,
Pe = vL/D and c(x) = c0 + (cL - c0) expm1(Pe x/L)/expm1(Pe).
At Pe = 0 the profile is linear.

## Structural load stages

Each optional study:loadStepTimes entry is the end time in seconds of one
stage. Times start above zero, increase strictly and match study:loadStepCount.
A study without times has ordered stages and no time. A reader never invents
stage times.

A structural boundary may author one boundary:stageActivation value per stage
of every study containing its elastic or piezoelectric field. When omitted,
all stages are active. Changes ramp linearly in time or subdivision from the
previous stage's end state, with zero as the initial value.

| Activation | Loads | Prescribed displacements |
|---|---|---|
| active | Ramps to the authored value at stage end | Ramps to the authored value at stage end |
| zero | Ramps to zero at stage end | Ramps to zero and remains imposed |
| released | Jumps to zero at the first subdivision | Is free from the first subdivision |

Switching a load off normally ramps it (zero). Switching a prescribed
displacement off normally removes it (released).
A load can become active again by ramping from zero. A displacement stays
released: imposing it again, at zero or at its value, is undefined and rejected. A staged activation
array cannot be combined with boundary:timeFunction.

## Time functions

The function:abscissa token defaults to time. With load_stage, a table holds
dimensionless positions in function:times. Position 0 starts the first stage
and integer k ends stage k. Interpolation is linear between positions.
The first position must be nonnegative. Trigonometric functions and periods
are forbidden on this axis. A boundary targeting the function needs a study
for its field with a load-stage count. The last position must reach the count
unless function:extrapolation is authored.


A table has increasing times, dimensionless multipliers and optional periodic closure.
A periodic table repeats starting at its first time and closes linearly when its
last sample precedes the end of the period. A sampled sine and an analytic sine
are different laws. Analytic cosine and sine use frequency in Hz and phase in
radians, with zero phase by default. The multiplied source amplitude is peak.
Coil phase describes harmonic excitation and cannot accompany a time function.

## Windings and circuits

See [Backward Euler for magnetic fields and circuits](#backward-euler-for-magnetic-fields-and-circuits) for transient step equations.

A coil region has `coil:turnCount` turns and carries `coil:current` per turn.
In planar models, when the region of a circuit winding source consists of
several bodies, each body has `coil:turnCount` turns in series and carries
turnCount times the current per turn. A body is one target of the region's
`region:supports` relationship. In a planar model it is one connected face.
Bodies that touch along an edge still count separately. The linkage of the
source is the sum over the bodies of turnCount times the area average over
the body of the signed linkage of one turn, for turns spread uniformly over
the body. A coil side divided into several faces cannot be described this way.
Write it as one body. For several bodies in axisymmetric or three-dimensional
models, in coils without a circuit, or bound without `region:supports`, the
reader refuses or states its choice.
`source:timeFunction` multiplies that peak current. Winding sources are ordered
and carry the same series group current. Drawn flux linkage is the signed sum of their linkages,
with every omitted sign taken as +1. See the terminal linkage conversion in
[Backward Euler for magnetic fields and circuits](#backward-euler-for-magnetic-fields-and-circuits). Series and parallel counts describe
the whole machine, including sector copies. Terminal current is group current
times parallel count, and terminal voltage is group voltage times series count.
Drawn-section resistance describes one drawn group. All drawn groups are
equal. Convert drawn-section resistance to assembled resistance by multiplying by
series count and dividing by parallel count.

The branch kind labels the element. The region links its physical region, the
source links its excitation, and the voltage links its voltage description
(a property table in the legacy record). A prescribed branch can use a peak voltage or current amplitude instead of
the existing source or voltage relationship. A branch time function requires
one such amplitude and multiplies it. Without a time function the amplitude
is constant. Recommended element kinds are `resistor`, `inductor`,
`capacitor`, `winding`, `voltage_source`, and `current_source`. A winding branch's resistance and inductance describe the
complete branch as connected, including sector contributions. The branch
resistance, when stated, is used regardless of the linked winding value. If
it is omitted, use the assembled
resistance of the linked winding. Positive current
flows from the positive node through the element to the negative node. A
capacitor obeys i = C dv/dt, with voltage measured positive node minus negative
node and initial voltage zero when omitted. For a `current_source`, a
positive amplitude flows through the source from the positive node to the
negative node, where it enters the rest of the circuit.

From ModelIR 1.2.0, `circuit:sourceTimeEvaluation` selects one independent
voltage or current per step when the transient scheme evaluates the source
once per step. It applies to voltage, current and custom source branches.
The time law is `circuit:timeFunction` multiplied by the amplitude, or the
time law of the linked voltage or source description. With this rule, link
at most one of `circuit:voltage` and `circuit:source`. Each of these
relationships and `circuit:timeFunction` takes at most one target. Direct and
linked circuit time functions use time as their axis. Constant sources
retain their value.

- `step_midpoint` uses the law at t_(n-1) + dt_n / 2. A reader refuses a
  jump exactly at that midpoint.
- `step_end` places a step boundary at each switch and uses the left limit
  at the end of the step.
- `step_mean` divides the exact integral of the law over the step by dt_n.

Step boundaries are common to all coupled equations. A source switch that
requires a boundary divides the step for every equation. The midpoint and
mean rules require no additional boundary and use the resulting steps.
Different source branches may select different rules. The branch rule alone
controls the value placed into the circuit. When it is absent, the reader
states its choice even when `study:sourceTimeEvaluation` is authored.

With `magnetic:initialState = stationary_solution`, the start state solves
the stationary fields and circuit with each source evaluated at the start
of the study using the right limit at any switch, and zero voltage across
inductances. The first motion torque is taken from this start field. Each capacitor is held
at `circuit:initialVoltage` (0 V when omitted), so current can flow through
the capacitor at the start. For a 10 V source in series with 10.1 ohm total
resistance and a capacitor held at 0 V, the first current is 0.990099 A.

Describe three-phase excitation
with three single sources.

## Rotating machines

Electrical angle is pole-pair count times mechanical angle. The sector must
tile a full revolution and is periodic or antiperiodic. Drawn groups times the
number of sectors equals the product of whole-machine series and parallel
counts. An omitted drawn group count is one. A model without
`motor:sectorAngle` has one sector. With `motor:movingRegions`, or with a
periodic boundary and no sector angle, the number of copies is unknown and
the product rule above is not checked.

Geometry already shows the rotor at time zero. The rotor reference axis marks
a north-pole magnetization centre or a salient pole in a machine without
magnets. The angle from the stator reference axis to the rotor reference axis
is right-handed about `motor:rotationAxis` for `equation_of_motion`,
or otherwise about the turning frame's angular velocity or the model plane
normal, and is compared modulo one revolution. Readers use the drawn position
directly.

Sliding boundaries list the rotating side first. Radii are inner then outer
about the frame rotation origin. Linear interpolation and matching nodes use
one radius. Air gap elements and deformable meshed bands use two distinct radii.
The coupling describes the source model. Readers report any different method
they use. Gap layer count and node pitch record source discretization.

An explicit false induced-current flag suppresses induced current independently
of conductivity. An omitted flag leaves the choice unstated. A conductor group
collects its drawn induced-current regions and can impose zero net current in
a planar two-dimensional model. The image side of a joined periodic or
antiperiodic sector contributes with sign +1 or -1, respectively. A transient
study can start from zero field or the stationary solution at time zero with
the drawn rotor position, currents and magnets and without induced currents.

## Laminated regions

The lamination factor is sheet volume fraction. The unit normal is given in
the region coordinate system or in model axes and follows any region rotation.
An omitted factor leaves lamination unstated. The material curve is the sheet
curve, with permeability evaluated from the magnitude of the whole sheet flux
density vector. Tangential H and normal B equal their sheet values. Tangential
B averages sheet B and vacuum B by volume fraction, and normal H averages sheet
H and vacuum H by volume fraction. Loss and mass density fall outside this law.

## Generated regions

A generated box, sphere or cylinder is its shape after cutting, minus every
other region in the model. `mesh_cells` selects exact cells and uses no
subtraction. Use it for shapes such as a gap, sector or fluid cavity without
an analytic extent.

In three-dimensional space, a generated cylinder gives the distinct centres
of its two uncut ends in the region frame and a positive radius. The endpoint
positions and radius give the full uncut geometry. Centre, box bounds and
scale-rule inputs are forbidden.

For `mesh_cells`, the cell selection defines the entire region.
Use either `GeometryBindingAPI` on the region or `region:supports` targeting
one or more prims with complete geometry bindings. The latter form takes the
union of the selections. All targets share the mesh asset, SHA-256, format
and, for HDF5, node dataset. Element datasets may differ. Each element kind
and index pair occurs at most once across the targets.

Each geometry binding identifies the mesh artifact with the SHA-256 of the
file bytes and selects cells by element kind and distinct zero-based positions
in the file's element list for that kind. `geometry:meshFormat` fixes that
list: `netgen_vol` and `msh` count the elements of the kind in file order,
across blocks, and `hdf5` counts the rows of `geometry:meshElementDataset`,
which holds elements of that one kind. Each row lists zero-based rows of
`geometry:meshNodeDataset`, the node coordinates in m in model axes (three
columns, or two in a planar or axisymmetric model). Second-order elements list
the vertices first and then the further nodes, in the node order of the msh
format, whatever the source of the file. Contact, periodic, outer and
generated cut boundary sets are disjoint. The reader verifies that every
outer face or edge belongs to one set by checking the mesh. Sliding pairs
continue to use the motor's sliding-boundary relationship.

## Material coordinate systems

In three-dimensional space a region can use `coordinateSystem:directionLaw =
nodal_axes` through `region:coordinateSystem`. Author all five axis words:
`axisValues`, `axisValuesSha256`, `axisValuesMeshSha256`, `axisColumns`, and
`axisInterpolation` in the `coordinateSystem:` namespace. Constant frame
words cannot accompany them. Both digests use 64 lower-case hexadecimal
digits. Mesh digests on the region or its supports must agree with the axis
mesh digest. The same material uses and magnet restrictions as for
`cylindrical_components` apply.

The axis asset uses the HDF5 layout in Imported study results. Its int64
`index` gives zero-based mesh nodes, covering each node of the region exactly
once. Its float64 `values` contains global z components for `axisColumns = z`,
or z followed by x for `z_x`. Each direction has unit length within 1e-6.
Regions sharing nodes can use different assets. A frame normalizes z, then
normalizes y = z × x and sets x = y × z. With z alone a reader refuses unless
every material tensor used in the region is invariant under rotation about z.
Any right-handed transverse frame then produces the same nodal tensor.
For z_x, each row's normalized z and x must have cross product of length at
least 1e-6.

- `nodal_tensor` rotates the material tensor into global components at each
  node, then interpolates those components with the shape functions of all
  geometry nodes. Directions are never averaged, so reversing a direction
  that leaves the tensor unchanged gives the same result. A reader refuses
  magnet directions, lamination normals, nonlinear anisotropic laws, and
  symmetric positive definite properties whose interpolated tensor loses
  positive definiteness at an evaluation point.
- `element_mean` uses one frame for all tensors in an element. Its inputs are
  the plain arithmetic means of the z and (when supplied) x rows over all
  geometry nodes. These means can differ from shape-function interpolation at
  the centroid of a second-order element. Adjacent rows need consistent
  signs. A reader refuses an element if the mean z has length below 1e-6.
  For z_x it also refuses if the cross product of normalized mean z and
  mean x has length below 1e-6.

`region:coordinateSystem` orients all anisotropic material data in the region,
including elastic, piezoelectric, dielectric, electric and thermal conductivity,
thermal expansion, permeability, uniform magnet direction and lamination normal.
Model axes apply when the relationship is absent.

The default `coordinateSystem:directionLaw` is `uniform`.
For `cylindrical_components`, give an origin on the axis, a unit axis and
orthogonal unit `xAxisComponents` and `zAxisComponents`. Their signed
coefficients multiply the radial, tangential and axial unit vectors in that
order. The radial vector points from the axis to the evaluation point. The
tangent is the axis crossed with the radial vector. The local y axis is the
local z axis crossed with the local x axis. Uniform x and y axes are forbidden.
A planar model requires an axis parallel or antiparallel to its plane normal.
The plane normal is space:planeNormal, or model z when that is not authored.
Axisymmetric models forbid this law.

Use this frame through `region:coordinateSystem` for material data. Generated
geometry and other relationships requiring constant frames cannot use it.
Readers must reject regions whose support intersects the axis and magnets that
also specify their own cylindrical direction law.

## Machine motion

With `motor:motion = equation_of_motion`, angular velocity is an unknown.
`motor:rotatingRegions` identifies the regions whose fields and materials
rotate with the rotor. Their frames omit `frame:angularVelocity`.

Prescribed rotation uses `frame:angularVelocity` on the rotating regions.
For `equation_of_motion`, the required unit `motor:rotationAxis` defines positive
speed and torque by the right-hand rule. The required initial speed is in rad/s.
The drawn geometry is the configuration at time zero.

The whole-machine balance is (J + J_L) dω/dt = N T_em − T_load(ω).
J is positive and J_L is optional and nonnegative, both in kg*m^2.
Readers multiply the torque T_em of the modeled part by N = 2π / sectorAngle,
or by one when no sector angle is given. Source data may leave unstated which
torque was already scaled.

For positive ω, T_load = table(ω) + C + b ω + q ω². The optional table
maps angular speed in rad/s to torque in N*m. C, b and q are nonnegative
and have units N*m, N*m*s/rad and N*m*s^2/rad^2, respectively.
At rest the quadratic load torque is zero. Coulomb friction balances the sum
of the other torques up to magnitude C. If the magnitude exceeds C, friction
opposes the sum with magnitude C. At negative speed the directions of the
Coulomb and quadratic terms remain unspecified.

From ModelIR 1.2.0, `motor:motionIntegration = start_torque_mean_speed`
for the equation of motion advances angular speed by
(J + J_L) (ω_n - ω_(n-1)) / dt_n = N T_em(t_(n-1)) - T_load(ω_(n-1)).
Use the converged electromagnetic torque from the preceding step with
that step's source values, and evaluate the load law above at the start speed. The first step uses the electromagnetic torque of the
start state. Advance the angle by
θ_n = θ_(n-1) + dt_n (ω_(n-1) + ω_n) / 2. The field at t_n uses θ_n.
The reader advances motion first and solves the field next, without
iteration between them. When the start and end speeds have opposite signs,
the reader refuses the step or reports its treatment. When the integration
rule is absent, the reader states its choice.

Translation moves the drawn regions by v t, with a nonzero velocity v in
model axes in m/s. Translation and rotation are mutually exclusive. Sliding
boundaries are ordered with the moving surface first.

## Floating temperature

One floating thermal boundary gives all its face supports one common unknown
temperature, including supports on different bodies. Their integrated outward
heat flow is `boundary:totalHeatFlow` in watts, zero when omitted. The total
is for the modeled part, with no symmetry multiplier. Planar models require
positive thickness and axisymmetric models integrate the full revolution.
The boundary stores no heat in time studies. A floating boundary requires
explicit supports and each is exclusive of other thermal boundaries.

## Inflow state

At an `inlet_outlet` boundary, the reference gauge pressure p0 is
`boundary:pressure` in Pa, zero when omitted. Outflow has static pressure p0.
Inflow satisfies p + ρ |V|² / 2 = p0 using the full velocity V.

Inflow temperature is positive in kelvins. Turbulent inflow can specify
positive intensity I and either positive mixing length lm in metres or
positive turbulent viscosity ratio r = μ_t/μ. The relations are
k = 3/2 (I U)², ε = Cμ^(3/4) k^(3/2) / lm or ε = Cμ ρ k² / (μ r),
and ω = ε / (Cμ k), with Cμ = 0.09. The speed U is unstated.
A reader refuses to solve where inflow requires temperature or turbulence
state and that state is missing. Automatic mode tokens preserve source notes.

## Region activity by load stage

A structural region can specify one activity flag per load stage. Omission
means always active. A region can re-enter after an inactive stage. At entry,
displacement carries over and the entry shape is stress-free. Strain, stress,
plastic and creep strains and their accumulations start at zero. The stress-free
temperature is the temperature at the start of the entry stage unless the region
specifies one.

An excluded inactive region has no equations. A soft-material inactive region
continues deforming with Young's modulus multiplied by the specified factor,
strictly between zero and one. From ModelIR 1.2.0, it has no thermal strain
while it is inactive. Temperature changes before the entry stage do not enter
later either: from entry on, thermal strain counts from the stress-free
temperature stated above. Omission leaves the inactive-region method
unstated. Loads on inactive regions and the timing of force removal when a
region leaves are also unstated.

## Multilinear hardening and two-phase flow

Multilinear hardening tables map equivalent plastic strain to stress in Pa.
Without an end rule on a hardening table, a reader refuses strain beyond its last row.
The first strain is zero and its stress is the initial yield stress. Stress
is nondecreasing. With multiple tables, specify one increasing temperature
in kelvins per table. Between those temperatures a reader requires
`linear_at_equal_plastic_strain`. Interpolate each curve at the requested
strain before blending in temperature. Strain beyond a table uses the
corresponding extrapolation rule, or is refused if the rule is omitted.

Both multilinear laws permit plastic:hardeningTemperatureExtrapolation
when hardening temperatures are authored. Outside their interval,
constant uses the nearest table. linear_nearest_two_tables uses the line
through the nearest two tables at equal plastic strain. A reader refuses
extrapolation without a rule, a nonpositive extrapolated initial yield
stress, or a negative extrapolated slope.

multilinear_kinematic uses one von Mises surface with radius equal to
the first stress at the current temperature. A reader requires
plastic:kinematicModel = accumulated_strain_modulus. The back stress
increment is $d\boldsymbol{\alpha} = (2/3)H(T,p)d\boldsymbol{\varepsilon}_p$,
where $p$ is accumulated equivalent plastic strain and $H$ is the
table slope. An interior knot uses the following segment. At and beyond
the final knot the slope is zero for constant continuation and the final
segment slope for linear_last_two_rows. A reader refuses a tangent if
the strain rule supplies no continuation. In a uniaxial plastic increment
at fixed temperature the signed back stress change is the difference of
the table stresses at the end and start of the increment. The difference
integrates the slope across every crossed knot. A temperature change
alone leaves the back stress unchanged.

Volume of fluid uses two ordered material phases and requires surface tension
in N/m. Zero disables surface tension and excludes contact angles. A contact
angle is measured through the first phase in radians from zero to π.
The inflow phase also enters during backflow. Initial phase assignments apply
to the specified regions. Gravity is `frame:acceleration`.

## Incident acoustic plane waves and dispersive fluids

A frequency study may describe a plane wave throughout an acoustic field with
`IncidentWaveAPI`. The study supplies the peak or RMS amplitude convention.
With `exp(+jwt)`, incident pressure is
`P exp(j (phase - k d · (x - x0)))`, where `k = 2 pi f / c`.
With `exp(-jwt)`, use the conjugate with the same physical wave parameters.
Total pressure is incident plus scattered. Wall laws use total pressure and
the open boundary uses scattered pressure, p - p_i.

From ModelIR 1.2.0, planar space supports
`incidentWave:evaluation = nodal_interpolation`. In the absorbing term on
an open boundary, evaluate p_i by interpolating the exact incident pressure
at the boundary element's nodes with its shape functions. Evaluate the
normal derivative of p_i exactly at the integration points. An absent
evaluation word leaves the method unknown. A missing space or study kind
leaves that fact unknown.

From ModelIR 1.2.0, `boundary:excitationForm = incident_wave` on a
`normal_particle_velocity` boundary of a frequency study describes a normal
plane wave entering the field. Use the adjoining region's density rho and
sound speed c, with k = w/c and w the angular frequency. The outward normal
is n. The signed `boundary:normalParticleVelocity` is vn of the incident wave
alone, so an entering wave has negative vn. The pressure p is total pressure.
Superposing p = pi + pr with pi = -rho c vn gives the incident boundary law.

| Excitation form | Time convention | dp/dn |
|---|---|---|
| incident_wave | exp(+jwt) | `-2*j*w*rho*vn - j*k*p` |
| incident_wave | exp(-jwt) | `+2*j*w*rho*vn + j*k*p` |
| prescribed_motion | exp(+jwt) | `-j*w*rho*vn` |
| prescribed_motion | exp(-jwt) | `+j*w*rho*vn` |

For prescribed_motion, vn is the prescribed outward velocity.
`boundary:normalParticleVelocityMagnitude` supplies no direction. A reader
needs `boundary:normalParticleVelocity` to apply the formula and refuses
the record without it.

A complex density or sound speed uses the matching RealTable and ImaginaryTable
relationships on the material. Both target property tables on the same
frequency grid in Hz and use the units of the replaced scalar property.
The imaginary sign follows the authored study time convention. Each component
uses its table's end rules. A reader refuses a missing component or a
frequency outside the table when the corresponding end rule is missing.

## Porous flow and age of air

A porous region requires two nonnegative momentum resistance coefficients,
with at least one positive. The momentum sink is
`grad p = -(C1 + C2 |u|) u` for superficial (volume-averaged) velocity `u`.
Optional porosity is greater than zero and at most one. Optional solid material
identifies one material. Acoustic flow resistivity describes a separate law.
A reader refuses to infer effective conductivity or derive the resistance
coefficients from particle data.

The transported scalar `age` is in seconds. It satisfies
`u · grad(tau) - div(D grad(tau)) = 1` at steady state. The unit source is
implicit. Use `prescribed_scalar` with value zero at inlets and `no_flux` at
walls. Turbulent age transport uses the turbulent Schmidt number. A reader
refuses turbulent age transport without it.

## Field couplings

Each `CouplingAPI` prim transfers one quantity. The `coupling:sourceField`
and `coupling:targetField` relationships each identify one field, and the
fields must differ. Omit `coupling:supports` to apply the transfer everywhere
both fields meet. The closed vocabulary and validation below apply from
ModelIR 1.1.0. Earlier records retain their authored spellings.

| Quantity | Source | Target | Law |
|---|---|---|---|
| `temperature` | Thermal | Structural, electromagnetic or fluid | Transfer the temperature field. |
| `joule_heating` | Electric currents or magnetic | Thermal | Conduction loss only, q = J·E = σ‖E‖² for isotropic conductivity. |
| `electromagnetic_loss` | Magnetic, electric or electromagnetic wave | Thermal | Sum the named loss components. With no component list, the set is unstated. |
| `magnetic_force` | Magnetic | Structural | Total magnetic force on currents, magnetized material and magnets. |
| `lorentz_force` | Magnetic | Structural | Force density f = J × B on conductors only. |
| `electrostatic_force` | Electrostatic | Structural | Traction from the electric field Maxwell stress. |
| `fluid_traction` | Fluid | Structural | Traction on the solid t = −p n + τ n, with static pressure p and viscous stress τ. |
| `structural_velocity` | Structural | Acoustic | The fluid's normal velocity equals the structure's. Harmonic velocity is v = jωu with exp(+jωt) and v = −jωu with exp(−jωt). |
| `acoustic_pressure` | Acoustic | Structural | Traction t = −p n for acoustic pressure p. |
| `displacement` | Structural | Any other field | Solve the target field on the deformed geometry. |
| `thermoelastic_damping` | Thermal or elastic | Elastic or thermal, respectively | Mutual coupling under the structural thermoelastic damping law. |

Structural fields include elasticity and piezoelectricity. Piezoelectricity
also counts as an electric field. Magnetic fields include magnetostatics and
magnetodynamics. For both traction laws, n is the unit normal from the solid
into the fluid.

Optional `coupling:lossComponents` applies only to `electromagnetic_loss`.
The list must be nonempty and distinct, drawn from `conduction`,
`hysteresis`, `lamination_eddy`, `excess` and `dielectric`. Use
`joule_heating` for conduction alone.

Optional `coupling:forceRepresentation` applies to `magnetic_force`,
`lorentz_force` and `electrostatic_force`. The choices are
`body_force_density` (N/m³), `surface_traction` (N/m²) and `nodal_force`
(N at nodes of the source mesh). These can produce the same resultant and
different local stress. `lorentz_force` excludes `surface_traction`.

Optional `coupling:direction` is `one_way` when the target does not influence
the source solve. `two_way` means the fields are solved together and requires
an opposite `two_way` coupling between the same fields. The pair may transfer
different quantities, such as `structural_velocity` and `acoustic_pressure`.
Opposite directions
cannot both be `one_way` or mix `one_way` and `two_way`.
`thermoelastic_damping` is already mutual and excludes this attribute.

Optional `coupling:temporalMode` is `stationary` for the value of a steady
source, `instantaneous` for the value at each transient time, or
`period_average` for the mean over one period of a periodic source.
`harmonic` carries a complex amplitude at the source study frequency for
linear quantities and for forces linearized about a static state. Quadratic
losses exclude `harmonic`. `second_harmonic` carries the complex amplitude at
twice the source frequency and applies only to the three electromagnetic
force quantities, `joule_heating` and `electromagnetic_loss`. The quadratic
response to a purely harmonic source has a mean and a second harmonic. Use
one prim per component when transferring both. An omitted mode leaves the
mode unknown. `thermoelastic_damping` excludes `coupling:temporalMode`.

When the source field belongs to a frequency study, `period_average`,
`harmonic` and `second_harmonic` require that study's `study:phasorAmplitude`.
The convention applies to the input phasors and to the second-harmonic
output amplitude. For inputs a and b, the mean product is Re(a conj(b))/2
with peak phasors or Re(a conj(b)) with RMS phasors. The second-harmonic
product is a b/2 with peak phasors or a b/√2 with RMS phasors.

A missing optional word leaves its meaning unstated unless a default is given.
When a reader needs an unstated choice, it refuses the record or asks for it.

Thermal advection uses `field:advectingField` on the thermal field with a
single fluid field target. That field's velocity u contributes div(ρ c u T)
to the heat equation, where ρ is density and c is specific heat capacity.
When thermal and fluid fields share regions, omission leaves their advection
relationship unstated and a reader refuses the record. Purely solid models
need no advecting field. For a thermal field with turbulent advection,
`field:turbulentPrandtlNumber` is positive and adds conductivity
rho c nu_t / Pr_t in the clear fluid. The eddy viscosity comes from the
same-study solution or the frozen flow. If the number is missing, a reader
refuses or documents its own value. A reader refuses turbulent heat diffusion
inside porous regions. The number defines no wall heat law.
`field:scalarQuantity`, `field:ambientScalarValue`
and `field:turbulentSchmidtNumber` remain specific to passive scalars.

## Distributed point-pair spring

In ModelIR 1.2, set `boundary:pairedSpringLaw = distributed_point_pairs` on
`paired_spring` for an elastic field. Let A be the union of `boundary:supports`
and B the union of `boundary:pairedSupport`. Use undeformed areas |A| and |B|
and area centroids c_A and c_B. The reader refuses overlapping supports or
coincident centroids. The direction d = (c_B - c_A)/|c_B - c_A| stays fixed,
including with geometric nonlinearity.

Use `boundary:pairedSpringDirection = longitudinal` and
`boundary:pairedSpringStiffness = (K, 0, 0)` with finite K > 0 in N/m. The
stored energy is K/(2 |A| |B|) times the integral over A and B of
[d · (u_B(y) - u_A(x))]², using undeformed points and area measures.
There is no initial force. Both signs of elongation contribute, and K is
independent of the centroid distance. For rigid translations t_A and t_B,
the force on A along d is K d · (t_B - t_A), with opposite force on B.
The law does not select integration points on the faces, and the reader
states its rule. The reader refuses `global_xyz` with this law. Without the law token the
reader refuses the spring or states its chosen law.

## Rigid coupling

In ModelIR 1.2, all supports of one elastic `rigid_coupling` record move as
one rigid body. In three-dimensional space, u(x) = t + r × (x - p), where
p is the finite `boundary:remotePoint` and t and r each have three unknown
components. Every node of the supports follows this motion, including
midside nodes. This small-rotation law is incompatible with
`study:geometricNonlinearity = true`. Separate records define separate
bodies. The coupling adds no mass.

The optional `boundary:remoteForce` acts at p and does work with t. Its
default is zero. The support reactions balance the resultant force and
the moment about p. If an eigenfrequency study has a remote force without
stated prestress, the reader reports that the force is omitted from the result.

## Mean-motion support

From ModelIR 1.2.0, all supports of one elastic `remote_displacement` record
form one undeformed surface S. With finite `boundary:remotePoint` p, the
translation t at p and the small rotation r minimise
∫ₛ |u(x) − (t + r × (x − p))|² dA. Changing p changes the point at which t
is expressed and preserves the fitted rigid motion. The surface can still
deform. Each record defines a separate condition.

The translation and rotation masks (`boundary:remoteTranslationMask` and
`boundary:remoteRotationMask`) each have three entries. True prescribes the
corresponding component of t to `boundary:remoteDisplacement` or the
corresponding component of r to zero. False leaves that component free.
Nonzero prescribed rotation is undefined. A reader refuses a missing mask
or a true translation entry with missing displacement.

The support traction has the adjoint form a + b × (x − p), where a and b are
constant vectors. Its resultant does work with t and its moment about p does
work with r. Each free translation component has zero resultant unless it
balances the optional `boundary:remoteForce` applied at p. Each free rotation
component has zero moment about p. Force on a prescribed translation leaves
the displacement unchanged and the reader reports any such nonzero force.

`boundary:remoteMeanQuadrature = edge_midpoints` uses the same three reference
edge midpoints on each flat six-node triangle for the fit and the traction.
Each point has weight one sixth of the local surface Jacobian, equal to a
third of the face area. A reader refuses curved faces and other shapes under
this rule. The reader states its rule when the attribute is absent.
`field:surfaceQuadrature` does not govern this condition.

The condition requires three-dimensional space and at least three
noncollinear quadrature points. It is incompatible with
`study:geometricNonlinearity = true`.

## Equal displacement

In ModelIR 1.2, on `fixed_displacement`, each true entry of
`boundary:displacementComponentMask` prescribes the corresponding
`boundary:displacement` component. With `boundary:equalDisplacement = true`,
the mask must be authored with three entries and at least one false entry.
Each false component has one unknown value shared by all supports of the
record. Its summed reaction is zero, so the shared value balances the loads
on those supports. Other records can load the same supports.

With the option false or absent, unmasked components are free at each
point. The `uniform_displacement` kind shares all three components and
prescribes none. Components use global axes. There is no boundary-local
frame for this kind, and a reader refuses a local-frame interpretation of
equal displacement.

## Linearized buckling

In ModelIR 1.2, `study:bucklingLinearization` selects the stiffness
correction for `linearized_buckling` of a linear elastic solid. The option
is incompatible with `study:geometricNonlinearity = true`. Other material
laws are outside this definition.

Let u₀ be the linear static displacement under the given loads, ε the
symmetric displacement gradient, C the elastic stiffness tensor, σ₀ = C : ε(u₀),
and K the linear stiffness. Solve (K + λ K₁) φ = 0, with λ multiplying the
given loads. The mode φ has no defined amplitude. The loads retain their
direction and size per undeformed area. Nonzero prescribed displacements
belong to the given loads, so u₀ includes their effect and λ multiplies
them too. The components they prescribe, like all restrained components,
are zero in φ and in the test function v. A reader refuses initial or
thermal strain, which this definition of σ₀ does not contain. An authored
`field:stiffnessQuadrature` applies to K and K₁ alike.

For `initial_stress`, the bilinear form K₁(v, φ) is the volume integral of
σ₀ : (∇φᵀ ∇v). For `initial_stress_and_displacement`, also integrate
E₁(u₀; v) : C : ε(φ) + ε(v) : C : E₁(u₀; φ), where
E₁(a; b) = sym(∇aᵀ ∇b) and (∇a)ᵢⱼ = ∂aᵢ/∂xⱼ. The second form uses the
Green–Lagrange linear elastic tangent expanded through first order in u₀,
dropping terms of second and higher order. Without the token, the reader
states which form it used.

## Structural joint load and thermoelastic damping

A `joint_load` uses `boundary:supports` for the primary supports and
`boundary:pairedSupport` for the secondary supports. Both sets must be
nonempty and disjoint. The signed force acts along the line between the two
support centroids. A positive force pulls the supports together. With
geometric nonlinearity, the line follows the centroids. A reader refuses
coincident centroids. The required lateral constraint flag holds relative
motion transverse to this line when true.

From ModelIR 1.2.0, `boundary:jointForceDistribution = uniform_over_area`
applies only to a `joint_load` in three dimensions on the undeformed mesh.
A reader refuses curved faces and requires flat faces with straight edges.
Compute both centroids from the area integrals of the mesh faces on their
respective supports. For signed force F and unit vector e from the primary
centroid to the secondary centroid, apply uniform traction (F / A_h) e on
the primary and (-F / A_h) e on the secondary. Each side uses its own
integrated mesh area A_h irrespective of `support:area`. The resultants
are exactly F e and -F e. Multiply the traction by the integral of each
shape function to obtain its nodal force. Any rule exact for quadratics gives
the same integral for quadratic shape functions on these faces. Author
`geometry:elementIndices` on both supports to identify the mesh faces.
Without them the reader states how it matched each support to mesh faces.

The reactions from `boundary:jointLateralConstraint` add to the applied
load. This distribution excludes geometric nonlinearity for the boundary's
field. When the distribution word is absent, the reader states its choice.

A `thermoelastic_damping` coupling joins one elastic and one thermal field in
a frequency or eigenfrequency study. It requires a positive absolute
reference temperature T0. For isotropic material the volumetric heat source
is `Q = -T0 alpha (3 lambda + 2 mu) d(div u)/dt`, with thermal strain from the
same temperature. A reader refuses anisotropic thermoelastic damping.

## Position-dependent initial velocity

Author paired `initial:velocityPoints` and `initial:velocityValues` in model
axes with the same nonzero length and distinct points. The table replaces
`initial:velocity`. With `nearest`, use the velocity of the point at minimum
Euclidean distance, choosing the first authored row if distances tie.
With `linear_along_line`, author at least two collinear points in any order
and interpolate each velocity component piecewise linearly at the orthogonal
projection onto the line, refusing projections outside the table endpoints.
A reader refuses a missing interpolation token.

For an incompressible single-phase fluid field, initial:velocityLaw =
potential_flow sets $\mathbf u = \nabla\phi$ with $\nabla^2\phi = 0$.
The potential is single-valued, so circulation around holes is zero.
The law is exclusive with a uniform velocity or velocity table. Use
prescribed normal inlet and outlet velocities at the start of the
study. Walls and symmetry supports impose zero normal velocity on the
initial potential problem. A reader refuses a moving or rotating wall
with a nonzero initial normal velocity beyond the approximation of a
mesh representing a surface moving in itself. Wall velocity enters by
no-slip from the first time step.

Within each connected fluid region, potential has the same constant on
all pressure openings. The constant is independent between regions.
A reader refuses different prescribed pressures among openings of the
same region, or unbalanced prescribed fluxes in a region with no pressure
opening. Incompressible pressure has no initial condition. A reader
requires an initial velocity in a transient fluid study. Author
initial:velocity = (0, 0, 0) for a start from rest.

## Power-law convection, emissivity and thermostats

With `power_law_film`, ModelIR defines the outward flux as
q = c |T − Ta|^n (T − Ta). The flux is negative below ambient Ta. Author a
positive film coefficient c, a nonnegative film exponent n and the ambient
temperature. This law excludes the linear coefficient, its table and the
natural-plate inputs and applies to the convection boundary kind.

`boundary:surfaceEmissivityTable` targets one property table mapping increasing
surface temperatures in K to dimensionless emissivities in [0, 1]. It excludes
scalar surface emissivity and applies to the surface_radiation and convection
boundary kinds. The table governs interpolation and extrapolation.
A reader refuses evaluation beyond an end with no authored extrapolation rule.

A `discontinuity` gives each side of the face its own field nodes. Each side
has zero normal heat flux, zero traction without contact, or zero normal
current or electric flux, as appropriate to the field. Use ContactAPI for
contact with finite resistance or transmitted force.

A thermostat applies to volumetric heating or total heat power in a transient
study. Supply sensor regions of the same thermal field, a statistic (maximum,
minimum or volume average), two increasing positive thresholds in K, an
initial state. Evaluation timing (previous or current step) is optional
in the record. A reader refuses a thermostat without explicit timing.
The source
turns off above the upper threshold and on below the lower threshold. It keeps
its state at and between the thresholds. The on state uses the authored heat
input and the off state supplies zero heat.

## Hall law and electrode deposit growth

For electric currents, a signed `material:hallCoefficient` R_H in m^3/C and
a uniform `field:hallMagneticFluxDensity` B in model axes give
E = ρ J + R_H (B × J), with isotropic ρ = 1/σ. The Hall coefficient is
positive for positive carriers. The Hall contribution is zero when either
input is absent. A reader refuses an active Hall law with tensor conductivity.
Planar models require B along the plane normal and axisymmetric models forbid the law.

For `electrode_kinetics`, author electrochemical equivalent k, deposit
density ρ_d and current efficiency η together. The equivalent and density
are positive and efficiency is in (0, 1]. Deposit thickness grows normal to
the face at ds/dt = η k |J| / ρ_d. Geometry moves only when a displacement
coupling specifies motion.

A permanent magnet with magnet:demagnetizationModel = recoil_from_lowest_point
tracks the lowest demagnetizing field Hm at the location selected by
magnet:demagnetizationState, element or integration_point. The choice
magnet:demagnetizationField = along_magnetization compares H along the
magnetization direction with Hm. The magnitude choice compares the
negative magnitude of H with Hm. The reader initializes Hm at zero,
updates it only at accepted steps and retains it throughout the study.

The relation magnet:demagnetizationCurve targets a linear property
table of B in tesla versus H in amperes per metre. Its H rows strictly
increase, its B rows are nondecreasing, and the row at H = 0 has positive
B. The curve supplies the undamaged remanence and requires positive
magnet:recoilRelativePermeability. The magnet omits
magnet:remanentFluxDensityNorm when the curve is supplied. A reader
refuses a missing curve, missing state or field choice, or a
demagnetizing field below the first row.

The longitudinal B is B_curve(Hm) + μ0 μ_rec (H_along − Hm). In the
along_magnetization mode a new minimum is on the curve. Positive H
in an undamaged magnet follows the recoil line from (0, B(0)).
The transverse response follows the reversible magnet law. The
demagnetization ratio is one minus the recoil line's zero-field
intercept divided by the curve's B(0). A curve flatter than the
recoil line can give a negative ratio, which is reported directly.
A magnet without the model word uses the reversible law.

## Staged body loads

On structural fields, `frame:stageActivation` stages an authored acceleration
or angular velocity. It lists `active` or `zero` for
each load stage of each applicable study. An omitted schedule is active in
every stage. Use the structural stage ramp to obtain the multiplier s. It
multiplies force density, giving ρ a s for an imposed acceleration and
ρ ω² r s for centrifugal loading at radius r. The angular velocity stays
fixed during a load ramp.

### Source time tables

Use time in seconds and dimensionless multipliers. Linear interpolation is
the default. With previous interpolation, row i holds from its time up to
the next row's time. At a switch the right limit is the new value. With no
source time rule or with `step_end`, place a step boundary at each switch
and use the left limit for the step ending there, including implicit endpoint
evaluation. This boundary divides the step for all coupled equations.
Midpoint and mean rules use the resulting steps and require no additional
boundary. States such as
temperature stay continuous. A periodic previous table holds its last row
until the next period starts. Load-stage tables use linear interpolation.
Outside a nonperiodic table, constant extrapolation holds the nearest end
value. A reader refuses extrapolation when no rule is given.

From ModelIR 1.2.0, `study:timeIntegrationScheme = backward_euler` for
transient heat solves C (T_n - T_(n-1)) / dt_n + K T_n = f_n using each
resulting step length. K contains conduction and the convection term h T,
which is therefore implicit. Prescribed values and boundary loads, including
h T_ambient, use t_n. Sources with `source:timeFunction` follow
`study:sourceTimeEvaluation`. Coupled Joule heat follows
`coupling:sourceTimeEvaluation` when stated.
For thermal fields, readers refuse temperature-dependent heat capacity, thermal conductivity or
volume heat sources, and phase change. They also refuse surface radiation and
temperature-dependent boundary coefficients, except for the laws that
`study:boundaryCoefficientTime` covers below. The scheme governs every first-order thermal and magnetic field in the study,
including when both are present. It requires a thermal or magnetic formulation
and excludes transient acoustic fields and authored Newmark parameters.
Structural fields are outside its scope. Source evaluation and thermal capacity
discretization are independent choices. Readers state their choices when the
corresponding options are absent. See
[Backward Euler for magnetic fields and circuits](#backward-euler-for-magnetic-fields-and-circuits).

### Backward Euler for magnetic fields and circuits

For the step from t_(n-1) to t_n of length dt_n, the field equation, material
law and constraints hold at t_n. Evaluate B-H curves at the field at t_n and
solve to convergence. The induced current density is
J_n = -sigma (A_n - A_(n-1)) / dt_n plus the electric scalar potential or
imposed voltage contribution at t_n where the formulation has one. With
motion, take the difference at the same material point with components in
axes that rotate with the material, and use the scalar potential of that
frame. For the out-of-plane component of a planar model, use the plain
difference. A static
magnetic formulation in a transient study gives a sequence without induced
current.

For [windings and circuits](#windings-and-circuits), a winding satisfies
v_n = (Psi_n - Psi_(n-1)) / dt_n + R i_n + L (i_n - i_(n-1)) / dt_n,
where v_n and i_n are terminal voltage and current of the complete winding,
and R and L describe the complete branch. Each group's current is
i_n / parallelCount. Terminal linkage Psi is the signed sum of the drawn
source linkages, counting every drawn group once, times seriesCount /
drawnGroupCount. The drawn group count defaults to one. If the series or
parallel count is absent, the reader refuses the winding equation unless the
product of drawn groups and sectors is one, in which case both counts are
one. An unknown number of copies, as defined in
[Rotating machines](#rotating-machines), also requires both counts. A resistor satisfies v_n = R i_n, an inductor satisfies
v_n = L (i_n - i_(n-1)) / dt_n, and a capacitor satisfies
i_n = C (v_n - v_(n-1)) / dt_n. Node and loop equations hold at t_n.
Source values follow their source time rules as a separate choice.
With `magnetic:initialState = stationary_solution`, take A, Psi and all
winding and inductor currents from that solution. A reader refuses a
required current that is nonunique. With `zero_field`, those quantities
are zero. Capacitor voltages follow the capacitor initial conditions.
When the state word is absent, the reader states its choice. For a diode or switch, a reader refuses the branch or states
how it evaluates it within a step.

From ModelIR 1.2.0, `study:boundaryCoefficientTime = step_end` with
`backward_euler` evaluates the whole outward flux F of these nonlinear
boundary laws at the temperature T_n of the end of the step, with the ambient
temperature Ta at t_n:

- `boundary:convectionModel = power_law_film`: F = c |T_n - Ta|^n (T_n - Ta).
- `boundary:convectionModel = natural_plate`: the flux law of that model at
  T_n. Its plate factor and characteristic length do not depend on temperature
  and follow `field:plateCoefficientEvaluation`. The law is not defined below
  the ambient temperature. The reader refuses the solve if the converged T_n is
  below Ta at an integration point of the boundary.
- Surface radiation to the ambient, `boundary:radiationTarget = ambient`, with
  constant emissivity: F = epsilon sigma_SB (T_n^4 - Ta^4). Radiation between
  surfaces, `surface_to_surface`, remains refused.

The one choice applies to every such law in the study. The equation is
C (T_n - T_(n-1)) / dt_n + K T_n + F(T_n) = f_n, where F sums these laws and K
and f_n contain the remaining terms. Solve F(T_n) together with T_n to
convergence. A fixed number of corrections defines a different scheme.
Integration points follow the boundary rules of the thermal field, stated at
`field:boundaryMatrixQuadrature`. If this option is absent in a
`backward_euler` study with one of these laws, the time evaluation is unknown
and the reader refuses the solve. Stationary studies do not need it. Tabulated
h(T) and temperature-dependent emissivity remain outside the supported laws.

A structural field may share the study. From ModelIR 1.2.0,
`field:inertia = neglected` states that a structural field in a transient
study is in static equilibrium with the loads and temperature of t_n at the
end of each resulting step, t_1 to t_N. The start time is not included, and the
word does not define the structural state there. Mass, damping and initial
velocity or acceleration do not enter. The word is incompatible with a Newmark study and with
`field:massQuadrature` on the same field. When it is absent, inertia is
unknown, and a reader refuses to solve that structural field with
`backward_euler`. The thermal field can still be solved if it does not
depend on the structural field.

`study:initialPrescribedValues = prescribed` sets every node on a prescribed
boundary, including mid-edge nodes, to its prescribed value at the start
time. The other nodes retain the authored initial field. This defines T_0
independently of the scheme. It only affects cases where the two values
differ. When absent, the initial boundary treatment is unknown, and a reader
that solves such a case states its choice.

For transient heat, `study:massMatrix = consistent` uses the same shape
functions for trial and test in the capacity matrix without lumping. In the
same study it says nothing about a structural field with neglected inertia.
Quadrature remains a separate choice.

From ModelIR 1.2.0, `study:sourceTimeEvaluation` selects one source load
value per step in a transient scheme for fields first order in time.
A reader refuses schemes that evaluate loads several times per step.
`step_end` places a step boundary at each switch and uses the left limit
at the step end.
With `step_mean`, a step may contain a switch. The load value is the exact
integral of the stated time law over the step divided by the step length,
including kinks, periodic repetitions and extrapolation. Values at isolated
switches do not affect the mean. The spatial distribution is unchanged.
For a load quadratic in current, average the square of the current.
When the token is absent the reader states its choice.

The rule covers `source:timeFunction` loads entering a field directly.
Sources entering a circuit follow `circuit:sourceTimeEvaluation` on their
branch. When that branch rule is absent, the reader states its choice. Python `time_multiplier` maps to
this source relationship. Python records have no study option for selecting
the rule. Boundary time functions, prescribed values and coupled loads
are outside its scope. See `coupling:sourceTimeEvaluation` for coupled Joule
heat. A reader refuses the rule for sources depending on the unknown.

In a transient study, Source.time_multiplier scales instantaneous current
and excludes phase_rad. Both Python tables apply to coil and current_density
sources. In a frequency study, Source.amplitude_envelope
(or source:amplitudeEnvelope on the USD source) is a nonnegative time-table
factor on peak harmonic amplitude and preserves phase. The source cannot
also specify a time multiplier or source:timeFunction. The envelope uses
the slow study's time, for example thermal time. Away from a switch its
variation must be slow over a carrier period. With linear materials the
period-averaged loss scales by the square of the envelope. With nonlinear
materials solve the harmonic problem again for each amplitude.

### Surface radiation

A surface with emissivity epsilon and view factor one to a black ambient
has outward heat flux q = epsilon sigma_SB (T^4 - Ta^4). Temperatures are
absolute. From ModelIR 1.2.0, the optional positive finite
`study:stefanBoltzmannConstant` defines one constant per problem for all surface radiation in the study. The
default is 5.670374419e-8 W/(m^2 K^4). The choice has no effect without
surface radiation. A study with an explicit field list whose formulations are
all known requires a thermal field to author the constant. This law applies to both
the typed USD surface radiation and the Python surface_radiation record.
The Python record requires surface_emissivity in [0, 1] and positive
radiation_ambient_temperature in kelvin. Use one record per law. To apply
convection and radiation on the same boundary, use two records with the
same boundary name and add their outward fluxes.

The ModelIR solve entry refuses source time multipliers, harmonic amplitude
envelopes and surface radiation before selecting a route.

### Uniform mechanical temperature

When study:mechanicalConstantTemperature is true, thermal strain uses
study:mechanicalTemperature as the uniform reached temperature and
study:stressFreeTemperature as the stress-free temperature, both in K.
A reader refuses if either temperature is missing or if a temperature
field coupling or imported temperature load also supplies thermal strain
to the same study.

When the flag is false, thermal strain receives a temperature only from
an authored temperature field coupling or imported temperature load.
Omitting the flag leaves the uniform temperature treatment unstated. A
reader refuses an authored study:mechanicalTemperature without the flag.
With study:loadSequence set to temperature_stages, each value in
study:loadStepTemperatures is the uniform temperature at the end of its
stage. Temperature varies linearly over the subdivisions or elapsed
time from the previous stage's end temperature. The first stage starts
at study:stressFreeTemperature. A reader refuses the sequence if that
temperature is absent.

These properties select temperatures for thermal strain. The format has
no property for selecting a fixed evaluation temperature for
temperature-dependent material values.

### Temperature-dependent thermal expansion

For a temperature table targeting the scalar or tensor thermal expansion
coefficient, a reader requires `table:expansionMeaning`. With `tangent`,
small strain is the integral of alpha from the stress-free temperature T0
to T. With `secant`, it is alpha(T)(T-Tr) - alpha(T0)(T0-Tr), where Tr is
the positive absolute temperature in `table:expansionReferenceTemperature`.
T0 is the initial or reference temperature of the study.

Tensor rows use `table:expansionTensorValues` in place of `table:values`.
Each row is a 3 by 3 matrix in the same component order as the constant
tensor, in the local axes identified by `region:coordinateSystem`.
Apply the strain law component by component.

### Prony viscoelasticity

From ModelIR 1.2.0, transient studies and stationary studies with timed load
steps can state `study:hereditaryIntegration = exponential_constant_rate`
when a selected elastic field uses a Prony material. Let \(S_0\) be the
stress calculated with the instantaneous constants. Apply the update
separately to its deviatoric and spherical parts, using their respective
series. For a term with ratio \(\beta\), time \(T\), and
\(x=\Delta\xi/T\), use
\[
h_{n+1}=e^{-x}h_n+\beta\frac{1-e^{-x}}{x}(S_{0,n+1}-S_{0,n}),\qquad
S_{n+1}=(1-\sum\beta)S_{0,n+1}+\sum h_{n+1}.
\]
The increment factor at zero is \(\beta\). The trace response is elastic
when the bulk series is absent. This update is exact when \(S_0\) varies
linearly in reduced time. Both \(S_0\) and the histories start at zero.
The first step treats a load jump at its start as a ramp over the step.
In a stationary study each division of a timed load step is one step of
this rule.
Readers refuse nonzero initial stress or strain with this rule.
At constant temperature \(\Delta\xi=\Delta t/a_T\), with \(a_T=1\) in the
absence of a shift law. The reader states how it integrates reduced time
when temperature varies within the step. Without the token, the reader
states its hereditary integration rule.

A series given for Young's modulus with a constant Poisson ratio is
written as identical deviatoric and bulk ratios and times. This is exact.

The authored isotropic E and nu are instantaneous values, giving
G0 = E/[2(1 + nu)] and K0 = E/[3(1 - 2 nu)]. For the deviatoric series,
G(t) = G0 [1 - sum(beta) + sum(beta_i exp(-t/T_i))]. The optional bulk
series has the same form with K0. Without that series the bulk response is
elastic. The positive ratios are fractions of the instantaneous modulus,
and their sum may reach one. Positive relaxation times increase strictly.

Reduced time is the integral of dt/aT. The single-branch WLF law requires T > Tref - C2.
WLF uses
log10(aT) = -C1 (T-Tr)/(C2+T-Tr). The two-branch law, wlf_two_branch,
uses wlfC1 and wlfC2 at or above Tr and wlfC1Below and wlfC2Below below Tr.
The reference temperature and all four finite coefficients are required.
Both upper coefficients are positive and both lower coefficients are
negative. The lower branch has no pole below Tr and log10(aT) grows on
cooling. At Tr the shift is zero in log space. The one-sided slopes at
Tr are -C1/C2 for the respective coefficient pairs and need not agree.
The lower coefficients belong exclusively to the two-branch law. Arrhenius uses
ln(aT) = (Ea/R)(1/T - 1/Tr) with R = 8.314462618 J/(mol K).
The table law supplies log10(aT) in a temperature table in K.
A reader requires a shift law if only the reference temperature is given.
The explicit `none` law takes no shift data and uses aT = 1.

### Power-law creep

Let A = a0 (sigma/sigma_ref)^a1, where sigma is the von Mises stress.
At constant stress and temperature the equivalent creep strain is
A (t/t_ref)^a2. The positive reference stress and time are in Pa and s.
The associated tensor rate is 3/2 times the equivalent rate times the
deviatoric stress divided by sigma, with zero creep at zero stress.

Time hardening uses equivalent rate (a2 A/t_ref)(t/t_ref)^(a2-1).
Strain hardening uses equivalent rate (a2 A/t_ref)(eps/A)^(1-1/a2)
for accumulated equivalent creep strain eps and positive A.
Both give zero when A is zero. The hardening word is required unless
a2 is the constant one or all its table rows equal one.

Each coefficient is either a constant or a separate temperature table
targeting that material property. The temperatures are in K and the
coefficients are dimensionless. Use linear or interpolating cubic spline
rows. Each table uses the existing lower and upper extrapolation rules.
A reader refuses evaluation outside the rows when the corresponding
rule is missing. Reference scales keep interpolation of a0 independent
of the unit system. Row-wise conversion of a0 changes the interpolation
when a1 varies with temperature.

### Alternating magnet poles

For `cylindrical_components`, optional pole metadata consists of the even
full-circle pole count P, the unit reference perpendicular to the axis, the
right-handed first start angle phi0 in radians, and the first sign (+1 or -1).
Author all four together. With phi measured from the reference, reduce
phi-phi0 to [0, 2 pi) and let k = floor((phi-phi0)/(2 pi/P)).
Multiply all cylindrical components by the first sign times (-1)^k.
Direction is undefined on pole boundaries, where readers split elements.

For `polar_arc`, author the same four words and positive arc radius R.
The origin and axis define the cylindrical frame and no direction
coefficients are used. Choose the nearest edge angle phi0 + 2 pi k/P.
The arc centre Ck is R along that radial direction in the plane through
the evaluation point perpendicular to the axis. With d directed from Ck
to the point, the direction is sign (-1)^k (d cross axis)/|d|.
It is undefined at the centre and at the pole middle, where readers split
elements. The neighbouring directions at a middle coincide only at
r = R cos(pi/P). Both laws use the authored remanence magnitude throughout
and exclude a separate region coordinate system.

### DC-biased magnetics

First solve the nonlinear DC bias using the main B-H curve and DC
currents. At each point, use the operating H or B to look up dB/dH on
the separate `magnetic:incrementalBHCurve`. Use this incremental
permeability in the linear harmonic or static solve for a signal small
relative to the bias. The lookup word selects H or B. The direction word
applies the increment along the local bias direction (`parallel_only`)
or in every direction (`isotropic`). A reader requires both words to
interpret the incremental curve.

The incremental table has strictly increasing H in A/m and nondecreasing B
in T. For linear interpolation, the segments give piecewise constant slopes. The derivative at
a row is undefined and the reader uses the segment above it. When looking
up B at repeated row values, use the segment above the last equal B row.
At the upper endpoint no segment is available above the row.
Look up the magnitude of the operating H or B vector, so a curve starting at
zero serves both signs of the bias. A reader refuses magnitudes outside the
rows.

From ModelIR 1.2.0, an incremental table may use
`table:interpolation = cubic_bspline_control_points`. The incremental
slope is B′(u)/H′(u) on the control-point spline. Find u from H(u) for
lookup H or B(u) for lookup B. Both endpoints are included with one-sided
derivatives. A reader refuses an out-of-range value and a B value with
more than one parameter on a constant part of the spline. A spline table
has two or at least four rows.

From ModelIR 1.2.0, `field:incrementalPermeabilityEvaluation =
element_centroid` selects one constant incremental permeability per
element. Author it on the field solved for the small signal. That field
can be static or harmonic, and it can be the same field as the bias. The
bias must come from a static vector-potential solution. A reader refuses
other bias formulations. Evaluate the static B vector at the element
centroid. For lookup H, obtain H from the main curve at |B|, then evaluate
the incremental slope at H. Do not interpolate H to the centroid, because
a nonlinear curve gives a different value. For lookup B, evaluate the
incremental slope directly at |B|. The centroid B gives the direction
for `parallel_only`. For curved elements the reader states its centroid
convention or refuses the option. Without the word, use pointwise
evaluation. The word has no effect in materials without an incremental
curve.

A coil in a frequency study of its field may have a plain DC
`coil:biasCurrent` in A per turn, multiplied by the same `coil:turnCount`
as the AC current. Only the AC signal uses `study:phasorAmplitude`.
The bias can also be used in fields with linear materials.

### Isochoric neo-Hookean elasticity

A material with HyperelasticMaterialAPI authors all four properties together.
The law is neo_hookean_isochoric and the volumetric law is
quadratic_volume_ratio. The initial shear modulus G and bulk modulus K are
finite and positive in Pa. Linear elastic constants, stiffness tensors and
their temperature rows, Prony terms, creep terms and creep coefficient tables
are incompatible with this law.

For deformation gradient F, let J = det(F) > 0, b = F Fᵀ and I₁ = tr(b).
The energy density per reference volume is
G/2 (J^(-2/3) I₁ - 3) + K/2 (J - 1)^2. The Cauchy stress is
G J^(-5/3) dev(b) + K (J - 1) I. In the small-strain limit this gives
Hooke's law with G and K. For Poisson ratio ν,
K = 2G(1 + ν)/(3(1 - 2ν)).

A mechanical study using the material in a region of its selected fields
requires study:geometricNonlinearity = true. For an eigenfrequency study
with deformed-state linearization, this requirement applies to its base
study. With no field selection,
the study uses all fields.

### Eigenfrequency about a deformed stationary state

An eigenfrequency StudyAPI can declare study:linearizationState =
deformed_state together with study:linearizationStudy. The relationship
targets exactly one different stationary StudyAPI. The base study cannot
author either linearization property. Geometric nonlinearity alone does
not imply this linearization. If the eigenfrequency study uses a
hyperelastic material, its base study requires geometric nonlinearity.

The eigenproblem uses tangent stiffness at the final converged state of
the base study, including its deformed geometry and stress, with mass
conserved. Base loads are held as dead loads with fixed direction
and magnitude. A reader refuses loads that follow the surface.

For piezoelectricity the base state consists of displacement, electric
potential and total stress, including piezoelectric stress, under the
conditions acting in the base study. A piezoelectric base study may omit
geometric nonlinearity. Material axes rotate with the rotation part of
the base deformation gradient. Material coefficients are constant, and
the formulation excludes Maxwell stress and electrostriction. The
eigenproblem uses homogeneous conditions, with zero prescribed
displacement and potential. A `floating_conductor` retains one unknown
equipotential with zero net charge, as defined below.

### Boundary conditions per study

From 1.1.0, an authored boundary:studies relationship must list distinct
StudyAPI targets. Each target must solve at least one of the condition's
fields. The condition acts only on the fields it shares with each target
study. Omitting the relationship applies the condition in every study
solving any of its fields. An empty authored relationship is invalid.
A default boundary condition omits this relationship. For each study and
field, the default applies on supports unclaimed by an applicable
condition. Conditions overlap only on common supports in a common
study and field.

Imported deformed_geometry carries shape without stress. It is
incompatible with this linearization on the same eigenfrequency study
because it would apply the shape twice.

### Initial strain

From 1.1.0 a structural region may specify exactly one finite
`initialStrain:value` (isotropic scalar) or `initialStrain:tensor` (symmetric
matrix). Off-diagonal entries are tensor shear strains, equal to half the
engineering shear strains. Use the authored region coordinate system or the
global axes when absent. The initial strain is the strain of the unconstrained,
stress-free body. A positive scalar describes swelling. It adds to thermal
strain and enters the small-strain law σ = C : (ε − ε₀), where ε₀ includes both
stress-free contributions. A geometrically nonlinear study of the field requires both
`initialStrain:measure = nominal` and `initialStrain:loadStepScaling = proportional`.
These words require a geometrically nonlinear study of the field.
At stage fraction t in [0, 1], the stress-free stretch on the drawn shape
is F0 = I + t eps. The deformation gradient factors as F = Fe F0.
The material law acts on Fe, and its energy is per unit volume of the
stress-free body, whose volume is the reference volume times det F0.
With stress present, adding the strains instead differs at second order.
A reader refuses if I + eps is not positive definite, which also ensures
positive definiteness at intermediate fractions.

In axisymmetry the global model axes for this tensor are, in order, the
local radial direction, the hoop direction and space:axisDirection.


### Structural sheets in three dimensions

From 1.1.0, a region with thickness in three-dimensional space can specify
`region:sheetModel` as `shell` (membrane and bending) or `membrane` (no bending).
The reference surface is `mid_surface`. A reader refuses a structural sheet
with either the sheet model or the reference surface omitted. For a shell,
`region:transverseShear` can be `included` or `neglected`. When it is
omitted, a reader may choose either and must report its choice.

`prescribed_shell_rotation` constrains only the shell rotation degrees of
freedom and leaves edge positions free. It requires `boundary:shellRotation`,
a right-handed rotation vector θ in radians in global axes, and
`boundary:shellRotationActive`, three activation flags. The vector magnitude
may exceed 2π. With load factor s the director is d = exp(s [θ]×) d₀, with
[θ]× the matrix that takes the cross product with θ. A reader refuses partial
activation with geometric nonlinearity enabled. A reader also refuses a shell
edge where a displacement condition leaves its rotation unstated. The
`prescribed_rotation` condition describes positional motion. In ModelIR
1.2.0, with `boundary:rotationRadiusFixed = true`, each point turns about the
axis by the stated angle at its own radius. Apply the exact finite rotation
to the components perpendicular to the axis. The displacement along the
axis is free. The value false has no defined meaning and a reader refuses
it. Validation continues to accept existing files.

On `edge_load`, `boundary:edgeMomentResultant` is a finite right-handed
moment in N·m in global axes, total over the record's edges and distributed
uniformly per unit edge length. `boundary:surfaceMomentDensity` has units
N/m. Follower behavior for the edge moment is unspecified, so a reader
refuses it when geometric nonlinearity is enabled.


### Diode and switch circuit branches

From 1.1.0 a `diode` requires positive `circuit:saturationCurrent` Iₛ in A,
`circuit:idealityFactor` n, and `circuit:junctionTemperature` T in K. Current
into the anode is Iₛ expm1(qv/(nkT)), using the exact SI elementary charge q
and Boltzmann constant k. The voltage v is the positive node (anode) potential
relative to the negative node.

A `switch` requires `circuit:switchTable` targeting one property table with
independent quantity `rotor_angle`, unit `rad`, and interpolation `previous`.
Its mechanical rotor angle is measured from the start of the study with the
same positive direction as rotor speed. Reduce the angle modulo the required
`circuit:switchAnglePeriod`, including for negative angles. The first row
is at zero, further rows increase strictly, and the final row is below the
period. Values are 0 (open) or 1 (closed), with the new state in effect at
each row angle. The closed branch has zero voltage. A positive
`circuit:offResistance` is the open-state resistance as authored. Omission
gives an ideal open circuit. Symmetry and parallel factors apply as for
other circuit branches.


### Periodic pair factor

From 1.1.0, a `periodic` boundary may specify both finite components
`boundary:periodicFactorReal` and `boundary:periodicFactorImaginary` of a
nonzero factor F. Omit both for F = 1. With an authored factor the boundary
targets one field, and the ordered pair is the single own support in
`boundary:supports` followed by the single partner in
`boundary:pairedSupport`. Different fields may use different factors
on the same pair. The partner value and each stress or flux component in
the same axes equal F times the respective own value. The test function
factor is 1/F. A nonzero imaginary component requires a frequency or
eigenfrequency study and uses that study's phasor convention.


### Total core loss tables

From 1.1.0, a material can apply `CoreLossTableAPI` alongside `MaterialAPI`.
All seven properties are required. `coreLoss:frequencies` gives one or more
strictly increasing frequencies in Hz. `coreLoss:rowCounts` gives at least
two rows per frequency. The `coreLoss:fluxDensities` amplitudes in T and
`coreLoss:lossDensities` in W/m³ concatenate the curves in frequency order.
Both arrays have length equal to the sum of row counts, and both increase
strictly within each curve. Frequencies, amplitudes and losses in the table
are finite and positive.

Use `log_log` interpolation, `log_log_end_slope` extrapolation, and
`total_core_loss` content. At positive amplitude B, interpolate each curve
linearly in (ln B, ln p), then interpolate in (ln f, ln p). Outside the
tabulated range, extend the line through the two nearest points on the
respective axis. With one frequency a reader refuses other frequencies.
Loss is zero at B = 0. Evaluate local loss at each integration point before
integration. Averaging flux density over an element first gives a different
result in general.

A frequency study uses its study frequency and
B = √(|Bₓ|² + |Bᵧ|² + |B𝓏|²) from peak phasor components, converting RMS
components first. A stationary study has zero core loss. A transient reader
refuses the table because the extraction of B and f from a waveform is
unspecified.

The `total_core_loss` coupling component includes eddy-current and
hysteresis losses together. It excludes separate `hysteresis`,
`lamination_eddy` and `excess` components. When the coupling also lists
`conduction` or `dielectric`, those contributions come only from other
materials.


### Material loss factors

From 1.1.0, `elastic:lossFactor` is a constant nonnegative η in frequency
and eigenfrequency studies. Multiply the stiffness tensor C by (1 + iη).
`dielectric:lossTangent` is a constant nonnegative tan δ in those studies.
Multiply the entire permittivity tensor by (1 − i tan δ), using the
constant-strain permittivity of a piezoelectric material. Piezoelectric
coupling and mass density remain real.

These factors use exp(+iωt). Conjugate them under exp(−iωt). Eigenfrequencies
are complex with loss, and a positive imaginary part under exp(+iωt) gives
decay. Transient use is unspecified, so a reader refuses it.

### Floating conductor

In electrostatics and the electric field of piezoelectricity, each
`floating_conductor` record defines one conductor with one unknown
potential and zero total charge. Disconnected closed surfaces in one
record share the potential and the charge balance. Its supports include
all conductor faces bounding or lying inside the field region, including
cavity faces. In planar and axisymmetric models the supports are the edges
of that surface, and the zero charge is per unit depth or per full
revolution. The Python record names the support set in `boundary`.

A meshed conductor interior is charge-free at the same potential. A
reader that needs interior elements derives the body enclosed by the
faces and refuses faces that enclose no body. Crossing each face toggles
inside and outside, which leaves cavities unfilled.

The record carries no prescribed potential, current or charge. The
Python `value` must be absent, including when its proposed value is zero.
A reader refuses contact with another floating conductor or a prescribed
potential, including ground. Another condition must fix the electric
potential level. A reader refuses a floating conductor on an electric
currents field.

From 1.2.0, USD validation checks the field formulation, the supports,
absence of prescribed data and shared support targets with another
floating conductor or a prescribed electric potential in a common study
and field. One electrode may be driven in one study and floating in
another. Ground is a prescribed electric potential of zero. Readers resolve physical contact
and enclosure using the mesh. USD 1.0 and 1.1 retain their previous
validation rules.

### Prescribed current electrode

For `prescribed_current` on an electric currents field, the whole support
of a record is one equipotential at an unknown value. `boundary:current`
is the total current entering the field region through that support.
The solution determines the current density, which can vary over the
support. At least one other condition must fix the potential level.
A reader refuses the problem without that condition. A uniform current
density condition requires separate vocabulary. The current distribution
for other field physics is unspecified here. The Python
`terminal_current` record uses this electrode law, with a required finite
`value` in amperes. Readers must preserve the equipotential constraint
and total current.

### Electric currents in a frequency study

The potential V is a complex phasor. The strong form is −div(y grad V) = 0, and the weak form integrates (y grad V) · grad v over the volume. The law omits induction by assuming curl E = 0.

For exp(+jwt), y = σ + jωε₀εᵣ(1 − j tan δ). For exp(−jwt), y = σ − jωε₀εᵣ(1 + j tan δ). `dielectric:lossTangent` supplies tan δ, which multiplies the whole permittivity as in "Material loss factors". A material without `DielectricAPI` has tan δ = 0. An applied `DielectricAPI` without a loss tangent leaves it unknown. `study:phasorTimeConvention` selects the convention. An unstated convention is unknown. Conductivity and relative permittivity may be tensors in the same material axes as in the stationary records.

Zero conductivity is valid at positive frequency with stated permittivity. An omitted conductivity or permittivity is unknown. A reader must refuse or report its chosen value for the missing quantity, and must refuse when both are missing. Total electrode current, the asymptotic open face and four-point quadrature in a frequency study are outside this record.

### Electromagnetic waves in a three-dimensional frequency study

The electric field E is a complex phasor. The volume equation is curl((1/μᵣ) curl E) − ω²ε₀μ₀εc E = 0. For exp(+jwt), εc = εᵣ(1 − j tan δ) − jσ/(ωε₀). For exp(−jwt), εc = εᵣ(1 + j tan δ) + jσ/(ωε₀). `dielectric:lossTangent` supplies tan δ, which multiplies the whole permittivity as in "Material loss factors". A material without `DielectricAPI` has tan δ = 0. An applied `DielectricAPI` without a loss tangent leaves it unknown. The coefficients are scalar. Omitted conductivity, relative permittivity and relative permeability are unknown. Magnetic loss is outside this record, and a reader refuses `magnetic:lossTangent` on the medium or on the wall material. The two-dimensional wave eigenfrequency study is outside this record.

The weak form integrates (1/μᵣ) curl E · curl N − ω²ε₀μ₀εc E · N over the volume. With outward normal n, integrating N · curl A adds the surface integral of (n × A) · N, where A = (1/μᵣ) curl E. A perfect electric conductor fixes tangential E to zero. A perfect magnetic conductor is natural and contributes no surface term.

From ModelIR 1.2.0, a plane absorbing face uses `boundary:kind = absorbing`, `boundary:absorbingLaw = plane` and `boundary:absorbingOrder = 1`. It adds the surface integral of (jk/μᵣ) Eₜ · Nₜ for exp(+jwt), where the subscript denotes tangential components. The adjoining medium supplies k = (ω/c₀) sqrt(μᵣεc) with Re k > 0 and Im k ≤ 0. For exp(−jwt), conjugate the whole coefficient. The face absorbs a plane wave at normal incidence. A stated law requires the order, and the face permits neither an origin nor a radius rule. An absorbing boundary without a law leaves the law unknown. Each face targets wave fields alone.

From ModelIR 1.2.0, `boundary:kind = good_conductor_wall` adds the surface integral of (jωμ₀/Zs) Eₜ · Nₜ for exp(+jwt). The wall surface impedance is Zs = (1+j)/(σδ), with skin depth δ = sqrt(2/(ωμσ)). For exp(−jwt), conjugate the impedance and the whole surface coefficient. The relationship `boundary:wallMaterial` identifies one MaterialAPI prim that supplies the wall conductivity and absolute permeability μ = μ₀μᵣ. Stated conductivity or resistivity and relative permeability must be finite, positive scalars. B–H curves and permanent magnet descriptions are excluded. A missing wall material, conductivity or permeability is unknown and a reader must refuse the wall when any is missing.

The wall thickness and radius of curvature must be much larger than the skin depth. The wall itself is unmeshed and the support is an exterior face of the field region. The wall targets electromagnetic wave fields. A stated space must be three-dimensional and any stated applicable study kind must be frequency for either wave boundary law.

### Acoustic absorbing boundaries

The plane wave boundary uses the same law and order attributes from ModelIR 1.2.0.

From ModelIR 1.1.0, an absorbing boundary on an acoustic field may state
`boundary:absorbingLaw`, `boundary:absorbingOrder` (1 or 2), and
`boundary:absorbingOrigin` in model coordinates. A reader refuses a stated
law without an order, and an outgoing law without an origin. A plane law
forbids an origin. Spherical laws apply in 3-D and axisymmetry, with the
origin on the model axis in axisymmetry. Cylindrical laws apply in planar
space. The plane normal fixes orientation. The plane offset is unspecified,
so validation cannot locate the planar absorbing origin relative to the plane.

Let p_s be scattered pressure (whole pressure with no incident wave), k the
wavenumber, r and r_hat the distance and unit direction from the absorbing
origin O, and n the outward normal. With exp(+jwt), the normal derivative
for order 1 is the following coefficient times p_s.

- `plane` uses -jk.
- `outgoing_spherical` uses -(jk + 1/r)(n dot r_hat).
- `outgoing_cylindrical` uses -(jk + 1/(2r))(n dot r_hat), a large-r approximation.

Order 2 applies only to `outgoing_spherical` in frequency studies. From
ModelIR 1.2.0, the same prim may state `boundary:absorbingRadiusRule` as
`sphere` or `local_point` when it explicitly states that law and order.
The default is `sphere`. It requires a true sphere of radius R centred at O,
and a reader refuses it on any other surface.
The normal derivative is -(jk + 1/R) p_s plus the surface Laplacian of p_s
divided by 2 (jk + 1/R). The weak form uses the product of tangential
gradients. The helper requires |n dot r_hat - 1| <= 1e-3, using the same
numerical tolerance as the relative geometry check for the second-order
asymptotic boundary.

The `local_point` rule is defined by the following contribution to the
left side of the weak equation for a test function q, with exp(+jwt):

    ∫ (jk + 1/r) p_s q dS + ∫ [r / (2 (1 + jkR))] grad_s p_s · grad_s q dS

The factor 1/density multiplies both terms when the acoustic equation uses
that factor. Here R is the common radius of the sphere through the corner
nodes of the entire boundary about O, and r is evaluated at each
integration point. The reader refuses the rule if the largest and smallest
corner radii differ by more than 1e-6 times the largest radius. Midside nodes
and integration points may lie inside the sphere. The surface gradients
grad_s and measure dS are those of the actual face, flat or curved. The
rule uses no radial normal factor or projection to the sphere. The normal
check for `sphere` does not apply. At r = R the two weak forms agree.
The reader refuses `local_point` in two-dimensional models, including
axisymmetric space. The `local_point` rule is a convention to reproduce a
calculation on a faceted sphere, and `sphere` is the spherical condition
itself.

Integration points for `local_point` follow
`field:boundaryMatrixQuadrature`. The reader chooses its own rule when
the word is absent. The result depends on the quadrature choice.
Conjugate the coefficients for exp(-jwt). In transient order 1, replace
jk by (1/c) d/dt. A reader refuses outgoing laws at r = 0 and requires
n dot r_hat > 0 for outgoing laws using the radial normal.

### Strain measure about a deformed state

From ModelIR 1.1.0, a reader requires `study:linearizationStrainMeasure`
when `study:linearizationState = deformed_state` for a non-hyperelastic field.
The hyperelastic energy fixes its own measure, and authoring the word for
such a field is rejected.

- `green_lagrange` uses the second variation of the integral of
  W(E) = (E - e_th):C:(E - e_th)/2 over undeformed volume, with
  Green–Lagrange strain E and e_th zero in the absence of thermal strain.
  The stress term is S:(grad u^T grad v), with S = C:(E - e_th).
  Piezoelectric coupling
  and permittivity act on the undeformed shape with E and the undeformed
  electric field.
- `small_strain_deformed_geometry` uses the symmetric gradient in deformed
  coordinates with C rotated with the material. Material stiffness, the
  stress term with base-state Cauchy stress, piezoelectric coupling, and
  permittivity are integrated on the deformed shape.

Both measures conserve mass. Loss factors multiply only the material
stiffness. The stationary base-state stress is real and contributes no loss.

### Magnetic nodal force

From ModelIR 1.1.0, `coupling:forceStress = maxwell_hb` applies to
`magnetic_force` couplings with `coupling:forceRepresentation = nodal_force`.
Use linear constitutive laws B = mu H + Br and obtain H from the local
material law. The stress is T_ij = H_i B_j - (H dot B) delta_ij/2. The
nodal force component is the integral of -T_ij d_j N over the contributing
elements containing the node. Nodes belonging exclusively to air are
excluded from transfer.

`coupling:forceStressRegions = all` includes every element, including air.
The resultant on an air-surrounded body is independent of the choice of
material stress, while the distribution depends on it. Where H and B are
not parallel, the stress is nonsymmetric and the nodal forces carry an
extra moment equal to the integral of H cross B. A reader refuses to
compute torque from these forces.

`nonmagnetic` includes only regions with exact B = mu0 H and zero current.
For a node touching a region with prescribed current, use the integral
of N (J cross B) over the conductor elements instead. At an iron-conductor
contact this omits the interface force, so resultant and moment are valid
only for bodies surrounded by air. A reader refuses a conductor touching
a magnet, a conductor with only induced current, or a relative permeability
merely close to one. A stated stress requires explicit regions at read time.

`coupling:forceQuadrature = four_point` requires a stress law. It uses
tetrahedral barycentric points (a,b,b,b) and its permutations, with
a = (5 + 3 sqrt(5))/20 and b = (5 - sqrt(5))/20. At each point use
|det J|/24, interpolate B with the element shape functions, form the
stress, and evaluate the shape gradients. A reader refuses other shapes.
When the quadrature word is absent the reader selects its rule.

### Dielectric nodal force

From ModelIR 1.2.0, use `coupling:forceStress = maxwell_de` with
`electrostatic_force` and `coupling:forceRepresentation = nodal_force`.
Use `maxwell_hb` only for `magnetic_force`. For the dielectric law,
D = eps E with full permittivity eps = eps0 eps_r. The stress is
T_ij = D_i E_j - (D dot E) delta_ij / 2. Integrate -T_ij d_j N over
each source element incident to the node to obtain its force component.

The reader requires constant isotropic permittivity shared by the entire
source field. Tensors must be exact scalar multiples of the identity.
Permittivity tables and piezoelectric fields are excluded. The law assumes
zero remanent polarization and no electrostriction. The schema has no
separate attributes for these two assumptions.

The reader requires `coupling:forceStressRegions = all` and source bodies
or regions covered by the receiving field. This excludes surrounding air
and a second dielectric. The reader requires stationary studies and
evaluates the load once on the undeformed shape in one-way coupling.
Geometric nonlinearity of the target study is excluded. Use
`coupling:forceQuadrature = four_point` on straight tetrahedra with E
evaluated from the shape gradients at every quadrature point.

### Field thickness and surface quadrature

From ModelIR 1.1.0, `field:thickness` is a positive depth in metres
for a planar field. It replaces `space:thickness` for that field.
In a region with `region:thickness`, the region depth takes precedence.
Total heat power, point loads, and floating-temperature heat flow can use
the field depth. Couplings transfer the total in newtons or watts across
fields of different thickness. A thinner receiver carries the full total.

From ModelIR 1.2.0, `coupling:heatQuadrature` states the coupled heat
spatial integration rule. When the word is absent, the reader states its rule.

- `four_point` requires `electromagnetic_loss` or electric-current
  `joule_heating` on straight volume tetrahedra with both fields on the
  same mesh. For Joule heat, evaluate σ |grad V|² from the source field
  at the four points. The coupling's temporal mode supplies the average
  for a harmonic source. The validator refuses magnetic Joule sources
  and face or shell supports. Use the points `(a,b,b,b)` and their
  permutations as in `coupling:forceQuadrature`, each with weight 1/4.
  The load on each thermal shape function sums weight times element volume
  times loss density times the shape function at each point. Evaluate
  loss density directly from the source field at each point. Nodal and
  element-mean loss interpolation do not implement this rule.
  For electromagnetic loss, the loss components can be `hysteresis`, `lamination_eddy`, `excess`,
  or `total_core_loss`. The validator refuses lists containing
  `conduction` or `dielectric`. The reader requires an explicit list.
- `edge_midpoints` requires `joule_heating` from an electric-current
  field on straight six-node triangular faces on the same mesh as the
  target field. Each edge midpoint contributes face area divided by three,
  times `region:thickness`, times J·E, times the thermal shape function.
  Evaluate E as the negative in-surface gradient of the potential at
  each midpoint. Nodal interpolation of E does not implement this rule.
  The entire load falls on mid-edge nodes. Total heat is exact for a
  straight triangle with quadratic potential and constant conductivity
  and thickness over the face. With temperature-dependent conductivity,
  the reader states the temperature used. The validator refuses volume
  supports and magnetic source fields. The reader requires thickness.

The reader refuses other element shapes, curved elements or different
meshes for either rule.

With `field:surfaceQuadrature = edge_midpoints`, integrate boundary loads
and sources on triangular faces at the three reference edge midpoints.
Use a weight of 1/6 times the local surface Jacobian at each point on
the reference triangle of area 1/2. On a flat affine face each weight is
one third of the face area. A reader refuses other face shapes with this
rule and selects its own rule when the word is absent.
From ModelIR 1.2.0, `coupling:interfaceQuadrature` states a single rule for
both transfers on a common acoustic–structural wet surface. Acoustic pressure
gives traction t = -p n on the structure, with n outward from the solid.
Structural normal motion gives the transfer into the fluid. Using one rule
makes the two coupling matrices transposes up to the physical factor.
The word applies to acoustic_pressure, structural_velocity and displacement
into an acoustic field. A reader refuses other quantities, incompatible
spaces and different rules authored on opposite records of a two-way pair.
If one record states a rule, it applies to both transfers.
Coupled interface loads use `coupling:interfaceQuadrature`.

Coupled heat uses only `coupling:heatQuadrature` to state its quadrature.

### Coupled Joule heat evaluation in time

From ModelIR 1.2.0, `coupling:sourceTimeEvaluation = step_end | step_mean`
applies to instantaneous `joule_heating` from an electric-current field
to a thermal field solved in the same transient study. Other studies may
use either field. With `step_end`,
evaluate the heat grad V · σ grad V once from the source field at t_n,
including for tensor conductivity σ. At a switch use the left limit.
With `step_mean`, at each instant take V from the stationary conduction
solution with the driving values at that instant. Integrate the heat
of that field over the step and divide by the step length. Do not
interpolate the field between the step ends. Treat kinks,
switches, periodic repetitions and extrapolation of driving time functions
as for `study:sourceTimeEvaluation`. The coupled heat rule is independent
of spatial integration by `coupling:heatQuadrature` and of time evaluation
for `source:timeFunction` loads by `study:sourceTimeEvaluation`. When absent,
the time evaluation of coupled heat is unknown and the reader states its
choice. A reader refuses the rule when the electric conductivity depends on
the unknown temperature.

### Coupled temperature evaluation

From ModelIR 1.2.0, `coupling:temperatureEvaluation = first_vertex_point`
requires a `temperature` coupling targeting a magnetostatic or
magnetodynamic field. On straight tetrahedra shared by both fields,
evaluate the thermal field with its full shape functions once per element.
Use barycentric weight a on the first vertex listed in the mesh file
identified by `geometry:meshSha256` and b on the other three vertices,
using the values of a and b from `coupling:forceQuadrature`.

For each explicit coupling support, use its own mesh binding or the
geometry binding whose `geometry:body` targets the support. Replace a
region support with its `region:supports` targets when supplied. Surface
and edge bindings do not participate. The validator requires exactly one
complete tetrahedral mesh binding per support. Use the element rows
selected by `geometry:elementIndices` in the identified file and the
vertex order within each row. In a second-order row the vertices come
first. The reader checks that the selection covers the whole support and
can recover the listed first vertex. It refuses if either check fails.
When coupling supports are absent, the reader applies the same binding
and coverage rules to every body where both fields meet.

Use that temperature for temperature-dependent permeability, B-H tables,
and electric conductivity or resistivity. Evaluate tables using their own
interpolation words. The reader states its rule for other material values.
This is a discretization convention. Material laws remain defined by the
material record. A mesh file listing vertices in another order defines a
different record.

### Field integration rules

From ModelIR 1.2.0, each optional field quadrature word sets the named
integration rule. When absent, the reader selects and states its rule.
Unless stated otherwise, volume rules use ten-node tetrahedra. Multiply each weight fraction by
the reference element measure and by |det J| at its point. Evaluate curved geometry
at the integration points where the rule permits it. A reader refuses
other element shapes.

The table lists one representative of each barycentric orbit. Include
all distinct permutations, each with the stated weight fraction.

| Rule | Barycentric point | Weight fraction |
|---|---|---|
| four_point | (a,b,b,b) | 1/4 |
| five_point | (1/4,1/4,1/4,1/4) | -4/5 |
| five_point | (1/2,1/6,1/6,1/6) | 9/20 |
| eleven_point | (1/4,1/4,1/4,1/4) | -444/5625 |
| eleven_point | (11/14,1/14,1/14,1/14) | 2058/45000 |
| eleven_point | (c,c,d,d) | 336/2250 |
| vertices_and_face_centers | (1,0,0,0) | 1/40 |
| vertices_and_face_centers | (1/3,1/3,1/3,0) | 9/40 |
| seven_point | (1/3,1/3,1/3) | 9/40 |
| seven_point | (1-2*e,e,e) | (155+sqrt(15))/1200 |
| seven_point | (1-2*f,f,f) | (155-sqrt(15))/1200 |
| edge_midpoints | (1/2,1/2,0) | 1/3 |
| edge_gauss_3 | (1/2,1/2) | 4/9 |
| edge_gauss_3 | (1/2+sqrt(3/5)/2,1/2-sqrt(3/5)/2) | 5/18 |

For interface transfers, edge_midpoints uses six-node triangles in three
dimensions. edge_gauss_3 uses three-node edges in planar space. The rule
fractions multiply the reference measure and the local Jacobian.

Here a = (5+3*sqrt(5))/20, b = (5-sqrt(5))/20,
c = (1+sqrt(5/14))/4, d = 1/2-c,
e = (6+sqrt(15))/21, f = (6-sqrt(15))/21.

`field:stiffnessQuadrature = four_point` uses four tetrahedral points for
terms with a gradient of both trial and test functions. It covers elastic
strain-stress terms, electrostatic grad v · ε grad φ, and the elastic, coupling, and permittivity
terms of piezoelectricity. In a coupled pair the elastic field's rule
covers elasticity and coupling, and the electric field's rule covers
permittivity. A single piezoelectric field's rule covers all three. A
reader refuses different stated stiffness rules on the coupled pair.
From ModelIR 1.2.0, thermal formulations also use this rule for the
conductive term grad v · k grad T. At each of the four points, a
temperature-dependent scalar or tensor k is evaluated at the temperature
of that point. The reader states its own rule for heat capacity, volume
heat, advection, and boundary terms. On a structural field, the same four
points integrate the thermal strain load C : ε_th tested against the strain
of v. Evaluate temperature and all temperature-dependent coefficients at
those points.

For stationary electric currents, `field:stiffnessQuadrature = four_point`
integrates grad v · σ grad V on ten-node tetrahedra. The elements may be
curved; evaluate the element geometry at each point. The reader refuses
temperature-dependent conductivity. Surface terms and Joule heat
use separate integration rules.

`field:massQuadrature = four_point | eleven_point` integrates mass on
structural and piezoelectric fields used by a frequency, eigenfrequency or
transient study. The element rule is independent of the time scheme and is
compatible with `study:massMatrix = consistent`. A field used only by
stationary studies refuses this rule. The eleven-point rule is exact through degree 4. Its centre weight
is negative, so positive definiteness on strongly curved elements is not
guaranteed. The four-point rule is reduced for quadratic shape functions.
Element mass rank is at most 4 per displacement component with 10 shape
functions.

For three-dimensional acoustic fields on ten-node tetrahedra,
`field:stiffnessQuadrature = four_point` integrates grad p . grad q / rho.
`field:massQuadrature = five_point` integrates only the volume mass term
p q/(rho c^2), including complex material. The rule is exact through degree
3 and the element mass has one negative eigenvalue even on a straight
element, making it indefinite for positive real material. It is defined
only for frequency studies. Eigenfrequency and transient studies refuse it.
Acoustic mass refuses four_point and eleven_point, and structural and
piezoelectric mass refuse five_point.

The `gauss_3x3` stiffness and mass rules use the tensor product of
abscissae `0, -sqrt(3/5), sqrt(3/5)` with weights `8/9, 5/9, 5/9` on
the reference square [-1, 1]². This integrates polynomials through
degree five in each reference coordinate. Multiply each weight by the local
Jacobian determinant and planar thickness. The rules apply to straight
and curved eight-node quadrilaterals in planar elasticity and piezoelectricity,
in plane stress or plane strain. Stiffness uses the small-strain BᵀCB
integrand with elementwise constant isotropic or anisotropic stiffness.
The single-field and coupled-pair piezoelectric terms follow the same
allocation of stiffness rules as for `four_point`. An electrostatic field
on the same element shape accepts the stiffness rule for grad v · ε grad φ,
so the electric half of a pair can state it. The reader states the
rule for thermal strain loads. A field with a finite-strain law refuses
this stiffness rule. The mass rule is independent of the strain law and
requires a frequency, eigenfrequency or transient study using the field.

`field:massQuadrature = seven_point` uses six-node triangles. Its weights
are positive and the rule is exact through degree 5. Planar and
axisymmetric acoustic fields use it only for the volume term p q/(rho c^2)
in frequency studies, including complex material. In axisymmetric space
multiply the measure at each integration point by 2 pi r at that point.
Planar structural fields use the rule for mass in frequency, eigenfrequency
or transient studies, with the same study applicability as four_point and
eleven_point. Piezoelectric fields and three-dimensional space refuse
seven_point.

`field:stiffnessQuadrature = edge_midpoints` integrates grad p . grad q / rho
on planar acoustic fields with six-node triangles. It is exact through degree 2 and gives the exact stiffness matrix for a
straight triangle with constant material. Axisymmetric acoustic stiffness
has no quadrature word. The reader states its own rule for that term.

From ModelIR 1.2.0, the same edge-midpoint rule also covers planar
plane-stress elastic fields on straight or curved six-node triangles.
It integrates the small-strain stiffness Bᵀ C B with isotropic elasticity
constant within each element. At each reference edge midpoint, multiply
one third of the reference triangle area by the Jacobian determinant and
evaluate the stiffness using the geometry at that point. This gives the
exact stiffness on a straight triangle. On a curved triangle it is an
approximation. The reader states its own rule for the thermal strain load
and refuses temperature-dependent or anisotropic elasticity with this
quadrature. Small-strain elastic fields use it only in plane stress. The
Green–Lagrange linear law uses it in plane stress or plane strain as
described below.

From ModelIR 1.2.0, `field:stiffnessQuadrature = fourteen_point` integrates
the small-strain stiffness Bᵀ C B of three-dimensional elastic fields on
20-node rectangular bricks with isotropic elasticity constant within each
element. On the reference cube [-1,1]³, use six points at ±sqrt(19/30)
along the coordinate axes with weight 320/361 each, and eight points at
(±sqrt(19/33), ±sqrt(19/33), ±sqrt(19/33)) with weight 121/361 each.
Multiply each weight by the Jacobian determinant. The rule integrates
polynomials through total degree 5 exactly. The brick stiffness contains
higher-degree terms, and this rule gives an approximation. The reader
refuses other hexahedra, element shapes, and materials with this rule.
The reader states its own rules for mass, thermal strain, and body loads.

On an acoustic field, boundaryMatrixQuadrature covers absorbing and impedance
terms containing p. surfaceQuadrature covers prescribed velocity or
acceleration and the incident part.

`field:bodyForceQuadrature = four_point` integrates body forces, including
forces linear in position such as centrifugal load. The rule is exact
through degree 2. On a straight element a uniform force gives a degree-2
integrand and a linear force gives a degree-3 integrand, which the rule
does not integrate exactly in general. The reader states its own rule
for the rotational acceleration part of `study:inertiaRelief`.

`field:boundaryMatrixQuadrature = edge_midpoints` integrates boundary terms
containing both the unknown and test function, such as an asymptotic open
boundary. Use six-node triangles and the reference edge midpoints with
the weights of `field:surfaceQuadrature`. The fractions in the table
multiply the reference triangle area and local surface Jacobian.

On a thermal field, `field:boundaryMatrixQuadrature` covers every
unknown-temperature-dependent part of convection and surface radiation,
including nonlinear terms. `field:surfaceQuadrature` covers prescribed
flux and ambient-only terms. For constant emissivity, the radiation terms
eps sigma T^4 and -eps sigma Ta^4 use the boundary-matrix and surface rules,
respectively. An inseparable law, such as natural_plate, power_law_film or
h(T)(T - Ta), uses the boundary-matrix rule for the entire flux. Evaluate
nonlinear laws at the temperature at the quadrature point.

`field:magneticQuadrature = vertices_and_face_centers` integrates
H(B) · curl w in a stationary three-dimensional magnetostatic vector
potential formulation on straight tetrahedra with second-order edge
functions. The rule is exact through degree 3 and fails at degree 4.
At each point evaluate B = curl A and read H at |B| using the material
curve's stated interpolation. H is evaluated locally at every point.
With only linear materials the word has no effect. Curved elements,
two-dimensional space, and time-harmonic studies are undefined and a
reader refuses them.

### Transient structures and free bodies

From ModelIR 1.1.0, `study:massMatrix = consistent` uses the consistent
mass matrix for a structural transient, frequency, or eigenfrequency study.
It uses the same shape functions for trial and test. Integration points
are a separate choice. Without `field:massQuadrature`, the reader selects
and states the integration rule.

For a transient structural field, `initial:accelerationLaw = equilibrium`
solves M a = F - K u - C v at the start. For nonlinear response use the
internal force in place of K u. `zero` sets a to zero. With an unbalanced
starting load this excites oscillations, which average-acceleration Newmark
does not damp. An absent choice causes reader refusal only if the scheme
uses initial acceleration and the start is unbalanced.

In a stationary elastic study, `study:freeMotionBalance = equal_nodal_force`
balances the resultant on free translations by applying the same force
vector to each solved node. This choice depends on the mesh. It cannot
balance a moment, and the reader refuses a residual moment about the node
centroid. The choice is incompatible with enabled inertia relief. If there
is a net load on a free direction and this choice is absent, a reader
refuses unless the record specifies another applicable balance method.
From ModelIR 1.2.0, the restraint `nodal_mean_zero` described below is such
a method and carries both the resultant force and the resultant moment.

`study:suppressRigidBodyMotion = true` removes free rigid motion.
`study:rigidModeRestraints` describes how. The token `nodal_mean_zero`
requires suppression and sets the plain nodal mean of u and of
(x - node centroid) cross u to zero in the free modes. The constraint is
mesh dependent. Changing only the rigid displacement leaves stress and
strain unchanged. Compare displacements after removing the best-fit rigid motion.

From ModelIR 1.2.0, in a stationary elastic study of one connected body
with all rigid motions free, every node has equal weight, including midside
nodes. Volume and mass weights are excluded. Parts that share their nodes
across faces, or across edges in a planar model, count as one connected
body. A three-dimensional body has
six rigid motions. A planar model has two in-plane translations and the
in-plane rotation. Let the columns of \(O\) be these rigid motions at the
nodes, orthonormal under the plain nodal sum. For the nodal load vector
\(F\) in the Lagrange basis, the solved load is \(F-O(O^TF)\). The nodal
reactions use the inertia-relief reaction formula above, with the applied resultant force
and the applied moment about the node centroid as the residuals.

The displacement and, for an unbalanced load, the stress depend on the
mesh. This is a convention of the discrete equations and requires the
same mesh and nodes for reproduction. The rule does not cover axisymmetric
models or several bodies. For balanced loads the reactions vanish and the
stress is independent of the restraint. Full inertia relief with its
acceleration list omitted may be combined with this restraint from
ModelIR 1.2.0. In that combination inertia relief balances the load and
the restraint only fixes the displacement.

In a stationary elastic study, `study:weakSpringStabilization = true`
enables a mesh-dependent numerical aid. A reader refuses if its law
is absent. `study:weakSpringLaw = equal_nodal_stiffness` attaches each
displacement component of each free node to ground with stiffness k.
Set k to `study:weakSpringRelativeStiffness` times the mean diagonal of
the assembled stiffness over the free unknowns, before adding springs.
The factor is positive and requires the law. These springs are numerical
aids and do not represent a physical support. Enabling springs is
incompatible with rigid motion suppression, inertia relief, or free
motion balance in the same study.

### Closed solid coil current

From ModelIR 1.1.0, `coil:currentDistribution = stationary_conduction`
defines J = -grad(phi) at uniform conductivity, with div J = 0 and n dot J
= 0 on the sides. The net current through each section along
`coil:windingDirection` is N I. This is a continuous problem. Interpolation
of phi is the reader's discretization choice. If the distribution is absent,
a reader refuses to choose one for a closed solid coil.

`coil:cutSurfaces` and `coil:cutCondition` require stationary conduction and
a closed loop. Loop closure is a reader check when geometry is the only
source of that information. With `constant_jump` the current distribution
is independent of cut placement. With `equipotential`, the relationship
must identify all cut surfaces. Current depends on their placement, and
the normal current agrees across a cut in its integral only. This gives
J a surface divergence there. A reader uses the stated
`coil:divergenceTreatment`. If it is absent, a reader refuses unless it
states its own treatment of that divergence. A reader refuses when the cut
condition is absent.

A closed solid coil may also use the
[projected winding angle](#closed-solid-coil-current-from-the-winding-angle).

### Closed solid coil current from the winding angle

From ModelIR 1.2.0, `coil:currentDistribution = projected_angle_gradient`
defines a mesh-dependent current density with one constant vector per
straight linear tetrahedron. `coil:windingAxisPoint` (m) and
`coil:windingAxisDirection` (dimensionless) give a finite point and a finite nonzero
direction in model coordinates. Missing coordinates are unknown. A positive
ampere-turn value flows right-handed about the stated direction.

At the mesh nodes, take the right-handed angle theta about the winding axis.
Continue theta without a 2 pi jump within each element and interpolate it
linearly there. Set J0 = grad(theta) / (2 pi). Find the elementwise constant
field P minimizing the sum of V |P - J0|^2, where V is the element volume,
subject to continuous normal components on interior coil faces and zero
normal component on the coil surface. P is divergence-free.

Set J = N I P / (integral of |P|^2 over the coil), where N is
`coil:turnCount` and I is the current per turn. The denominator equals the
flux of P through any cut across the winding, so no cross-section is chosen.
The result is independent of node and element ordering and differs from
stationary conduction. This token defines J. Loading the field equation is
a separate operation.

The coil must be one connected body closing exactly once around the axis,
and the axis must stay outside the body. A reader refuses missing axis
data, other element types or curved elements, terminals, separate pieces,
symmetry or periodic cuts, other winding numbers, and planar or
axisymmetric models. When stated, `coil:returnConvention` must be
`closed_loop`. The coil must omit `coil:cutSurfaces`, `coil:cutCondition`,
`coil:positiveTerminal`, `coil:negativeTerminal`, `coil:windingDirection`
and `coil:sheetCurrentQuadrature`.

### Coil current by material

From ModelIR 1.2.0, `coil:currentDistribution = stationary_conduction_by_material`
defines the coil current of a stationary study. The conductor consists of all
parts named by `source:supports` of the coil. Each part uses its scalar
`material:electricConductivity` sigma, with J = -sigma grad phi. The potential
phi and normal current are continuous between volume parts. Normal current
vanishes on the surface of the conductor away from terminals, also where it
touches a conducting part outside the coil.

A sheet with `geometry:sheetThickness` t carries K = -sigma t grad_S phi.
The surface divergence of K equals the net normal inflow from both sides.
The same potential is used on the sheet and in the adjoining volumes on both
sides. The current through a free edge of a sheet, one that meets no other
sheet and belongs to no terminal, is zero. Where several sheets meet in an
edge away from terminals, their outward edge currents sum to zero.
The weak form adds the surface integral of sigma t grad_S phi dot grad_S psi to
the volume integral of sigma grad phi dot grad psi.
This is a continuous problem. The interpolation of phi is the reader's
discretization choice, and the reader states it, because the discrete current
and resistance depend on it.

The potential is constant on each of the required `coil:positiveTerminal`
and `coil:negativeTerminal`. Each terminal is a set of faces or, for a sheet,
edges. For an edge terminal, `support:edgeEndpoints` should be authored
because centroid and length do not identify the edge. The current through an
edge terminal integrates K dot n_edge along the edge, with n_edge the outward
in-surface normal. With N I the product of
`coil:turnCount` and `coil:current`, the outward integral is -N I at the
positive terminal and +N I at the negative one: positive current enters the
conductor at the positive terminal. A sheet edge lying on a terminal face is
part of that terminal, and N I is the total over its faces and edges. When
several separate pieces join the two terminals, N I is their total and the
division follows from the conduction problem.

A reader refuses missing terminals, a coil part whose conductivity is missing
or not positive, a missing sheet thickness, a connected piece of the coil that
does not reach both terminals, and any study that is not stationary. It also
refuses parts that touch only along an edge or at a point, except sheets that
meet in an edge. USD
validation accepts missing facts and refuses `coil:returnConvention =
closed_loop`, authored `coil:cutSurfaces` and authored `coil:cutCondition` with
this distribution. Earlier versions refuse the new token.
`stationary_conduction` remains the uniform-conductivity rule.
`coil:divergenceTreatment = edge_incidence_projection` acts on the total load
of volumes and sheets. `volume_weighted_projection` is defined for volume
current only, so a reader refuses it for a coil with sheets.

### Magnetic sheets

From ModelIR 1.2.0, `geometry:sheetMagneticFields` on `GeometryBindingAPI`
names the magnetic fields in which the sheet participates with its thickness
t. `geometry:sheetConductionFields` continues to name the conduction fields.

For a three-dimensional magnetostatic vector-potential field, add the surface
integral of (t/mu_s)(n dot curl A)(n dot curl v) to the bilinear form, where A
is the magnetic vector potential, v is its test function and mu_s is the
sheet permeability. Integrate this contribution exactly on straight
triangles. It accounts for the magnetic energy of flux through the sheet
thickness. The thickness is added to the model: the volume elements on both
sides keep their full extent, nothing is subtracted for the space of the
sheet, and the term does not vanish for a sheet with the permeability of its
surroundings. The rule leaves out the energy of the tangential field in the
sheet. This is a choice of the approximation, and a reader does not add it.
The sheet current K loads the field by the surface integral of K dot v.
Magnetic energy, and an inductance derived from it, include the sheet energy:
half the surface integral of (t/mu_s)(n dot curl A)^2.

The rule is defined for a sheet with linear isotropic permeability and volume
elements on both sides. A reader refuses a missing, anisotropic or
field-dependent sheet permeability, sheets on an outer or symmetry face,
curved sheets, time-harmonic, transient and nonlinear problems, and other
formulations. The
kind of problem follows from the study, so USD validation does not refuse it
from the formulation. A reader also refuses a sheet carrying coil current if
the source field is absent from its `geometry:sheetMagneticFields`.

USD validation requires each target to exist and have `FieldAPI`. When stated,
the formulation must be a magnetic vector-potential formulation, the space
must be `three_dimensional`, and the sheet thickness must be positive and
finite. Missing formulation, space and thickness remain unknown.

With `coil:currentDistribution = stationary_conduction_by_material`,
`coil:sheetCurrentQuadrature = edge_midpoints` evaluates the sheet load K dot
v at the three edge midpoints of each straight triangle with weights area/3.
With second-order edge functions this is exact for linear phi and differs
from exact integration for quadratic phi. If the word is absent, the reader
states its quadrature rule.

### Second-order magnetic edge space

From ModelIR 1.2.0, `field:edgeSpace = second_order_serendipity` selects a
three-dimensional magnetic vector-potential space. Write
w_ab = L_a grad L_b - L_b grad L_a.

A tetrahedron has 20 functions. With barycentric coordinates L_1 through L_4,
take w_ab and grad(L_a L_b) for each edge a < b. For each face a < b < c,
take L_c w_ab and L_a w_bc. Removing the six edge gradients gives the
14 functions in [Discrete coil load projection](#discrete-coil-load-projection).
Both sets span the same 11-dimensional curl space.

A prism has 28 functions. Use the triangle barycentric coordinates L_1
through L_3 and the axial functions h_0 = 1 - z and h_1 = z. The functions
are given below for a < b and k = 0, 1.

| Count | Functions |
|---|---|
| 6 | h_k w_ab |
| 3 | L_a grad z (all three vertices) |
| 6 | grad(L_a L_b h_k) |
| 3 | grad(L_a h_0 h_1) (all three vertices) |
| 4 | h_k L_3 w_12 and h_k L_1 w_23 |
| 6 | h_0 h_1 w_ab and L_a L_b grad z |

Map the reference prism to physical space by x = Σₐ Σₖ Lₐ hₖ Xₐₖ,
where Xₐₖ is the physical vertex at triangle vertex a and axial end k.
Use the affine vertex map on a tetrahedron. Map the reference functions
by the covariant transformation J⁻ᵀ, where J is the derivative of the
corresponding map. Use that map’s Jacobian determinant for quadrature.

The prism space contains the gradients of the 15-node functions and has
14 independent curls. Both cell shapes have two unknowns per edge and
two per face, and share the same eight tangential functions on a triangle.
Tangential components are continuous between cells. The two functions of a
face depend on the vertex numbering, so adjacent cells use one global vertex
order. On each triangle take L_c w_ab and L_a w_bc with a < b < c in that
order, separately for the two triangles of a prism. On a quadrilateral, the
function h_0 h_1 w_ab belongs to the pair of opposite triangle edges,
and L_a L_b grad z belongs to the pair of opposite axial edges. Join
functions associated with the same pair across adjacent cells, including
where one cell’s axial direction is the other cell’s triangle direction.
Orient each function along the edge of its pair leaving the face vertex
with the lowest global number.

Outside conductors the gradient part of A is undetermined. The reader chooses
and states a gauge that leaves B unchanged. It may, for example, remove the
gradient function of each edge strictly inside a non-conducting region:
grad(L_a L_b) on tetrahedra, and grad(L_a L_b h_k) and grad(L_a h_0 h_1) on
prisms. This alone does not make A unique, because gradients of the vertex
functions remain in the span of w_ab. A Lagrange multiplier or a consistent
singular system is equally valid. The load must be discretely divergence-free. When A alone carries the
eddy current, the gradients on every conductor edge, including its surface
edges, are part of the solution and stay in the space, except on edges where
the tangential component of A is prescribed. Compare B and the conductor
current density between readers, not A.

`field:edgeSpace` does not select the functions of a separately solved coil
potential; the reader states them. The 10-node functions on tetrahedra and
the 15-node functions on prisms have gradients in this space. The 18-node
prism functions do not, and can give a different source load.

The space applies to straight-edged tetrahedra and prisms, including tapered
prisms. A reader refuses other shapes and curved cells. When the word is
absent, the reader states the space it uses.

### Magnetic edge volume quadrature

From ModelIR 1.2.0, `field:edgeVolumeQuadrature = eleven_and_twenty_four_point`
requires `field:edgeSpace = second_order_serendipity` and applies to linear
time-harmonic problems. Use the same rule for all field volume terms, including
curl-curl, eddy current, source load, coil-current normalisation, coupling
with the coil potential, and the coil-potential equation. The word does not
cover surface terms.

On tetrahedra use the eleven points and weights of `eleven_point` in
[Field integration rules](#field-integration-rules).

On prisms take the product of six triangle points and four axial points.
Use the three barycentric permutations of (1-2a,a,a), each with weight w_a,
and the three of (1-2b,b,b), each with weight w_b, where

- a, b = (8 - sqrt(10) +/- sqrt(38 - 44 sqrt(2/5))) / 18
- w_a, w_b = (620 +/- sqrt(213125 - 53320 sqrt(10))) / 3720

The two axial points (1 +/- sqrt(3/7 - (2/7) sqrt(6/5))) / 2 each have
weight (18 + sqrt(30)) / 72. The two points
(1 +/- sqrt(3/7 + (2/7) sqrt(6/5))) / 2 each have weight
(18 - sqrt(30)) / 72. Multiply the triangle and axial weights by 1/2
and by the Jacobian determinant at the point.

On a tapered prism the integrand is nonpolynomial, so changing the number
of points changes the result. When the word is absent, the reader states
the rule it uses.

### Discrete coil load projection

From ModelIR 1.2.0, `coil:divergenceTreatment` requires
`coil:currentDistribution`. It defines a numerical rule that depends on
the mesh and edge space. The continuous problem remains the stationary
conduction problem above.

Order the vertices by global number. With barycentric coordinates
L, the edge function for a < b is w_ab = L_a grad L_b − L_b grad L_a.
It has unit circulation along its oriented edge and zero circulation
along every other edge. The face functions of the 14-function second-order
space are L_c w_ab and L_a w_bc for each a < b < c. Their line integral
is zero on every edge. The gradient of L_i is the signed sum of incident
edge functions, with signs given by the incidence column for vertex i.

For `edge_incidence_projection`, let b be the load of J on the edge
functions and G the node-to-edge incidence matrix with entries −1, 0, 1.
Solve Gᵀ G φ = Gᵀ b, use b − G φ on the edge functions, and keep the face
loads. This projection uses Euclidean weights and the edge-function
scaling above. It covers the 6-function and 14-function spaces on straight
tetrahedra. A reader refuses curved elements and the complete 20-function
space, which also contains gradients of L_a L_b.

For `volume_weighted_projection`, replace J by J − grad q and form
the load from that current. Require the integral of
(J − grad q) · grad v to vanish for every v in the potential space.
Use all scalar functions whose gradients lie in the assembled edge
space over the entire field region, including outside the coil. Their
local spaces are linear functions on 6- and 14-function tetrahedra,
10-node functions on 20-function tetrahedra, and 15-node functions on
28-function prisms. Use the same quadrature for both integrals to cancel the discrete divergence.

On outer faces with n × A = 0, remove their nodes and edges and fix φ
or q to zero on the faces. If natural outer faces exist, a reader requires
`coil:divergencePotentialCondition = zero | free`. This fixes the
potential to zero or leaves it free there. The condition requires a
treatment. On each connected part with no fixed potential, the potential
is determined up to a constant and the load is unique.

Both treatments keep a discretely divergence-free load unchanged.
Both treatments act on the load alone and are independent of the
material law. They are defined for stationary studies. When conductors
carry eddy currents, the treatment inside them is not defined here, and
the reader states its choice.

Units are free text checked by the unit rules, and `output:quantity`, `table:independentQuantity`, and `physical:classification` (including its plural form) use open vocabularies.

The `custom_source` circuit kind preserves the authored source description. A reader must define how it handles the source before solving. The mesh element kind `triangle` preserves the existing mesh-cell selector spelling.

### Previous-step surface traction

From ModelIR 1.2.0, an absent `boundary:loadConfiguration` retains integration
over the undeformed face. For `mechanical_surface_load`, `previous_step` gives
\(F_a(t_n)=\int_{G_{n-1}}N_a\,t(X,t_n)\,dS\), where
\(G_{n-1}=\{X+u_{n-1}(X)\}\). The first step uses the initial displacement
\(u_0\). Traction is `boundary:traction` in fixed global axes per unit moved
area. Its spatial variation follows the material point \(X\) and its time
function is evaluated at \(t_n\).

The moved face is \(x=X+u\), with \(dS/dS_0=|\operatorname{cof}(F)N|\),
\(F=I+\nabla u\), and undeformed unit normal \(N\). A linearised rotation
therefore stretches the face. The definition uses the exact integral. The
reader states its quadrature rule and integrates the area factor as well.
One centroid point is generally insufficient.

Stiffness, damping and mass use the undeformed shape. The load is explicit
in displacement, so each step is linear with respect to this load and the
result depends on the step sequence. Contact and material iterations within
the step keep \(G_{n-1}\) fixed. Each applicable study must be transient,
state `study:geometricNonlinearity = false`, and supply prescribed
`study:timeSteps`. Adaptive stepping, pressure, edge loads and body forces
are excluded.

### Green–Lagrange linear elastic law

From ModelIR 1.2.0, an elastic field with
`field:finiteStrainLaw = green_lagrange_linear` uses \(F=I+\nabla_X u\),
\(E=(F^T F-I)/2\), and \(W(E)=E:C:E/2\) per undeformed volume.
\(S=C:E\) is the second Piola–Kirchhoff stress. \(C\) is the stated
small-strain stiffness, with anisotropic axes fixed in the undeformed material.

Equilibrium equates the integral of \(S : \delta E\) over the undeformed
volume to external virtual work. From ModelIR 1.2.0, a transient study
with geometric nonlinearity and Green–Lagrange linear laws on all selected
elastic fields can state `study:inertiaDensityMeasure`. Both measures
integrate over the undeformed volume. The token `reference` uses
\(\int\rho_0 a\cdot v\,dV_0\) and conserves mass.
`reference_over_volume_ratio` uses
\(\int(\rho_0/J)a\cdot v\,dV_0\), where \(J=\det(I+\nabla_Xu)\)
is evaluated at the same time level as the acceleration and updated within
the nonlinear iteration. This measure changes the total mass and is a
convention for reproducing a calculation, with no status as a physical law.
The choice is independent of the
time integration scheme and `field:massQuadrature`. It is incompatible
with `field:inertia = neglected`. Initial acceleration from equilibrium
uses the same measure. In plane stress, only `reference` is allowed.
Without the token, the reader states its choice within these restrictions.

With geometric nonlinearity, the body load of `frame:acceleration` g is
\(\int\rho_0 g\cdot v\,dV_0\): the density and the volume are those of the
undeformed body, so the load keeps the weight of the body. This holds for
every elastic law and for stationary studies. `study:inertiaDensityMeasure`
governs only the inertia term and leaves this load unchanged.

From ModelIR 1.2.0, a transient elastic study can state
`study:prescribedNodeInertia` as `consistent` or `omitted`. Let f be the free
displacement components and p the components with prescribed motion. In the
equations of the free components, `consistent` keeps the mass term M_fp a_p
of the prescribed accelerations and `omitted` drops it. Both keep M_ff a_f.
The choice applies at every solved time, including an initial acceleration
found from equilibrium. It is a convention of the discrete equations that
depends on the mesh and the mass integration, and `omitted` is not a
physical law. With a diagonal mass matrix or zero prescribed acceleration
both give the same solution. The word does not cover velocity terms, such as
mass-proportional damping, or the reactions at prescribed components, and
the reader states its choice for them. A reader refuses the word in other
study kinds and when every elastic field of the study has
`field:inertia = neglected`. Without the word, the reader states its choice.

Load definitions independently specify whether traction or
pressure follows deformation. When stated, `field:stiffnessQuadrature`
selects the points on the undeformed element for both S : δE and its
consistent tangent, including its geometric term. The `edge_midpoints`
rule applies to planar isotropic elastic fields in plane stress or plane
strain on straight or curved six-node triangles. Each reference edge
midpoint has weight 1/6 times the local Jacobian determinant of the
undeformed element and its undeformed thickness. The law refuses
`fourteen_point`.

The law applies in three dimensions, plane stress, plane strain and axisymmetry without
swirl. In axisymmetry \(F_\theta=1+u_r/r\) and
\(E_\theta=u_r/r+(u_r/r)^2/2\), with weight \(2\pi r\) for undeformed
radius \(r\). On the axis \(u_r=0\) and \(u_r/r\) tends to \(du_r/dr\).
In plane stress the in-plane deformation gradient determines the in-plane
Green–Lagrange strain. Set \(S_{33}=S_{13}=S_{23}=0\) and condense the
stated three-dimensional stiffness on \(E_{33}, E_{13}, E_{23}\).
The in-plane stress is \(S_{\parallel}=C_{\mathrm{ps}}:E_{\parallel}\),
where \(C_{\mathrm{ps}}\) is the condensed stiffness. For isotropy it
is the usual plane-stress stiffness and
\(E_{33}=-\nu(E_{11}+E_{22})/(1-\nu)\). Integrate over the undeformed
area times the authored undeformed thickness throughout equilibrium.
Prony materials are excluded in plane stress.

Thermal strain enters with a temperature coupling, an imported temperature load,
`study:mechanicalConstantTemperature = true` or `study:loadStepTemperatures`.
The law then uses e_th = alpha (T - T0) I, S = C : (E - e_th), and
W = (E - e_th) : C : (E - e_th) / 2 per undeformed volume. Use the
existing stress-free temperature T0 and evaluate T at the points used for
S : δE. The consistent geometric tangent includes the thermal contribution
to S, including in eigenfrequency analysis about the deformed state.
In plane strain E33 is zero and thermal strain contributes to S33. In
axisymmetry thermal strain contributes to the hoop stress.

Thermal strain requires three dimensions, plane strain or axisymmetry,
constant isotropic elastic coefficients and constant scalar thermal
expansion. It is incompatible with a nonzero thermal expansion tensor,
temperature tables of expansion or elastic coefficients, and
`elastic:stiffnessTemperatureValues`.

Shells, plates, initial strain, initial stress and combinations with hyperelasticity,
plasticity or creep are excluded. For a Prony material, the same hereditary
update uses \(S_0=C:E\) and the ordinary trace of \(E\) in the undeformed
frame to obtain the second Piola–Kirchhoff stress. With a Prony material,
temperature acts only through the shift factor. It requires a shift law
other than `none` in at least one region material and zero or absent
thermal expansion in all of them. Thermoelastic damping remains excluded.

A study using the field must state `study:geometricNonlinearity = true`.
For eigenfrequency analysis about a deformed state, this requirement
applies to its base study. The eigenfrequency study must state
`study:linearizationStrainMeasure = green_lagrange`, which uses the same
energy. `small_strain_deformed_geometry` is incompatible.

At its evaluation points a reader requires \(\det F>0\). In plane stress
this check requires both \(\det F_{\parallel}>0\) and \(1+2E_{33}>0\).
The law softens
in compression. Under uniaxial strain the force has zero slope at stretch
\(1/\sqrt{3}\), a property of the law.

## Strong and weak forms of the standard laws

Each volume residual holds inside its material region. The sum of the
listed weak integrals is zero for every admissible test function. On a
natural face the listed volume conormals and the face residual sum to
zero. Tests are used without complex conjugation. Given values constrain
the trial and test spaces. The following catalogue covers the listed
Cartesian laws with their stated assumptions and loads.

Three-dimensional Cartesian models only.

The strong form holds inside each region. At a material interface without a source on it and without given values the weak form gives continuity of flux . n of the volume terms together: normal flux (scalar), traction (elastic), tangential field strength (magnetic).

The integral of a constraint states its meaning in the continuous problem. In a discrete problem, replace the unknowns of the support by one common value and set the sum of all weak integrals of the form, tested with a function that is one on the support and zero on every other constrained support, equal to the stated value. Numerical integration of the gradient over the support does not implement the constraint: the field is singular at electrode edges and the total is then inaccurate.

Here n is the outward unit normal and x is the position in metres.
For a vector u, grad(u)[i,j] is the derivative of u[i] in direction j.
Divergence contracts the last index. The product * requires a scalar operand.

A quadrature word applies to the stated part of the weak integrand, within the scope of that word.
A term without a word has no authored rule, and the reader states its own.

Constants used by the coefficient relations. A reader using other values states them.

- `eps0 = 8.8541878128e-12` F/m
- `mu0 = 4*pi*1e-7` H/m

### heat

Formulations `thermal`, `heat_transfer`. Studies `stationary`, `transient`.
Unknown `T` and test `v` have rank 0.

| Coefficient | Rank | Unit | Meaning | Attributes | Relation |
|---|---|---|---|---|---|
| `c` | 0 | J/(m^3 K) | Heat capacity per unit volume. | `material:density`, `material:heatCapacity` | `density*heatCapacity` |
| `k` | 2 | W/(m K) | thermal conductivity | `material:thermalConductivity`, `material:thermalConductivityTensor` | `k_tensor if supplied else k_scalar*identity(3)` |
| `Q` | 0 | W/m^3 | heat per volume | `distributedSource:volumetricHeating` | — |
| `q` | 0 | W/m^2 | Outward heat flux. Positive values remove heat. | `boundary:heatFlux` | — |
| `h` | 0 | W/(m^2 K) | film coefficient | `boundary:heatTransferCoefficient` | — |
| `Ta` | 0 | K | ambient temperature | `boundary:ambientTemperature` | — |
| `sigma` | 2 | S/m | electric conductivity | `material:electricConductivity`, `material:electricConductivityTensor`, `material:resistivity` | `sigma_tensor if supplied else (sigma_scalar if supplied else 1/resistivity)*identity(3)` |
| `V` | 0 | V | electric potential of a steady current. No ModelIR attribute directly supplies this coefficient. | — | — |
| `Vr` | 0 | V | real part of the peak phasor of the potential. No ModelIR attribute directly supplies this coefficient. | — | — |
| `Vi` | 0 | V | imaginary part. No ModelIR attribute directly supplies this coefficient. | — | — |


| Term | Domain | Strong | Weak | Flux | Conormal | Closes | Selection |
|---|---|---|---|---|---|---|---|
| `heat_capacity` | volume | `c*dt(T)` | `c*dt(T)*v` | — | — | — | `study:kind = transient` |
| `conduction` | volume | `-div(matmul(k,grad(T)))` | `dot(matmul(k,grad(T)),grad(v))` | `matmul(k,grad(T))*v` | `dot(matmul(k,grad(T)),n)` | — | — |
| `volume_heat` | volume | `-Q` | `-Q*v` | — | — | — | `source:kind = heat_source` |
| `joule_heat_steady` | volume | `-dot(matmul(sigma,grad(V)),grad(V))` | `-dot(matmul(sigma,grad(V)),grad(V))*v` | — | — | — | `coupling:quantity = joule_heating`, `coupling:temporalMode = stationary`, `coupling:temporalMode = instantaneous` |
| `joule_heat_peak_phasor` | volume | `-(dot(matmul(sigma,grad(Vr)),grad(Vr)) + dot(matmul(sigma,grad(Vi)),grad(Vi)))/2` | `-(dot(matmul(sigma,grad(Vr)),grad(Vr)) + dot(matmul(sigma,grad(Vi)),grad(Vi)))/2*v` | — | — | — | `coupling:quantity = joule_heating`, `coupling:temporalMode = period_average` |
| `convection` | surface | `h*(T-Ta)` | `h*(T-Ta)*v` | — | — | `conduction` | `boundary:kind = convection` |
| `heat_flux` | surface | `q` | `q*v` | — | — | `conduction` | `boundary:kind = prescribed_flux` |

| Term | Quadrature word | Integrand |
|---|---|---|
| `conduction` | `field:stiffnessQuadrature` | `dot(matmul(k,grad(T)),grad(v))` |
| `joule_heat_steady` | `coupling:heatQuadrature` | `-dot(matmul(sigma,grad(V)),grad(V))*v` |
| `joule_heat_peak_phasor` | `coupling:heatQuadrature` | `-(dot(matmul(sigma,grad(Vr)),grad(Vr)) + dot(matmul(sigma,grad(Vi)),grad(Vi)))/2*v` |
| `convection` | `field:boundaryMatrixQuadrature` | `h*T*v` |
| `convection` | `field:surfaceQuadrature` | `-h*Ta*v` |
| `heat_flux` | `field:surfaceQuadrature` | `q*v` |

- The two Joule terms exclude each other. The phasor term is the time average over one period and takes the electric field as -grad(V) only: no induced part.
- V, Vr and Vi are solution fields. Convert RMS phasors to peak before using the phasor term.
- Q denotes local volumetric heating; a uniform total heat input gives Q equal to power divided by support volume.
- The convection term covers a constant heat transfer coefficient. Laws selected by boundary:convectionModel, radiation and contact are outside this record.
- For the instantaneous mode, V is the potential at that time.

### electrostatic

Formulations `electrostatic`. Studies `stationary`.
Unknown `phi` and test `v` have rank 0.

| Coefficient | Rank | Unit | Meaning | Attributes | Relation |
|---|---|---|---|---|---|
| `eps` | 2 | F/m | permittivity | `material:relativePermittivity`, `material:relativePermittivityTensor` | `eps0*(relative_tensor if supplied else relative_scalar*identity(3))` |
| `rho` | 0 | C/m^3 | charge per volume | `distributedSource:volumeChargeDensity` | — |
| `s` | 0 | C/m^2 | charge per area on the face | `boundary:surfaceChargeDensity` | — |
| `e` | 0 | F/m | permittivity of the region adjoining the open boundary face | `material:relativePermittivity` | `eps0*relativePermittivity` |
| `o` | 1 | m | centre of the open boundary | `boundary:asymptoticOrigin` | — |


| Term | Domain | Strong | Weak | Flux | Conormal | Closes | Selection |
|---|---|---|---|---|---|---|---|
| `permittivity` | volume | `-div(matmul(eps,grad(phi)))` | `dot(matmul(eps,grad(phi)),grad(v))` | `matmul(eps,grad(phi))*v` | `dot(matmul(eps,grad(phi)),n)` | — | — |
| `volume_charge` | volume | `-rho` | `-rho*v` | — | — | — | — |
| `surface_charge` | surface | `-s` | `-s*v` | — | — | `permittivity` | — |
| `asymptotic_open_1` | surface | `e*dot(n,x-o)/dot(x-o,x-o)*phi` | `e*dot(n,x-o)/dot(x-o,x-o)*phi*v` | — | — | `permittivity` | `boundary:kind = asymptotic_open` |

| Term | Quadrature word | Integrand |
|---|---|---|
| `permittivity` | `field:stiffnessQuadrature` | `dot(matmul(eps,grad(phi)),grad(v))` |
| `surface_charge` | `field:surfaceQuadrature` | `-s*v` |
| `asymptotic_open_1` | `field:boundaryMatrixQuadrature` | `e*dot(n,x-o)/dot(x-o,x-o)*phi*v` |

| Constraint | Selection | Equal over the support | Integral over the support | Value | Meaning |
|---|---|---|---|---|---|
| `floating_conductor` | `boundary:kind = floating_conductor` | `phi` | `dot(matmul(eps,grad(phi)),n)` | `0` | Each record has one unknown potential, shared by disconnected closed surfaces. The total is the charge of the conductor. |

- asymptotic_open_1 is exact for a point charge at o; eps at the face is e times the identity.
- The surface charge term uses the outward electric displacement on the modeled side with zero exterior field.
- Volume charge and surface charge are selected by their density attributes.

### steady_current

Formulations `electric_currents`. Studies `stationary`, `transient`.
Unknown `V` and test `v` have rank 0.

| Coefficient | Rank | Unit | Meaning | Attributes | Relation |
|---|---|---|---|---|---|
| `sigma` | 2 | S/m | electric conductivity | `material:electricConductivity`, `material:electricConductivityTensor`, `material:resistivity` | `sigma_tensor if supplied else (sigma_scalar if supplied else 1/resistivity)*identity(3)` |
| `j` | 0 | A/m^2 | Given local current density into the body. No ModelIR attribute directly supplies this coefficient. | — | — |


| Term | Domain | Strong | Weak | Flux | Conormal | Closes | Selection |
|---|---|---|---|---|---|---|---|
| `conduction` | volume | `-div(matmul(sigma,grad(V)))` | `dot(matmul(sigma,grad(V)),grad(v))` | `matmul(sigma,grad(V))*v` | `dot(matmul(sigma,grad(V)),n)` | — | — |
| `current_in` | surface | `-j` | `-j*v` | — | — | `conduction` | — |

| Term | Quadrature word | Integrand |
|---|---|---|
| `conduction` | `field:stiffnessQuadrature` | `dot(matmul(sigma,grad(V)),grad(v))` |
| `current_in` | `field:surfaceQuadrature` | `-j*v` |

| Constraint | Selection | Equal over the support | Integral over the support | Value | Meaning |
|---|---|---|---|---|---|
| `current_electrode` | `boundary:kind = prescribed_current` | `V` | `dot(matmul(sigma,grad(V)),n)` | `boundary:current` | Each record has one unknown potential. The total is the current entering the field region. |

- Four-point stiffness quadrature applies only to stationary studies on ten-node tetrahedra, straight or curved, with temperature-independent conductivity.
- No net current may enter a body whose potential is nowhere given.
- The current_in term needs a known local density. prescribed_current gives only the total and is a constraint.
- In a transient study the same equation holds at each time with the values of that time. Charge accumulation is outside this record.

### electric_currents_frequency

Formulations `electric_currents`. Studies `frequency`.
Unknown `V` and test `v` have rank 0.

| Coefficient | Rank | Unit | Meaning | Attributes | Relation |
|---|---|---|---|---|---|
| `y` | 2 | S/m | Complex conductivity sigma plus j omega eps0 eps_r (1 - j tan_delta) for exp(+jwt), and sigma minus j omega eps0 eps_r (1 + j tan_delta) for exp(-jwt), with tan_delta from dielectric:lossTangent. Use common material axes for the tensors. Both quantities and the time convention must be known. | `material:electricConductivity`, `material:electricConductivityTensor`, `material:resistivity`, `material:relativePermittivity`, `material:relativePermittivityTensor`, `dielectric:lossTangent`, `study:frequencies`, `study:phasorTimeConvention` | — |


| Term | Domain | Strong | Weak | Flux | Conormal | Closes | Selection |
|---|---|---|---|---|---|---|---|
| `conduction` | volume | `-div(matmul(y,grad(V)))` | `dot(matmul(y,grad(V)),grad(v))` | `matmul(y,grad(V))*v` | `dot(matmul(y,grad(V)),n)` | — | — |

- V is a complex phasor and induction is omitted by assuming curl E = 0.
- Zero conductivity is allowed at positive frequency with stated permittivity. Missing conductivity or permittivity is unknown. A reader refuses or states its chosen value, and refuses when both are missing.
- A material without DielectricAPI has no dielectric loss (tan_delta = 0). An applied DielectricAPI without a loss tangent leaves it unknown.
- Total electrode current, the asymptotic open face and four-point quadrature in a frequency study are outside this record.

### electromagnetic_waves_frequency

Formulations `electromagnetic_waves`. Studies `frequency`.
Unknown `E` and test `N` have rank 1.
Selection requires `space:kind = three_dimensional`.

| Coefficient | Rank | Unit | Meaning | Attributes | Relation |
|---|---|---|---|---|---|
| `inverse_permeability` | 0 | 1 | Reciprocal of scalar relative permeability. | `material:relativePermeability` | — |
| `wave_mass` | 0 | 1/m^2 | omega^2 eps0 mu0 eps_c, where eps_c is eps_r (1 - j tan_delta) minus j sigma/(omega eps0) for exp(+jwt), or eps_r (1 + j tan_delta) plus j sigma/(omega eps0) for exp(-jwt), with tan_delta from dielectric:lossTangent. | `material:electricConductivity`, `material:relativePermittivity`, `dielectric:lossTangent`, `study:frequencies`, `study:phasorTimeConvention` | — |
| `absorbing` | 0 | 1/m | j k/mu_r for exp(+jwt), conjugated for exp(-jwt). The adjoining medium supplies k = (omega/c0) sqrt(mu_r eps_c), on the branch with positive real part and nonpositive imaginary part for exp(+jwt). | `material:electricConductivity`, `material:relativePermittivity`, `material:relativePermeability`, `dielectric:lossTangent`, `study:frequencies`, `study:phasorTimeConvention` | — |
| `wall` | 0 | 1/m | j omega mu0/Zs for exp(+jwt), conjugated for exp(-jwt). The wall material supplies sigma (or inverse resistivity) and mu = mu0 mu_r for Zs = (1+j)/(sigma delta), delta = sqrt(2/(omega mu sigma)). | `boundary:wallMaterial`, `material:electricConductivity`, `material:resistivity`, `material:relativePermeability`, `study:frequencies`, `study:phasorTimeConvention` | — |


| Term | Domain | Strong | Weak | Flux | Conormal | Closes | Selection |
|---|---|---|---|---|---|---|---|
| `curl_curl` | volume | `curl(inverse_permeability*curl(E))` | `inverse_permeability*dot(curl(E),curl(N))` | `cross(N,inverse_permeability*curl(E))` | `cross(inverse_permeability*curl(E),n)` | — | — |
| `mass` | volume | `-wave_mass*E` | `-wave_mass*dot(E,N)` | — | — | — | — |
| `plane_absorbing` | surface | `absorbing*(E-dot(E,n)*n)` | `absorbing*(dot(E,N)-dot(E,n)*dot(N,n))` | — | — | `curl_curl` | `boundary:kind = absorbing`, `boundary:absorbingLaw = plane` |
| `good_conductor_wall` | surface | `wall*(E-dot(E,n)*n)` | `wall*(dot(E,N)-dot(E,n)*dot(N,n))` | — | — | `curl_curl` | `boundary:kind = good_conductor_wall` |

- E is a complex phasor. The scalar conductivity, relative permittivity and relative permeability are each unknown when absent.
- A material without DielectricAPI has no dielectric loss (tan_delta = 0). An applied DielectricAPI without a loss tangent leaves it unknown.
- Magnetic loss is outside this record. A reader refuses magnetic:lossTangent on the medium or on the wall material.
- A perfect electric conductor gives the essential condition of zero tangential E. A perfect magnetic conductor is natural and contributes no term.
- The absorbing face requires order one and absorbs at normal incidence.
- The wall thickness and curvature radius must be much larger than the skin depth. The wall is unmeshed and the support is an exterior face of the field region.

### acoustic_frequency

Formulations `acoustic`. Studies `frequency`.
Unknown `p` and test `v` have rank 0.

| Coefficient | Rank | Unit | Meaning | Attributes | Relation |
|---|---|---|---|---|---|
| `rho` | 0 | kg/m^3 | density | `material:density` | — |
| `K` | 0 | Pa | bulk modulus | `material:density`, `material:soundSpeed` | `density*soundSpeed**2` |
| `w` | 0 | rad/s | angular frequency | `study:frequencies` | `2*pi*frequency` |
| `a` | 0 | m/s^2 | normal acceleration into the fluid | `boundary:normalParticleVelocity`, `study:phasorTimeConvention` | `-dt(normalParticleVelocity)` |


| Term | Domain | Strong | Weak | Flux | Conormal | Closes | Selection |
|---|---|---|---|---|---|---|---|
| `stiffness` | volume | `-div(grad(p)/rho)` | `dot(grad(p),grad(v))/rho` | `grad(p)/rho*v` | `dot(grad(p),n)/rho` | — | — |
| `mass` | volume | `-w**2/K*p` | `-w**2/K*p*v` | — | — | — | `study:kind = frequency` |
| `normal_acceleration` | surface | `-a` | `-a*v` | — | — | `stiffness` | `boundary:kind = normal_particle_velocity` |

| Term | Quadrature word | Integrand |
|---|---|---|
| `stiffness` | `field:stiffnessQuadrature` | `dot(grad(p),grad(v))/rho` |
| `mass` | `field:massQuadrature` | `-w**2/K*p*v` |
| `normal_acceleration` | `field:surfaceQuadrature` | `-a*v` |

- For boundary:excitationForm = incident_wave, use total pressure p and signed outward incident velocity vn from boundary:normalParticleVelocity. With adjoining material rho and c, k = w/c, the derivative dp/dn is -2*i*w*rho*vn - i*k*p under exp(+jwt) and +2*i*w*rho*vn + i*k*p under exp(-jwt).
- a is inward acceleration. For outward velocity phasor U, a = -i*w*U under exp(+jwt) and a = +i*w*U under exp(-jwt). Use the same peak or RMS convention for pressure and velocity.
- Sound speed is real. Losses and moving media are outside this record.
- boundary:normalParticleVelocityMagnitude states no direction along the normal, so it does not determine a. Use boundary:normalParticleVelocity.

### elastic_small

Formulations `elastic`. Studies `stationary`, `transient`, `frequency`, `eigenfrequency`.
Unknown `u` and test `v` have rank 1.

| Coefficient | Rank | Unit | Meaning | Attributes | Relation |
|---|---|---|---|---|---|
| `la` | 0 | Pa | first Lame constant | `elastic:youngModulus`, `elastic:poissonRatio` | `youngModulus*poissonRatio/((1+poissonRatio)*(1-2*poissonRatio))` |
| `mu` | 0 | Pa | shear modulus | `elastic:youngModulus`, `elastic:poissonRatio` | `youngModulus/(2*(1+poissonRatio))` |
| `rho` | 0 | kg/m^3 | density | `material:density` | — |
| `f` | 1 | N/m^3 | force per volume | `distributedSource:bodyForceDensity` | — |
| `t` | 1 | N/m^2 | force per area | `boundary:traction`, `boundary:pressure` | `traction - pressure*n` |


| Term | Domain | Strong | Weak | Flux | Conormal | Closes | Selection |
|---|---|---|---|---|---|---|---|
| `mass` | volume | `rho*dt(dt(u))` | `rho*dot(dt(dt(u)),v)` | — | — | — | `study:kind = transient`, `study:kind = frequency`, `study:kind = eigenfrequency` |
| `stiffness` | volume | `-div(la*div(u)*identity(3) + 2*mu*sym(grad(u)))` | `inner(la*div(u)*identity(3) + 2*mu*sym(grad(u)),sym(grad(v)))` | `matmul(la*div(u)*identity(3) + 2*mu*sym(grad(u)),v)` | `matmul(la*div(u)*identity(3) + 2*mu*sym(grad(u)),n)` | — | — |
| `body_force` | volume | `-f` | `-dot(f,v)` | — | — | — | `source:kind = body_force` |
| `traction` | surface | `-t` | `-dot(t,v)` | — | — | `stiffness` | `boundary:kind = mechanical_surface_load` |

| Term | Quadrature word | Integrand |
|---|---|---|
| `mass` | `field:massQuadrature` | `rho*dot(dt(dt(u)),v)` |
| `stiffness` | `field:stiffnessQuadrature` | `inner(la*div(u)*identity(3) + 2*mu*sym(grad(u)),sym(grad(v)))` |
| `body_force` | `field:bodyForceQuadrature` | `-dot(f,v)` |
| `traction` | `field:surfaceQuadrature` | `-dot(t,v)` |

- Isotropic.
- Anisotropic stiffness is outside this isotropic law.
- This law applies to a linear elastic material when the record states no field:finiteStrainLaw and no other strain or material law. Initial strain, thermal strain and damping are outside this record.
- The traction term integrates over the undeformed face. It excludes boundary:loadConfiguration = previous_step.

### elastic_green_lagrange_linear

Formulations `elastic`. Studies `stationary`, `transient`.
Unknown `u` and test `v` have rank 1.
Selection requires `field:finiteStrainLaw = green_lagrange_linear`.

| Coefficient | Rank | Unit | Meaning | Attributes | Relation |
|---|---|---|---|---|---|
| `la` | 0 | Pa | first Lame constant | `elastic:youngModulus`, `elastic:poissonRatio` | `youngModulus*poissonRatio/((1+poissonRatio)*(1-2*poissonRatio))` |
| `mu` | 0 | Pa | shear modulus | `elastic:youngModulus`, `elastic:poissonRatio` | `youngModulus/(2*(1+poissonRatio))` |
| `f` | 1 | N/m^3 | force per undeformed volume | `distributedSource:bodyForceDensity` | — |
| `t` | 1 | N/m^2 | force per undeformed area | `boundary:traction`, `boundary:pressure` | `traction - pressure*n` |
| `rho` | 0 | kg/m^3 | Density per undeformed volume. | `material:density` | — |

- `F = identity(3) + grad(u)`
- `E = (matmul(transpose(F),F) - identity(3))/2`
- `S = la*trace(E)*identity(3) + 2*mu*E`
- `P = matmul(F,S)`

| Term | Domain | Strong | Weak | Flux | Conormal | Closes | Selection |
|---|---|---|---|---|---|---|---|
| `mass` | volume | `rho*dt(dt(u))` | `rho*dot(dt(dt(u)),v)` | — | — | — | `study:kind = transient` |
| `stiffness` | volume | `-div(P)` | `inner(P,grad(v))` | `matmul(transpose(P),v)` | `matmul(P,n)` | — | — |
| `body_force` | volume | `-f` | `-dot(f,v)` | — | — | — | `source:kind = body_force` |
| `traction` | surface | `-t` | `-dot(t,v)` | — | — | `stiffness` | `boundary:kind = mechanical_surface_load` |

| Term | Quadrature word | Integrand |
|---|---|---|
| `mass` | `field:massQuadrature` | `rho*dot(dt(dt(u)),v)` |
| `stiffness` | `field:stiffnessQuadrature` | `inner(P,grad(v))` |
| `body_force` | `field:bodyForceQuadrature` | `-dot(f,v)` |
| `traction` | `field:surfaceQuadrature` | `-dot(t,v)` |

- All integrals, x and n belong to the undeformed body. Isotropic. This residual uses the instantaneous stress and the reference inertia density. With a supported temperature load, replace E by E - alpha*(T - T0)*I in S only. The tangent uses this same stress in the geometric term. The residual is nonlinear in u.
- Anisotropic stiffness is outside this isotropic law.
- Eigenfrequencies about a deformed state use the tangent of this residual.
- The traction term integrates over the undeformed face. It excludes boundary:loadConfiguration = previous_step.

### magnetostatic_A

Formulations `magnetostatic`, `magnetostatic_A`. Studies `stationary`.
Unknown `A` and test `v` have rank 1.

| Coefficient | Rank | Unit | Meaning | Attributes | Relation |
|---|---|---|---|---|---|
| `nu` | 2 | m/H | reluctivity | `material:relativePermeability`, `material:relativePermeabilityTensor`, `magnet:recoilRelativePermeability` | `inv(mu0*relative), relative = recoilRelativePermeability*identity(3) in a magnet, else relative_tensor if supplied else relative_scalar*identity(3)` |
| `Br` | 1 | T | remanence | `magnet:remanentFluxDensityNorm`, `magnet:directionLaw`, `magnet:directionCoefficients` | `remanentFluxDensityNorm*resolved_unit_direction` |
| `J` | 1 | A/m^2 | current density | `distributedSource:currentDensity` | — |
| `K` | 1 | A/m | surface current density. No ModelIR attribute directly supplies this coefficient. | — | — |


| Term | Domain | Strong | Weak | Flux | Conormal | Closes | Selection |
|---|---|---|---|---|---|---|---|
| `curl_curl` | volume | `curl(matmul(nu,curl(A)))` | `dot(matmul(nu,curl(A)),curl(v))` | `cross(v,matmul(nu,curl(A)))` | `cross(matmul(nu,curl(A)),n)` | — | — |
| `remanence` | volume | `-curl(matmul(nu,Br))` | `-dot(matmul(nu,Br),curl(v))` | `-cross(v,matmul(nu,Br))` | `-cross(matmul(nu,Br),n)` | — | — |
| `source_current` | volume | `-J` | `-dot(J,v)` | — | — | — | `source:kind = current_density` |
| `surface_current` | surface | `-K` | `-dot(K,v)` | — | — | `curl_curl`, `remanence` | — |

| Term | Quadrature word | Integrand |
|---|---|---|
| `curl_curl` | `field:magneticQuadrature` | `dot(matmul(nu,curl(A)),curl(v))` |
| `remanence` | `field:magneticQuadrature` | `-dot(matmul(nu,Br),curl(v))` |
| `surface_current` | `field:surfaceQuadrature` | `-dot(K,v)` |

- Solvable only if div J = 0 in every region, J . n is continuous across interfaces, and on natural faces J . n equals the surface divergence of K.
- A is fixed only up to a gradient. The gauge is not part of this record; the reader states it. Flux density and field strength do not depend on it.
- K flows on the outer face, n points outward and the field strength outside is zero: n x (0 - H) = K, so H x n = K.
- The order-2 asymptotic open boundary has a surface curl operator and uses its separate specification.
- nu may depend on the magnitude of curl(A) through a material curve. The terms then are the residual of a nonlinear equation. Hysteresis and demagnetization models are outside this record.
- field:magneticQuadrature integrates H(B) . curl(v), the sum of the curl_curl and remanence terms, and has no effect when every material is linear.


## Typed USD schema

Generated from `schema.usda`. Required fields are conditional on the solve profile.
A dash in the unit column indicates a nonphysical property or a unit
determined by the accompanying quantity or unit field. Typed APIs are
available to USD consumers. The solve reader uses the record profile
above and reads the typed OpenBoundaryAPI block.

### PhysicalQuantityAPI

| Field | USD type | Unit | Presence | Solve reader | Allowed tokens | Meaning |
|---|---|---|---|---|---|---|
| `physical:quantity` | string | — | Optional | — | — | Identifier of the represented physical observable |
| `physical:unit` | token | — | Optional | — | — | Unit of the associated scalar observation |
| `physical:scalar` | double | — | Optional | — | — | Scalar |
| `physical:time` | double | s | Optional | — | — | Observation time |
| `physical:classification` | token | — | Optional | — | — | Classification |
| `physical:classifications` | token[] | — | Optional | — | — | Classifications |
| `physical:enabled` | bool | — | Optional | — | — | Enabled |

### GeometryBindingAPI

| Field | USD type | Unit | Presence | Solve reader | Allowed tokens | Meaning |
|---|---|---|---|---|---|---|
| `geometry:sheetThickness` | double | m | Optional | — | — | Sheet thickness |
| `geometry:sheetConductionFields` | relationship | — | Optional | — | — | USD target paths for sheet Conduction Fields |
| `geometry:sheetMagneticFields` | relationship | — | Optional | — | — | Magnetic fields in which the sheet participates with its thickness. |
| `geometry:body` | relationship | — | Optional | — | — | Geometry body associated with the selected mesh entities |
| `geometry:mesh` | relationship | — | Optional | — | — | Mesh containing the selected entities |
| `geometry:meshAsset` | asset | — | Optional | — | — | Artifact containing the referenced mesh cells. |
| `geometry:meshSha256` | string | — | Optional | — | — | Lower-case SHA-256 digest of the mesh artifact file bytes. |
| `geometry:meshFormat` | token | — | Optional | — | `netgen_vol`, `msh`, `hdf5` | File format of geometry:meshAsset. It fixes the element order that geometry:elementIndices counts. |
| `geometry:meshElementDataset` | string | — | Optional | — | — | Required with hdf5 and forbidden otherwise: absolute dataset path whose rows are the elements counted by geometry:elementIndices. Each row holds the zero-based node rows of one element in the msh node order. |
| `geometry:meshNodeDataset` | string | — | Optional | — | — | Required with hdf5 and forbidden otherwise: absolute dataset path of the node coordinates in m, model axes, one row per node. |
| `geometry:elementKind` | token | — | Optional | — | `face`, `edge`, `vertex`, `tet4`, `tet10`, `tri3`, `tri6`, `prism6`, `prism15`, `pyr5`, `hex8`, `hex20`, `quad4`, `quad8`, `triangle` | Element kind |
| `geometry:elementIndices` | int[] | — | Optional | — | — | Zero-based positions in the mesh artifact element list of the specified kind for mesh_cells |
| `geometry:sourceBodyKey` | string | — | Optional | — | — | Source identifier preserving the body association through conversion |

### GeometryAssetAPI

| Field | USD type | Unit | Presence | Solve reader | Allowed tokens | Meaning |
|---|---|---|---|---|---|---|
| `geometry:sourceAsset` | asset | — | Optional | — | — | External geometry asset locator |
| `geometry:sourceFormat` | token | — | Optional | — | `parasolid_text`, `step` | Interchange format of the source asset: text transmit (.x_t) or STEP |
| `geometry:sourceSha256` | string | — | Optional | — | — | Hexadecimal SHA-256 digest of the original geometry bytes |
| `geometry:sourceMetersPerUnit` | double | m | Optional | — | — | Metres per coordinate unit in the source asset |
| `geometry:importedBodies` | relationship | — | Optional | — | — | USD target paths for imported Bodies |

### RegionAPI

| Field | USD type | Unit | Presence | Solve reader | Allowed tokens | Meaning |
|---|---|---|---|---|---|---|
| `porous:linearResistance` | double | Pa*s/m^2 | Optional | — | — | Linear resistance |
| `porous:quadraticResistance` | double | Pa*s^2/m^3 | Optional | — | — | Quadratic resistance |
| `porous:porosity` | double | 1 | Optional | — | — | Porosity |
| `porous:solidMaterial` | relationship | — | Optional | — | — | USD target paths for solid Material |
| `magnetic:solveInducedCurrent` | bool | — | Optional | — | — | Solve induced current |
| `region:laminationFactor` | double | — | Optional | — | — | Lamination factor |
| `region:laminationNormal` | double3 | — | Optional | — | — | Lamination normal |
| `initialStrain:measure` | token | — | Optional | — | `nominal` | Measure |
| `initialStrain:loadStepScaling` | token | — | Optional | — | `proportional` | Load step scaling |
| `initialStrain:value` | double | — | Optional | — | — | Isotropic stress-free small strain in the region. |
| `initialStrain:tensor` | matrix3d | — | Optional | — | — | Symmetric stress-free small strain in region axes with tensor shear components. |
| `region:thickness` | double | m | Optional | — | — | Thickness |
| `region:sheetModel` | token | — | Optional | — | `shell`, `membrane` | Sheet model |
| `region:sheetReferenceSurface` | token | — | Optional | — | `mid_surface` | Sheet reference surface |
| `region:transverseShear` | token | — | Optional | — | `included`, `neglected` | Transverse shear |
| `region:extentMode` | token | — | Optional | — | `explicit`, `automatic` | Absent leaves the extent unspecified. Explicit forbids scale inputs. Automatic requires a generated shape and a complete rule or computed geometry. |
| `region:generatedReferenceParts` | relationship | — | Required with a scale rule | — | — | Exact as-modelled reference parts after any cuts, measured in the region frame or model axes. |
| `region:generatedScaleRule` | token | — | Required for rule-based extent | — | `centred_cube`, `centred_sphere`, `directional_box` | A centred cube scales the longest reference side. A directional box extends one cube face. A centred sphere scales the farthest exact part distance from the centre. |
| `region:generatedScale` | double | 1 | Required with a scale rule | — | — | Positive multiplier for a reference length or radius. |
| `region:generatedAxis` | double3 | 1 | Required for directional box | — | — | Unit outward direction of the extended face, parallel to one active frame axis. |
| `region:generatedBackScale` | double | 1 | Required for directional box | — | — | Positive outward displacement of the face on the positive axis side, in reference lengths. |
| `region:generatedCenterRule` | token | — | Required with a scale rule | — | `bounds_midpoint`, `explicit` | Required with a scale rule. Explicit uses region:generatedCenter. |
| `region:generatedReferenceLength` | double | m | Optional for cube and directional box rules | — | — | Longest side of the exact reference bounds, measured on the revolved body for axisymmetry. |
| `region:generatedReferenceRadius` | double | m | Optional for sphere rule | — | — | Farthest distance from the generated centre to the exact reference parts. |
| `region:contactBoundaries` | relationship | — | Optional | — | — | USD target paths for contact Boundaries |
| `region:periodicBoundaries` | relationship | — | Optional | — | — | USD target paths for periodic Boundaries |
| `region:outerBoundaries` | relationship | — | Optional | — | — | USD target paths for outer Boundaries |
| `region:generatedCutBoundaries` | relationship | — | Optional for automatic extent | — | — | Distinct boundary condition prims defining planar cuts applied after generation. Keep the side containing the reference parts. |
| `region:generatedShape` | token | — | Required for automatic extent | — | `box`, `sphere`, `mesh_cells`, `cylinder` | Generated region shape (box, sphere, cylinder, or a selection of mesh cells) |
| `region:generatedCylinderStart` | double3 | m | Optional | — | — | Centre of the first uncut cylinder end in the region frame. |
| `region:generatedCylinderEnd` | double3 | m | Optional | — | — | Centre of the second uncut cylinder end in the region frame. |
| `region:generatedCenter` | double3 | m | Required with computed sphere | — | — | Uncut shape centre in region:coordinateSystem if authored, otherwise in model axes. |
| `region:generatedRadius` | double | m | Required with computed sphere | — | — | Radius of the sphere, circle or cylinder before cutting. |
| `region:generatedBoundsMin` | double3 | m | Required with computed box | — | — | Uncut box minimum in region:coordinateSystem if authored, otherwise in model axes. |
| `region:generatedBoundsMax` | double3 | m | Required with computed box | — | — | Uncut box maximum in region:coordinateSystem if authored, otherwise in model axes. |
| `region:supports` | relationship | — | Optional | — | — | Geometric selections defining the physical region |
| `region:material` | relationship | — | Optional | — | — | Constitutive data assigned to the region |
| `region:stageActive` | bool[] | — | Optional | — | — | Stage active |
| `region:coordinateSystem` | relationship | — | Optional | — | — | Frame for anisotropic material data, and for generated geometry and reference bounds when uniform |
| `region:pressureFlowInterpolation` | token | — | Optional | — | `linear`, `spline` | Pressure flow interpolation |

### MagneticMaterialAPI

| Field | USD type | Unit | Presence | Solve reader | Allowed tokens | Meaning |
|---|---|---|---|---|---|---|
| `magnetic:permeabilityState` | token | — | Optional | — | `unknown`, `unset` | Permeability state |
| `magnetic:incrementalBHCurve` | relationship | — | Optional | — | — | USD target paths for incremental BHCurve |
| `magnetic:incrementalLookup` | token | — | Optional | — | `H`, `B` | Incremental lookup |
| `magnetic:incrementalDirection` | token | — | Optional | — | `parallel_only`, `isotropic` | Incremental direction |
| `magnetic:bhCurve` | relationship | — | Optional | — | — | Constitutive table relating field strength H to flux density B |
| `magnetic:lossTangent` | double | 1 | Optional | — | — | Loss tangent |

### BHCurveAPI

| Field | USD type | Unit | Presence | Solve reader | Allowed tokens | Meaning |
|---|---|---|---|---|---|---|
| `bh:fieldStrengths` | double[] | A/m | Optional | — | — | H sample coordinates paired by index with flux densities |
| `bh:fluxDensities` | double[] | T | Optional | — | — | B samples paired by index with field strengths |
| `bh:startSlopeRule` | token | — | Optional | — | `extrapolated`, `odd_reflection` | Lower-end segment slopes for Akima interpolation. |
| `bh:interpolationVariable` | token | — | Optional | — | `flux_density`, `field_strength` | Interpolation variable |
| `bh:interpolation` | token | — | Optional | — | `akima`, `cubic_bspline_control_points`, `cubic_spline`, `linear` | Evaluation policy between tabulated samples |
| `bh:extrapolation` | token | — | Optional | — | `vacuum_permeability`, `linear_last_two_rows`, `reject` | Upper-end B-H evaluation policy; missing means unknown |

### PermanentMagnetAPI

| Field | USD type | Unit | Presence | Solve reader | Allowed tokens | Meaning |
|---|---|---|---|---|---|---|
| `magnet:poleCount` | int | — | Optional | — | — | Pole count |
| `magnet:poleReferenceDirection` | double3 | — | Optional | — | — | Pole reference direction |
| `magnet:firstPoleStartAngle` | double | rad | Optional | — | — | First pole start angle |
| `magnet:firstPoleSign` | int | — | Optional | — | — | First pole sign |
| `magnet:poleArcRadius` | double | m | Optional | — | — | Pole arc radius |
| `magnet:directionLaw` | token | — | Optional | — | `uniform`, `cylindrical_components`, `polar_arc` | Direction law |
| `magnet:directionAxisOrigin` | double3 | m | Required for cylindrical_components only | — | — | Direction axis origin |
| `magnet:directionAxis` | double3 | 1 | Required for cylindrical_components only | — | — | Direction axis |
| `magnet:directionCoefficients` | double3 | 1 | Required for cylindrical_components only | — | — | Direction coefficients |
| `magnet:demagnetizationModel` | token | — | Optional | — | `recoil_from_lowest_point` | Demagnetization model |
| `magnet:demagnetizationCurve` | relationship | — | Optional | — | — | USD target paths for demagnetization Curve |
| `magnet:demagnetizationState` | token | — | Optional | — | `element`, `integration_point` | Demagnetization state |
| `magnet:demagnetizationField` | token | — | Optional | — | `along_magnetization`, `magnitude` | Demagnetization field |
| `magnet:remanentFluxDensityNorm` | double | T | Optional | — | — | Magnitude of remanent flux density |
| `magnet:recoilRelativePermeability` | double | 1 | Optional | — | — | Relative permeability of the magnet on its recoil line |

### DielectricAPI

| Field | USD type | Unit | Presence | Solve reader | Allowed tokens | Meaning |
|---|---|---|---|---|---|---|
| `dielectric:lossTangent` | double | 1 | Optional | — | — | From 1.1.0, a nonnegative constant tan delta in frequency and eigenfrequency studies. Scale all permittivity components (at constant strain for piezoelectricity) by 1 - i tan delta for exp(+i omega t) and conjugate for exp(-i omega t). Transient use is unspecified. |

### CoreLossTableAPI

| Field | USD type | Unit | Presence | Solve reader | Allowed tokens | Meaning |
|---|---|---|---|---|---|---|
| `coreLoss:frequencies` | double[] | Hz | Required with CoreLossTableAPI | — | — | Frequencies |
| `coreLoss:rowCounts` | int[] | — | Required with CoreLossTableAPI | — | — | Row counts |
| `coreLoss:fluxDensities` | double[] | T | Required with CoreLossTableAPI | — | — | Flux densities |
| `coreLoss:lossDensities` | double[] | W/m^3 | Required with CoreLossTableAPI | — | — | Loss densities |
| `coreLoss:interpolation` | token | — | Required with CoreLossTableAPI | — | `log_log` | Interpolation |
| `coreLoss:extrapolation` | token | — | Required with CoreLossTableAPI | — | `log_log_end_slope` | Extrapolation |
| `coreLoss:content` | token | — | Required with CoreLossTableAPI | — | `total_core_loss` | Content |

### HyperelasticMaterialAPI

| Field | USD type | Unit | Presence | Solve reader | Allowed tokens | Meaning |
|---|---|---|---|---|---|---|
| `hyperelastic:law` | token | — | Optional | — | `neo_hookean_isochoric` | Law |
| `hyperelastic:volumetricLaw` | token | — | Optional | — | `quadratic_volume_ratio` | Volumetric law |
| `hyperelastic:initialShearModulus` | double | Pa | Optional | — | — | Initial shear modulus |
| `hyperelastic:initialBulkModulus` | double | Pa | Optional | — | — | Initial bulk modulus |

### ElasticMaterialAPI

| Field | USD type | Unit | Presence | Solve reader | Allowed tokens | Meaning |
|---|---|---|---|---|---|---|
| `elastic:stiffnessTemperatures` | double[] | K | Optional | — | — | Stiffness temperatures |
| `elastic:stiffnessTemperatureValues` | double[] | Pa | Optional | — | — | Consecutive 6x6 stiffness matrices, 36 row-major values per temperature; stress = C * strain with engineering shear strain (twice the tensor component). Component order xx, yy, zz, yz, zx, xy. |
| `elastic:stiffnessTemperatureInterpolation` | token | — | Optional | — | `linear` | Stiffness temperature interpolation |
| `elastic:stiffnessTensor` | double[] | Pa | Optional | — | — | 36 row-major values of the 6x6 stiffness; stress = C * strain with engineering shear strain (twice the tensor component). Component order xx, yy, zz, yz, zx, xy. |
| `elastic:youngModulus` | double | Pa | Optional | — | — | Young modulus |
| `elastic:poissonRatio` | double | 1 | Optional | — | — | Poisson ratio |
| `elastic:massProportionalDamping` | double | 1/s | Optional | — | — | Mass proportional damping |
| `elastic:stiffnessProportionalDamping` | double | s | Optional | — | — | Stiffness proportional damping |
| `elastic:lossFactor` | double | 1 | Optional | — | — | Nonnegative constant structural loss factor eta. From 1.1.0, all stiffness components use C * (1 + i * eta) in frequency and eigenfrequency studies for exp(+i omega t), conjugated for exp(-i omega t). Transient use is unspecified. |

### PiezoelectricAPI

| Field | USD type | Unit | Presence | Solve reader | Allowed tokens | Meaning |
|---|---|---|---|---|---|---|
| `piezoelectric:stressChargeCoupling` | double[] | C/m^2 | Optional | — | — | 18 row-major values of the 3x6 coupling e in D = e * strain + eps * E. Rows are electric displacement x, y, z. Columns are engineering strains in the order xx, yy, zz, yz, zx, xy. |
| `piezoelectric:stiffnessAtConstantElectricField` | double[] | Pa | Optional | — | — | 36 row-major values of the 6x6 stiffness at constant electric field; stress = C * strain with engineering shear strain (twice the tensor component). Component order xx, yy, zz, yz, zx, xy. |
| `piezoelectric:permittivityAtConstantStrain` | matrix3d | F/m | Optional | — | — | Permittivity at constant strain |

### AcousticFluidAPI

| Field | USD type | Unit | Presence | Solve reader | Allowed tokens | Meaning |
|---|---|---|---|---|---|---|
| `acoustic:flowResistivity` | double | Pa*s/m^2 | Optional | — | — | Flow resistivity |

### FieldAPI

| Physics | USD formulation | Accepted aliases |
|---|---|---|
| Magnetostatics | `magnetostatic` | `magnetostatic_A`, `magnetic_scalar` |
| Magnetodynamics | `magnetodynamic` | `magnetodynamic_A` |
| Electrostatics | `electrostatic` | — |
| Electric currents | `electric_currents` | — |
| Electromagnetic waves | `electromagnetic_waves` | — |
| Heat transfer | `thermal` | `heat_transfer` |
| Elasticity | `elastic` | — |
| Piezoelectricity | `piezoelectric` | — |
| Acoustics | `acoustic` | — |
| Fluid flow | `fluid` | — |
| Potential flow | `potential_flow` | — |
| Scalar transport | `passive_scalar` | — |

| Field | USD type | Unit | Presence | Solve reader | Allowed tokens | Meaning |
|---|---|---|---|---|---|---|
| `field:scalarQuantity` | token | — | Required for scalar_transport | — | `tracer`, `molar_concentration`, `mass_concentration`, `mole_fraction`, `mass_fraction`, `age` | Scalar quantity |
| `field:advectingField` | relationship | — | Optional | — | — | Fluid velocity field for passive scalar transport or thermal advection. |
| `field:turbulentPrandtlNumber` | double | 1 | Optional | — | — | Positive thermal Prandtl number for turbulent advection in clear fluid, whether solved or frozen. Adds conductivity rho c nu_t / Pr_t and defines no wall heat law. |
| `field:turbulentSchmidtNumber` | double | 1 | Optional with turbulent advection | — | — | Turbulent schmidt number |
| `field:ambientScalarValue` | double | — | Optional | — | — | For open flow boundaries without a scalar condition, total outward flux equals outward normal velocity times this value on inflow; diffusive flux is zero otherwise. |
| `field:buoyancyModel` | token | — | Optional | — | `density_difference`, `boussinesq` | Buoyancy model |
| `field:referenceDensity` | double | kg/m^3 | Required with buoyancy | — | — | Reference density |
| `field:referenceTemperature` | double | K | Required for thermal Boussinesq term | — | — | Reference temperature |
| `field:temperatureField` | relationship | — | Optional | — | — | USD target paths for temperature Field |
| `field:buoyancyScalarField` | relationship | — | Optional | — | — | USD target paths for buoyancy Scalar Field |
| `field:densityScalarSlope` | double | — | Optional | — | — | Density derivative in kg/m^3 per unit of the transported scalar. |
| `field:referenceScalarValue` | double | — | Optional | — | — | Reference value in the unit of the transported scalar. |
| `field:referencePressure` | double | Pa | Required for ideal-gas flow | — | — | Reference pressure |
| `field:appliedFieldQuantity` | token | — | Paired with appliedFieldValue | — | `magnetic_flux_density`, `magnetic_field_strength` | Applied field quantity |
| `field:hallMagneticFluxDensity` | double3 | T | Optional | — | — | Uniform magnetic flux density in model axes for the Hall law. |
| `field:appliedFieldValue` | double3 | — | Paired with appliedFieldQuantity | — | — | Far field in global axes, in T for magnetic_flux_density or A/m for magnetic_field_strength. |
| `field:appliedFieldTimeFunction` | relationship | — | Optional | — | — | USD target paths for applied Field Time Function |
| `field:bodies` | relationship | — | Optional | — | — | USD target paths for bodies |
| `field:defaultBoundary` | token | — | Optional | — | `free`, `insulation`, `convection`, `sound_hard`, `solid_wall`, `electrically_insulating_free`, `perfect_electric_conductor`, `perfect_magnetic_conductor`, `zero_surface_charge`, `slip_wall` | Applies to exterior faces of field bodies or regions unclaimed by a BoundaryConditionAPI for this field. Exclusive with field:defaultBoundaryCondition. Perfect electric conductor sets tangential vector potential (planar A_z) to zero, or tangential electric field for electromagnetic waves. Perfect magnetic conductor sets tangential H to zero. Zero surface charge sets normal D to zero. Slip wall sets normal velocity and tangential traction to zero. |
| `field:defaultBoundaryCondition` | relationship | — | Optional, exclusive with default token | — | — | One BoundaryConditionAPI prim with kind and values and no boundary:supports. Applies to the same unclaimed exterior faces as the mutually exclusive default token. |
| `field:multiphaseModel` | token | — | Optional | — | `volume_of_fluid` | Multiphase model |
| `field:phases` | relationship | — | Optional | — | — | USD target paths for phases |
| `field:surfaceTension` | double | N/m | Optional | — | — | Surface tension |
| `field:flowRegime` | token | — | Optional | — | `laminar`, `turbulent` | Flow regime |
| `field:turbulenceModel` | token | — | Optional | — | `realizable_k_epsilon`, `standard_k_epsilon`, `sst_k_omega` | Turbulence model |
| `field:wallTreatment` | token | — | Optional | — | `two_layer_wolfshtein_wall_function` | Wall treatment |
| `field:wallBlending` | token | — | Optional | — | `power_mean` | Wall blending |
| `field:wallBlendingExponent` | double | — | Optional | — | — | Wall blending exponent |
| `field:thermalWallTreatment` | token | — | Optional | — | `jayatilleke_wall_function` | Thermal wall treatment |
| `field:thermalWallBlending` | token | — | Optional | — | `kader` | Thermal wall blending |
| `field:wallLogConstant` | double | — | Optional | — | — | Wall log constant |
| `field:wallKarmanConstant` | double | — | Optional | — | — | Wall karman constant |
| `field:thickness` | double | m | Optional | — | — | Thickness |
| `field:incrementalPermeabilityEvaluation` | token | — | Optional | — | `element_centroid` | Incremental permeability evaluation |
| `field:finiteStrainLaw` | token | — | Optional | — | `green_lagrange_linear` | Finite strain law |
| `field:stiffnessQuadrature` | token | — | Optional | — | `four_point`, `edge_midpoints`, `fourteen_point`, `gauss_3x3` | Stiffness quadrature |
| `field:inertia` | token | — | Optional | — | `neglected` | Inertia |
| `field:massQuadrature` | token | — | Optional | — | `four_point`, `eleven_point`, `five_point`, `seven_point`, `gauss_3x3` | Mass quadrature |
| `field:edgeSpace` | token | — | Optional | — | `second_order_serendipity` | Edge space |
| `field:edgeVolumeQuadrature` | token | — | Optional | — | `eleven_and_twenty_four_point` | Edge volume quadrature |
| `field:bodyForceQuadrature` | token | — | Optional | — | `four_point` | Body force quadrature |
| `field:plateCoefficientEvaluation` | token | — | Optional | — | `nodal_maximum` | Plate coefficient evaluation |
| `field:boundaryMatrixQuadrature` | token | — | Optional | — | `edge_midpoints` | Boundary matrix quadrature |
| `field:magneticQuadrature` | token | — | Optional | — | `vertices_and_face_centers` | Magnetic quadrature |
| `field:surfaceQuadrature` | token | — | Optional | — | `edge_midpoints` | Surface quadrature |
| `field:formulation` | token | — | Optional | — | `magnetostatic`, `magnetostatic_A`, `magnetic_scalar`, `magnetodynamic`, `magnetodynamic_A`, `electrostatic`, `electric_currents`, `electromagnetic_waves`, `thermal`, `heat_transfer`, `elastic`, `piezoelectric`, `acoustic`, `fluid`, `potential_flow`, `passive_scalar` | Formulation |
| `field:regions` | relationship | — | Optional | — | — | USD target paths for regions |

### SourceAPI

| Field | USD type | Unit | Presence | Solve reader | Allowed tokens | Meaning |
|---|---|---|---|---|---|---|
| `source:kind` | token | — | Optional | — | `coil`, `current_density`, `heat_source`, `body_force` | Kind |
| `source:field` | relationship | — | Optional | — | — | Physical field equation receiving the excitation |
| `source:supports` | relationship | — | Optional | — | — | Geometric entities on which the excitation acts |
| `source:amplitudeEnvelope` | relationship | — | Optional | — | — | USD target paths for amplitude Envelope |
| `source:timeFunction` | relationship | — | Optional | — | — | Time dependence associated with the source |

### CoilAPI

| Field | USD type | Unit | Presence | Solve reader | Allowed tokens | Meaning |
|---|---|---|---|---|---|---|
| `coil:turnCount` | double | 1 | Optional | — | — | Number of turns represented by the winding |
| `coil:excitationKind` | token | — | Optional | — | `prescribed_current`, `external_circuit` | Excitation kind |
| `coil:returnConvention` | token | — | Optional | — | `closed_loop`, `terminal_fed` | Return convention |
| `coil:biasCurrent` | double | A | Optional | — | — | Bias current |
| `coil:current` | double | A | Optional | — | — | Current carried by the excitation |
| `coil:voltage` | double | V | Optional | — | — | Voltage |
| `coil:phase` | double | rad | Optional | — | — | Phase in rad of the real cosine winding excitation. Positive phase leads. |
| `coil:positiveTerminal` | relationship | — | Optional | — | — | USD target paths for positive Terminal |
| `coil:negativeTerminal` | relationship | — | Optional | — | — | USD target paths for negative Terminal |
| `coil:azimuthalSense` | token | — | Optional | — | `positive`, `negative` | Sign of azimuthal circulation in the coil frame |
| `coil:divergenceTreatment` | token | — | Optional | — | `edge_incidence_projection`, `volume_weighted_projection` | Divergence treatment |
| `coil:divergencePotentialCondition` | token | — | Optional | — | `zero`, `free` | Divergence potential condition |
| `coil:currentDistribution` | token | — | Optional | — | `stationary_conduction`, `stationary_conduction_by_material`, `projected_angle_gradient` | Current distribution |
| `coil:windingAxisPoint` | double3 | m | Optional | — | — | Winding axis point |
| `coil:windingAxisDirection` | double3 | 1 | Optional | — | — | Winding axis direction |
| `coil:cutSurfaces` | relationship | — | Optional | — | — | USD target paths for cut Surfaces |
| `coil:sheetCurrentQuadrature` | token | — | Optional | — | `edge_midpoints` | Sheet current quadrature |
| `coil:cutCondition` | token | — | Optional | — | `equipotential`, `constant_jump` | Cut condition |
| `coil:windingDirection` | relationship | — | Optional | — | — | Vector identifying the winding direction |

### DistributedSourceAPI

| Field | USD type | Unit | Presence | Solve reader | Allowed tokens | Meaning |
|---|---|---|---|---|---|---|
| `distributedSource:scalarSource` | double | — | Optional | — | — | Uniform source in the field scalar unit per second. |
| `distributedSource:volumeChargeDensity` | double | C/m^3 | Optional | — | — | Volume charge density |
| `distributedSource:currentDensity` | double3 | A/m^2 | Optional | — | — | Electric current per cross-sectional area |
| `distributedSource:thermostatRegions` | relationship | — | Optional | — | — | USD target paths for thermostat Regions |
| `distributedSource:thermostatStatistic` | token | — | Optional | — | `maximum`, `minimum`, `volume_average` | Thermostat statistic |
| `distributedSource:thermostatLowerTemperature` | double | K | Optional | — | — | Thermostat lower temperature |
| `distributedSource:thermostatUpperTemperature` | double | K | Optional | — | — | Thermostat upper temperature |
| `distributedSource:thermostatInitialState` | token | — | Optional | — | `on`, `off` | Thermostat initial state |
| `distributedSource:thermostatEvaluation` | token | — | Optional | — | `previous_step`, `current_step` | Thermostat evaluation |
| `distributedSource:volumetricHeating` | double | W/m^3 | Optional | — | — | Heat input per unit volume |
| `distributedSource:totalHeatPower` | double | W | Optional | — | — | Total heat input, uniform over the volume of all supports together. Exclusive with volumetricHeating. |
| `distributedSource:bodyForceDensity` | double3 | N/m^3 | Optional | — | — | Force vector per unit volume |

### BoundaryConditionAPI

| Field | USD type | Unit | Presence | Solve reader | Allowed tokens | Meaning |
|---|---|---|---|---|---|---|
| `boundary:scalarValue` | double | — | Required for prescribed_scalar | — | — | Scalar value in field units: fixed at the opening for prescribed_scalar, or carried by entering fluid for inflow_scalar. |
| `boundary:velocityPotential` | double | m^2/s | Required for prescribed_velocity_potential | — | — | Velocity potential |
| `boundary:wallVelocity` | double3 | m/s | Required for moving_wall | — | — | Wall velocity |
| `boundary:wallAngularVelocity` | double | rad/s | Required for rotating_wall | — | — | Wall angular velocity |
| `boundary:pointCharge` | double | C | Required for point_charge | — | — | Point charge |
| `boundary:acousticPressureAmplitude` | double | Pa | Required for prescribed_acoustic_pressure | — | — | Acoustic pressure amplitude |
| `boundary:acousticPressurePhase` | double | rad | Required for prescribed_acoustic_pressure | — | — | Acoustic pressure phase |
| `boundary:specificAcousticImpedanceImaginary` | double | Pa s/m | Optional | — | — | Specific acoustic impedance imaginary |
| `boundary:electrodeFilmModel` | token | — | Optional | — | `extruded_flat_facet` | Discretize the electrode law in a layer extruded from each six-node triangle. |
| `boundary:electrodeFilmThickness` | double | m | Optional | — | — | Positive thickness of the extruded electrode layer. |
| `boundary:electrodeFilmReversedFaces` | relationship | — | Optional | — | — | Mesh bindings for six-node triangles whose two film normals point into the electrolyte. |
| `boundary:electrodeSurfacePotential` | token | — | Optional | — | `uniform_electrolyte` | Share one unknown electrolyte potential across a current-controlled linear electrode. |
| `boundary:electrodeKineticsLaw` | token | — | Required for electrode_kinetics | — | `tafel_anodic`, `tafel_cathodic`, `linear_anodic`, `linear_cathodic` | Electrode kinetics law |
| `boundary:electrodeExchangeCurrentDensity` | double | A/m^2 | Required for Tafel branches only | — | — | Electrode exchange current density |
| `boundary:electrodeTafelSlope` | double | V | Required for Tafel branches only | — | — | Electrode tafel slope |
| `boundary:electrodeOverpotentialOffset` | double | V | Required for linear branches only | — | — | Electrode overpotential offset |
| `boundary:electrodeArealResistance` | double | Ohm m^2 | Required for linear branches only | — | — | Electrode areal resistance |
| `boundary:electrochemicalEquivalent` | double | kg/(A*s) | Optional | — | — | Electrochemical equivalent |
| `boundary:depositDensity` | double | kg/m^3 | Optional | — | — | Deposit density |
| `boundary:currentEfficiency` | double | 1 | Optional | — | — | Current efficiency |
| `boundary:electrodeEquilibriumPotential` | double | V | Required for electrode_kinetics | — | — | Electrode equilibrium potential |
| `boundary:selectorStatus` | token | — | Optional | — | `unresolved` | Selector status |
| `boundary:edgeLoad` | double3 | N/m | Optional | — | — | Edge load |
| `boundary:rotationAxis` | double3 | — | Optional | — | — | Rotation axis |
| `boundary:rotationOrigin` | point3d | m | Optional | — | — | Rotation origin |
| `boundary:rotationAngle` | double | rad | Optional | — | — | Rotation angle |
| `boundary:rotationRadiusFixed` | bool | — | Optional | — | — | Rotation radius fixed |
| `boundary:outletNormalSpeed` | double | m/s | Optional | — | — | Outlet normal speed |
| `boundary:flowDistribution` | token | — | Optional | — | `uniform_normal_speed` | Flow distribution |
| `boundary:inflowLossCoefficient` | double | — | Optional | — | — | Inflow loss coefficient |
| `boundary:fanPressureFlowTable` | double2[] | — | Optional | — | — | Increasing volumetric flow [m^3/s] and corresponding pressure rise [Pa]. |
| `boundary:fanSlipFactor` | double | — | Optional | — | — | Fan slip factor |
| `boundary:fanSpeedRPM` | double | rev/min | Optional | — | — | Fan speed rpm |
| `boundary:normalDisplacement` | double | m | Optional | — | — | Displacement along the outward normal of the field region. Positive values move the surface outward. |
| `boundary:tangentialConstraint` | token | — | Optional | — | `free`, `fixed` | Tangential constraint |
| `boundary:pairedSpringLaw` | token | — | Optional | — | `distributed_point_pairs` | Longitudinal stiffness distributed over all pairs of points on the two support sets. |
| `boundary:pairedSpringStiffness` | double3 | N/m | Optional | — | — | Paired spring stiffness |
| `boundary:pairedSpringDirection` | token | — | Optional | — | `longitudinal`, `global_xyz` | Paired spring direction |
| `boundary:spatialValueTable` | relationship | — | Optional | — | — | USD target paths for spatial Value Table |
| `boundary:spatialValueAxis` | double3 | — | Optional | — | — | Spatial value axis |
| `boundary:spatialValueMultiplier` | double | — | Optional | — | — | Spatial value multiplier |
| `boundary:convectionModel` | token | — | Optional | — | `natural_plate`, `linear_film`, `power_law_film` | natural_plate gives the outward heat flux q = 2.51 * plateFactor * characteristicLength^(-1/4) * (T - ambientTemperature)^(5/4) for a plate in air, with q in W/m^2, length in m, temperatures in K and a dimensionless plateFactor. The constant 2.51 has the unit W/(m^1.75 K^1.25). The law is not defined below ambient temperature. |
| `boundary:filmCoefficient` | double | W/(m^2*K^(1+n)) | Optional | — | — | Film coefficient |
| `boundary:filmExponent` | double | 1 | Optional | — | — | Film exponent |
| `boundary:plateFactorModel` | token | — | Optional | — | `prescribed`, `linear_inclination` | Plate factor model |
| `boundary:plateFactorVertical` | double | — | Optional | — | — | Plate factor vertical |
| `boundary:plateFactorUp` | double | — | Optional | — | — | Plate factor up |
| `boundary:plateFactorDown` | double | — | Optional | — | — | Plate factor down |
| `boundary:characteristicLengthModel` | token | — | Optional | — | `prescribed`, `vertical_height_or_4a_over_p` | Characteristic length model |
| `boundary:verticalAngleLimit` | double | deg | Optional | — | — | Vertical angle limit |
| `boundary:upDirection` | double3 | — | Optional | — | — | Up direction |
| `boundary:plateFactor` | double | — | Optional | — | — | Plate factor |
| `boundary:characteristicLength` | double | m | Optional | — | — | Characteristic length |
| `boundary:normalParticleVelocityMagnitude` | double | m/s | Optional | — | — | Normal particle velocity magnitude |
| `boundary:conductorBodies` | relationship | — | Optional | — | — | USD target paths for conductor Bodies |
| `boundary:ownerBodies` | relationship | — | Optional | — | — | Resolved geometry body prims that own this condition or its selected supports. |
| `boundary:portNumber` | int | — | Optional | — | — | Port number |
| `boundary:portType` | token | — | Optional | — | `power`, `current`, `voltage`, `waveguide` | Port type |
| `boundary:kind` | token | — | Optional | — | `prescribed_electric_potential`, `floating_conductor`, `perfect_electric_conductor`, `perfect_magnetic_conductor`, `insulation`, `symmetry`, `periodic`, `antiperiodic`, `kelvin_open`, `asymptotic_open`, `absorbing`, `pml`, `fixed_displacement`, `mechanical_surface_load`, `convection`, `floating_temperature`, `port`, `normal_particle_velocity`, `acoustic_impedance`, `prescribed_acoustic_pressure`, `electrode_kinetics`, `prescribed_normal_inlet_speed`, `outlet`, `slip_wall`, `solid_wall`, `free`, `edge_load`, `prescribed_shell_rotation`, `prescribed_normal_displacement`, `prescribed_rotation`, `interface_contact`, `discontinuity`, `uniform_displacement`, `sound_hard`, `spring_foundation`, `fan_inlet`, `fan_outlet`, `internal_fan`, `prescribed_normal_outlet_speed`, `prescribed_volume_flow_rate`, `paired_spring`, `prescribed_temperature`, `surface_radiation`, `prescribed_current`, `no_flux`, `prescribed_flux`, `no_diffusion`, `referenced_field_load`, `inlet_outlet`, `remote_displacement`, `rigid_coupling`, `prescribed_scalar`, `inflow_scalar`, `prescribed_velocity_potential`, `moving_wall`, `rotating_wall`, `point_charge`, `point_load`, `joint_load`, `good_conductor_wall` | uniform_displacement gives all support nodes one common unknown translation (UX, UY, UZ) per boundary, with no applied load of its own. floating_conductor gives the entire support one unknown electric potential with zero total charge. |
| `boundary:wallMaterial` | relationship | — | Optional | — | — | USD target paths for wall Material |
| `boundary:absorbingLaw` | token | — | Optional | — | `plane`, `outgoing_spherical`, `outgoing_cylindrical` | Absorbing law |
| `boundary:absorbingOrder` | int | — | Optional | — | — | Absorbing order |
| `boundary:absorbingRadiusRule` | token | — | Optional | — | `sphere`, `local_point` | Radius rule for the second-order outgoing spherical boundary. |
| `boundary:absorbingOrigin` | double3 | m | Optional | — | — | Absorbing origin |
| `boundary:asymptoticOrder` | int | — | Required only for asymptotic_open | — | — | Asymptotic open boundary order. Use 1 for electrostatics or 2 for magnetostatics. |
| `boundary:asymptoticOrigin` | double3 | m | Required only for asymptotic_open | — | — | Expansion origin in the model coordinates of the support faces. |
| `boundary:passiveScalarFlux` | double | — | Optional | — | — | Outward scalar flux in the scalar unit times m/s. Positive values leave the field region. |
| `boundary:resultAsset` | asset | — | Optional | — | — | Result asset |
| `boundary:resultSha256` | string | — | Optional | — | — | Result sha256 |
| `boundary:resultAnalysisKind` | token | — | Optional | — | — | Result analysis kind |
| `boundary:resultField` | token | — | Optional | — | — | Result field |
| `boundary:resultMode` | int | — | Optional | — | — | Result mode |
| `boundary:resultStep` | int | — | Optional | — | — | Result step |
| `boundary:resultTime` | double | s | Optional | — | — | Result time |
| `boundary:remoteForce` | double3 | N | Optional | — | — | Remote force |
| `boundary:remoteDisplacement` | double3 | m | Optional | — | — | Remote displacement |
| `boundary:remoteMeanQuadrature` | token | — | Optional | — | `edge_midpoints` | Quadrature for the surface mean-motion fit and traction. |
| `boundary:remoteTranslationMask` | bool[] | — | Optional | — | — | Remote translation mask |
| `boundary:remoteRotationMask` | bool[] | — | Optional | — | — | Remote rotation mask |
| `boundary:remotePoint` | point3d | m | Optional | — | — | Remote point |
| `boundary:field` | relationship | — | Optional | — | — | USD target paths for field |
| `boundary:studies` | relationship | — | Optional | — | — | Studies in which this condition acts on the fields they solve. |
| `boundary:pressureFlowInterpolation` | token | — | Optional | — | `linear`, `spline` | Pressure flow interpolation |
| `boundary:radiationExchange` | token | — | Optional | — | `surface_to_surface` | Radiation exchange |
| `boundary:radiationTarget` | token | — | Optional | — | `none`, `ambient`, `surface_to_surface`, `inherit_outer_boundary` | Radiation target |
| `boundary:radiationTemperatureSource` | token | — | Optional | — | `study_ambient`, `convection_ambient`, `prescribed` | Radiation temperature source |
| `boundary:radiationAmbientTemperature` | double | K | Optional | — | — | Far-field radiation temperature in kelvin for a prescribed source. Independent of convection. |
| `boundary:radiationGroup` | int | — | Optional | — | — | Exchange group for surface-to-surface radiation within the thermal field. |
| `boundary:supports` | relationship | — | Optional | — | — | Prescribed acoustic pressure uses edges in planar and axisymmetric spaces and faces in 3-D. From ModelIR 1.1.0 this rule also applies to moving and rotating walls, prescribed velocity potential, scalar boundary values, and floating temperature. |
| `boundary:jointForce` | double | N | Optional | — | — | Joint force |
| `boundary:jointForceDistribution` | token | — | Optional | — | `uniform_over_area` | Uniform traction normalized by each side's integrated mesh area. |
| `boundary:jointLateralConstraint` | bool | — | Optional | — | — | Joint lateral constraint |
| `boundary:shellRotation` | double3 | rad | Optional | — | — | Right-handed shell rotation vector in global axes. |
| `boundary:shellRotationActive` | bool[] | — | Optional | — | — | Three component activation flags for the shell rotation vector. |
| `boundary:edgeMomentResultant` | double3 | N*m | Optional | — | — | Total right-handed moment over all record edges in global axes. |
| `boundary:periodicFactorReal` | double | — | Optional | — | — | Periodic factor real |
| `boundary:periodicFactorImaginary` | double | — | Optional | — | — | Periodic factor imaginary |
| `boundary:pairedSupport` | relationship | — | Optional | — | — | USD target paths for paired Support |
| `boundary:pairTransform` | relationship | — | Optional | — | — | USD target paths for pair Transform |
| `boundary:current` | double | A | Optional | — | — | Total current entering the field region through the supports. For prescribed_current on an electric currents field the entire support is one unknown equipotential and another condition must fix the potential level. The solution determines the current density. |
| `boundary:potentialTimeTable` | double2[] | — | Optional | — | — | Strictly increasing time in seconds and signed electric potential in volts relative to the model electrical reference. |
| `boundary:electricPotential` | double | V | Optional | — | — | Electric potential |
| `boundary:displacement` | double3 | m | Optional | — | — | Displacement |
| `boundary:displacementComponentMask` | bool[] | 1 | Optional | — | — | Displacement component mask |
| `boundary:equalDisplacement` | bool | 1 | Optional | — | — | Equal displacement |
| `boundary:loadConfiguration` | token | — | Optional | — | `previous_step` | Load configuration |
| `boundary:traction` | double3 | Pa | Optional | — | — | Force per unit area in global model axes, applied on the boundary supports. |
| `boundary:surfaceForceResultant` | double3 | N | Optional | — | — | Surface force resultant |
| `boundary:surfaceMomentDensity` | double3 | N/m | Optional | — | — | Surface moment density |
| `boundary:temperature` | double | K | Optional | — | — | Temperature |
| `boundary:heatTransferCoefficient` | double | W/(m^2*K) | Optional | — | — | Heat transfer coefficient |
| `boundary:ambientTemperature` | double | K | Optional | — | — | Ambient temperature |
| `boundary:excitationForm` | token | — | Optional | — | `incident_wave`, `prescribed_motion` | Excitation form |
| `boundary:normalParticleVelocity` | double | m/s | Optional | — | — | Particle velocity along the outward normal of the field region. |
| `boundary:specificAcousticImpedance` | double | Pa*s/m | Optional | — | — | Specific acoustic impedance |
| `boundary:contactAngle` | double | rad | Optional | — | — | Contact angle |
| `boundary:inflowPhase` | relationship | — | Optional | — | — | USD target paths for inflow Phase |
| `boundary:inflowTemperature` | double | K | Optional | — | — | Inflow temperature |
| `boundary:inletTurbulenceIntensity` | double | 1 | Optional | — | — | Inlet turbulence intensity |
| `boundary:inletTurbulenceMixingLength` | double | m | Optional | — | — | Inlet turbulence mixing length |
| `boundary:inletTurbulentViscosityRatio` | double | 1 | Optional | — | — | Inlet turbulent viscosity ratio |
| `boundary:pressure` | double | Pa | Optional | — | — | Mechanical scalar or spatialValueTable pressure p in Pa gives traction -p*n for outward unit normal n. Positive mechanical pressure acts inward. On inlet_outlet, pressure is the reference pressure relative to ambient. |
| `boundary:pointLoad` | double3 | N | Required for point_load | — | — | Point load |
| `boundary:pointLoadBasis` | token | — | Required for point_load | — | `per_point`, `total` | Point load basis |
| `boundary:stageActivation` | token[] | — | Optional | — | `active`, `zero`, `released` | Boundary state at each load stage |
| `boundary:heatTransferCoefficientTable` | relationship | — | Optional | — | — | Surface-temperature table of film coefficients |
| `boundary:timeFunction` | relationship | — | Optional | — | — | USD target paths for time Function |
| `boundary:inletNormalSpeed` | double | m/s | Optional | — | — | Inlet normal speed |
| `boundary:inletTurbulentKineticEnergyMode` | token | — | Optional | — | `automatic` | Inlet turbulent kinetic energy mode |
| `boundary:inletDissipationRateMode` | token | — | Optional | — | `automatic` | Inlet dissipation rate mode |
| `boundary:inletVelocity` | double3 | m/s | Optional | — | — | Inlet velocity |
| `boundary:volumeFlowRate` | double | m^3/s | Optional | — | — | Outward volume flow rate. Positive values leave the field region. |
| `boundary:outletPressure` | double | Pa | Optional | — | — | Outlet pressure |
| `boundary:totalHeatFlow` | double | W | Optional | — | — | Total heat flow |
| `boundary:heatFlux` | double | W/m^2 | Optional | — | — | Outward heat flux. Positive values remove heat from the field region. |
| `boundary:surfaceEmissivityTable` | relationship | — | Optional | — | — | USD target paths for surface Emissivity Table |
| `boundary:surfaceEmissivity` | double | 1 | Optional | — | — | Surface emissivity |
| `boundary:surfaceChargeDensity` | double | C/m^2 | Optional | — | — | Surface charge density |
| `boundary:pmlThickness` | double | m | Optional | — | — | Pml thickness |
| `boundary:kelvinRadius` | double | m | Optional | — | — | Kelvin radius |

### PortAPI

| Field | USD type | Unit | Presence | Solve reader | Allowed tokens | Meaning |
|---|---|---|---|---|---|---|
| `port:positiveTerminal` | relationship | — | Optional | — | — | USD target paths for positive Terminal |
| `port:negativeTerminal` | relationship | — | Optional | — | — | USD target paths for negative Terminal |
| `port:referenceImpedance` | double | ohm | Optional | — | — | Reference impedance |
| `port:kind` | token | — | Optional | — | — | Kind |
| `port:modeCount` | int | 1 | Optional | — | — | Mode count |

### CouplingAPI

| Field | USD type | Unit | Presence | Solve reader | Allowed tokens | Meaning |
|---|---|---|---|---|---|---|
| `coupling:quantity` | token | — | Required with CouplingAPI from 1.1.0 | — | `temperature`, `joule_heating`, `electromagnetic_loss`, `magnetic_force`, `lorentz_force`, `electrostatic_force`, `fluid_traction`, `structural_velocity`, `acoustic_pressure`, `displacement`, `thermoelastic_damping` | Quantity |
| `coupling:referenceTemperature` | double | K | Required for thermoelastic_damping | — | — | Reference temperature |
| `coupling:direction` | token | — | Optional | — | `one_way`, `two_way` | Direction |
| `coupling:temporalMode` | token | — | Optional | — | `stationary`, `instantaneous`, `period_average`, `harmonic`, `second_harmonic` | Temporal mode |
| `coupling:lossComponents` | token[] | — | Optional | — | — | Distinct contributions to electromagnetic loss, including total_core_loss for combined core loss. |
| `coupling:forceStress` | token | — | Optional | — | `maxwell_hb`, `maxwell_de` | Force stress |
| `coupling:forceStressRegions` | token | — | Optional | — | `all`, `nonmagnetic` | Force stress regions |
| `coupling:forceQuadrature` | token | — | Optional | — | `four_point` | Force quadrature |
| `coupling:temperatureEvaluation` | token | — | Optional | — | `first_vertex_point` | Temperature evaluation |
| `coupling:interfaceQuadrature` | token | — | Optional | — | `edge_midpoints`, `edge_gauss_3` | Interface quadrature |
| `coupling:sourceTimeEvaluation` | token | — | Optional | — | `step_end`, `step_mean` | Source time evaluation |
| `coupling:heatQuadrature` | token | — | Optional | — | `four_point`, `edge_midpoints` | Heat quadrature |
| `coupling:forceRepresentation` | token | — | Optional | — | `body_force_density`, `surface_traction`, `nodal_force` | Spatial representation of the transferred force, when stated. |
| `coupling:sourceField` | relationship | — | Required with CouplingAPI from 1.1.0 | — | — | USD target paths for source Field |
| `coupling:targetField` | relationship | — | Required with CouplingAPI from 1.1.0 | — | — | USD target paths for target Field |
| `coupling:supports` | relationship | — | Optional | — | — | USD target paths for supports |

### StudyAPI

| Field | USD type | Unit | Presence | Solve reader | Allowed tokens | Meaning |
|---|---|---|---|---|---|---|
| `magnetic:initialState` | token | — | Optional | — | `zero_field`, `stationary_solution` | Stationary start solves fields and circuit using source values at study start, zero voltage across inductances, and fixed capacitor initial voltages with current allowed. |
| `study:stefanBoltzmannConstant` | double | W/(m^2 K^4) | Optional | — | — | Stefan boltzmann constant |
| `study:inertiaReliefAccelerations` | token[] | — | Optional | — | `translation_x`, `translation_y`, `translation_z`, `rotation_x`, `rotation_y`, `rotation_z` | Inertia relief accelerations |
| `study:hereditaryIntegration` | token | — | Optional | — | `exponential_constant_rate` | Hereditary integration |
| `study:inertiaDensityMeasure` | token | — | Optional | — | `reference`, `reference_over_volume_ratio` | Inertia density measure |
| `study:prescribedNodeInertia` | token | — | Optional | — | `consistent`, `omitted` | Prescribed node inertia |
| `study:inertiaRelief` | bool | — | Optional | — | — | Inertia relief |
| `study:inertiaReliefBodies` | relationship | — | Optional | — | — | USD target paths for inertia Relief Bodies |
| `study:defaultTemperature` | double | K | Optional | — | — | Default temperature |
| `study:boundaryCoefficientTime` | token | — | Optional | — | `step_end` | Boundary coefficient time |
| `study:sourceTimeEvaluation` | token | — | Optional | — | `step_mean`, `step_end` | Source time evaluation |
| `study:bucklingLinearization` | token | — | Optional | — | `initial_stress`, `initial_stress_and_displacement` | Terms retained in the linearized buckling stiffness. |
| `study:kind` | token | — | Optional | — | `stationary`, `transient`, `frequency`, `eigenfrequency`, `linearized_buckling` | Kind |
| `study:mechanicalTemperature` | double | K | Optional | — | — | Mechanical temperature |
| `study:stressFreeTemperature` | double | K | Optional | — | — | Stress free temperature |
| `study:mechanicalConstantTemperature` | bool | — | Optional | — | — | Mechanical constant temperature |
| `study:linearizationStudy` | relationship | — | Optional | — | — | USD target paths for linearization Study |
| `study:linearizationStrainMeasure` | token | — | Optional | — | `green_lagrange`, `small_strain_deformed_geometry` | Linearization strain measure |
| `study:linearizationState` | token | — | Optional | — | `deformed_state` | Linearization state |
| `study:geometricNonlinearity` | bool | — | Optional | — | — | Geometric nonlinearity |
| `study:loadSequence` | token | — | Optional | — | `temperature_stages` | Load sequence |
| `study:loadStepTemperatureMode` | token | — | Optional | — | `uniform_absolute` | Load step temperature mode |
| `study:mechanicalTemperatureRole` | token | — | Optional | — | `ignored` | Mechanical temperature role |
| `study:loadStepOutput` | token | — | Optional | — | `every_stage` | Load step output |
| `study:loadStepState` | token | — | Optional | — | `continue_previous` | Load step state |
| `study:loadTableSampling` | token | — | Optional | — | `step_points` | Load table sampling |
| `study:timeIntegrationScheme` | token | — | Optional | — | `newmark`, `backward_euler` | Time integration scheme |
| `study:initialPrescribedValues` | token | — | Optional | — | `prescribed` | Initial prescribed values |
| `study:timeIntegrationParameterMode` | token | — | Optional | — | `automatic`, `prescribed` | Time integration parameter mode |
| `study:newmarkBeta` | double | — | Optional | — | — | Newmark beta |
| `study:newmarkGamma` | double | — | Optional | — | — | Newmark gamma |
| `study:rayleighMassCoefficient` | double | 1/s | Optional | — | — | Rayleigh mass coefficient |
| `study:rayleighStiffnessCoefficient` | double | s | Optional | — | — | Rayleigh stiffness coefficient |
| `study:timeStepPolicy` | token | — | Optional | — | `prescribed` | Time step policy |
| `study:inactiveRegionMethod` | token | — | Optional | — | `excluded`, `soft_material` | Inactive region method |
| `study:inactiveStiffnessFactor` | double | 1 | Optional | — | — | Inactive stiffness factor |
| `study:loadStepCount` | int | — | Optional | — | — | Load step count |
| `study:loadStepTimes` | double[] | s | Optional | — | — | Optional end times of the ordered load stages |
| `study:loadStepDivisions` | int[] | — | Optional | — | — | Load step divisions |
| `study:loadStepTemperatures` | double[] | K | Optional | — | — | Load step temperatures |
| `study:nonlinearMaxIterations` | int | — | Optional | — | — | Nonlinear max iterations |
| `study:nonlinearRelaxation` | double | — | Optional | — | — | Nonlinear relaxation |
| `study:automaticRelaxation` | bool | — | Optional | — | — | Automatic relaxation |
| `study:nonlinearRelativeTolerance` | double | — | Optional | — | — | Nonlinear relative tolerance |
| `study:nonlinearAbsoluteTolerance` | double | — | Optional | — | — | Nonlinear absolute tolerance |
| `study:predecessorResult` | asset | — | Optional | — | — | Predecessor result |
| `study:predecessorResultSha256` | string | — | Optional | — | — | Predecessor result sha256 |
| `study:predecessorResultPath` | string | — | Optional | — | — | Predecessor result path |
| `study:restartInputs` | asset[] | — | Optional | — | — | Restart inputs |
| `study:restartInputSha256` | string[] | — | Optional | — | — | Restart input sha256 |
| `study:restartInputPaths` | string[] | — | Optional | — | — | Restart input paths |
| `study:secondIterationReference` | bool | — | Optional | — | — | Second iteration reference |
| `study:checkInelasticStrain` | bool | — | Optional | — | — | Check inelastic strain |
| `study:continueOnNonconvergence` | bool | — | Optional | — | — | Continue on nonconvergence |
| `study:automaticStepAdjustment` | bool | — | Optional | — | — | Automatic step adjustment |
| `study:stepRetryLimit` | int | — | Optional | — | — | Step retry limit |
| `study:stepReductionFactor` | double | — | Optional | — | — | Step reduction factor |
| `study:massMatrix` | token | — | Optional | — | `consistent` | Mass matrix |
| `study:freeMotionBalance` | token | — | Optional | — | `equal_nodal_force` | Free motion balance |
| `study:weakSpringStabilization` | bool | — | Optional | — | — | Weak spring stabilization |
| `study:weakSpringLaw` | token | — | Optional | — | `equal_nodal_stiffness` | Weak spring law |
| `study:weakSpringRelativeStiffness` | double | 1 | Optional | — | — | Weak spring relative stiffness |
| `study:suppressRigidBodyMotion` | bool | — | Optional | — | — | Suppress rigid body motion |
| `study:rigidModeRestraints` | token[] | — | Optional | — | — | Rigid mode restraints |
| `study:rigidModeTranslations` | double3[] | — | Optional | — | — | Rigid mode translations |
| `study:rigidModeRotations` | double3[] | — | Optional | — | — | Rigid mode rotations |
| `study:rigidModeCenter` | point3d[] | — | Optional | — | — | Rigid mode center |
| `study:rigidModePoints` | point3d[] | — | Optional | — | — | Rigid mode points |
| `study:rigidModeLengthScale` | double | — | Optional | — | — | Rigid mode length scale |
| `study:excludeRigidBodyModes` | bool | — | Optional | — | — | Exclude rigid body modes |
| `study:fields` | relationship | — | Optional | — | — | USD target paths for fields |
| `study:frequencies` | double[] | Hz | Optional | — | — | Frequencies |
| `study:sweepScale` | token | — | Optional | — | `linear`, `log` | Sweep scale |
| `study:sweepStart` | double | Hz | Optional | — | — | Sweep start |
| `study:sweepStop` | double | Hz | Optional | — | — | Sweep stop |
| `study:sweepStep` | double | Hz | Optional | — | — | Sweep step |
| `study:sweepCount` | int | 1 | Optional | — | — | Sweep count |
| `study:timeSteps` | double[] | s | Optional | — | — | Time steps |
| `study:outputTimes` | double[] | s | Optional | — | — | Output times |
| `study:eigenmodeCount` | int | 1 | Optional | — | — | Eigenmode count |
| `study:eigenFrequencyTarget` | double | Hz | Optional | — | — | Eigen frequency target |
| `study:phasorAmplitude` | token | — | Optional | — | `peak`, `rms` | Current and current density amplitude convention: peak or rms. |
| `study:phasorTimeConvention` | token | — | Optional | — | `exp(+jwt)`, `exp(-jwt)` | Complex data time convention: exp(+jwt) or exp(-jwt). Required for stored complex data and for laws that depend on the convention. |

### OutputAPI

| Field | USD type | Unit | Presence | Solve reader | Allowed tokens | Meaning |
|---|---|---|---|---|---|---|
| `output:quantity` | token | — | Optional | — | — | Quantity |
| `output:torqueMethod` | token | — | Optional | — | — | Torque method |
| `output:fields` | relationship | — | Optional | — | — | USD target paths for fields |
| `output:supports` | relationship | — | Optional | — | — | USD target paths for supports |
| `output:networkRepresentation` | token | — | Optional | — | — | Network representation |
| `output:ports` | relationship | — | Optional | — | — | USD target paths for ports |

### ModelSpaceAPI

| Field | USD type | Unit | Presence | Solve reader | Allowed tokens | Meaning |
|---|---|---|---|---|---|---|
| `space:planeFormulation` | token | — | Optional | — | `plane_stress`, `plane_strain` | Plane formulation |
| `space:kind` | token | — | Optional | — | `three_dimensional`, `planar`, `axisymmetric` | three_dimensional uses all three coordinates. planar ignores the coordinate along space:planeNormal, model z when absent, and uses space:planeFormulation and space:thickness. axisymmetric is about space:axisOrigin and space:axisDirection. |
| `space:thickness` | double | m | Optional | — | — | Thickness |
| `space:planeOrigin` | double3 | m | Optional | — | — | Plane origin |
| `space:planeXAxis` | double3 | 1 | Optional | — | — | Plane xaxis |
| `space:planeNormal` | double3 | 1 | Optional | — | — | Plane normal |
| `space:axisOrigin` | double3 | m | Optional | — | — | Axis origin |
| `space:axisDirection` | double3 | 1 | Optional | — | — | Axis direction |

### PropertyTableAPI

| Field | USD type | Unit | Presence | Solve reader | Allowed tokens | Meaning |
|---|---|---|---|---|---|---|
| `table:lowerExtrapolation` | token | — | Optional | — | `constant`, `linear_last_two_rows`, `reject` | Lower extrapolation |
| `table:upperExtrapolation` | token | — | Optional | — | `constant`, `linear_last_two_rows`, `reject` | Upper extrapolation |
| `table:temperatureMeaning` | token | — | Required for a film coefficient table | — | `surface` | Temperature meaning |
| `table:expansionMeaning` | token | — | Optional | — | `tangent`, `secant` | Expansion meaning |
| `table:expansionReferenceTemperature` | double | K | Optional | — | — | Expansion reference temperature |
| `table:expansionTensorValues` | matrix3d[] | 1/K | Optional | — | — | Expansion tensor values |
| `table:independentQuantity` | token | — | Optional | — | — | Independent quantity |
| `table:independentUnit` | token | — | Optional | — | — | Independent unit |
| `table:dependentUnit` | token | — | Optional | — | — | Dependent unit |
| `table:dependentProperty` | relationship | — | Optional | — | — | USD target paths for dependent Property |
| `table:inputs` | double[] | — | Optional | — | — | Inputs |
| `table:values` | double[] | — | Optional | — | — | Values |
| `table:interpolation` | token | — | Optional | — | `linear`, `cubic_bspline_control_points`, `previous`, `spline`, `cubic_spline` | cubic_bspline_control_points uses rows as clamped cubic B-spline control points. cubic_spline interpolates every row. |
| `table:extrapolation` | token | — | Optional | — | `linear` | Extrapolation |

### InitialConditionAPI

| Field | USD type | Unit | Presence | Solve reader | Allowed tokens | Meaning |
|---|---|---|---|---|---|---|
| `initial:scalarValue` | double | — | Optional | — | — | Initial value in the field scalar unit. |
| `initial:field` | relationship | — | Optional | — | — | USD target paths for field |
| `initial:phase` | relationship | — | Optional | — | — | USD target paths for phase |
| `initial:regions` | relationship | — | Optional | — | — | USD target paths for regions |
| `initial:temperature` | double | K | Optional | — | — | Temperature |
| `initial:displacement` | double3 | m | Optional | — | — | Displacement |
| `initial:velocityLaw` | token | — | Optional | — | `potential_flow` | Velocity law |
| `initial:velocityPoints` | double3[] | m | Optional | — | — | Velocity points |
| `initial:velocityValues` | double3[] | m/s | Optional | — | — | Velocity values |
| `initial:velocityInterpolation` | token | — | Optional | — | `nearest`, `linear_along_line` | Velocity interpolation |
| `initial:accelerationLaw` | token | — | Optional | — | `zero`, `equilibrium` | Acceleration law |
| `initial:velocity` | double3 | m/s | Optional | — | — | Velocity |
| `initial:electricPotential` | double | V | Optional | — | — | Electric potential |

### TimeFunctionAPI

| Field | USD type | Unit | Presence | Solve reader | Allowed tokens | Meaning |
|---|---|---|---|---|---|---|
| `function:abscissa` | token | — | Optional | — | `time`, `load_stage` | Time (default) or dimensionless load-stage position |
| `function:kind` | token | — | Optional | — | `table`, `cosine`, `sine` | Kind |
| `function:period` | double | s | Optional | — | — | Period |
| `function:frequency` | double | Hz | Optional | — | — | Frequency |
| `function:phase` | double | rad | Optional | — | — | Phase |
| `function:times` | double[] | s or 1 | Optional | — | — | Time samples or dimensionless positions, as defined by function:abscissa |
| `function:multipliers` | double[] | 1 | Optional | — | — | Multipliers |
| `function:interpolation` | token | — | Optional | — | `linear`, `previous` | Interpolation |
| `function:extrapolation` | token | — | Optional | — | — | Extrapolation |

### ContactAPI

| Field | USD type | Unit | Presence | Solve reader | Allowed tokens | Meaning |
|---|---|---|---|---|---|---|
| `contact:electricResistanceBasis` | token | — | Optional | — | `areal`, `total_uniform` | Electric resistance basis |
| `contact:electricArealResistance` | double | Ohm m^2 | Optional | — | — | Electric areal resistance |
| `contact:electricTotalResistance` | double | Ohm | Optional | — | — | Electric total resistance |
| `contact:thermalResistanceBasis` | token | — | Optional | — | `areal`, `total_uniform` | Thermal resistance basis |
| `contact:thermalArealResistance` | double | K m^2/W | Optional | — | — | Thermal areal resistance |
| `contact:thermalTotalResistance` | double | K/W | Optional | — | — | Thermal total resistance |
| `contact:discretization` | token | — | Optional | — | `node_to_flat_facet`, `matched_face_penalty` | Discretization |
| `contact:normalStiffnessPerArea` | double[] | N/m^3 | Optional | — | — | Positive penalty stiffness per primary face in geometry:elementIndices order. |
| `contact:primarySupport` | relationship | — | Optional | — | — | USD target paths for primary Support |
| `contact:secondarySupport` | relationship | — | Optional | — | — | USD target paths for secondary Support |
| `contact:penetrationTolerance` | double | m | Optional | — | — | Penetration tolerance |
| `contact:frictionCoefficient` | double | 1 | Optional | — | — | Friction coefficient |

### HigherOrderConnectivityAPI

| Field | USD type | Unit | Presence | Solve reader | Allowed tokens | Meaning |
|---|---|---|---|---|---|---|
| `connectivity:cellKind` | token | — | Optional | — | `tet10`, `tri6` | Cell kind |
| `connectivity:midEdgePointIndices` | int[] | — | Optional | — | — | Mid edge point indices |

### ModelNameAPI

| Field | USD type | Unit | Presence | Solve reader | Allowed tokens | Meaning |
|---|---|---|---|---|---|---|
| `model:name` | string | — | Required on record | All record routes | — | Name |
| `model:annotationPrefixes` | string[] | — | Optional | — | — | Optional annotation namespace prefixes declared on the default prim. |

### MaterialAPI

| Field | USD type | Unit | Presence | Solve reader | Allowed tokens | Meaning |
|---|---|---|---|---|---|---|
| `creep:a0` | double | — | Optional | — | — | A0 |
| `creep:a1` | double | — | Optional | — | — | A1 |
| `creep:a2` | double | — | Optional | — | — | A2 |
| `creep:referenceStress` | double | Pa | Optional | — | — | Reference stress |
| `creep:referenceTime` | double | s | Optional | — | — | Reference time |
| `creep:hardening` | token | — | Optional | — | `time`, `strain` | Hardening |
| `prony:deviatoricRatios` | double[] | — | Optional | — | — | Deviatoric ratios |
| `prony:deviatoricTimes` | double[] | s | Optional | — | — | Deviatoric times |
| `prony:bulkRatios` | double[] | — | Optional | — | — | Bulk ratios |
| `prony:bulkTimes` | double[] | s | Optional | — | — | Bulk times |
| `prony:shiftLaw` | token | — | Optional | — | `none`, `wlf`, `wlf_two_branch`, `arrhenius`, `table` | Shift law |
| `prony:referenceTemperature` | double | K | Optional | — | — | Reference temperature |
| `prony:wlfC1` | double | — | Optional | — | — | Wlf c1 |
| `prony:wlfC2` | double | K | Optional | — | — | Wlf c2 |
| `prony:wlfC1Below` | double | — | Optional | — | — | Wlf c1 below |
| `prony:wlfC2Below` | double | K | Optional | — | — | Wlf c2 below |
| `prony:activationEnergy` | double | J/mol | Optional | — | — | Activation energy |
| `prony:shiftTable` | relationship | — | Optional | — | — | USD target paths for shift Table |
| `material:scalarDiffusivity` | double | m^2/s | Required on scalar transport materials | — | — | Scalar diffusivity |
| `material:volumetricThermalExpansionCoefficient` | double | 1/K | Required for thermal Boussinesq term | — | — | Volumetric thermal expansion coefficient |
| `material:densityModel` | token | — | Optional | — | `ideal_gas` | Density model |
| `material:molarMass` | double | kg/mol | Required for ideal_gas | — | — | Molar mass |
| `material:viscosityModel` | token | — | Optional | — | `newtonian`, `power_law` | Viscosity model |
| `material:powerLawFlowBehaviorIndex` | double | — | Optional | — | — | Power law flow behavior index |
| `material:powerLawConsistencyIndex` | double | — | Optional | — | — | Consistency in Pa*s^n, where n is the flow behavior index. |
| `material:powerLawLimitingViscosity` | double | Pa*s | Optional | — | — | Power law limiting viscosity |
| `material:densityRealTable` | relationship | — | Optional | — | — | USD target paths for density Real Table |
| `material:densityImaginaryTable` | relationship | — | Optional | — | — | USD target paths for density Imaginary Table |
| `material:density` | double | kg/m^3 | Optional | — | — | Density |
| `material:heatCapacity` | double | J/(kg*K) | Optional | — | — | Heat capacity |
| `material:thermalConductivity` | double | W/(m*K) | Optional | — | — | Thermal conductivity |
| `material:thermalConductivityTensor` | matrix3d | W/(m*K) | Optional | — | — | Thermal conductivity tensor |
| `material:hallCoefficient` | double | m^3/C | Optional | — | — | Signed Hall coefficient, positive for positive carriers. |
| `material:electricConductivity` | double | S/m | Optional | — | — | Electric conductivity |
| `material:electricConductivityTensor` | matrix3d | S/m | Optional | — | — | Electric conductivity tensor |
| `material:relativePermittivity` | double | 1 | Optional | — | — | Relative permittivity |
| `material:relativePermittivityTensor` | matrix3d | 1 | Optional | — | — | Relative permittivity tensor |
| `material:relativePermeability` | double | 1 | Optional | — | — | Relative permeability |
| `material:relativePermeabilityTensor` | matrix3d | 1 | Optional | — | — | Relative permeability tensor |
| `material:thermalExpansionCoefficient` | double | 1/K | Optional | — | — | Linear thermal expansion coefficient of a solid. |
| `material:thermalExpansionCoefficientTensor` | matrix3d | 1/K | Optional | — | — | Thermal expansion coefficient tensor |
| `material:dynamicViscosity` | double | Pa*s | Optional | — | — | Dynamic viscosity |
| `material:soundSpeedRealTable` | relationship | — | Optional | — | — | USD target paths for sound Speed Real Table |
| `material:soundSpeedImaginaryTable` | relationship | — | Optional | — | — | USD target paths for sound Speed Imaginary Table |
| `material:soundSpeed` | double | m/s | Optional | — | — | Sound speed |
| `material:lossFactor` | double | 1 | Optional | — | — | Loss factor |
| `material:resistivity` | double | ohm*m | Optional | — | — | Resistivity |

### LinearizedResistivityAPI

| Field | USD type | Unit | Presence | Solve reader | Allowed tokens | Meaning |
|---|---|---|---|---|---|---|
| `linzRes:referenceResistivity` | double | ohm*m | Optional | — | — | Reference resistivity |
| `linzRes:temperatureCoefficient` | double | 1/K | Optional | — | — | Temperature coefficient |
| `linzRes:referenceTemperature` | double | K | Optional | — | — | Reference temperature |

### MaterialOverrideAPI

| Field | USD type | Unit | Presence | Solve reader | Allowed tokens | Meaning |
|---|---|---|---|---|---|---|
| `override:field` | relationship | — | Optional | — | — | USD target paths for field |
| `override:regions` | relationship | — | Optional | — | — | USD target paths for regions |
| `override:property` | relationship | — | Optional | — | — | USD target paths for property |
| `override:value` | double | — | Optional | — | — | Value |
| `override:valueTensor` | matrix3d | — | Optional | — | — | Value tensor |
| `override:unit` | token | — | Optional | — | — | Unit |

### CoordinateSystemAPI

| Field | USD type | Unit | Presence | Solve reader | Allowed tokens | Meaning |
|---|---|---|---|---|---|---|
| `coordinateSystem:directionLaw` | token | — | Optional | — | `uniform`, `cylindrical_components`, `nodal_axes` | Direction law |
| `coordinateSystem:axisValues` | asset | — | Optional | — | — | HDF5 node indices and global direction rows. |
| `coordinateSystem:axisValuesSha256` | string | — | Optional | — | — | Lower-case SHA-256 digest of the axis file. |
| `coordinateSystem:axisValuesMeshSha256` | string | — | Optional | — | — | Lower-case SHA-256 digest of the indexed mesh. |
| `coordinateSystem:axisColumns` | token | — | Optional | — | `z`, `z_x` | Axis columns |
| `coordinateSystem:axisInterpolation` | token | — | Optional | — | `nodal_tensor`, `element_mean` | Axis interpolation |
| `coordinateSystem:axis` | double3 | 1 | Optional | — | — | Axis |
| `coordinateSystem:xAxisComponents` | double3 | 1 | Optional | — | — | X axis components |
| `coordinateSystem:zAxisComponents` | double3 | 1 | Optional | — | — | Z axis components |
| `coordinateSystem:origin` | double3 | m | Optional | — | — | Origin |
| `coordinateSystem:xAxis` | double3 | 1 | Optional | — | — | X axis |
| `coordinateSystem:yAxis` | double3 | 1 | Optional | — | — | Y axis |

### FrameMotionAPI

| Field | USD type | Unit | Presence | Solve reader | Allowed tokens | Meaning |
|---|---|---|---|---|---|---|
| `frame:stageActivation` | token[] | — | Optional | — | `active`, `zero` | Stage activation |
| `frame:acceleration` | double3 | m/s^2 | Optional | — | — | Uniform acceleration applied to the regions; the body force density is +density * acceleration unless the field declares a buoyancy model. Gravity along -z is (0, 0, -9.8). This is not the acceleration of a moving frame, whose inertial force has the opposite sign. |
| `frame:angularVelocity` | double3 | rad/s | Optional | — | — | Angular velocity |
| `frame:rotationOrigin` | point3d | m | Optional | — | — | Rotation origin |
| `frame:motionModel` | token | — | Optional | — | `steady_rotating_frame` | Motion model |
| `frame:parentFrame` | relationship | — | Optional | — | — | USD target paths for parent Frame |
| `frame:regions` | relationship | — | Optional | — | — | USD target paths for regions |
| `frame:field` | relationship | — | Optional | — | — | USD target paths for field |

### SupportDescriptorAPI

| Field | USD type | Unit | Presence | Solve reader | Allowed tokens | Meaning |
|---|---|---|---|---|---|---|
| `support:dimension` | int | — | Optional | — | — | Topological dimension of a support: 0 vertex, 1 edge, 2 face. |
| `support:centroid` | point3d | m | Optional | — | — | Centroid |
| `support:normal` | double3 | 1 | Optional | — | — | Normal |
| `support:area` | double | m^2 | Optional | — | — | Area |
| `support:length` | double | m | Optional | — | — | Length |
| `support:edgeEndpoints` | point3d[] | m | Optional | — | — | Edge endpoints |
| `support:kind` | token | — | Optional | — | `face`, `edge`, `vertex` | Kind |

### EdgeMeshSizeAPI

| Field | USD type | Unit | Presence | Solve reader | Allowed tokens | Meaning |
|---|---|---|---|---|---|---|
| `mesh:edgeSize` | double | m | Optional | — | — | Target mesh size in metres for the referenced edges. |
| `mesh:edges` | relationship | — | Optional | — | — | USD target paths for edges |

### MotorAPI

| Field | USD type | Unit | Presence | Solve reader | Allowed tokens | Meaning |
|---|---|---|---|---|---|---|
| `motor:polePairCount` | int | — | Optional | — | — | Pole pair count |
| `motor:rotorReferenceAxis` | double3 | — | Optional | — | — | Rotor reference axis |
| `motor:rotorAngleReferenceAxis` | double3 | — | Optional | — | — | Rotor angle reference axis |
| `motor:initialRotorAngle` | double | rad | Optional | — | — | Initial rotor angle |
| `motor:slidingRadii` | double2 | m | Optional | — | — | Sliding radii |
| `motor:rotatingRegions` | relationship | — | Optional | — | — | USD target paths for rotating Regions |
| `motor:slidingBoundaries` | relationship | — | Optional | — | — | USD target paths for sliding Boundaries |
| `motor:slidingCoupling` | token | — | Optional | — | — | Sliding coupling |
| `motor:gapLayerCount` | int | — | Optional | — | — | Gap layer count |
| `motor:gapCutFraction` | double | — | Optional | — | — | Gap cut fraction |
| `motor:gapNodePitch` | double | rad | Optional | — | — | Mechanical angle between adjacent nodes on the sliding circle, for a uniform pitch. |
| `motor:motionIntegration` | token | — | Optional | — | `start_torque_mean_speed` | Angular speed and angle step rule for the equation of motion. |
| `motor:motion` | token | — | Optional | — | `prescribed`, `equation_of_motion` | Motion |
| `motor:rotationAxis` | double3 | — | Optional | — | — | Rotation axis |
| `motor:inertia` | double | kg*m^2 | Optional | — | — | Inertia |
| `motor:loadInertia` | double | kg*m^2 | Optional | — | — | Load inertia |
| `motor:loadTorque` | relationship | — | Optional | — | — | Whole-machine load torque table from angular speed in rad/s to torque in N*m |
| `motor:coulombFriction` | double | N*m | Optional | — | — | Coulomb friction |
| `motor:viscousFriction` | double | N*m*s/rad | Optional | — | — | Viscous friction |
| `motor:quadraticLoad` | double | N*m*s^2/rad^2 | Optional | — | — | Quadratic load |
| `motor:initialAngularVelocity` | double | rad/s | Optional | — | — | Initial angular velocity |
| `motor:movingRegions` | relationship | — | Optional | — | — | USD target paths for moving Regions |
| `motor:translationVelocity` | double3 | m/s | Optional | — | — | Translation velocity |
| `motor:cageEndRingResistance` | double | — | Optional | — | — | Cage end ring resistance |
| `motor:cageEndRingInductance` | double | — | Optional | — | — | Cage end ring inductance |
| `motor:sectorAngle` | double | rad | Optional | — | — | Sector angle |
| `motor:sectorPeriodicity` | token | — | Optional | — | — | Sector periodicity |
| `motor:windings` | relationship | — | Optional | — | — | USD target paths for windings |
| `motor:phaseCount` | int | — | Optional | — | — | Phase count |
| `motor:Ld` | double | H | Optional | — | — | Ld |
| `motor:Lq` | double | H | Optional | — | — | Lq |
| `motor:lambdaPM` | double | Wb | Optional | — | — | Lambda pm |

### CircuitBranchAPI

| Field | USD type | Unit | Presence | Solve reader | Allowed tokens | Meaning |
|---|---|---|---|---|---|---|
| `circuit:capacitance` | double | F | Optional | — | — | Capacitance |
| `circuit:initialVoltage` | double | V | Optional | — | — | Capacitor voltage, positive node minus negative node, held in the stationary start solution. Defaults to zero; current may be nonzero. |
| `circuit:voltageAmplitude` | double | V | Optional | — | — | Voltage amplitude |
| `circuit:currentAmplitude` | double | A | Optional | — | — | Positive current crosses a current_source from its positive node to its negative node, where it enters the rest of the circuit. |
| `circuit:sourceTimeEvaluation` | token | — | Optional | — | `step_midpoint`, `step_end`, `step_mean` | Per-step evaluation of an independent circuit source. |
| `circuit:timeFunction` | relationship | — | Optional | — | — | Time function multiplying the source amplitude |
| `circuit:winding` | relationship | — | Optional | — | — | Winding connected in this branch |
| `circuit:saturationCurrent` | double | A | Optional | — | — | Saturation current |
| `circuit:idealityFactor` | double | — | Optional | — | — | Ideality factor |
| `circuit:junctionTemperature` | double | K | Optional | — | — | Junction temperature |
| `circuit:switchTable` | relationship | — | Optional | — | — | USD target paths for switch Table |
| `circuit:switchAnglePeriod` | double | rad | Optional | — | — | Switch angle period |
| `circuit:offResistance` | double | Ohm | Optional | — | — | Off resistance |
| `circuit:kind` | token | — | Optional | — | `winding`, `current_source`, `voltage_source`, `diode`, `switch`, `resistor`, `capacitor`, `inductor`, `custom_source` | Source model element classification |
| `circuit:positiveNode` | relationship | — | Optional | — | — | USD target paths for positive Node |
| `circuit:negativeNode` | relationship | — | Optional | — | — | USD target paths for negative Node |
| `circuit:region` | relationship | — | Optional | — | — | Physical region associated with the branch |
| `circuit:source` | relationship | — | Optional | — | — | Excitation source associated with the branch |
| `circuit:resistance` | double | — | Optional | — | — | Resistance |
| `circuit:inductance` | double | — | Optional | — | — | Inductance |
| `circuit:voltage` | relationship | — | Optional | — | — | Branch voltage description |

### WindingAPI

| Field | USD type | Unit | Presence | Solve reader | Allowed tokens | Meaning |
|---|---|---|---|---|---|---|
| `winding:drawnGroupCount` | int | — | Optional | — | — | Drawn group count |
| `winding:signs` | int[] | — | Optional | — | — | Flux linkage signs in source order, defaulting to +1 |
| `winding:seriesCount` | int | — | Optional | — | — | Series count |
| `winding:parallelCount` | int | — | Optional | — | — | Parallel count |
| `winding:resistance` | double | Ohm | Optional | — | — | Resistance |
| `winding:resistanceBasis` | token | — | Optional | — | `drawn_section`, `assembled_winding` | Resistance basis |
| `winding:phase` | string | — | Optional | — | — | Phase |
| `winding:sources` | relationship | — | Optional | — | — | Ordered coil sources carrying the series group current |
| `winding:terminals` | relationship | — | Optional | — | — | USD target paths for terminals |

### OpenBoundaryAPI

| Field | USD type | Unit | Presence | Solve reader | Allowed tokens | Meaning |
|---|---|---|---|---|---|---|
| `openBoundary:method` | token | — | Required with block | All record routes | `kelvin`, `shell_transform` | Exterior-domain mapping selected for the analysis |
| `openBoundary:center` | double3 | m | Required with block | All record routes | — | World-space centre of the open-boundary sphere |
| `openBoundary:innerRadius` | double | m | Required with block | All record routes | — | Radius enclosing the bounded physical domain |
| `openBoundary:outerRadius` | double | m | Required for shell transform | All record routes | — | Radius of the exterior surface of the transformed shell |
| `openBoundary:airRegion` | relationship | — | Optional | All record routes | — | Physical air region inside the interface |
| `openBoundary:shellRegion` | relationship | — | Optional | All record routes | — | Region representing the transformed exterior |
| `openBoundary:outerBoundary` | relationship | — | Optional | All record routes | — | Selection identifying the exterior boundary |

### ImportedStateAPI

| Field | USD type | Unit | Presence | Solve reader | Allowed tokens | Meaning |
|---|---|---|---|---|---|---|
| `importedState:study` | relationship | — | Required | Refuses stage | — | USD target paths for study |
| `importedState:quantity` | token | — | Required | Refuses stage | `displacement`, `volumetric_heating`, `temperature`, `pressure`, `velocity` | Quantity |
| `importedState:role` | token | — | Required | Refuses stage | `deformed_geometry`, `load`, `initial_value`, `frozen_field` | Role |
| `importedState:field` | relationship | — | Required for load or initial value | Refuses stage | — | USD target paths for field |
| `importedState:regions` | relationship | — | Exclusive with supports | Refuses stage | — | USD target paths for regions |
| `importedState:supports` | relationship | — | Exclusive with regions | Refuses stage | — | USD target paths for supports |
| `importedState:location` | token | — | Required with values | Refuses stage | `node`, `element` | Location |
| `importedState:values` | asset | — | Exclusive with sourceStudy | Refuses stage | — | Values |
| `importedState:valuesSha256` | string | — | Required with values | Refuses stage | — | Values sha256 |
| `importedState:valuesMeshSha256` | string | — | Required with values | Refuses stage | — | Values mesh sha256 |
| `importedState:sourceStudy` | relationship | — | Exclusive with values | Refuses stage | — | USD target paths for source Study |
| `importedState:sourceTime` | double | s | Required for transient source study | Refuses stage | — | Source time |

### PlasticMaterialAPI

| Field | USD type | Unit | Presence | Solve reader | Allowed tokens | Meaning |
|---|---|---|---|---|---|---|
| `plastic:hardeningTables` | relationship | — | Optional | — | — | USD target paths for hardening Tables |
| `plastic:hardeningTemperatures` | double[] | K | Optional | — | — | Hardening temperatures |
| `plastic:kinematicModel` | token | — | Optional | — | `accumulated_strain_modulus` | Kinematic model |
| `plastic:hardeningTemperatureExtrapolation` | token | — | Optional | — | `constant`, `linear_nearest_two_tables` | Hardening temperature extrapolation |
| `plastic:hardeningTemperatureInterpolation` | token | — | Optional | — | `linear_at_equal_plastic_strain` | Hardening temperature interpolation |
| `plastic:law` | token | — | Required with PlasticMaterialAPI | — | `bilinear_isotropic`, `multilinear_isotropic`, `multilinear_kinematic` | Law |
| `plastic:yieldFunction` | token | — | Required with PlasticMaterialAPI | — | `von_mises` | Yield function |
| `plastic:initialYieldStress` | double | Pa | Required with PlasticMaterialAPI | — | — | Initial yield stress |
| `plastic:isotropicHardeningModulus` | double | Pa | Required with PlasticMaterialAPI | — | — | Isotropic hardening modulus |
| `plastic:stressStrainMeasure` | token | — | Required with PlasticMaterialAPI | — | `true`, `engineering` | Stress strain measure |

### ConductorGroupAPI

| Field | USD type | Unit | Presence | Solve reader | Allowed tokens | Meaning |
|---|---|---|---|---|---|---|
| `conductor:regions` | relationship | — | Optional | — | — | USD target paths for regions |
| `conductor:netCurrent` | token | — | Optional | — | `zero`, `unconstrained` | Net current |
| `conductor:joinedAcross` | relationship | — | Optional | — | — | USD target paths for joined Across |

### IncidentWaveAPI

| Field | USD type | Unit | Presence | Solve reader | Allowed tokens | Meaning |
|---|---|---|---|---|---|---|
| `incidentWave:field` | relationship | — | Optional | — | — | USD target paths for field |
| `incidentWave:kind` | token | — | Optional | — | `plane` | Kind |
| `incidentWave:evaluation` | token | — | Optional | — | `nodal_interpolation` | Evaluation |
| `incidentWave:pressureAmplitude` | double | Pa | Optional | — | — | Pressure amplitude |
| `incidentWave:phase` | double | rad | Optional | — | — | Phase |
| `incidentWave:direction` | double3 | — | Optional | — | — | Direction |
| `incidentWave:phaseOrigin` | double3 | m | Optional | — | — | Phase origin |
