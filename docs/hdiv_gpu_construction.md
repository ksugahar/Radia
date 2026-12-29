# HDiv resident GPU construction

Status: implementation design. The current public workflow still constructs
its charge Gram on the CPU and exports leaves. The private affine-TET input
preparation is a first seam, not device assembly or performance qualification.

## Ownership and supported first route

NGSolve owns HDiv spaces, orientation, Piola maps, geometry, FE assembly and
quadrature semantics. Radia owns the charge Green operator, compression and
resident material solve. The first device-construction route targets affine
pure tetrahedra, HDiv orders 1 and 2, without live mesh deformation or images.
Unsupported geometry must raise before device allocation; no CPU construction
fallback is permitted for a selected device-build route. Keep the current
DOF, charge, element, workspace and reserve guards.

The receipt-checked mesh snapshot remains the sole input to workflow-owned
FE staging. Do not reopen mutable caller files after checking their bytes.

## Preserve the actual CPU entry contract

`_flat_tet_charge_inputs` preserves charge numbering, the NG charge map,
geometry, and separate near, inner and low-order far rules from the existing
CPU builder. The private GPU preparation uses the current workflow defaults;
it must not silently substitute the nonlinear builder's different defaults.

For supported affine polynomial charges, CPU `PhiInner` selects analytic
moments for volume degree <= 2 and surface degree <= 3. The near entry integrates
that potential over the target rule. The far entry uses the existing low-rule
double quadrature and geometric separation criterion. Preserve ordered symmetric
averaging and diagonal normalization. The existing curved CUDA entry kernel
is therefore not an unconditional replacement: it has no equivalent flat
near/far dispatch. Merely carrying inner-rule arrays does not mean this CPU
route executes a Duffy/subtraction rule for these supported polynomial degrees.

Reuse the shared affine analytic moment kernels after checking vertex/reference
conventions against the CPU route. Audit mapping, target weights, far product,
separation and symmetry independently. Fixed constant-charge assembly is not
a substitute for the order-1/2 polynomial charge basis.

## Device data path

1. Stage NG-owned charge mapping and geometry once, retaining original numbering.
2. Generate the HACApK block frame and permutation without evaluating coefficients.
   Existing pre-fill admission borrows unfilled leaves; a durable frame export
   must also bind the control/permutation lifetime and copy metadata safely.
3. Upload geometry, rules, sparse maps and frame metadata once. Compute diagonal
   normalization and matrix coefficients on device.
4. Construct compressed factors on device. Keep pivot rows, columns and factors
   resident. CPU-side ACA calling a GPU entry oracle and receiving coefficient
   arrays is an intermediate route, not resident GPU compression.
5. Retain coefficients, factors, reference mass, material maps, preconditioner and
   solver workspace across nonlinear iterations. Transfer convergence scalars
   and explicitly requested final outputs rather than repeated full states.

A new explicit device constructor must consume a validated owned payload,
fail before publishing partially initialized owners, and support deterministic
close and exception cleanup. It must not reuse the leaf-upload constructor by
first creating CPU coefficient arrays.

## Shared compilation boundary

Compile Radia-owned CUDA with nvcc and package the same compiled objects in a
CMake STATIC numerical archive. Python/nanobind is the first development and
qualification gateway. The present MEX gateway links the same archive. The next
one is built with `mexcuda` from the same source and can take `gpuArray`. NG staging remains host C++, outside the CUDA unit.

Keep creation/destruction and diagnostics inside each linked gateway module;
do not exchange native handles between gateways. Static linking shares the
compiled numerical implementation, not process state. A runtime DLL and generic
opaque ABI are not required by this design. The current child adds the static
archive and provenance seam only; a MEX consumer and device constructor are
still separate work, not certified here.

Bind exact source, compiler/CRT, architectures and object/archive hashes. The
archive is a build artifact, not a wheel payload or a new runtime dependency.
Missing/invalid artifacts fail explicitly. Preserve the existing runtime,
packaging, fault/lifecycle and numerical checks.

## Bundled Windows CUDA SDK layout

The selected MATLAB-bundled nvcc uses its own CICC/profile configuration, while
libdevice is located in the MATLAB binary directory. Pass that directory
explicitly using nvcc's documented `--libdevice-directory` option. Require the
bundled compiler, profile, CICC, libdevice and matching-version CUDA header;
record their paths/hashes privately and reject SDK changes during the build.
Do not select another toolkit via PATH or
environment fallback. The profile is retained; a broader profile bypass requires
separate compile evidence. Source fixtures do not certify this invocation.

NVIDIA documents the option in its [CUDA 12.8 compiler driver manual](https://docs.nvidia.com/cuda/archive/12.8.0/cuda-compiler-driver-nvcc/index.html).

## Memory accounting and measurements

Admit the maximum simultaneously live bytes, including geometry/rules,
coefficient/factor capacity, sparse maps and transposes, compression scratch,
preconditioner, solver vectors, and library/graph resources. Account separately
for construction and solve peaks and preserve the existing device reserve.
A matrix fitting in memory does not imply the complete workflow fits or is fast.

Record host FE preparation, H2D input, GPU construction, compression,
preconditioner, solve, D2H result, and end-to-end times. Use stream events for
GPU stages and wall time for complete workflows; distinguish cold/warm runs.
Record transfer bytes/counts, live/peak/closed owned device bytes and device-wide
free-memory observations separately. Do not sum overlapping intervals or
attribute another process's allocations to this owner.

## Precision

`Precision="fp32"` is the default of `PreparedHDivLinear`, `PreparedHDivNonlinear` and the
GPU `LatticeChargeGram`; `Precision="fp64"` computes everything in FP64. The CPU route is FP64.

| Mesh | FP32 | FP64 |
| --- | --- | --- |
| Pure HEX | pair products, matrix coefficients | sums, inner products, right-hand side, material state |
| Pure TET with ACA | matrix tiles and selected quadrature terms | sensitive integrals, sums and inner products |
| Lattice FFT | charge action inside CG | true-residual correction |

FP32 requires ACA on pure HEX or pure TET for prepared non-lattice solves. Mixed meshes,
dense Gram and `gram_compression="hca"` require `Precision="fp64"`, as do order 1 HEX
meshes with flat elements, gaps beyond a
length ratio of 5 or contacts over a part of a face. These raise and name
`Precision="fp64"`; the precision never changes by itself. `Field` has its own
`Precision` with default `"fp64"`, and `FieldGradient` is always FP64.

The preconditioner for saturated iron (`preconditioner="patch"`) is not available on the GPU for meshes
with tetrahedra yet. Strongly saturated order 2 tetrahedra therefore take long there: use the CPU
`radia.Solve` for them.

`FieldSource(x)` returns a solved state for the CPU field functions, such as
`radia.FieldDerivatives` and beam tracking.

## Images

`PreparedHDivLinear` and `PreparedHDivNonlinear` take `image`, `image_cyclic`,
`image_cyclic_alternating` and, on pure HEX, `cyclic_periodic_boundaries`. The
terms cross as 72-byte rows of mask, sign and angle, recorded in the byte ledger,
and the device folds them into each Gram entry and field row; no matrix crosses.
An image list must be closed under inversion with equal signs and holds at most
63 images; a list that is not, a mask 0 with angle 0, and a family or mesh with no
route raise before device allocation.

One direction of a pair under one image is one pair of the explicit copies. Each
direction takes the rule of its own distance, so a rotation that brings one
direction into contact at the seam and leaves the other far is integrated as the
ring would be. The compressed route is admissible only when every image of the
column cluster is admissible.

The connected sector takes the `Compress(Periodic(HDiv))` numbering and the
orientation of the periodic wrapper as non-matrix inputs. Its paired faces carry
no charge. It refuses a mesh numbering on which the wrapper ties no DOF. The
limits of the device image tests and validations are PROPOSED, not adopted.

The curved TET sector at its seam has no CPU reference: the CPU route takes a far
rule for those touching pairs. Its entries are held against a connected ring with
shared seam vertices on the same device route, read from stored P2 meshes. A loaded
mesh with no geometry must not be curved after an OCC mesh in the same process:
`Curve(2)` projects its boundary edges onto that stale geometry.

The CPU typed route refuses images, so a mixed sector is held against the dense CPU
equation folded from the entries of its explicit copies. That route integrates a
pair of two hosts from one side, so the copies of one explicit solve differ from
each other and the subspace equation is one row of that matrix, not its mean; the
distance to the explicit solve is first order in that one-sided rule.

## Qualification

The device flat Gram applies the same affine P1 self/touching rule as the CPU
`ChargeGram`. A direct pair is graded when both hosts carry only cell-constant
or face-degree-at-most-one charges and share a vertex with bitwise-equal
coordinates; well-separated pairs are tested first, as on the CPU. Graded
entries use the shared `pairEntry` arithmetic, instantiated with production
CPU potentials on the host and production device potentials in CUDA; other
near pairs keep the analytic moment potentials on the outer rule. Curved
geometry and mixed hex/wedge/polyhedral routes are outside the flat device
domain and fail before construction. For linear faces the charge
monomial is `A + gradient . (x - center)` in the triangle's own reference
vertex frame; NGSolve retains ownership of the FE/Piola/orientation map and
the charge map B. A reference-vertex permutation changes the polynomial basis
and cannot be tested by moving vertices without transforming the charge.
Shared arithmetic does not make the CPU and GPU entries bitwise identical.
The private `_diagnostic_flat_charge_entries` returns raw device entries for
explicit charge pairs from a fresh preparation, for comparison with the CPU
`ChargeGram.entry`; pairs and values cross, no matrix does, and it is never on
the construction path.

Compare against the independent CPU entry/solve route using identical inputs
and existing adopted numerical criteria. Include near/self, separated pairs,
polynomial order, permutations and geometry rejection controls. Inject failures
at construction/allocation/publication and verify cleanup and no CPU fallback.
Keep Python/MEX same-kernel bitwise parity distinct from CPU/GPU tolerance checks.
Source tests or import/compile success do not certify numerical GPU acceptance.
Scaling and speed require measured end-to-end evidence; timings are diagnostic.
