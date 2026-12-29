# Changelog

## Unreleased

- Region and boundary selectors now match whole mesh labels. Check these changes in scripts written for 5.8.1:
  - `kelvin_mats` defaults to `"kelvin.*"`. An exterior region named `air_Kelvin` needs `kelvin_mats=("air_Kelvin",)`. `kelvin_match_exact` is removed; use `radia.exact_pattern((label,))`.
  - `BuildMaterialCoefficientFunction` takes `outer_pattern`, with the default `"outer.*"`, instead of `outer_keyword`. A region named `air_outer` needs `outer_pattern="air_outer"`.
  - A region or boundary selector, including a default, that matches nothing raises. Unmatched keys in a dictionary of materials are still ignored. Pass `dirichlet_bbnd=""` to `SolveReducedVectorPotentialKelvin` for a mesh without a `GND` edge.
  - Boundary strings such as `"left|right"` are now patterns everywhere, so characters such as `.` and `+` in a label need `radia.exact_pattern`.
  - With `image_cyclic` and `cyclic_periodic_boundaries`, every boundary whose name starts with `periodic_` or `cyclic_` must belong to the pair. Rename other surfaces.
  - In a dictionary of materials, a key that is a mesh label is taken literally. Any other key is a pattern, and later entries win.
- The uncapped CUDA Newton solver uses the directly computed energy change to accept a step. Prepared Python solves continue to use their existing rule.

- H-matrix build failures raise Python exceptions and release partial matrices.
- PEEC builders raise on invalid segment geometry before assembling inductance or generating face panels.
- Correct B and M at conforming interfaces between magnetized tetrahedra, hexahedra, prisms and pyramids. A point on a shared face, edge or vertex now gets the field of the joined body, and a point on the outer surface of a magnet gets the mean of both sides. Coordinates below 1e-60 m count as zero when the side of a face is decided.

## 6.0.0

Radia 6.0.0 needs the Netgen/NGSolve r24 pair and builds its native bindings with nanobind. The prepared HDiv GPU solves use FP32 matrices with FP64 sums by default, and take hexahedral sectors with rotation images. Lie maps go up to order 6 without the paraxial approximation. This version also corrects results that earlier versions returned without an error: read the next sections before you reuse stored results.

Experimental, with no adopted accuracy criterion yet: `radia.hddm`, and `radia.beam.LieMapFromField`, whose maps depend on the derivatives of the solved field. Check its `compare_steps` and derivative diagnostics.

### Results to check from versions up to 5.8.1

- Recalculate results from `SolveReducedVectorPotentialKelvin` when the exterior region was named `kelvin_exterior` and you used the default `kelvin_mats`. In 5.8.1 the exterior source load was omitted and the reduced solution was exactly zero. Passing `kelvin_mats=("kelvin_exterior",)` avoids this in 5.8.1. On the finest manufactured sphere, the centre field error fell from 1.192 to 0.000000331 in normalized field units.

These results can be wrong, and those versions gave no error or warning. Recalculate them.

- **Surface current and loss from order-2 and order-3 FEM surface-impedance solves:** the tangential approximation omitted higher-order gradients and could leave the surface current converging at first order. Recalculate stored surface currents, losses and thermal loads derived from these solves.

- **Line integrals** (`radia.IntegrateField`): B was returned as the integral of H, without the factor mu0. With coils, H was wrong too.
- **Forces** (`radia.Force` on a `radia.ForceSurface`): the integration stopped too early. With a coil the force could be off by tens of percent or more. Between magnets it could be off by more than 10 % on a surface close to a magnet.
- **B inside mirror or rotation images** of solved soft iron (`image`, `image_cyclic`): the magnetization was missing. H was right. B just outside the iron surface, within about 1e-4 element lengths, wrongly included the magnetization.
- **Vector potential of soft iron solved with mirror or rotation images:** `radia.FieldCoefficient(solution, "a")`, for the result of `radia.Solve` with `image` or `image_cyclic`, left out the iron of the images. In two compared cases A was off by 74 % and 114 %. Beam tracking and other results that use this A are affected. H and B are not.
- **Solved soft iron that was moved, changed, copied or placed in another Compound**: `radia.Field` returned the field of the old state, or a coarser field from one constant magnetization per element. A source added to the Compound after the solve was missing.
- **`CanonicalHCurlElement` and `CanonicalHCurlChain` with a reference curvature that changes along the orbit:** the vacuum equations lacked the terms with the slope of the curvature, so an exact vacuum field could not be represented exactly. In a test with a strong slope the fit error of a uniform field of 0.375 T was 3e-3 T; it is now below 1e-12 T. A constant curvature is not affected.
- **Scalar potential of some sources** (confirmed in 5.8.1): racetrack coils, straight `CoilBuilder` segments, box currents and filament currents gave an incomplete or incorrect scalar potential. Cylindrical and other round magnets built from extruded polygons, and `BackgroundField`, gave zero. These requests now raise. Recompute the results from the magnetic field strength or the vector potential.
- **Callable background fields** (confirmed in 5.8.1): a callback that raised or returned an array or the wrong number of values counted as zero applied field. Field evaluations and solves only printed a message to standard error. Check the callback return value and rerun affected fields and solves.
- **`radia.ams.AMSSolver.Solve` with nonzero values in constrained entries of the solution vector** (confirmed in 5.8.1): the free entries were solved as if these values were zero, and the result still said `converged`. Example: for the matrix [[2, 1], [1, 2]], right-hand side 0.3 in the free row and the constrained value 2, the free entry was 0.15 instead of -0.85. Results with zero constrained values are not affected.
- **`radia.ams.GMRESSolver`** (confirmed in 5.8.1): it returned without an error when it reached `maxiter`, when rounding kept the residual above `tol`, and with a zero solution when the norm of the right-hand side was below 1e-30. Compute the residual of stored solutions with the system matrix. The solver now raises when it misses the tolerance.
- **`radia.ams.COCRSolver`** (confirmed in 5.8.1): convergence was judged by the updated residual, not by the one of the returned solution. For nearly singular matrices it returned solutions above the tolerance: 7e-7 at a tolerance of 1e-8 in a matrix with a condition number of about 4e10. In the tested eddy-current problems the returned solutions met the tolerance. The solver now checks the residual with the matrix and raises when it misses the tolerance.
- **`radia.ams` solvers with the same vector for right-hand side and solution** (confirmed in 5.8.1): `COCRSolver`, `GMRESSolver` and `NativePCG` returned zero without an error. The usual form `x.data = inverse * b` with two vectors is not affected.
- **Linear solves of soft iron (`radia.Solve` with `mu_r`) on curved elements, and on hexahedra and wedges with a non-affine shape** (confirmed in 5.8.1): the mass matrix was integrated with too few points. Curved tetrahedra change most: for a half ball of 75 tetrahedra (order 1, `mu_r=500`) M was off by 0.7 %, H in the iron by 0.024 % and the total field at five points in and near the iron by 0.0025 %. For the hexahedra of a ring sector (order 1) the differences were 3e-6, 1.4e-4 and 1.4e-5 relative. Tetrahedra with flat faces, parallelepipeds and solves with a B-H table are not affected. Recalculate linear results on curved elements.
- **Saturated solves with a B-H table:** the tolerance limited the residual and the energy gap, not the error of M at a point that is held at saturation. In small test problems with a known answer, M at such points was off by up to 1.5e-4 of the saturation magnetization at the tolerance 1e-6, and by more with very uneven weights. The error can be larger when the load changes in small steps. In six compared solves of small saturated meshes, M changed by at most 2.4e-4 and the field outside by at most 5e-6. No wrong result on a practical model is known. The new solver checks every such point.

- **Interior conductor vector Foster modes** (`BulkFosterVectorViaEigen`): earlier releases returned incorrect decay times and residues for the zero-tangential-potential conductor model. Recalculate stored results derived from this spectrum.

### Results to check from 5.5.0 to 5.8.1

- **Potentials of rectangular-section arc currents:** the vector potential in `radia.Field` and `radia.FieldCoefficient` and the scalar potential in `radia.Field` were inaccurate without an error or a warning. In the compared partial arcs the error was up to about 3 % for the vector potential and up to about 11 % for the scalar potential, and 0.34 % for the scalar potential near the tested full ring.
  - Affected: the vector potential of arc currents and the swept-sector solid-angle contribution to the scalar potential. Results computed from those potentials are affected, including results for coils assembled from arcs. The scalar potential is available for full rings and for arcs that close into a ring around one axis. In one compared case with a coil inside a Kelvin sphere the energy changed by 5 %.
  - Not affected: the magnetic field B of the arcs.
  - Recalculate results that use these potentials of arc coils.

### Results to check from 5.5.3 to 5.8.1

- **Beam maps on curved references:** map terms from second order were wrong for curved references with gradient or higher multipoles.
  - Affected: `CanonicalBodyHamiltonianJet`, `CanonicalBodyHamiltonianRightHandSide`, `ThirdOrderLieMapFromMultipoles`, `FourthOrderLieMapFromMultipoles`, and the Lie objectives, material inverse pipelines, optimizers and canonical trackers that use them.
  - Recalculate these maps.
- **Sampled-field and Taylor maps:** from second order, curved references with field gradients and fields with a longitudinal component could give incorrect map coefficients. The Taylor builders also used paraxial chromatic terms.
  - Affected: `PropagateGridFunctionMultipoleMap`, `PropagateHCurlGridFunctionMultipoleMap`, `FourthOrderLieMapFromTrackedOrbit` and its convergence and tracking helpers, and `SecondOrderTaylorMapFromMultipoles` and `ThirdOrderTaylorMapFromMultipoles` with their objectives, reachability certificates, section optics and FFAG optimization pipelines.

### Upgrading

- `radia.Field` of solved soft iron raises unless the points have shape `(3,)` or `(N, 3)`, as for the other sources.
- The scalar-potential solvers raise for a B-H table with neighbouring H values closer than 1e-9 of their size.
- `BackgroundField` raises on callback errors and invalid return values, complex components included. Three-component arrays are accepted. Requests for vector potential require an `"A"` entry. Requests for scalar potential from a callable background field or an analytic extrusion raise.
- Scalar-potential requests for straight current conductors, including racetrack coils and compounds containing straight conductors, now raise an error. Use `'h'` for the magnetic field strength or `'a'` for the vector potential.
- Require the Netgen/NGSolve r24 pair (6.2.2608.post2005) and use nanobind for the native Python bindings. Pickles from older Radia releases cannot be read. Native bindings reject None and incompatible objects where an NGSolve or Netgen object is required.
- `radia.ams.COCRSolver` and `radia.ams.GMRESSolver` raise when rounding keeps the residual above `tol`. Then use a larger `tol` that your problem allows, or a direct solver. The output vector holds the last iterate.
- Complex input to `radia.Field` raises an error instead of discarding the imaginary part with a warning.
- `DesignOrbit`, `PeriodicDesignOrbit` and the FFAG closed-orbit functions record the charge sign in `PlanarDesignOrbit.charge_sign`. The transfer-map, Lie-map and tracking functions now raise `ValueError` when this sign and their `curvature_sign` or particle charge disagree. An orbit recovered with the FFAG default sign needs `curvature_sign=-1` there; the default of `+1` was accepted before and bent the particle the wrong way. Orbits built without `charge_sign` work as before.
- The beam, accelerator and FFAG functions accept only `curvature_sign` +1 or -1 and raise `ValueError` for any other value. A larger value scaled the solved orbit without changing the recorded magnetic rigidity.
- The prepared HDiv GPU solves and the GPU lattice charge Gram now use `Precision="fp32"` by default. The CPU stays in FP64.
  - HEX meshes: ordinary pair products and the matrix use FP32 with ACA. Affine and curved tetrahedral ACA uses FP32 matrix tiles and selected FP32 quadrature terms, retaining FP64 for sensitive integrals. Pure tetrahedral meshes support the patch preconditioner. Dense tetrahedral and mixed GPU solves now require explicit `Precision="fp64"`. Sums and inner products are always FP64. `Field` and `FieldGradient` stay in FP64 by default.
  - Results without the option can change slightly. In the tested cases, GPU FP32 results and CPU FP64 references differed by less than 1e-4 (linear) and 1e-3 (nonlinear) in the magnetization and by less than 1e-5 in B, relative.
  - To request FP64 products and storage, pass `Precision="fp64"`.
  - These inputs worked without the option and now raise until `Precision="fp64"` is given: order 1 HEX meshes with flat elements, gaps beyond a length ratio of 5 or contacts over a part of a face; pure HEX meshes with `gram_compression="dense"`; dense tetrahedral meshes; all mixed meshes; `gram_compression="hca"`.
- `radia.Solve` raises when `image_cyclic` is not an integer or `image_cyclic_alternating` is given without it. Before, 4.9 was solved as 4 and the lone alternating flag was ignored.
- The prepared HDiv GPU solves report the precision of the near pair products and of the matrix as `arithmetic` in the result and the statistics.
- Order 2 solves on mixed meshes of hexahedra, pyramids and tetrahedra use more integration points for touching and near elements, on CPU and GPU. In a small nonlinear test case with warped hexahedra, the relative difference in B from a much finer rule falls from 1.2e-4 to 7e-6, and CPU and GPU agree within 2e-7. Building the charge matrix on the CPU takes longer, about two to three times in the tested cases. Order 1 and meshes of one element type do not change.
- Known property of the saturated solve on the CPU and the GPU: |M| is held at or below the saturation value at the integration points of the material law. Between them, in particular at the corners of order 2 elements, |M| can be above it.
- The licence expression now lists LGPL-2.1-only for the Cubit-to-Netgen conversion, which earlier wheels already contained, and LGPL-2.1-or-later for sorting code in the new HDDM extension.

### Changes

- Batched HDiv mass-Riesz CG reports the failing row and true residual after a repeated breakdown.
- HDiv block PCG deflates dependent directions and raises with the unfinished rows and their true residuals if it reaches its iteration limit.

- Mixed Omega solves with CG and a condensed matching trace (`linear_solver="cg", condense_matching_trace=True`, and `cg_preconditioner="h1amg"` or `"bddc_h1amg"` on the CPU) no longer stop with "did not converge", which happened at random on small meshes and in every compared run on finer ones. The H1 AMG of NGSolve left out single unknowns; Radia now uses its own AMG there. Earlier versions raised an error in these cases and did not return the inaccurate solution.
- The stream coil CLI runs again with its default options. It uses the method `aca_qr_tsvd`; the numbers 2 and 3 are no longer accepted.
- Coil design with a stream function no longer stops with an error when the compression of the field operator slightly disturbs the constant potential. The original operator is checked instead.
- Greedy coil design applies the connector weight also to the length of the connections when it chooses their order and position.
- Experimental HDDM solver for linear, current-driven complex HCurl eddy-current problems. Import it with `from radia.hddm import HDDM`. Supports orders up to 3 in one process on Windows and Linux.
- `radia.ams.HighOrderAMS` solver for complex symmetric HCurl eddy-current volume forms of orders 1–3 on tetrahedra and prisms, with sectorial material terms and finite scalar complex right-hand sides. It meets the adopted analytic slab criterion at orders 1–3 with conductor gradients. For eddy currents at order 2 or 3, keep the gradients in conductors with `gradientdomains` by default. A space with `nograds=True` is faster, but the current density in a conductor then converges at first order in the element size at every polynomial order.
- `radia.ams.AMSSolver` used as an inverse (`inverse * b`, or inside another operator) returned the last iterate without an error when it did not converge. It now raises with the iteration count and the true residual. `Solve` still returns its result object with `converged`.
- At very tight tolerances, the COCR solver in `radia.ams.HighOrderAMS` could raise, or run to its iteration limit, when rounding stopped the solution from changing. It now recomputes the true residual and restarts if that residual has improved and the requested tolerance is still unmet.
- Add `radia.meshed_current.CorrectCoilCurrent`. It makes a given coil current density consistent for curl-curl solvers, also in coils cut by symmetry planes, and in curved or mixed elements. It reports the part it removes and raises when this part is large. Coils that the mesh does not follow are accepted when the integration points resolve them, with a warning when a finer rule differs by more than 0.1 %. A layer so thin that it lies between all integration points is not always detected: compare the ampere turns.
- Fix the arc potentials and the beam maps named above.
- Sampled-field maps use canonical `py`, which includes the normalized axial-gauge vector potential. The fit samples 25 points per plane instead of 9. Reports include `field_taylor_t_per_m_power` and `reference_vertical_force_residual_per_m`. The latter gives the omitted constant vertical force per segment, positive toward increasing mechanical `py`. `FourthOrderLieMapFromTrackedOrbit` clips terms of the new fit below its noise.
- Add `radia.beam.LieMap`: the transfer map of a static field about a curved design orbit from the transverse Taylor coefficients of B, at a selectable order from 1 to 6. It uses the exact Hamiltonian without the paraxial approximation and no derivative along the orbit. Maps evaluate as polynomials (`Evaluate`), track symplectically (`Track`) and combine with `@`.
- Experimental: build order-one through order-six Lie maps from solved magnets and planar reference orbits with `radia.beam.LieMapFromField`. The result retains the transverse field Taylor coefficients and derivative diagnostics. A supplied orbit is tracked once from its entrance and compared at every station. `compare_steps=True` returns the change of the map with twice the steps.
- The periodic closed-orbit search tracks its trial orbits together and stops when the orbit cannot reach the exit plane or the residual stops decreasing.
- `radia.IntegrateField` and `radia.Force` now integrate `radia.Field` adaptively, also through magnets and with solved soft iron. They raise if the integral does not converge, and a line integral raises if the path touches a line current.
- Add `radia.FieldDerivatives`: the field and its derivatives through a chosen order at points in the air, for example along a reference orbit. For solved iron the kernel of the charges is differentiated, through order 7. The other sources are sampled on a small sphere around each point, and `uncertainty` gives the scatter of the samples in each derivative: enlarge the sphere if it is not small. It does not contain the error of the field calculation itself.
- Expand far charges of every element family, and groups of them, in `radia.Field` of solved iron and in its gradient. The cost of many points on large meshes grows much more slowly with the number of elements. The values change by less than 1e-7.
- Remove the unused native entry points `_planar_cone`, `_hdiv_cone` and `RadFldShimSig`.
- Remove the old native line integral and force code. `radia.IntegrateField` and `radia.Force` do not use it.
- `radia.SetFieldPrecision` with numbers takes four values, for B, A, trajectory coordinate and trajectory angle. The options `PrcBInt`, `PrcForce`, `PrcTorque` and `PrcEnergy` are gone, because nothing reads them.
- `radia.Field` of a Compound now sums the solution of each soft iron and the field of every other object in it, at any depth. The magnetization of the iron stays as solved: solve again, with all irons and sources in one Compound, to include their effect on each other. `radia.Field` also accepts a 3D or planar `radia.SoftIron`.
- Changing solved soft iron now raises until it is valid again:
  - Moved, rotated or mirrored, or given another element material: build `radia.SoftIron` from a mesh at the new position, or with the new material, and solve it.
  - Copied, or given another element magnetization: solve it.
- `radia.FieldCoefficient` of a Compound with solved soft iron now uses the solution for H, and raises for B, A, M and the scalar potential.
- `radia.ExportFieldSources` and the `KelvinRadia...` coefficients raise for solved soft iron: use `radia.Field` or `radia.FieldCoefficient`. `radia.Solve` raises for soft iron inside a nested Compound, which it used to leave out.
- Compute the field of warped HEX, prism and mixed meshes with one integration kernel on CPU and GPU. Inside the iron it is about 2 to 7 times faster on the CPU in the compared cases, and the values change by less than 1e-7. For prism meshes, targets outside the iron and within about one element length can take up to about 1.6 times as long.
- Add the field gradient inside the iron for HEX, prism and mixed meshes. It raises on the surface of the iron and on a face where the charge density jumps by more than the tolerance of 1e-7.
- Targets nearer to a charged face than about 1e-12 of the size of the element, or about 2e-15 of their distance from the origin, raise. The limit was about 1e-9.
- Add `FieldGradient` to the prepared GPU solves, for HEX and mixed meshes in FP64.
- `image_cyclic` also combines with a `+x` or `+y` mirror that halves the sector, alone or with `-z`, on the CPU and the GPU. A quarter of one magnet then represents a ring of separate magnets. Iron that reaches the next mirror plane of the ring raises, and so does a curved face too close to that plane to tell.
- Add `FieldSource` to the prepared GPU solves. It turns a solved state into a source for the CPU field functions, such as `radia.FieldDerivatives` and beam tracking.
- Order 1 HEX meshes take `Precision="fp32"` on the GPU. Flat elements, gaps beyond a length ratio of 5 and contacts over a part of a face raise: use FP64 or order 2 there.
- Build the matrix of order 1 HEX meshes with flat elements about 1.5 to 2.5 times faster on the CPU, with the same rule and the same values to rounding.
- Build the matrix of distorted HEX meshes faster on the CPU, with the same rules: about 18 times at order 1 (216 elements) and 1.4 times at order 2 (125 elements) in the compared cases.
- The pair rules of the HEX charge Gram take at most 16 points per dimension. Remove the diagnostic variable `RADIA_HDIV_HEX_GLPAIR_W_N`.
- Fix the gradient of flat TET meshes on such faces: it raises instead of returning a value.
- Solve saturated soft iron with a proximal augmented Lagrangian Newton method, on CPU and GPU. Order 2 TET and prism meshes with sharp corners that ran out of steps near or beyond saturation now converge, with the same tolerances, and the returned magnetization is still within the cap at every rule point. The accepted state also satisfies the assembled equation with H(M) of the law itself. The time depends on the case. Six small cases with 27 HEX or 99 TET elements were faster on the CPU than with 5.8.1, and two order 2 TET cases that stopped with an error in 5.8.1 were solved. Larger strongly saturated meshes of curved order 2 HEX elements can take longer on the CPU than with 5.8.1, and so can a small order 1 TET mesh. `nonlinear_cap_excess` replaces `nonlinear_complementarity` in the solve statistics.
- The saturated solve raises its penalty only as far as the material needs, and speeds up the last multiplier updates when a few small sites stay above the saturation cap. Two cases that stopped with "did not settle after 100 multiplier updates" now converge with the default tolerance: a block of order 2 hexahedra far into saturation, which still takes many steps, and a small order 1 mesh of hexahedra, pyramids and tetrahedra. Tolerances and limits are unchanged. Some strongly saturated meshes still stop with `nl_tol` of 1e-8 or less; the error then names the tolerance to use. Use the default `nl_tol` of 1e-6 for strongly saturated iron. The lattice topology solves use a fixed tolerance of 1e-8 and at most 100 Newton steps, which leaves little room there: a small L-shaped iron far into saturation, which stopped at that limit before, now takes 91 to 93 steps.
- Solve nonlinear mixed Omega problems faster and with less memory: about 25 to 38 % less time and 30 % less peak memory in the compared cases, with the same field, and faster still with a Kelvin exterior on the CPU, where the linear part is assembled once. The change of B is computed only where the residual has converged and for the last step (`relative_B_change` is `None` in the other rows of the history), and the matching trace is eliminated with sparse matrices of NGSolve instead of SciPy.

## 5.8.1

### Results to check from 5.4.3 to 5.8.0

- **Field of meshes that mix HEX, pyramid and TET cells:** the magnetic field of the solution was wrong without an error or a warning. The charges of pyramids, TETs and their triangular faces were read as those of a HEX. In the cases compared with a direct integral of the charges, the error was 19 % to 7 times the field, at BDM1 and BDM2, near and far from the iron and inside it.
  - Affected: `radia.Field` and `radia.FieldCoefficient` for H, and B where it is computed from H, on `radia.Solve` results and `radia.MagnetizationSource` with such a mesh, meshes of pyramids only, and what is computed from them. In coupled solves of several bodies the magnetization is affected too, because each body sees the field of the others.
  - Not affected: the magnetization of a single body, the vector potential, and meshes of HEX or TET cells only.
  - Recalculate the field. The solution of a single body can be used again.

### Results to check up to 5.8.0

- **Field near and inside meshes of prisms:** H was inaccurate without an error or a warning, because meshes of prisms only used a fixed quadrature. In one compared case the error was 0.6 to 3 % at 0.2 element lengths from the iron, 9 to 25 % at 0.1, and 9 to 33 % inside. One longest edge away it was about 1e-6 or less in the compared shapes.
  - Affected: `radia.Field` and `radia.FieldCoefficient` for H, and B where it is computed from H, near and inside such meshes, and coupled solves of several bodies close to each other.
  - Not affected: the magnetization of a single body and the vector potential.
  - Recalculate the field. The solution of a single body can be used again.

### Changes

- Fix the field of mixed meshes, outside and inside the iron.
- Fix the field of prism meshes near and inside the iron. Prisms now use the same integration as warped HEX and mixed meshes. Requests for field gradients inside the iron raise an error.
- Raise for targets on a charged face of a warped HEX, prism or mixed mesh, or nearer to it than about 1e-9 of the size of the element. At the middle of a face the mean of both sides was returned.
- Fix refusals inside very thin warped HEX and mixed cells (aspect ratios near 10000).
- Compute the field near and inside warped HEX, prism and mixed meshes with fewer integration points. In the compared cases it is about 6 to 20 times faster inside the iron, and the values change by less than 1e-7.
- The point source snapshot for CUDA raises for prism meshes, as for warped HEX meshes.
- Remove the arguments `field_tri_pts` and `field_tri_w` of the native prism charge Gram.
- The shape derivatives of single charge blocks and the lattice kernels raise for mixed meshes.
- Fix singular preconditioner assembly at orders 2 and 3 for general closed 3D FEM-BEM workpieces.

## 5.8.0

- The Windows wheel bundles the CUDA modules. Install `radia[gpu]` for the pinned NVIDIA runtime. CPU use needs no NVIDIA packages, and the manylinux x86_64 wheel remains CPU-only.
- The bundled modules include sm_75 native code and PTX. Only sm_75 is run in the GPU agreement tests. Newer GPUs compile PTX on first use, about 11 minutes for HDiv-MMM on an A100; the driver cache keeps the result.

### Results to check from 5.7.0

The figures are the largest errors in the cases that were compared, not general bounds.

- **BDM1 HEX across a narrow gap:** the magnetization was wrong by up to 56 %. BDM2 stayed within 0.8 % in the same cases.
- **BDM1 HEX plates:** the magnetization was wrong by about 0.5 %, 14 % and 130 % at element length ratios of 6, 10 and 11.9. Release 5.8.0 uses the affected pair rule only up to a length ratio of 5.
- **Curved TET exterior field:** the field changes by 0.01 to 0.4 % on the coarse meshes that were compared.

Release 5.7.0 gave no error or warning in these cases. Recalculate results that depend on them.

### Known limits

- Two-way coupling between the coil and the workpiece is not included in 3D FEM-BEM.
- BDM1 HEX shape derivatives raise for elements more elongated than 5.
- Small HEX problems can take longer on the CPU than in 5.7.0.
- Fields inside the iron of distorted HEX meshes are much slower on the GPU than on the CPU. Use the CPU for them.

### Changes

- Fix `radia.ams.COCRSolver` for right-hand sides with small values. An absolute breakdown threshold ended the iteration before convergence without an error; in one eddy-current case the relative residual was 6e-4 for a requested 1e-9. The solver now depends only on relative values, and raises when it does not converge. Pass `freedofs` for a space with constrained degrees of freedom; without it such a solve now raises.

- Fix the residual check of the matrix-free eddy-current solve (`HybridVIMSystem.solve` and the coupled HDiv route) for right-hand sides with a norm below 1. The check was not relative there, so an inaccurate solution could be returned without an error.

- Fix a crash in the vector-potential Newton solver when assembling the iron tangent with cached source values on pyramids.

- Fix the edge orientation of the AMS coarse solver (`radia_ams`) on periodic and Kelvin meshes. Edges whose vertex order reverses under the periodic identification had the wrong sign in the discrete gradient, so CG needed far too many iterations and could stop above the residual limit. On a C-type Kelvin mesh of 91,794 tetrahedra one linear step now takes 59 iterations instead of 1,999. The converged solution of that case is unchanged.

- Fix `radia.SolveHysteresis` at `order=2` with `state_quadrature_order` of 5 or higher. Quadrature states were paired with the wrong points, so earlier results with these settings are invalid; no error was raised. The default order 3 is unaffected.
- Fix the coil position of ESRF example 7. Both coil layers were centred at the pole base, 178 mm from the beam axis, and 36 % of the coil volume lay inside the iron. They are now centred at 134 mm and 139 mm as in the original notebook. Earlier example 7 fields, exports and meshes are not valid for the original magnet.
- Reuse directed charge-Gram blocks in the CPU HACApK build for mirror-symmetric mapped HEX BDM2 meshes. Build statistics report detected host maps and reused blocks.

- **Breaking:** mixed total/reduced Omega always solves the iron with total Omega, `H = -grad(phi_total)`, for linear and B-H iron. The alternative that kept the coil field in the iron is removed: it left a cancellation error that reaches tens of percent of the iron B on coarse meshes and barely shows in the air gap.
  - `SolveStaticElectromagnetMixedTotalReducedOmega` has no `total_source_load` argument, and `source_potential_contract="total_hodge"` requires `source_trace_tolerance`.
  - A coil that links the iron raises `SurfaceFluxGateFailed` instead of falling back with a warning; use a vector potential formulation for it.
  - `SolveMagnetostaticMixedTotalReducedOmegaKelvin`, its Newton counterpart and `SolveMagnetostaticMatchingTraceTotalReducedOmega` no longer take `total_source_h`, `total_source_materials`, `total_source_load` or `total_source_potential`.
  - `ProjectSourceTotalHodge` requires `tangential_tolerance`, has no `source_load` argument and returns no harmonic field or norm.
- `SolveStaticElectromagnetMixedTotalReducedOmega` solves its volume systems by AMG-preconditioned CG by default (`linear_solver="cg"`), including the iron source projection and the initial Newton solve; `linear_solver="direct"` keeps sparse Cholesky. `ProjectSourceTotalHodge` and `SolveMagnetostaticMixedTotalReducedOmegaKelvin` accept the same option and default to `"direct"`.
- Cluster mapped HEX BDM1 and BDM2 charge Grams by element, with an internal ACA stopping tolerance of `1e-12` or tighter for grouped BDM2. CPU and GPU use the same ACA plan and quadrature rules. Near-disjoint mapped HEX BDM2 pairs now use seven outer quadrature points, which can slightly change default results.
- Add section-nonlocal surface impedance for linear swept conductors and a command-line coil R/L solver. Compressed solves sample 1,024 direct rows by default. Sampling can detect spread errors and miss defects confined to a few rows. Full direct validation is available explicitly.
- Reuse basis evaluations in HEX and curved TET charge-Gram blocks and omit unused geometric measures in reference-density TET quadrature. Charge-Gram build statistics report dense entry requests, ACA samples and directed HEX/TET integration work.
- Add axisymmetric FEM-BEM coupling for induction heating of workpieces of revolution. The steel FEM deposits Joule loss in the thermal volume, and the exterior BEM uses a circumferentially averaged, coil-only drive. Workpiece feedback on coil current and impedance is outside the model.
- Add an experimental 3D FEM-BEM induction-heating source for general closed workpieces and layered workpieces of revolution with prescribed complex incident fields. The 3D solve is steady harmonic with one-way coil coupling, and the general route uses NGSolve BDDC.
- Refine mapped HEX exterior field quadrature and evaluate curved TET fields from Piola-weighted HDiv charges.
  Both backends take the same charges; on a coarse curved half ball the field changes by 0.4 % from 5.7.0.
- BDM2 HEX charge Grams use sum-factorized pair rules and two-stage ACA on the CPU and the GPU. The default `gram_eps` is `1e-7`.
  Fields near and inside HEX elements are integrated by bisection towards the point where whole-element rules do not converge. Thin
  flat elements and narrow gaps between flat elements take a closed form on both backends. Gaps that are too narrow give a
  warning, except between elements more elongated than 5.
- BDM1 HEX elements more elongated than 5 (12 before) leave the exponentially convergent pair rules, whose magnetization error
  reached 14 % at 10. They have no shape derivative: it raises beyond a length ratio of 5.
- Add depth-temperature ESIM for induction heating of solid round bars. The axisymmetric workflow accepts a temperature-dependent electromagnetic material and deposits the calculated loss in the workpiece volume.
- ModelIR 1.1 readers reject unknown schema and property names and transforms they cannot apply. The default prim can declare prefixes for annotations.
- Cyclic sectors of tetrahedra choose the quadrature rule of each rotated pair from its own distance, on the CPU and the GPU, so a sector gives the charge Gram of the full ring. The two differed by up to 7e-5 in single entries.
- The Gmsh export and the near-field source command reject a `.sol` file whose size does not fit the declared space. NGSolve loads such a file without an error, which gave a wrong field.
- 3D FEM-BEM linear solves stop at the accuracy that the remaining Newton steps need. The Newton criterion is unchanged. On one 290,406-DOF nonlinear case the total fell from 1,382 to 800 iterations.

## radia-gpu 5.7.0

- Build the Windows x86-64 companion for sm_75, sm_80, sm_86, sm_89, sm_90, sm_100 and sm_120, with compute_75 PTX. Requires Radia 5.7.0 and pinned CUDA 12.8 runtime packages.
- Evaluate supported Classic magnet and rectangular current snapshots on CUDA. Prepared HDiv field evaluation supports FP64 and opt-in mixed precision, with opt-in FP32 near-field evaluation for supported affine tetrahedral multipole routes. Unsupported precision and geometry combinations raise an error.
- Match CPU charged-boundary behavior for affine TET and HEX field evaluation. Share CPU geometry and quadrature rules for mapped HEX, curved TET and cyclic image contributions, and enforce mirror-plane charge symmetry.
- Add resident lattice FFT charge actions, including an opt-in FP32 mode, and use resident lattice operators in HDiv Newton and adjoint solves.
- Use shared Newton trial certification and physical cone capacity in prepared CUDA HDiv solves. Reuse assembled tangents and add bounded tile caching and parallel ACA certification.
- Add experimental opt-in FP32 HDiv-MMM touching and near tetrahedral pair products with FP64 accumulation.
- Improve close facing-plate mutual quadrature on the CUDA PEEC/BEM route where available. The native CUDA PEEC/BEM module is Linux-only.
- Remove the ICCG route and use AMS naming for the H(curl) preconditioner.

## 5.7.0

### Breaking changes

- **Breaking:** Removed ICCG and incomplete Cholesky preconditioning, including the Simulink CUDA IC route. Use CG with AMS for H(curl), without an IC shift, or CG with AMG for scalar H1. Use block AMS/AMG for coupled problems and sparsecholesky for small direct solves.
- `SolveClosedCoilCurrentPhi` now requires an explicit `inverse`. Use `"cg_amg"` or `"sparsecholesky"`. `radia.ams.AMSSolver` requires `method="CG"` or `method="COCR"`.

| Removed or renamed | Migration |
| --- | --- |
| `sparsesolv.ams`, `sparsesolv.cocr` MEX commands | `ams.ams`, `ams.cocr` |
| `sparsesolv.ic`, `sparsesolv.iccg`, `cuda.ic` MEX commands | Removed |
| MATLAB `IC`, `ICCG`, `ICContext`, `HCurlICSystem` | Removed |
| `SolveP1Newton(ic_shift=...)`, `linear_solver="iccg"`, panel `solver="iccg"` | Use AMS or the supported direct route |
| `AMSSolver` IC options `shift`, `auto_shift`, `use_abmc`, `abmc_*` | Removed |
| `sparsesolv_ngsolve.pyd`, `tools/sparsesolv_ci_impact.py` | `ams.pyd`, `tools/ams_ci_impact.py` |
| C++ `HypreBasedAMS`, `ComplexHypreBasedAMS`, `CompactAMG` | `AMSPreconditioner`, `ComplexAMSPreconditioner`, `AMGPreconditioner` |
| Implicit method or inverse | Pass `method` to `AMSSolver` and `inverse` to `SolveClosedCoilCurrentPhi` explicitly |

| Previous name | New name |
| --- | --- |
| `radia.sparsesolv_ngsolve` | `radia.ams` |
| `SparseSolvSolver[D/C]`, `SparseSolvResult` | `AMSSolver[D/C]`, `AMSSolverResult` |
| `CompactAMSPreconditioner`, `HypreBasedAMSPreconditioner` | `AMSPreconditioner` |
| `ComplexCompactAMSPreconditioner`, `ComplexHypreBasedAMSPreconditioner` | `ComplexAMSPreconditioner` |
| `CompactAMGPreconditioner`, `HasCompactAMS` | `AMGPreconditioner`, `HasAMS` |
| `coarsetype="sparsesolv_ams"` | `coarsetype="radia_ams"` |
| C++ `src/ext/sparsesolv/include/sparsesolv`, namespace `sparsesolv` | `src/ext/ams/include/ams`, namespace `ams` |
| MATLAB `radia.sparsesolv.AMS` and `radia.sparsesolv.COCR` | `radia.ams.AMS` and `radia.ams.COCR` |

- The NGSolve preconditioner key `compactamg` is now `radia_amg`.

### Experimental features and numerical changes

- Add per-source `Perturb=False` to `ArcCurrent`, `RacetrackCoil`, and `CoilBuilder.ToRadia` to preserve exact arc geometry.

- Expose reduced-A Picard convergence diagnostics and raise when the iteration budget is exhausted.

- Migrate Python STEP and coil CAD processing to nanocct through build123d 0.15.

- Fixed cone Newton stalls near saturation by carrying the slack across steps and checking residual decrease when material energy cannot resolve the step.

- Fixed angle-sensitive charge Gram entries for mapped HEX BDM2 faces in cyclic images.

- radia SDK: expose device-only FP32 Classic magnet and current field kernels and support C++17 Classic hexahedron builds.

- radia SDK: support a device-only float instantiation of the shared HDiv field math.

- radia SDK: expose the shared cancellation-free HDiv near-edge forms and selector to CUDA builds.

- Reuse translated HDiv touching charge blocks and evaluate direct touching pairs in a canonical direction across scalar and host-block assembly.

- Stabilized CPU HDiv field evaluation near triangle and tetrahedron edges and vertices, including the inner potentials used by touching charge Gram pairs.

- Wheels install only the radia package (no stray core/ or ext/ directories).

- Cyclic sectors whose rotation images touch the sector no longer get a spurious large negative mode in the HDiv charge Gram (CG broke down), and far image pairs use the image far rule.


- The CPU lattice-FFT route supports ON/OFF topology optimization. Kernel construction reuses parallel charge blocks, operator application batches FFTs and tiles the frequency products, and affine iterations reuse material tangents and skip unused tangent assembly.
- In a diagnostic 30 × 30 × 30 full-cube CPU benchmark, lattice FFT took 179 seconds end to end versus 784 seconds for the H-matrix.
- Adjoint cell removal reuses a fixed lattice operator. Linear loads use the assembled representation and field evaluation can be deferred.
- Hysteresis offers an experimental opt-in Envelope Stop solver with batched material evaluation and a full-tangent fallback for stalled Newton steps. Hantila remains the default.
- Dense fin-volume PEEC sweeps share setup across frequencies, check provisional radial resolution before a solve, and report losses by lattice region.
- PEEC mutual inductance resolves close facing plates with dedicated quadrature.
- Added an experimental reduced HDiv Newton solve with projected nonlinear Gram and full-state training forces.
- Tetrahedral charges fixed by a single odd mirror are zeroed to enforce tangential-field symmetry.
- The shared energy Newton driver reports accepted steps and original-equation trial certification. The inverse material-law payload exposes physical capacity.
- Parallel HDiv field evaluation reports the lowest offending charged triangle index.
- Lattice FFT charge application reports phase timings, and polarization matvec timings are available without profiling flags.

## 5.6.0

### Experimental features and numerical changes

- Classic CPU B/H field accuracy is now covered by an adopted independent reference validation.

- CPU mixed Omega Newton supports AMG-preconditioned CG for the tangent with `linear_solver="cg"`. The direct solve remains the default.

- Mixed Omega and reduced-A Newton assemble the closed-form isotropic magnetic-material tangent on CPU, using the existing regularized energy and quadrature.

- Reduced-A Newton accepts `task_manager=ngsolve.TaskManager` to parallelize source sampling, assembly, energy evaluations, and Krylov solves. Native AMS setup and updates run between parallel regions.

- Mixed Omega Newton samples the coil field once at the iron energy quadrature points so NGSolve can assemble its tangent with SIMD.

- Fixed far-field cancellation for uniformly magnetized polyhedra, including prisms and tetrahedra, by using Gauss equivalent sources. Distant rectangular current blocks also use Gauss equivalent sources where faster. The truncation target is relative to each source's leading-order field scale, so relative error measured against the local field magnitude can exceed the target near a source field null.

- Fixed cancellation in the CPU analytic fields of magnetized polyhedra and rectangular current blocks, improving accuracy near edges and corners and at distant observation points.

- The CPU HDiv evaluator reports undefined quadratic face gradients and non-cancelling charged edges and vertices with the source index and target.

- The induction-heating meridian route is beta. Induction-heating panels record Radia runtime provenance and report excitation as 0-peak. The inductance panel requires PEEC proximity convergence by default and omits the linear skin-depth diagnostic for ESIM.
- EM tables support cylindrical cells, explicit temperature grids and tabulated B-H temperature factors.

- Fixed NaN fields from quadratic HDiv face charges at exactly coplanar interior targets by using the average of the two one-sided limits. Affine HDiv triangle evaluation also handles roundoff at face boundaries.

- Added immutable snapshots and exact CPU replay for classic B/H field sources, including magnetized hexahedra and volume and filament coils.

### Fixed

- Stabilized polyhedron current fields at face projections.

- Fin PEEC uses the requested station count for the STEP shape probe and suppresses section-area threshold chatter during feature placement. Long fins on round bodies can use the tube diameter in fin detection. Trimmed CAD sections use adaptive area integration.

- SparseSolv CG, ICCG, and COCR verify the true residual on the original system before reporting convergence. If that check fails, the solver restarts its recurrence within the existing iteration budget.

### Changed

- Corrected the ESIM cell-problem citation.

- Fin-volume solves can reuse a precomputed STEP sweep or opt into an on-disk section cache. PRIMA sweeps reuse the assembly fingerprints and the native full-matrix energy check.
- ESIM panel evaluation accepts an explicit worker count, defaulting to one.
- PEEC inductance assembly pairs long and short rows across the caller-owned NGSolve TaskManager.
- BEM source/sink sweeps reuse the Laplace single-layer operator across frequencies.

- Single-thread incomplete Cholesky applies traverse the triangular factors directly in row order, reducing scheduling overhead on smaller systems.

## 5.5.3

### Experimental features and numerical changes

- Reduced vector potential solves now accept `solver='bddc_ams'`, which uses
  Compact AMS for the BDDC wirebasket coarse solve.
- `VectorPotentialSolver` now raises `RuntimeError` when a linear solve's true
  relative residual on free degrees of freedom exceeds `1e-6`. Callers that
  previously received an unconverged result now receive an exception.
  Nonlinear solvers report the linear residual for each solve.

- Compact AMS preserves symmetry in its gradient projection when curl terms cancel, so the sparse coarse solve uses the same matrix as its range check.

- Fin BEM PRIMA limits Galerkin pivot requests before switching poorly compressing blocks to exact dense assembly.

- Reduced-A Newton samples the source once at the iron quadrature points on physical and Kelvin meshes.

- Closed STEP coil spines use Radia's checked BRep bridge to Netgen.
- Direct HDiv fields from prism meshes use more accurate triangular quadrature.

- Cubit meshes can be curved again after NGSolve takes ownership, and trimmed Kelvin faces use the periodicity of each surface parameter.
- Cubit-to-Netgen conversion requires an explicit `refit` choice for geometric orders 3–5 and records that choice in VOL provenance.

### Test coverage

- The CPU wheel tests now cover native result buffers, solve cache structure and round magnet builders.

### Python API migration

- Naming phase 1 made 285 implementation names private and removed 78 unused names, including an orphaned supporting type.
  - `radia.accelerator_field_validation` removed `compare_integrated_multipole_rows`, `longitudinal_reversal_symmetry`, `project_straight_quadrupole_symmetry`.
  - `radia.analysis` removed `PEECAnalysisSolver.compute_loop_star_from_topology`, `UnifiedAnalysis.compute_wpt_coupling`.
  - `radia.beam_curvilinear` removed `BishopRMFFrame.vector_components`.
  - `radia.bem.sibc_hacapk` removed `dl_pair_singular_curved`, `sl_pair_singular_curved`.
  - `radia.bem_sibc_solver` removed `compute_phi_inc_from_loop`.
  - `radia.biot_savart` removed `biot_savart_coilbuilder`, `h_segments`.
  - `radia.cohomology_cut` removed `CohomologyCutSolver.get_mesh`.
  - `radia.coil_spec` removed `CoilSpec.from_dict`, `CoilSpec.from_json`.
  - `radia.dielectric_solver` removed `DielectricSolver.compute_coupling_matrix`, `UnifiedSurfaceSolver.set_conductor_magnetic_coupling`.
  - `radia.energy_play_model` removed `EnergyBasedPlayModel.reset_state`.
  - `radia.esim_cell_problem` removed `BHCurveInterpolator.differential_mu`, `ESIMFiniteSlabSolver.get_dowell_ratio`.
  - `radia.esim_coupled_solver` removed `ESIMCoupledSolver.compute_coil_field_on_workpiece`, `ESIMCoupledSolver.get_field_distribution`, `InductionHeatingCoil.compute_field_batch`, `InductionHeatingCoil.compute_tangential_field`.
  - `radia.esim_multiport` removed `ESIMMultiportSolver.from_z_scalars`, `ESIMMultiportSolver.robin_coeffs`, `ESIMMultiportSolver.solve_dual`, `ESIMMultiportSolver.solve_primal`.
  - `radia.esim_workpiece` removed `ESIMWorkpiece.get_panel_centers`, `ESIMWorkpiece.get_panel_normals`, `ESIMWorkpiece.update_all_impedances`.
  - `radia.fasthenry_parser` removed `FastHenryParser.build_magnetic_objects`.
  - `radia.fin_observables` removed `integrate_ngsolve_fin_impedance`, `integrate_ngsolve_fin_power`, `peec_fin_impedance_observables`.
  - `radia.gmsh_post_export` removed `GmshPostExport.get_materials`.
  - `radia.ih_thermal` removed `axisymmetrize_ht`, `scale_field_artifact`.
  - `radia.ih_thermal_coupling` removed `ThermalQuadrature.native_config`.
  - `radia.isochronous_topopt` removed `restore_projected_volume`.
  - `radia.lanczos_reduction` removed `ACACircuitExtraction.compute_sparse_impedance`, `KANInverseLaplace.get_state_space`, `KANMaterialInterface.from_cole_cole`, `KANMaterialInterface.from_debye_relaxation`, `KANMaterialInterface.load_kan_model`, `LanczosReducer.truncate_lanczos`, `PRIMAWithKANMaterial.build_augmented_system`, `PRIMAWithKANMaterial.compute_impedance_with_kan`, `PRIMAWithKANMaterial.reduce_augmented_system`, `PRIMAWithKANMaterial.set_dielectric_material`, `PRIMAWithKANMaterial.simulate_transient`, `PyKANSurfaceImpedance.to_spice_pwl`, `PyKANSurfaceImpedance.to_verilog_a`, `RationalKrylovLC.auto_shifts_from_resonance`, `RationalKrylovLC.reduce_with_shifts`, `symmetrize_magnetic_block`.
  - `radia.motor_hdiv` removed `HDivReducedMotor.source_field_cf`.
  - `radia.ngsbem_eddy` removed `ShieldBEMSIBC.compute_A_scattered`.
  - `radia.ngsbem_interface` removed `LoopStarTransform.transform_vector`, `NGBEMBridge.to_circuit_solver`.
  - `radia.ngsbem_peec` removed `draw_loop_current`, `draw_star_charge`.
  - `radia.panels.calc_common` removed `build_occ_ih_mesh_hole`, `build_occ_ih_mesh_simple`, `detect_outer_boundary`, `detect_symmetry`, `estimate_kelvin_maxh`, `write_surface_only_vol`.
  - `radia.panels.panel_log` removed `panel_log_path`.
  - `radia.peec_fin_topology` removed `build_hybrid_surface_topology_from_step`, `rings_from_filament_paths`.
  - `radia.topology_optimization` removed `select_collaborative_element_batch`.
  - `radia.urn.universal_relaxation_network` removed `AttentionURN.get_attention_weights`, `AttentionURN.get_basis_contributions`, `HierarchicalURN.forward_cascade`, `URNEnsemble.predict_interval`.
  - `radia.veriloga_generator` removed `LowRankCouplingParams`, `VerilogAGenerator.generate_lowrank_mutual_L`, `VerilogAGenerator.generate_testbench`.

| Previous Python entry | Replacement |
|---|---|
| `MatLin` | `LinearMaterial(mu_r, easy_axis=None)` |
| `MatSatAniso` | `AnisotropicMaterial` for the 3D nonlinear saturation law |
| `MatPM` | `PermanentMagnet` |
| `MatEnergyHysteresis` | `EnergyHysteresisMaterial` |
| `MatPlayHysteresis` / `vim.PlayHysteresisMaterial` | `radia.PlayHysteresisMaterial` |
| `MatMvsH` | `material.Magnetization(H)` |
| `MatHysSaveState` / `MatHysRestoreState` / `MatHysCommitState` | `material.SaveState()` / `RestoreState(state)` / `CommitState()` |
| `MatHysGetNuRev` / `MatHysIrreversible` | `material.ReversibleReluctivity()` / `Irreversible(B)` |
| `MatHysForwardBatch` / `MatHysCommitBatch` | `material.ForwardBatch(B, states)` / `CommitBatch(B, states)` |
| `planar_materials.PlayHysteresis` | `PrandtlIshlinskiiMaterial` |
| `vim.SolveHysteresis` / `planar_hysteresis.solve_hysteresis_demag` | `radia.SolveHysteresis` |
| `MatSatIsoTab` / `MatSatIsoFrm` | `NonlinearMaterial(table=...)` or `NonlinearMaterial(formula=...)` |
| `MatSatLamTab` / `MatSatLamFrm` | `LaminatedMaterial` with `table=` or `formula=` |
| `planar_aniso.solve_anisotropic_demag` / `planar_materials.chi_tensor` | `Solve(SoftIron(mesh, material=LinearMaterial(...)), H_external=...)` |
| `FldLst` | `Field` on points sampled by the caller |
| `BuildMatrix` / `GetInteractMatrix` / `GetFaceGeom` | `InteractionMatrix(obj)`, `ToDense()`, and `FaceGeometry()` |
| `FldInt` | `IntegrateField` for finite B and H integrals |
| `FldFrc` / `FldFrcShpRtg` | `Force` / `ForceSurface` |
| `FldCmpPrc` / `FldCmpCrt` | `SetFieldPrecision` |
| `FldLenTol` / `FldLenRndSw` | `SetLengthTolerance` / `SetLengthRandomization` |
| `SolveNonl` | `Solve` with the nonlinear iteration selection |
| `UtiVer` | `radia.__version__` |
| `force_ngsolve.air_gap_maxwell_torque_2d` and its line and Arkkio variants | `AirGapTorque` |
| `ObjCenFld` | `obj.center` and `Field(obj, field, obj.center)` |
| `ObjArcPgnMag` | Removed from Python |
| `ObjThckPgn` / `ObjCylMag` | Use external CAD and a Netgen mesh with `Compound.FromMesh` for general shapes |
| `ObjTetrahedronCurrent` | `TetrahedronCurrent` |
| `ObjPyramid` | `Pyramid` |
| `ObjTetrahedron` / `ObjWedge` | `Tetrahedron` / `Prism` |
| `ObjHexahedron` | `Hexahedron` |
| `ObjRecMag` | `Hexahedron` with the eight block vertices |
| `ObjRecCur` / `ObjArcCur` | `BoxCurrent` / `ArcCurrent` |
| `ObjRaceTrk` | `RacetrackCoil` |
| `ObjFlmCur` | `FilamentCurrent` |
| `ObjBckg` | `BackgroundField` |
| `ObjGeoVol` / `ObjDegFre` | `obj.volume` / `obj.ndof` |
| `ObjScaleCur` | `obj.ScaleCurrent(factor)` |
| `TrfTrsl` / `TrfRot` / `TrfInv` | `Translation` / `Rotation` / `Mirror(point)` |
| `TrfCmbL(t1, t2)` / `TrfCmbR(t1, t2)` | `t2 * t1` / `t1 * t2` (both return a new transformation) |
| `TrfPlSym` / `TrfMlt` / `TrfZerPara` / `TrfZerPerp` | Already retired. Use image symmetry through `Solve(image=...)` or `InteractionMatrix(image=...)` |
| `TrfOrnt` | `obj.Transform(t)`, `obj.Move(vector)`, `obj.Rotate(point, axis, angle)`, or `obj.Mirror(point)` |
| `vim.NgsolvePlanarHarmonicPorts` / `vim.NgsolveHDivRegularSolidHarmonicPorts` | `vim.HarmonicPorts(mesh, ...)` |
| `vim.NgsolveHCurlPlanarVolumeInteraction` / `NgsolveHCurlCellVolumeInteraction` / `NgsolveHCurlTetVolumeInteraction` | `vim.HCurlVolumeInteraction(mesh, ...)`; pass `formulation="tetrahedron"` for the affine tetrahedron method |
| `vim.HACApKSampledLaplaceInteraction` / `HACApKSampledPlanarLogInteraction` | `vim.HACApKSampledInteraction(mesh, ...)`, or pass `dimension=3` or `dimension=2` for pre-sampled data |
| `vim.NgsolvePlanarHDivMMMResponseReduction` / `NgsolveHDivMMMResponseReduction` / `NgsolveBDMHDivMMMResponseReduction` | `vim.HDivMMMResponseReduction(mesh, fes=None, ...)` |
| `vim.PlanarHDivMMMReducedModel` / `PlanarHDivMMMReducedSolution` | `vim.HDivMMMReducedModel` / `HDivMMMReducedSolution` returned by the reduction |
| `create_radia_tetrahedron` / `create_radia_hexahedron` / `create_radia_wedge` | `Tetrahedron` / `Hexahedron` / `Prism` |
| `cubit_hex_to_radia` | Convert with cubit-to-netgen and use `Compound.FromMesh` |
| `netgen_mesh_to_radia` | `Compound.FromMesh(mesh, material=..., magnetization=..., material_filter=...)`; access individual elements through `.members` |
| `ObjM` / `ObjSetM` | Read or assign `obj.magnetization`. Read an element's position through `obj.center` |
| `ObjDpl` | `obj.Copy()` |
| `MatApl` | `obj.mat = material` |
| `ObjAddToCnt` / `ObjCntSize` / `ObjCntStuf` | `compound.Add(obj)`, `len(compound)`, and `compound.members` or iteration |
| `vim.MagnetizationSource` | `radia.MagnetizationSource` accepts prescribed magnetization on planar or 3D meshes |
| `vim.FieldFromSolution` / `FieldFromCoupledSolution` / `FieldFromCoupledHysteresis` | `radia.Field(result, "h", points)` |
| `vim.FieldCoefficientFromSolution` / `VectorPotentialCoefficientFromSolution` | `radia.FieldCoefficient(result, "h")` / `radia.FieldCoefficient(result, "a")` |
| `vim.Solve` / `vim.PlanarSolve` | `radia.Solve(mesh_or_iron, ...)` |
| `Fld` / `RadiaField` | `Field` / `FieldCoefficient` |
| `kelvin_nu_factor_*` and `kelvin_mu_factor_*` | `KelvinReluctivityFactor` and `KelvinPermeabilityFactor`; select symmetry and set `coefficient=True` for symbolic evaluation |
| `ObjCnt` | Use `Compound(members)` for owning sources |
| `UtiDel` / `UtiDelAll` | Release owning objects by dropping their Python references |
| `vim.MeshSoftIron` / `vim.VolSoftIron` | `radia.SoftIron(mesh_or_path, ...)` |
| `vim.soft_iron_box` / `vim.soft_iron_hex` | Generate the mesh in Netgen and pass it to `radia.SoftIron(mesh, ...)` |
| `vim.magnet_hex` / `vim.magnet_box` | Use `Hexahedron(vertices, magnetization)` for fixed-magnet elements. The existing top-level `radia.MagnetBox` remains available |
| `vim.HDivSolver` | Create a reusable `radia.SoftIron(mesh, order=..., ...)`; use `radia.Solve(iron, ...)` or `radia.SolveHysteresis(iron, ...)` |
| `vim.PlanarDemagBody` | Use `radia.Solve` with a planar mesh or `SoftIron`, and use `Field`, `FieldCoefficient` and `Torque` for results |
| `planar_charges.ExteriorField` / `magnet_field` / `magnet_field_cf` | Build a `MagnetizationSource` and use `Field` or `FieldCoefficient` |
| `planar_charges.maxwell_force` / `MaxwellTorque` / `vim.maxwell_torque_circle` | `Force(source, Circle(...))` / `Torque(source, Circle(...))` |
| `lie_apply_dragt_finn_batch` | Internal `_ApplyDragtFinnMapBatch` binding |
| `lie_dragt_finn_factorize` | Internal `_DragtFinnFactorize` binding |
| `lie_map_tensors_spoly` | Internal `_LieMapTensorsSPolynomial` binding |
| `track_reference_orbit_native` | Internal `_TrackReferenceOrbit` binding |
| `track_reference_orbit_to_plane_native` | Internal `_TrackReferenceOrbitToPlane` binding |

`Compound.FromMesh(mesh, material=..., magnetization=...)` creates owning
polyhedra from Netgen tetrahedra, prisms and hexahedra.

The planar and 3D prescribed-magnetization routes use `Field(source, ...)`
and `FieldCoefficient(source, ...)`. Planar out-of-plane vector potential
uses selector `"a"`. Import vacuum permeability from `radia.MU0`.

Use `KelvinReluctivityFactor` or `KelvinPermeabilityFactor` with a symmetry
argument for numeric Kelvin factors, or add `coefficient=True` for NGSolve.

Planar linear iron accepts a uniform material or a region-to-material
mapping. Convert susceptibility to relative permeability with
`mu_r = 1 + chi`, and pass the planar easy direction as a two-component
unit vector. `Force` and `Torque` integrate stress on a `Circle` for planar
sources. Pass `time_average=True` for peak-amplitude phasors.

HACApK retains its H-matrix operators and exposes `HACApKMaxThreads` for its
thread limit. The unused hierarchical LU arithmetic and the retired standalone
sample have been removed.

## 5.5.2

### Faster

- `radia.Field` no longer opens a task region on every call. Large batches and
  field-line tracing use the caller's `ngsolve.TaskManager()`, and field-line
  tracing evaluates interface probes in batches. Calls outside a task region
  run serially.
- SparseSolv complex COCR: fused sparse products and vector reductions, small
  AMG coarse levels solved with a dense inverse, and reused AMG strength flags.
- Induction heating (beta): for rotating workpieces the meridian PEEC-BEM ESIM
  route is the regular workflow (`python -m radia.panels.calc_ih case.json`);
  select `--route 3d` for a non-axisymmetric workpiece. ESIM table cells are
  evaluated on demand and cached, and constant heat factors and coil
  excitation are reused across time steps. The route averages the heat source
  around the axis. It agrees with the 3D route within the adopted limits
  (heating power 0.5 %, probe temperature rise 4.1 %; limits 3 % and 5 %).
  Equivalence with rotating time stepping and crossing the Curie point are not
  yet verified.
- PEEC fin PRIMA reduction: batched BLAS projection and a reused Schur lift.

### New (experimental)

- Terminal impedance-EFIE PRIMA reduction for surface BEM conductors, with the
  single layer assembled on demand into a HACApK H-matrix from batched Galerkin
  entry requests. It is checked against the dense surface BEM of the same
  discretization, not against an independent reference.

### Fixed

- The default HDiv-VIM energy-Newton inner PCG failed to converge for deeply
  saturated materials.
- SparseSolv AMG coarse factorization is reproducible across setups; with
  eight threads it could stagnate the outer solve.
- `ObjArcPgnMag` crashed when a cross-section edge lay on the rotation axis
  (a solid body of revolution without a bore).
- `Solve` reused a cached interaction matrix after `ObjAddToCnt`, a
  transformation or a material change on a member, and ignored the change.
- `ObjM`, `ObjCenFld`, `FldLst`, `FldInt` and `MatMvsH` allocated their
  output from a size estimate that could be smaller than the native result;
  they now read the reported result shape.
- `GetInteractMatrix` documents row-major layout and requires a matrix handle
  from `BuildMatrix`.

### Removed

- The `RADIA_HDIV_AUTO_JACOBI_TET_NFACE` environment variable. It has had no
  effect since 5.5.1.
- `radia.flux_tube_mesh` (experimental hexahedral flux tubes for Gmsh
  post-processing, added in 5.5.0). It is a display tool, not an analysis
  mesh, and now lives in radia-mcp as `radia_mcp.gmsh.flux_tube_mesh` with the
  same functions.

## 5.5.1 - 2026-12-10

- Add a manylinux x86_64 CPU wheel alongside the Windows CPU wheel for Python 3.12,
  built with the Intel compilers against pip MKL.
- Ship CPU wheels without CUDA modules or runtime loaders. `Backend="gpu"` raises
  `radia-gpu is not installed`; the GPU route will ship as a separate `radia-gpu`
  distribution.
- Breaking: rename `Fld` to `radia.Field`. Remove unused Python modules, geometry
  and export aliases and retired native stubs.
- HDiv-VIM: use the far-field rule (order 8) by default for admissible pairs, and a
  reference-diagonal inner PCG by default in the nonlinear energy-Newton solve.
- Use the sparse Cholesky direct solver for the eddy-current defaults.
- Move Cubit-to-Netgen mesh conversion into Radia (`radia.cubit_to_netgen`). It runs
  in an external Python with a licensed Cubit and needs the Cubit geometry.
- Validation: both exact wheels passed the ESIM finite-slab impedance and phase,
  AMS linear slab and PEEC fin axisymmetric p2 adopted cases. Other features are not
  independently validated in this release.

## 5.5.0

- Move circuit-simulator documentation and validation tooling out of Radia.

- Add the experimental PEEC fin-coil workflow for STEP inputs. Workpiece
  heating accuracy is unqualified. PRIMA is available for evaluation and
  remains outside production qualification.
- Use quadrature order 16 by default for the fin-volume oriented-box
  integrals. The energy gate, residual criteria and branch limit are
  unchanged.
- Keep HCurl matrices, the AMS hierarchy and the IC symbolic setup resident
  on the GPU. Python GPU AMS no longer uploads a hierarchy built on the CPU.
- Check the actual set of unvisited vertices in the coil-mesh tree-gauge
  reachability test.
- Require Gmsh 5 in the Radia Gmsh launchers and reject failed version probes.
- Add `radia.nastran_export`: write a `.vol` or an in-memory mesh as a first-
  or second-order Nastran BDF, keeping the curved geometry. It replaces the
  retired Cubit `export nastran_bdf` command.
- Raise in `GmshPostExport` when a curved export cannot import `gmsh`.
  It previously fell back to a node layout that wrote inverted Tet10 and
  unreadable Tet20 files.
- Integrate the source field in reduced-A `SolveNonlinearNewton` with the
  same quadrature as `solve_linear` on every element type, and accept
  `bonus_intorder` with the same meaning. Per-element iron B from the Newton path previously differed
  from the linear path in high-permeability iron; the iron mean agreed.
- Add experimental conforming hexahedral flux tubes for Gmsh post-processing
  (`radia.flux_tube_mesh`), including a conforming 2:1 transition layer at a
  refined rim. Add ring equal-flux cells and a spherical cap chart to
  `radia.flux_seeding`. Tested on a uniformly magnetized sphere and a straight
  wire. The tubes show where the field runs; they are not an analysis mesh.


## 5.4.5 - 2026-11-13

- Evaluate CPU energy-Newton Armijo steps using the direct energy change
  to reduce cancellation near convergence. The residual criterion is unchanged.
- Distribute the Windows x64 wheel through PyPI. Linux builds use the source
  from the release tag.

## 5.4.4 - 2026-11-12

- Reuse the assembled excitation for prepared nonlinear HDiv solves when the
  excitation changes by a scalar factor on the same mesh.
- Compute HDiv GPU material energy with a fixed-order parallel FP64 reduction.
  This preserves the quadrature rule and can change rounding in the energy sum.

## 5.4.3 - 2026-11-11

- Consume Cubit mesh export and MATLAB Optuna from their standalone
  distributions. The optional `cubit` extra requires `cubit-mesh-export>=2.4.0`
  on Windows with Python 3.12.

- Use the geometry order saved in HDiv meshes and reject requests to curve a
  loaded mesh. CAD-free exports retain their saved geometry, including P2 nodes.

- **Experimental — HDiv touching integration.** Use a graded rule for P1
  touching interactions and reuse work across the modes of a host pair.
  The batching changes floating-point rounding while retaining the quadrature rule.
- **Experimental — HDiv device images and ACA.** Support mirror and cyclic
  images, reuse ACA row work, and order dense host pairs by cost. Reject
  unsupported periodic seam numbering before constructing the reduced space.
- **Experimental — mixed and pyramid HDiv.** Extend the supported development
  routes to mixed meshes and pyramid elements. Curved pyramid validation uses
  Netgen 6.2.2608 with the apex and base-edge fixes in
  [the overlay recipe](validation_test/hmatrix_cuda/README.md). The mesh checker
  refuses pyramid inputs with the stock Netgen library.

- Windows GPU modules now contain sm_80 code and compute_80 PTX. GPUs
  older than Ampere are no longer supported by the Windows GPU modules.
  CPU features are unaffected. FP64 GPU validation for this release used the former Windows GPU route.

HDiv-MMM remains experimental across all element families. Linux GPU
qualification is pending for 5.4.3.

## 5.4.2 - 2026-10-30

- Give the Python AMS and resident AMG implementations distinct internal C++
  type identities while preserving their Python `Resident` APIs. The 5.4.1
  native wheel could not import these two modules together because their
  private types collided in pybind11's shared registry.
- Gate native packaging on importing all four Python CUDA modules together in
  forward and reverse order, with matching CPU/GPU source provenance and exact
  runtime dependencies. This checks module coexistence without constructing
  resident objects or requesting a solve.
- GPU features remain experimental pending exact-wheel runtime and numerical
  acceptance. Import coexistence does not certify GPU results, performance,
  architecture portability or full HDiv-MMM topology optimization. Numerical
  algorithms and solver controls are unchanged.

## 5.4.1 - 2026-10-30

- Build and package the Radia-owned Python CUDA bindings for explicit Windows
  sm_75 and sm_80 targets in the formal native release wheel. Reject missing or
  mismatched GPU payloads and build provenance before promotion. CUDA runtime
  libraries remain exact-version pip dependencies rather than bundled DLLs.
- Accept HDiv meshes through an externally approved check-vol receipt binding
  exact input/report bytes, installed checker identity and options. Validation
  precedes workflow-owned FE/GPU initialization; consumers need no checker
  installation. The producer's output requires independent artifact approval.
- HDiv GPU remains experimental pending exact-wheel numerical and runtime
  acceptance on each target. Compilation and package inventory do not certify
  full topology optimization, portability beyond the compiled architectures,
  performance or actual pybind11/MEX bitwise parity. Numerical criteria are unchanged.

## 5.4.0 - 2026-10-30

- Add experimental Python GPU HDiv-MMM preparation and nonlinear solver entries
  through `radia.hdiv_gpu`, with shared native kernels owned by Radia.
  The independently released Simulink package consumes these kernels through
  thin adapters; Radia does not depend on that package.
- Available component evidence covers two small linear and analytic-cubic
  cases on a prior development build. It does not certify this release wheel,
  full HDiv-MMM topology optimization, GPU architecture portability, performance,
  or actual pybind11/MEX bitwise parity. These remain unqualified pending their
  respective validation gates. Existing numerical acceptance criteria are unchanged.
- Retry transient Windows receipt-publication failures within a bounded interval,
  recording retry counts and preserving fail-loud behavior. Solver jobs and tests
  are never retried by this mechanism.

## 5.3.3 - 2026-10-22

- Update the CPU solver runtime to Netgen/NGSolve 6.2.2608. The P1 linear and
  Newton routes classify non-tetrahedral and curved elements through the
  element `type`/`curved` fields that replace the removed `np` field, and
  integrate current loads with `bonus_intorder=2` so cubic divergence-free
  currents receive sufficient quadrature.
- Hysteresis I/O is HDF5-only: `load_mat`, `mat_to_radia` and
  `mat_to_play_radia` are replaced by `LoadHierarchicalDataFormat5`, `hdf5_to_radia` and
  `hdf5_to_play_radia` with schema validation; `h5py>=3.10` is now a required
  dependency.
- Remove the `radia.equation` module.
- Mixed Omega: explicit batch source evaluation, separated Kelvin coupling
  probes, and discrete scalar lifts applied through their stiffness operator.
- Induction heating: a bounded CPU thermal quadrature reference for
  temperature-dependent c(T) and kappa(T) with radiation and energy-balance
  checks. Full electromagnetic coupling validation is not part of this release.
- ESIM: resolve depth cells with bounded adaptive refinement and explicit
  `mesh_tol` / `max_nodes` / `max_refinements` controls. Local surface LUTs
  and EM tables move to schema 2; older archives are rejected instead of being
  reused with different cell controls.
- HDiv VIM: optional compensated Newton arithmetic under an explicit memory
  budget (`newton_compensated_memory_mb`, energy solvers with `mass-riesz`
  only); the default arithmetic is unchanged.
- Owner-authored code is licensed under Apache-2.0.
- Add an explicit forward B(H) HDiv Newton route that retains falling
  magnetization segments (dB/dH < mu0) instead of capping the inverse M law,
  and honor the automatic inner tolerance. Existing routes are unchanged.
- Fix the declared AMS gradient nullspace in sparse coarse factorization and
  the ACA cyclic reference search; batch exact HACApK dense leaves.

## 5.3.2 - 2026-10-12

- Repair dedicated development-runtime intent recording for the current build
  host and preserve actionable diagnostics when a different host is refused.
- Keep CPU Python/pybind11 publication independent of MATLAB/CUDA, Simulink,
  MCP and mesh-exporter distributions. Numerical formulations are unchanged;
  validate the new wheel against independent one-hole HCurl FEM before promotion.

## 5.3.1 - 2026-10-12

- Release the CPU Python/pybind11 solver with bounded P1 HACApK entry-on-demand
  construction and the completed weak genus-1 validation. MATLAB/CUDA artifacts
  remain in independently released distributions.
- Include the genus-1 circulating-current cohomology implementation and its
  independent HCurl FEM/BEM validation on a synthetic bored workpiece;
  retain the existing residual, balance, carrier and 2% physical comparison gates.
- Document IH solver handoff, operator limits, independent validation, and
  the publication boundary for project-specific analysis data.

- Prevent a latent race in large P1/P2 dense Galerkin assembly: buffer test-triangle rows and synchronize shared-row merges. Quadrature is unchanged; grouped additions agree within contribution-based roundoff bounds. Audited structured cases showed no corruption.


- Add an owned native P1 Galerkin entry provider for HACApK SL/DL construction,
  sharing the existing singular and regular quadrature with the dense reference.
  On-demand managers retain geometry and a fixed-cap pair-block cache, with
  explicit route/storage diagnostics and no dense source entry table. Large
  dense-reference assembly merges task-local rows safely at shared vertices.
  Preserve dense-entry construction by default through 7,000 full P1 nodal
  DOFs; larger bodies use on-demand construction, an explicit time/memory
  tradeoff. Larger weak genus-1 solves require actual on-demand SL/DL and
  FMM P0, bounded at 20,000 faces / 10,000 full nodal DOFs. Dense/direct-P0
  and strong coupling limits remain. Record matched construction costs and
  residual/reciprocity/power checks; no general speed or linear-memory claim.


- Include the geometry updater's referenced input-path and panel-impedance provenance helpers in Simulink release archives, so extracted packages contain their MATLAB dependencies.

- Give fast-contracts a 120-second elapsed-time budget while retaining its required tests, assertions and fail-on-overrun check. Other tier budgets and host routing stay unchanged.

- Public validation records omit identifying machine/network/path metadata. Result writers record OS class and software/thread information; public evidence paths and documentation use neutral roles. A tracked-content privacy policy rejects new leaks, with exact documented exceptions for unchanged operational routing pending private configuration.

All notable changes to the `radia` package.  Format: each release lists
**what shipped** + **why** in compact form.  Packaged wheels on PyPI.

## 5.3.0 - 2026-10-08

- Genus-1 P1 SIBC supports an explicit HACApK body route with a loop/gauge
  bordered GMRES operator, sparse mass factor reuse, tagged panel impedance
  and per-panel ESIM in weak and strong coupling. Complete work, seam,
  residual and power gates are unchanged. Dense kernel-entry construction
  limits remain; source tables are released after compression.
  Frozen-loop diagnostics use the ordinary weak solver's unscaled gauge
  so tight controls do not introduce a gauge-row stopping floor.
- Reject genus greater than one for every workpiece backend and coupling
  mode: validated absolute heating requires every hole to be represented.

- Add geometry-boundary per-panel ESIM assembly for the native Simulink IH
  operators. The directly certified panel material state is frozen at a
  declared peak reference current; time-step amplitude outside its restricted
  operating band raises. This is not nonlinear time stepping. Material,
  frequency and reference-current changes invalidate geometry-update reuse.

- Add `radia.p1_linear.SolveP1Linear` and the MATLAB `p1Linear` wrapper
  for real lowest-order H(curl) magnetostatics on straight tetrahedra,
  in a finite domain with homogeneous tangential Dirichlet boundaries.
  Call outside TaskManager; the solver owns its parallel regions. The
  compatible current is solved with AMS-preconditioned CG and checked
  against the shared true-residual gate. Complex, periodic, Kelvin and
  higher-order problems are outside this API's scope.
- Register the linear API's numerical tests in solver-numerics and route
  both source and test changes to SparseSolv native CI. Document AMS-PCG
  for large supported real systems, ICCG for supported smaller systems
  and cross-checks, and ABMC as an explicit option whose per-iteration
  benefit does not guarantee a faster complete solve.


- Genus-1 P0 loop work now selects native Galerkin FMM at 512 or more
  surface faces (`--wp-loop-work-backend auto`); smaller cases keep native
  direct products. `dense` and `fmm` explicitly select either route in weak
  and both strong coil workflows. Far interactions are compressed; direct
  near/singular quadrature and the complete closure are unchanged. Results
  report the route, controls and NGSolve version; an unavailable FMM raises
  with the dense option, without fallback. The 0.1% heat-change budget is
  an implementation comparison, not a physical-accuracy bound.

- Genus-1 loop work retains the native singular Galerkin P0 single layer
  and uses its forward/transpose products, removing the COO-to-dense and
  face-permutation copies. Six products are reused for the row, reverse
  pairing and diagonal; conormal edge checks are vectorized. The quadrature
  and complete magnetic closure are unchanged. Direct assembly remains
  quadratic and still dominates its construction time and peak memory.

- Per-panel ESIM now defaults to the adaptive log-H table to reduce outer
  cell evaluations. Final certification still directly solves every panel.
  Select `--esim-panel-evaluator direct` to restore the reference evaluator;
  failed table construction raises with that guidance, without fallback.

- Per-panel nonlinear ESIM now connects the weak genus-1 loop and both
  strong coil routes on flat P1 dense genus-0/1 bodies. Material updates
  use the complete surface field at the actual current. A final EM re-solve
  and direct cells on every panel certify the same returned state; strong
  coil tolerance is at most one tenth of material tolerance. Material and
  inner EM histories are separate. Nonlinear port R/L are secant quantities
  at the accepted current, not values scalable to another drive. Higher
  bases, multiple handles and the strong native thermal handoff remain
  unsupported; this adds no general nonlinear-material accuracy claim.

- Fixed face-ordered panel impedance now supports linear strong coupling
  with the surface-coil and filament-coil solvers, for flat P1 dense bodies
  of genus 0 or 1. Every body response uses the specified face values,
  including loop current, local heat and complete reaction. Equal-face
  values retain scalar arithmetic; changing values or frequency refreshes
  the body factorization, while geometry work is retained. Returned powers
  and fields share the converged coil state. The strong Simulink thermal handoff remains unsupported; no new native model
  or physical-accuracy claim is implied.

- Scalar strong coupling now divides the surface-coil reaction RHS by mu0
  and uses complete mutual work from the total body current and incident
  electric projection. Previously the surface-coil redistribution was
  under-coupled by a factor mu0 and reaction omitted these total-field terms. A genus-1 circulating mode is solved during every
  coil iteration. Returned fields, currents and reaction share one state,
  with coil and body residual checks and an independent reaction/heat gate.
  Port resistance includes the change in coil self loss; it is no longer
  manufactured from body heat. The prescribed-source genus-0 route is unchanged.
  Fixed panel impedance and nonlinear strong ESIM remain separate extensions.

- Fixed face-ordered Zs now supports the weak flat-P1 genus-1 loop route.
  Weighted stiffness, loop electric work, complete reaction and local heat
  use every face value. Exported Ht retains the circulating mode, including
  faces with zero real impedance. Nonlinear genus-1 ESIM and strong panel
  coupling remain separate extensions.

- Genus-1 dense P1 SIBC loop closure now uses distributed Galerkin work
  with both tangential-current and normal-flux magnetic terms. Its
  magnetic source uses the scattered field; electric work and heat use
  the total field. This changes genus-1 results; the ordinary scalar BIE
  and genus-0 route are unchanged. Loop work reciprocity and seam
  diagnostics are reported. Flat undeformed triangular surfaces are required.
  A self-authored three-level ring study shows an approximately 1% current
  correction at its finest level. Historical cut-line results in that study
  fail the existing CLI reaction/heat power gate; corrected results pass.

- Per-panel weak P1 ESIM has an opt-in adaptive log-field table evaluator
  (`--esim-panel-evaluator table`) with empirical interpolation checks and
  direct certification of every panel at the final accepted field. Direct
  evaluation remains the default; call counts and separated timings are reported.

- Behavior change: the accelerator and Kelvin benchmark panels no longer
  call `Mesh.Curve` on a loaded `.vol`; `radia.mesh_curve.EnsureCurveOrder`
  keeps the geometry order stored in the file and curves only through its
  guarded checks. `calc_kelvin_benchmark` and Kelvin-enabled
  `calc_accel_magnet` now return an error dict when a CAD-less `.vol` has a
  lower geometry order than `fes_order >= 2` requires; previously the mesh
  was silently used with flat elements. Accelerator runs without Kelvin
  continue with the stored order. See `docs/ngsolve_integration/curve_order.md`.
- Automatic single-hole material carriers treat tangent, edge and vertex
  ray hits as ambiguous, retry other azimuths and heights, prove the ring's
  enclosure, and report diagnostics when no carrier is found.

## 5.2.3 - ICCG throughput and deterministic AMS corrections

- SparseSolv ICCG retains complex-symmetric defaults and uses natural row
  traversal for large serial triangular solves. Optional Hermitian
  positive-definite ICCG is available through Python `conjugate=True` and
  MATLAB `Conjugate=true`, with structural and encountered-curvature checks.
  Corrected the combined RCM/ABMC SpMV permutation and factor reuse after
  ordering or sparsity changes.
- AMS applies its existing sparse Cholesky coarse factors in a fixed block
  order, removing task-scheduling variation amplified by nearly singular
  gradient corrections. The numerical factorization and residual gates remain
  unchanged.

## 5.2.2 - Electromagnet block convergence reporting and B-H law

Contains everything in 5.2.1; `v5.2.1` and its wheel are unchanged.

- Electromagnet block, HDiv-VIM method (`panels/calc_accel_hdiv.py`,
  `em_design.EMDesignSpec`): the result JSON now carries the solver's own
  `nonlinear_final_relative_residual` and its tolerance (`residual`,
  `residual_kind`, `residual_tolerance`) instead of a fixed `residual=0.0`;
  a linear solve reports `residual: null`.  HDiv-VIM keeps its own solver and
  convergence contract (`radia.vim.Solve` defaults, recorded as
  `convergence_contract`), so the FEM iteration options that it never
  applied are gone: the DesignSpec no longer shows or sends
  `hdiv_solver`/`max_iter`/`tol`/`relax` for this method, and
  `calc_accel_hdiv.py` rejects `--solver`, `--max-iter`, `--tol` and
  `--relax`.
- `static_electromagnet`, `total_source_load="auto"`: when the surface-flux
  gate fails (a source that links the iron), the documented switch to the
  volume load now raises a typed `kelvin_solver.SurfaceFluxGateFailed`
  internally, records `load_selection["total_fallback"]` as a dict with the
  measured relative tangential residual, the tolerance and the selected
  load, and emits a `RuntimeWarning`.  An explicit `"surface_flux"` request
  still raises.  Correction to the 5.0.3 notes below: the C-type and coil-yoke
  three-engine drivers default to `"auto"`, not `"volume"`.
- `mixed_omega_newton` statistics report which monotone PCHIP branch of
  `radia.bh_law` the table took (`magnetization_pchip` or
  `flux_density_pchip`) instead of a generic `"pchip"`.
- Electromagnet block, Omega/A-Phi method (`panels/calc_accel_magnet.py`):
  the nonlinear material uses the shared `radia.bh_law` monotone PCHIP law
  inside the table and continues at the vacuum slope
  `B_max + mu0 (H - H_max)` beyond it, like the static electromagnet solver.
  The previous linear chord law held the last chord permeability beyond the
  table (claiming 10x B_max at 10x H_max), so saturated results change.
  Tables must start at [0, 0] with strictly increasing H and non-decreasing
  B, and the resulting law must be strictly increasing (dB/dH > 0 on every
  piece, needed for H(B)); others are rejected.  H(B) is solved to relative
  accuracy, so small nonzero B keeps its own nonzero H.
- Omega/A-Phi method, `--newton`: the Newton step now solves the tangent
  for the correction from the current nonlinear residual and adds it to the
  iterate; it previously solved the tangent against the chord source term,
  which is not a Newton step and diverged (also at 0.05 T).  It now converges
  in 5-8 iterations on the acceptance cases (Omega and A-Phi).  The
  correction solve keeps the 1e-6 true-residual gate, measured against the
  system load (`ApplyFiniteElementInverse(reference_norm=...)`, finite and positive)
  instead of the vanishing nonlinear residual.
- Omega/A-Phi method: `relax` is the fraction of the new material step, in
  (0, 1] (1 = full step), as the code always applied it; the help text said
  the opposite, and `relax=0` never updated the material yet reported the
  initial-permeability solution as converged.  Values outside (0, 1] are
  rejected.  The result also reports `nonlinear_relative_residual`, the
  residual of the panel's own discrete equations at the returned iterate.
- Omega/A-Phi method, energy: for a reversible nonlinear law `W_mag` is now
  the magnetic energy int(H dB) and `W_coenergy` the coenergy int(B dH), both
  from the shared `radia.bh_law` antiderivative on the solved field;
  `W_half_BH` keeps the former 0.5*int(B.H), which is an energy only for
  linear material.  `L` keeps its value, 2*W_half_BH/I^2, now described as a
  finite-domain B.H inductance estimate (Kelvin region excluded), not a
  validated flux linkage.  Hysteresis keeps its 0.5*nu_rev*|B|^2
  approximation and reports no coenergy.  Linear results are unchanged.

## 5.2.1 - SparseSolv ICCG contract and native MATLAB ICCG

Release candidate; publication and four-host acceptance are not yet complete.

- SparseSolv ICCG (`radia.sparsesolv_ngsolve.SparseSolvSolver`, `solve_iccg`)
  follows one documented contract, and **its defaults changed**: diagonal
  scaling on (the stop test uses the recursive residual of the scaled system),
  `tol=1e-8`, `maxiter=0` (2n), automatic IC shift from 1.0 in steps of 0.01
  (error if a pivot is still too small at shift 5), stagnation stop on with
  threshold 10 and count 10 (stop when the count is exceeded), and the best
  iterate, initial guess included, is returned.  Callers that relied on the old
  defaults (`tol=1e-10`, `maxiter=1000`, `shift=1.05`, no scaling, no
  stagnation stop) get different iteration counts and results; pass the
  options explicitly to keep a specific setting.  Results add
  `best_iteration`, `true_residual` (original system) and `actual_shift`.
  Now rejected instead of continuing: shift < 1, `tol <= 0`, negative
  `maxiter`/counts, zero or non-finite pivots (previously clamped), non-finite
  right-hand sides or initial guesses, `conjugate=True` with ICCG or COCR (use
  CG for Hermitian systems), unknown methods and symmetric-storage matrices.
  A zero right-hand side returns x = 0 and a converged initial guess returns
  before the IC factor is built.  The standalone `ICPreconditioner` keeps its
  fixed shift but now rejects shift < 1 and zero pivots.  Result JSON produced
  under the old defaults stays historical evidence.
- MATLAB: `radia.sparsesolv.ICCG` (native `sparsesolv.iccg`) runs the same
  ICCG contract on NGSolve matrix handles; `radia.sparsesolv.IC` documents
  that `Shift >= 1` is required (the native factorization rejects smaller values).
- PRIMA port-model export: `radia.prima_export.DescriptorPortModel` holds a
  real descriptor port model in impedance or admittance orientation (switched
  through the exact descriptor inverse; `FromPassiveReducedOrderInterconnectMacromodelingAlgorithmHACApK` for single-port
  PRIMA results).  `spicesim_subckt`/`write_spicesim_subckt` write an SpiceSim
  `.subckt` with one Laplace source per real pole section, in a proper
  orientation, from a pole-residue form checked against the descriptor
  response; `export_prima_lti_json` writes the `radia.prima.port_model.v1`
  exchange.  Unstable, defective or ill-conditioned poles, unpaired complex
  poles, a polynomial part of degree > 1, singular pencils, identically zero
  ports and models improper in both orientations are rejected.
- MATLAB/Simulink: `radia.simulink.loadPrimaPortModel` rebuilds the exchange as
  a `dss` model and checks its response at the stored frequencies; it rejects
  unsupported schemas, mismatched ports, an empty or non-positive check
  frequency list, a relative limit looser than the exporter's 1e-6, and
  non-finite responses or errors.  `addPrimaLTIBlock` places the model in an
  LTI System block and rejects improper models.
- `radia.prima_hacapk` descriptor branch now projects the MNA form
  `G = [[R, A^T], [-A, 0]]` (port vector `[0; e_port]`) instead of the
  symmetric saddle.  The Krylov basis is unchanged, `G + G^T` is positive
  semidefinite as PRIMA's passivity argument requires, and the previous
  symmetric-saddle projection could yield unstable out-of-band poles.
  `DirectCurrentInductanceResistance` returns `L = dZ/ds` at `s = 0` with the correct
  sign, and the series-chain model's `R_total`/`L_total` directly.

## 5.2.0 - Solver maintenance and label-specific cooling

Release candidate; publication and four-host acceptance are not yet complete.

- Thermal surface labels can specify independent convection coefficients and
  ambient temperatures in the Python/MCP thermal chain. Native Simulink scalar
  cooling inputs are unchanged.
- `SurfaceImpedanceModel` validates user-defined complex `Zs(H, T)` laws and
  tables, their frequency and validity domain, and peak-field heat flux.
  This is a material-evaluation API: local weak PEEC+BEM ESIM, nonlinear
  Simulink coupling and eddy-solution reuse remain unconnected and guarded.
- Sampled-current magnetic-field evaluation reuses the existing Biot-Savart
  kernel, and static normal lamination permeability has independent layered
  energy checks.
- The numerical CI lane includes thermal boundary-role regression tests;
  pure input and energy-audit contracts remain usable without native modules.

- MagLev demonstration names now identify their actual algorithms: sphere
  `G_lanczos`, TEAM 28 `team28_arnoldi_force.arnoldi_forces`, and rotating-magnet
  POD-Krylov result keys (`pod_krylov_*` instead of the former keys). Update demo imports
  and new-result consumers; these are demonstration interfaces, not package
  APIs. Numerical operations are unchanged. Historical JSON remains unchanged,
  and its evidence reader accepts both key conventions. No circuit is synthesized.

- **Planar optics convention unified (2026-10-01).** The right-handed frame
  uses `x = bend_axis × tangent`, with positive curvature bending toward
  `-x` and metric `1 + h*x`. `curvature_sign` applies the charge sign to
  every magnetic harmonic. The independent `gradient_sign` / `GradientSign`
  options and objective fields were removed; callers must update their
  keyword and positional arguments. FFAG defaults use charge sign `-1`.
  Native orbit curvature now follows this convention directly, so native
  callers must remove any previous extra sign reversal.

- **Restore analytic DtN continued fractions (2026-09-30).** Retirement is
  reversed for the exact/high-order non-reflecting boundary representation,
  including the public helpers, MCP topic and demonstration.


- Linear solve acceptance uses a shared 1e-6 true-residual limit, with an
  explicit fixed effective-load scale for small Newton correction equations.
- `solve_axi_eddy.total_current` now means cross-section current in amperes;
  planar and axisymmetric excitation is restricted to `driven_region`.

## 5.1.0 - NGSolve 2607 and induction-heating thermal chain

Published wheel: `v5.1.0` (`cc8f4b875`). Shared-runtime deployment and
MATLAB/Simulink acceptance are tracked separately and remain under verification.

### Compatibility changes

- mixed Omega uses Newton; its Picard API and Picard-only options were removed.
- Retired reduction MEX commands, VIM APIs and the URN reduction route were
  removed; Simulink MagLev/TEAM 28 use Foster models.
- The former Pade comparison API was removed. The analytic boundary API was renamed to
  `continued_fraction_*` in `1ecfde37f`, removed before 5.1.0, and is restored
  under Unreleased above; it is not present in the 5.1.0 wheel.
- Direct FE solves, including PEEC routes, select SparseCholesky rather than
  PARDISO. MKL remains the dense BLAS/LAPACK backend.

- **NGSolve/Netgen 6.2.2607 accepted (2026-09-29).** This supersedes the
  previous decision to retain 6.2.2606. Compatibility helpers follow the
  current runtime; historical validation retains its recorded version.
  Periodic identification inventories accept Netgen's identification ID.
  SciPy now requires 1.12 for the pressure-Schur CG relative-tolerance API.

- **Exact, verified heat-source transfer.** `radia.ih_thermal` ties every
  `.sol` to its mesh through a required `.sol.json` sidecar (mesh digest,
  H1 order, DOF count, quantity, heated boundaries, EM power, frequency) and
  loads fields without curving the mesh. A `.sol` without a sidecar is an
  error; `python -m radia.ih_thermal sidecar` adopts a trusted pair
  explicitly. Thermal heat-flux vertices are projected onto the EM heated
  surface under an explicit distance tolerance, with no zero-flux fallback.
  The circumferential average (`--q-phi-average`, and the axisymmetric
  solver) cuts every EM triangle at meridian arc-length bin edges, and
  splits triangles pierced by the axis, so it integrates the P1 source
  exactly, conserves power and has no azimuth sampling error; bodies that
  are not of revolution are rejected. Every transfer, including each
  rotation resample, is gated against the EM power over the sidecar's
  boundaries (`--power-tolerance`); thermal boundary names are never
  borrowed. Output, probe and source failures fail the run.
  `--q-phi-average-n` is removed; `--n-phi-samples` drives an independent
  ring check.
- **No fallbacks in the EM-to-thermal chain.** The q_surf producers write
  a P1 field gated at 2 % against the solved loss; |H| outside the EM
  table, a coil-current time outside its CSV, an out-of-range material
  table and a non-converging step are errors (`--max-halvings N` allows N
  explicit, reported step halvings; default 0). `--q-uniform` with any
  spatial-source option is an error.
- **Overheating is reported.** `thermal_exposure` integrates the volume
  above given temperatures over integration points, locates it, and
  reports the temperature spread around the hottest ring;
  `--exposure-thresholds` and `--temperature-limit` add it to heat results
  as an optimiser constraint.
- **Case depth with explicit ray outcomes.** `CaseDepth` and
  `python -m radia.ih_thermal_post depth` classify each ray as `ok`,
  `not_reached`, `through`, `beyond_span` or `edge` instead of reporting a
  probe length as a depth; station origins are projected onto the material
  surface, and meridian stations report the depth range over the azimuth.
  A hot ray that reaches a hole or the far surface reports the exit point.
  The command reads the region and geometry from the temperature sidecar.
- **Temperature-dependent materials.** `--material-table`
  (`T_C,k_W_mK,cp_J_kgK`), `--latent-heat` and `--latent-range` switch the
  heat solvers to an enthalpy backward-Euler Newton integrator. The energy
  balance is checked at the end of every run (tolerance 1e-4; the tests
  close it below 1e-6).
- **Coupled axisymmetric eddy-current + heat solver**
  (`radia.ih_axisym_coupled`, `calc_ih_axisym_coupled.py`): volumetric
  A_phi with element-wise sigma(T), mu_r(T), re-solved from the temperature
  (staggered), with an exact coil/Joule power identity checked every
  solve and a Bessel-solution check to 5e-4 on a mesh resolving the skin
  depth by three elements. A skin-depth gate (`--skin-resolution`, default
  one element per skin depth on the workpiece interface) refuses coarser
  meshes at every EM solve.
- **Frozen-|H_t| sources refused by default.** A two-route validation
  (`validation_test/induction_heating/coupled_curie_cylinder.py`) shows
  that freezing the EM run's surface field is wrong for ferromagnetic
  workpieces crossing the Curie band. `--em-table` therefore needs
  `--allow-frozen-ht`, and `calc_heat_with_em_table` documents that it
  holds for non-magnetic parts only; the latter also no longer turns
  unmapped |H_t| into zero.
- EM runs write a P1 `_Ht.sol` with a sidecar next to `qsurf.sol`.
- **Rotating parts of any shape.** `ih_thermal.RotatingSurfaceSource`
  tabulates the source in the body angle and applies, per time step, its
  exact average over the angles the step sweeps; the previous per-step
  sample at one angle aliased (a step of one revolution saw the part where
  it started). A body of revolution uses one EM solution turned with the
  part; any other part (cross holes, flats) uses `--rotor-states`, a
  manifest of one EM solution per rotor angle over its symmetry period
  (world or body frame), expanded to the revolution through the declared
  n-fold symmetry and gated by `--angle-step-tolerance`. A part that is not
  of revolution given one EM solution is refused.

## 5.0.3 - HDiv validation and solver maintenance

Published 2026-09-28 after exact tag-wheel and Simulink/MEX acceptance on
validation host, 100, worker-a and worker-b. Deployment status is tracked separately from
artifact acceptance by `release_quad done`.

- Conforming HDiv mass-Riesz solves use NGSolve SparseCholesky. Local dense
  Cholesky blocks remain unchanged. True residuals, cache replacement, batched
  right-hand sides and non-SPD rejection are protected by numerical CI.

- Arc-current quadrature now has fixed production tolerances (relative
  `1e-9`, absolute scale `1e-12`). The validated far-interval Gauss shortcut
  is always enabled and falls back to adaptive integration when its paired
  rules disagree. The experimental `PrcArc` option, `--arc-rel-tol` validation
  switch and `RADIA_ARC_FAR_RULE` environment switch have been removed.
- HDiv validation now follows the supported WEDGE field quadrature, symmetric
  outer rules and coupled multi-iron dispatch. The HEX compression gate uses
  a sufficiently large grid without disabling the production support-radius
  safeguard. Full/image comparisons retain explicit roundoff tolerances;
  these checks do not establish accuracy or speed for every ESRF model.
- The high-level mixed total/reduced Omega API now accepts `auto` source
  loads by default. With B-H material, exact source representation,
  `total_hodge`, and an explicit trace tolerance, it selects surface flux.
  A failed surface tangential gate restores the total volume load and records
  the reason in `source_trace["load_selection"]`. Other configurations retain
  volume loads, and explicit load choices are unchanged.
- This API change postdates the immutable 5.0.2 release. Historical field
  records retain their original settings and implementation identities.
  C-type/coil-yoke validation drivers explicitly select their source load
  (their CLI default remains `volume`); they do not inherit the API's `auto`.
  The hybrid-undulator driver uses `global_physical` and retains volume loads.

## 5.0.2 - Material assembly optimization

Published tag `v5.0.2` (`f6a682eac`). Evaluate the material tangent tensor once
per quadrature point in the HDiv material assembly.

## 5.0.1 - Source caching and mixed Omega controls

Published tag `v5.0.1` (`5757126e6`). Memoize source evaluation across the whole
solve, avoid air-side coil evaluation in iron material updates, and bind ESRF
mixed Omega solver controls to checkpoint identities.

## 5.0.0 - HDiv-MMM production milestone

Published as `v5.0.0`. The numerical scope and historical evidence below
remain separate from subsequent four-machine deployment gates.

- Promotes the HDiv-MMM production milestone with reproducible ESRF6 nominal
  nonlinear three-engine acceptance: full iron mesh, BDM1, no IMA, and
  second-order FEM. HDiv-MMM, reduced-A and mixed total/reduced Omega all
  converge; the maximum pairwise relative RMS field difference at the 27 core
  probes is 0.781862%, below the predeclared 3% acceptance threshold. This is
  cross-formulation agreement, not an absolute field-error bound or a blanket
  qualification of BDM2, IMA, strong saturation, or hysteresis. The recorded
  run uses the official 4.95.91 candidate wheel from source `59b094d8`; it is
  not represented as a run of the newly versioned 5.0.0 wheel.
- The accepted three-engine result, exact mesh/runtime identities, raw
  quadrature comparison and replayable gates are retained under
  `validation_test/esrf_three_engine/results/candidate_59b094d8/`.
  Fast CI now replays these records and rejects empty or incomplete residual
  block diagnostics, mismatched field arrays and non-finite observations.

- ESRF6 mixed-Omega production validation now rebuilds the total-volume Hodge
  source at the same `bonus_intorder` as every volume/interface solve, records
  the alignment per row, and applies a predeclared high-rule plateau gate.
  Formal three-engine runs can require and record a non-editable wheel runtime
  plus the exact native/Python implementation hashes.

## 4.95.92 - Corrected axisymmetric IH thermal handoff

Released 2026-09-14.

- Corrected the 3D-EM-to-2D-axisymmetric-heat surface-loss projection to
  evaluate the source mesh on its boundary facets rather than through a volume
  lookup.  The handoff now records sample and vertex coverage and fails fast
  instead of silently assigning zero heat flux to unmapped target vertices.
  The default azimuthal sampling count is 128.
  Axisymmetric heat results now also report the physical revolved volume and
  volume-weighted mean temperature.

- Split IH thermal boundary selection into explicit heat-flux, convection,
  and radiation roles. The former empty `surface_label` default silently
  applied every term to every workpiece boundary and could create or conceal
  inner-surface hotspots on multi-sideset meshes; the legacy option now fails
  with migration guidance. Thermal results include boundary-wise area and
  input-power audits. The EM-to-thermal `q_surf.sol` handoff is now fixed to
  P1 independently of EM and thermal solve order, avoiding invalid
  reconstruction of hierarchical high-order H1 coefficients from vertices.
  Axisymmetric heat now also rejects active surface selectors containing the
  zero-revolved-area `r=0` symmetry axis, including broad labels shared with
  physical surfaces.
- Decoupled IH thermal field order from serialized mesh geometry.  The 3D,
  axisymmetric, and EM-table heat solvers now preserve a loaded `.vol` exactly
  instead of calling `Mesh.Curve(fes_order)` after import; that call can silently
  destroy a curved CAD mapping (a reported curved mesh inflated its boundary
  area by many orders of magnitude).  Results now record the input curve order,
  domain/boundary measures, and the no-post-load-Curve policy.

- HDiv 3D energy-Newton now evaluates material energy, residual and tangent on
  shared quadrature samples and rejects exhausted Armijo searches. `nl_tol`
  now bounds the assembled nonlinear residual relative to the fixed stage
  source-load norm (initial residual for zero source), rather than a relative
  step or settled-step criterion. Existing numerical tolerance values are not
  equivalent to the former ones; campaigns must record and check
  `nonlinear_final_relative_residual`. This change does not redefine the
  stopping criteria of the separate Picard and FEM solvers.

- Added an independent three-dimensional HCurl-VIM validation of the MagLev
  ECB plate-force model.  Rank and mesh refinement converge below 0.2%, but
  the scalar local-reaction model differs from the converged 3-D lift by 63%
  at 50 Hz, 87% at 500 Hz, and 89% at 5 kHz on the recorded plate case.  The
  scalar Foster API now warns that it is not a quantitative 3-D model;
  `ComputeLorentzForceTorqueViaHCurlVIM` is the recommended common
  force/torque route.
  `ComputeLorentzForceViaFosterVerified` separately detects an
  insufficient Foster basis and falls back to the direct scalar solve, so
  high-frequency truncation error is no longer accepted silently.  Results
  produced by the scalar ECB model, including 4.95.91, should not be used as
  quantitative three-dimensional MagLev forces and must be recalculated with
  the HCurl-VIM route.
- Split IH thermal boundary selection into explicit heat-flux, convection,
  and radiation roles. The former empty `surface_label` default silently
  applied every term to every workpiece boundary and could create or conceal
  inner-surface hotspots on multi-sideset meshes; the legacy option now fails
  with migration guidance. Thermal results include boundary-wise area and
  input-power audits. The EM-to-thermal `q_surf.sol` handoff is now fixed to
  P1 independently of EM and thermal solve order, avoiding invalid
  reconstruction of hierarchical high-order H1 coefficients from vertices.
  Axisymmetric heat now also rejects active surface selectors containing the
  zero-revolved-area `r=0` symmetry axis, including broad labels shared with
  physical surfaces.
- Decoupled IH thermal field order from serialized mesh geometry.  The 3D,
  axisymmetric, and EM-table heat solvers now preserve a loaded `.vol` exactly
  instead of calling `Mesh.Curve(fes_order)` after import; that call can silently
  destroy a curved CAD mapping (a reported curved mesh inflated its boundary
  area by many orders of magnitude).  Results now record the input curve order,
  domain/boundary measures, and the no-post-load-Curve policy.

- Fixed MATLAB SpiceSim binary RAW precision/layout validation and transient
  state injection. Unsupported layouts, malformed payload sizes, missing or
  ambiguous `.end` directives, and unsupported hierarchical inductor states
  now fail explicitly. Added SpiceSim-generated binary/ASCII regression fixtures.

- `release_quad ci-verify` requires native release evidence on the exact SHA
  before tagging. The isolated build environment imports its dependencies
  immediately after installation so missing modules fail before the build.
  The native check has a distribution-specific name; another package's
  `build-test`, a skipped run or a neutral result cannot substitute for success.
- Added `bibliography_get_entries` so PowerPoint and other non-LaTeX generators
  can resolve ordered BibTeX keys from the bundled canonical bibliography and
  record its SHA-256 instead of carrying hand-written reference lists. Added
  the ten records needed by the IGTE 2026 SIBC talk and corrected the
  Senior impedance-boundary paper to its DOI-backed 1960 publication year.
- Added the presentation rule that a claim such as “generated from the
  canonical references.bib” is valid only when the build actually calls the
  bibliography API, fails closed on missing keys, and records provenance.
- Promoted the sparsesolv Hiruma benchmark to
  `validation_test/sparsesolv/hiruma/`.  The tracked `mesh1_2.5T.vol` fixture
  has explicit material-interface ownership, a strict label contract and a
  passing `check-vol` report.  Its Compact AMS + COCR gate fixes the mesh hash
  and FE dimensions, accepts 140--150 iterations and a true residual no larger
  than 2e-10, and records timings without treating machine speed as a golden.
  The four larger meshes remain optional scaling inputs.

## 4.95.91 - Corrected MagLev ECB force reconstruction

Released 2026-09-11.

- Made the MATLAB MEX `Matrix.matvec` gateway enter an NGSolve TaskManager
  region, matching `matvec_into`. This prevents the TaskManager-parallel real
  AMS path from intermittently returning its zero initial guess; the native
  MATLAB parity regression now repeats that direct solve three times.
- Refined recurring presentation agendas: full research talks now target four
  or five content-derived sections, agenda rows contain section names only,
  and explanatory taglines reduce the outline score. Each transition still
  repeats the same list and highlights only the section beginning there.
- Corrected `radia.maglev.ecb.lorentz.ComputeLorentzForceViaFoster`, which
  built the eddy current as `J_y = -omega sigma Im(v)` from a scalar `v` that is
  the reaction-field z component in tesla. That gave a current density in A/m^3
  with the wrong parity: zero lift for a centred magnet and a horizontal force
  that mirror symmetry forbids, 1906 N at 5 kHz against an 11.7 N physical
  bound. The current is now `(1/mu) curl(v z)` with the full dipole field, the
  drive projection keeps the boundary values of B_z, and the function returns
  `(F_x, F_y, F_z)` instead of `(F_x, F_z)`. No caller in the repository used
  it; **any result obtained from it before this release is wrong.**
  `validation_test/maglev/ecb_foster_lorentz_reference.py` locks it against a
  direct solve of the same scalar PDE and basic invariants.  That evidence does
  not establish quantitative 3-D accuracy; see the Unreleased 3-D result above.

## 4.95.90 - Recovered motor torque and completed the AMS contract

Released 2026-09-11.

- Recovered the air-gap electromagnetic torque of `calc_motor_transient`, which
  collapsed to round-off. The contour integral passed `grad(A)` straight into a
  boundary integral over the internal `airgap_mid` edge, which evaluates a
  volume field in the wrong space: on the PMSM golden case the machine reported
  max|T_em| = 1.1e-13 N m where it now reports 13.9 N m, so the mechanical
  equation was never driven by the field. **Motor transient torque, and the
  speed and angle histories that depend on it, from releases up to and
  including 4.95.89 must be recalculated.**
- Added the planar air-gap torque kernels to `radia.force_ngsolve`:
  `air_gap_maxwell_torque_line_2d` (single contour; the default, and the route
  the script always intended) and `air_gap_maxwell_torque_arkkio_2d` (the
  gap-thickness average that Arkkio's method actually is). `calc_motor_transient
  --airgap-torque {line,arkkio}` selects between them, and the force-result
  `method` now names the route that ran instead of always claiming Arkkio.

- Generalized recurring-outline detection to accept author-defined two-to-eight
  section taxonomies even when each divider is titled with its current section
  rather than ``Outline``.

- Rejected non-lowest-order HCurl input to the SparseSolv AMS preconditioners.
  The Python constructors accepted an order-2 `nograds=True` system, whose
  discrete gradient still has one column per vertex, and silently fell back to
  smoothing on the non-edge dofs (about five times more CG iterations on a unit
  cube); the MATLAB MEX already rejected it. The C++ constructor now requires
  every discrete-gradient row to be an edge-vertex pair, so both routes raise.

- Corrected the SparseSolv README: AMS iteration counts are not
  mesh-independent (144 to 499 over a 9.3-fold DOF increase in its own table),
  and the Hiruma benchmark meshes are documented as not distributed.

- Changed the presentation outline guidance and check to require the complete
  agenda at each major section transition, with only the section starting now
  distinctly emphasized. A one-time agenda or sparse section card no longer
  counts as recurring navigation.
- Made recurring-outline validation discover the author's section names from
  the repeated agenda instead of requiring Motivation, Method, and Results.
  Four-part and domain-specific structures such as Theory or Implementation
  now receive the same structural validation.

## 4.95.89 - Safe AMS setup and reliable native release packaging

Released 2026-09-11.

- Installed pytest explicitly into the native-release job's run-local Python
  environment. Tag builds no longer depend on pytest leaking in from the
  self-hosted runner and can execute the checked native-smoke tier after build.

- Installed the `build` and `wheel` packaging tools in that same isolated
  environment so a successful native smoke run can proceed to wheel creation
  without relying on packages inherited from the runner host.

- Corrected the SI normalization of `rad.FldFrc` for H-field inputs, replacing
  a spurious factor of about 6.33e11 with the Maxwell-stress result. **Force
  values obtained from `rad.FldFrc` before 4.95.89 must be recalculated.**
- Added the shared NGSolve-symbolic harmonic Maxwell-stress kernel in
  `radia.force_ngsolve`. Its current consumers are `calc_fem_kelvin.py` and
  `radia_mcp.radia_ngsolve.force`; Motor and MagLev are not yet wired to this
  kernel.
- Upgraded virtual-work and coenergy endpoint derivatives to second order for
  nonuniform and periodic samples in both Python and MATLAB.

- Retired `SolveMagnetostaticReducedOmegaKelvin`: calls now fail explicitly
  because its Kelvin exterior/interface convention is not validated. Migrate
  to the total/reduced Omega API with explicit interface/source data. Preserve
  the nonmatching historical comparison in `validation_test`, not as proof of
  complementary bounds or variable-transformation equivalence.

- AMS construction and matrix updates now reject active NGSolve TaskManager
  contexts with a catchable error before hierarchy setup. Real/complex factories
  and compatibility aliases are covered by subprocess regressions; parallel
  application of an already-built preconditioner remains supported.
- The Hiruma AMS benchmark now keeps its epsilon shift in the real
  preconditioner surrogate only. The physical complex system remains unshifted,
  and historical shifted-system timing data is labeled accordingly.
- Native tag builds now derive Cubit-only target enablement and its CMake path
  from the confirmed install directory, then embed fixed paths without delayed
  batch expansion. This prevents a stale runner variable or an unescaped
  parenthesis in the generated batch block from entering Cubit configuration.
  Release-ref discovery also cannot block on an interactive credential helper.

- AMS construction and matrix updates now reject active NGSolve TaskManager
  contexts with a catchable error before hierarchy setup. Real/complex factories
  and compatibility aliases are covered by subprocess regressions; parallel
  application of an already-built preconditioner remains supported.

- Simplified Eqnedit64 automation to a single input/output conversion contract
  and migrated the `eqnedit64` package plus `radia-mcp.presentation` bridge to
  it, while retaining the older native switches only as compatibility inputs.

## 4.95.81 - Projected box response and trace-safe magnet validation

Released 2026-09-04.

- Corrected Mixed Galerkin drive projection to retain boundary hat-function
  contributions through the full mass matrix, and added the coupled Schur
  formulation for box conductors.
- Recorded exact heat-content, independent edge/corner amplitude, and passive
  real-pole time-domain evidence in the canonical validation artifact.
- Made the ESRF three-engine comparison evaluate every formulation through the
  same microscopic volume average, avoiding ambiguous one-sided finite-element
  traces at observation points on internal faces.
- Hardened isolated release worktrees and two radia-mcp runtime paths without
  expanding the normal CI scope.

## 4.95.77 - Mixed Galerkin and native NGSolve MATLAB parity

Released 2026-09-02.

- Promoted the mixed-Galerkin cylinder, sphere, square, edge, wedge, cube,
  and time-domain studies into the validation lane with one canonical JSON
  result artifact. The review also records the failed separable 3D edge-basis
  attempt instead of presenting it as a completed repair.
- Stabilized the disk Pade reference in its dimensionless diffusion
  variable, added fail-fast input contracts, and preserved geometric
  similarity across scaled conductors.
- Extended the standalone MATLAB MEX boundary for NGSolve finite-element
  spaces, free DoFs, matrix-vector operations, and coefficient components.
  The public Python API is the numerical oracle for 100 core cases, 500
  breadth cases, 20 matrix-free scale cases, and 15 manufactured solutions.
- Added a checked pybind11-to-MEX bridge skill so future native capabilities
  share one C++ kernel while retaining independent MATLAB lifecycle, ABI,
  error, and performance gates.

## 4.95.76 - HDiv-MMM section optics and certified topology

Released 2026-09-01.

- Published the HDiv-MMM topology workflow on the current mainline with
  exact active-state reuse, bounded zero-rank fallback, and charge-map
  de Rham regression coverage.
- Added section-optics inverse design for curved accelerator magnets. The
  transfer-map specification is converted into a minimum-physical-field
  correction, with an explicit controllability diagnostic, correct
  endpoint-safe integrated-bend quadrature, a MATLAB batch entry point, and
  a result-bearing WebGUI notebook.
- Added Cubit high-order volume-accuracy fixtures and smoke coverage, and
  made the FFAG HDiv-MMM PoC expose its proposal-solve and performance
  controls as a checked CLI contract.

## 4.95.75 - Cyclic nonlinear FFAG closure

Released 2026-08-31.

- Closed the periodic-density filter contract for cyclic FFAG topology
  optimization. Filtered element values are projected back onto their cyclic
  equivalence classes before every physical solve, and the reverse chain uses
  the same self-adjoint group average before the filter transpose.
- Strengthened the Cubit 2025.12 fold-12 nonlinear certificate with exact
  geometry/mesh provenance and an independent rotation-covariant BDM2 source.
  The sector and explicit 96-HEX ring agree at source-scaled tolerances, while
  the prescribed-source direct field evaluators agree at roundoff.
- Preserved TeX semantics when exporting equations to Office MathML. Delimiter
  sizing, legacy and extended math alphabets, explicit spacing, text-box
  whitespace, ellipses, and nonbreaking spaces now normalize predictably;
  unsupported control sequences fail before a slide can be generated.

## 4.95.74 - Cubit cyclic FFAG topology densities

Released 2026-08-31.

- Added a real Coreform Cubit lane for connected FFAG return-yoke sectors.
  Cubit builds the ACIS sector and explicit full ring as pure curved-Q2 HEX
  meshes; Radia adds checked rotational point identifications without
  reconstructing the geometry.
- Added an explicit periodic material-density quotient map. Topology
  optimization expands reduced design variables to all elements, contracts
  element gradients and volumes with the exact transpose map, and keeps
  element-wise checkpoints and result artifacts compatible with existing
  workflows.
- Validated the sector against the explicit full ring with the production C++
  monotone-BH Picard/mass-Riesz solver. The gate records both the small
  cancellation-residual relative field error and the physically scaled source
  error; hysteresis remains outside this release contract.

## 4.95.73 - Curved HEX BDM2 and cyclic FFAG sectors

Released 2026-08-30.

- Promoted mapped and curved-Q2 HEX BDM2 material solves to the production
  lane. Complete-host tensor rules preserve high-order volume/surface charge
  cancellation for smooth pairs, while target-anchored radial Duffy rules
  resolve adjacent and self interactions without choosing a reference-cell
  diagonal.
- Added the matching native field path by converting affine HEX subcells to
  exact sextic-volume and quartic-surface polynomial sources. Focused Cubit
  evidence now checks a genuinely non-affine curved mesh, a physical demag
  spectrum, loop-nullspace annihilation, and direct-field agreement.
- Closed connected FFAG sectors in both supported formulations: conforming FEM
  identifies the two periodic HDiv traces and removes artificial seam charge;
  broken-HDiv VIM pairs the two rotation-related facet-charge rows while
  retaining independent element unknowns. Curved-Q2 face nodes, one-to-one
  periodic identifications, and operator-cache reuse are all fail-loud checked.

## 4.95.72 - HDiv entry strategies and repository hygiene

Released 2026-08-30.



## 4.95.71 - Three-formulation C-yoke convergence

Released 2026-08-30.

- Stabilized nonlinear periodic-Kelvin reduced-A by assembling the HCurl
  Picard operator as symmetric, using the MKL PARDISO SPD path with an explicit
  gauge regularization, and failing loudly on non-finite or excessive linear
  residuals. The former general-PARDISO path could intermittently lose several
  digits and prevent material convergence.
- Made reduced-A invert the same monotone PCHIP B(H) law used by HDiv-MMM and
  Omega-reduced-Omega, including the same vacuum-slope continuation, instead of
  defining an independent piecewise-linear H(B) material.
- Added a Cubit/ACIS geometric mesh-family builder and a fresh-process
  three-formulation convergence certificate with observed-order, Richardson,
  final-spread, combined-uncertainty, and independent-host reproducibility
  gates.

## 4.95.70 - Periodic-Kelvin C-yoke validation

Released 2026-08-29.

- Added a self-replaying Cubit/ACIS C-yoke validation that compares iron-only
  HDiv-MMM against Omega-reduced-Omega on a locally refined spherical Kelvin
  domain, with exact reflected topology, periodic identification, one coil,
  one material law, and hash-checked per-engine checkpoints.
- Unified the nonlinear HDiv and Omega B-H law as monotone PCHIP interpolation
  with vacuum-slope continuation beyond the final table point. The nonlinear
  order-2 primary comparison closes to 0.18032% relative RMS in the useful gap
  core; the retained order-1 failure remains 5.85% and is identified as a
  discretization limitation rather than an interpolation mismatch.
- Hardened the periodic Kelvin scalar/vector potential paths, propagated the
  requested HACApK rank cap through the native build, and made the C-yoke
  checkpoint provenance sensitive to the exact solver, coil, and pybind
  implementation.

## 4.95.69 - Typed Simulink optimization and IH telemetry

Released 2026-08-29.

- Released `radia-optuna` 0.1.5 as a standalone PyPI distribution and updated
  the `radia[optuna]` and `radia[optuna-upstream]` extras to that independently
  versioned, four-machine-validated wheel.
- Added fixed-width `OptunaMonitorBusV1` and `IHMonitorBusV1` contracts with a
  shared versioned status header. The student optimization model now exposes a
  compact typed monitor bus, while the IH model keeps fan-out wiring inside one
  masked monitor subsystem and preserves normalized trial and field histories
  in durable table/MAT artifacts.
- The standalone Optuna package includes the student-facing Simulink workflow,
  a 150-test MATLAB suite, executable upstream evidence for every required
  shared API entry, installed-wheel isolation checks, and public historical_cpu_worker performance
  evidence. On the checked historical_cpu_worker workload MATLAB was faster than upstream Python
  for scalar, grouped-conditional, and trial-table operations; four-worker
  objective batching achieved 2.36x speedup while preserving seeded proposals.
- Completed the previously named MATLAB Optuna sampler gaps against the pinned
  4.9.0 oracle: concurrent-RUNNING constant-liar TPE, source/separable/margin/
  learning-rate CMA-ES modes, pruned CMA history, and native unscrambled Sobol
  through 21,201 dimensions. The 21-command optimizer MEX uses contiguous
  Gray-code updates and is faster than SciPy for the checked 64-by-4096 batch.
- Indexed the MATLAB Study history stores, batched timestamp materialization,
  and added an explicit versioned MATLAB/JSON/Optuna-storage handoff that
  preserves names, constraints, attributes, metric names, and trial state.
  Missing or incompatible MEX gateways still fail loudly; no silent fallback
  was introduced.

## 4.95.68 - BDM2 TET directional sensitivity correction

Released 2026-08-29.

- Corrected the physical x/y/z contraction of degree-one Newtonian moments in
  BDM2 TET ChargeGram directional derivatives. The native regression now
  cross-checks the complete Gram and volume self-block against finite
  differences and verifies rigid-translation invariance and fifth-degree
  homogeneity.
- Replaced message-text matching in the shared block-PCG breakdown path with a
  typed zero-numerical-rank exception, preserving unrelated runtime failures.
- Added the production HDiv-MMM implementation review, including explicit
  capability limits and independently measured remaining validation gaps.

## 4.95.67 - Mainline HDiv-MMM release certification

Released 2026-08-28.

- Certified the deterministic HDiv-MMM and HACApK implementation from 4.95.66
  on the current mainline native build. The focused suite covers concurrent
  Charge-Gram construction, failed-build state recovery, image-folded diagonal
  safety, deterministic repeated solves, coupled HDiv/HCurl routes, transient
  workflows, and field reconstruction.
- Updated `radia-optuna` to 0.1.4. The MATLAB implementation retains the complete
  816-member Optuna 4.9.0 public inventory while tightening seeded numerical
  parity, distribution encoding, QMC and TPE behavior, trial import, and
  installed-wheel contracts.
- Updated `radia-mcp` to 1.4.48 with stronger MATLAB/Optuna oracle reporting,
  Japanese grant-genre safeguards, and presentation/figure diagnostics for
  reusable research outputs.
- Hardened the independent Optuna release gate across Windows checkout line
  endings and non-reproducible native builds. CI still requires byte-exact
  same-workspace payloads; four-machine consumers recheck the exact CI wheel
  SHA256 and validate its MEX as a Windows x64 binary.

- Added a Japanese-only readability score to `mcp-server-grant-writing` and
  exposed it through the integrated grant health report. The six-axis score
  diagnoses Japanese writing mechanics without mixing in English prose or
  claiming to predict scientific merit or funding decisions.
- Required an explicit Japanese document genre before grant scoring. Research
  manuscripts now receive a non-scoring `wrong_genre` response and are routed
  to paper-writing instead of being judged by grant-proposal criteria.
- Hardened `mcp-server-grant-writing` initialization and tool metadata so MCP
  clients receive server instructions, package version, titles, and complete
  read-only annotations.

## 4.95.66 - Deterministic HDiv H-matrices and complete Optuna oracle surface

Released 2026-08-28.

- Made HACApK callback and build state process-safe across HDiv-MMM, PEEC, and
  Stream Function use. Charge-Gram builds now isolate symmetric-fill and active
  diagonal state, clear failed rebuild state, guard CG breakdown, size hot
  scratch buffers deterministically, and propagate callback failures only after
  the C worker boundary has joined. The Stream Function ACA+ path shares the
  same operation lock and fail-loud exception channel.
- Updated `radia-optuna` to 0.1.3 and closed the pinned Optuna 4.9.0 public API
  inventory: all 816 symbols and members are present and oracle-mapped. The
  differential suite covers 115 MATLAB tests, storage and trial-data contracts,
  samplers, artifacts, terminators, integrations, visualizations, gRPC, retry,
  and evaluator surfaces while retaining the standalone 20-command MEX and
  Simulink distribution boundary.
- Strengthened clean-checkout, platform-stable oracle-hash, MCP quality, and
  installed-wheel verification so release evidence is tied to the exact source
  and independently packaged MATLAB Optuna artifact.
- Added a language-specific adjacent-reviewer readability gate to
  `mcp-server-paper-writing`. Japanese and English prose are now evaluated
  separately, TeX math and floats are excluded, and cognitively dense prose
  can no longer pass on layout and structural checks alone. Findings retain
  exact sentence source lines and are exercised by the stdio server self-test.
- Restricted the paper-writing recommendation policy to the three venues that
  match Radia's publication strategy: IEEJ, IEEE, and the accelerator
  community. A new MCP policy tool classifies concrete venue names, rejects
  unrelated targets, preserves independent Japanese/English review lanes, and
  lets the submission gate apply IEEJ keyword blocks without imposing the
  IEEE-only keyword form.

- Added a language-specific adjacent-reviewer readability gate to
  `mcp-server-paper-writing`. Japanese and English prose are now evaluated
  separately, TeX math and floats are excluded, and cognitively dense prose
  can no longer pass on layout and structural checks alone. Findings retain
  TeX source lines and are exercised by the stdio server self-test.

## 4.95.65 - Validated Cubit Nastran interchange

Released 2026-08-27.

- Hardened the standalone `cubit-mesh-export` Nastran interchange path for
  commercial-solver handoff: the Radia menu calls `export nastran_bdf`.
  Corrected 2D coordinates and properties, group cards and PID
  collisions, and added real-Cubit plus independent pyNastran validation.
- Added an executable MCP consumer gate that keeps producer validity separate
  from downstream import, remeshing, element-order, bounding-box, material,
  and set-semantics checks. Rebuilt the bundled Cubit `.ccm` from the reviewed
  source and retained strict NGSolve/Netgen 6.2.2606 ABI pins.

## 4.95.64 - Active HDiv H-matrix and Stream Function optimization

Released 2026-08-27.

- Accelerated the HDiv-VIM H-matrix path with active-leaf pruning, fused
  batched application, block-local mass factorization, and batched Riesz
  solves. Exact topology-state reuse now revalidates the true residual and
  inactive constraints before accepting cached state, while the tuning gate
  requires an accuracy-preserving measured speedup over the accepted action.
  Active-charge and leaf-pruning diagnostics are available through matching
  Python and standalone MATLAB MEX APIs. The checked 86-test MATLAB/Simulink
  validation artifact was regenerated against the exact release MEX.
- Vectorized cyclic tetrahedral image assembly and expanded regression coverage
  for alternating reductions, BDM2 field coefficients, native matrices, and
  projected field evaluation.
- Added the production Stream Function Optuna block to the Radia Simulink
  library. The workflow exposes ACA QR-TSVD controls, typed telemetry, result
  artifacts, and a checked outer optimization loop through the shared solver
  contract.
- Updated `radia-optuna` to 0.1.2 with upstream Optuna 4.9.0-oracle behavior for
  `Study.trials_dataframe`, including objective, parameter, distribution,
  attribute, intermediate-value, and trial-state columns. Expanded the same
  oracle-backed contract across public sampler hooks, NSGA population and
  crossover properties, BruteForce running-prefix traversal, and GP history
  replay/import with constraints. The complete MATLAB Optuna lane passes 97
  tests, including all 46 upstream-oracle cases added for this release.

## 4.95.63 - Shape-aware PEEC conductor impedance

Released 2026-08-26.

- Added shape-aware PEEC internal impedance. Strict four-edge rectangular
  conductor sections use the single-layer Dowell solution with the smaller
  dimension as diffusion thickness, while physical round conductors retain the
  cylindrical Bessel solution. Rounded, chamfered, and arbitrary sections are
  kept distinguishable and report an explicit equivalent-round approximation.
- Propagated checked cross-section kind, area, dimensions, and perimeter from
  STEP/CAD extraction into the coil solver. Proximity iteration now uses the
  actual conductor perimeter, so rectangular bars are not assigned a
  fictitious circular or chamfered boundary. The PEEC topology cache contract
  was advanced to version 3.
- Applied the same automatic Dowell/Bessel selection in MATLAB PEEC and added
  Python and MATLAB regression coverage for DC continuity, broad-face skin
  asymptotics, shape dispatch, real-perimeter proximity, and invalid bundles.
- Updated the independent `radia-optuna` distribution to 0.1.1. It now records
  the official Optuna MCP ownership and license boundary, bundles checked
  upstream notices, emits its MEX-bearing Windows platform wheel directly, and
  releases only the exact successful main-CI wheel after that wheel passes the
  standalone validation host / 100-machine / historical_cpu_worker / compute-host QUAD gate.

## 4.95.62 - Standalone MATLAB Optuna 4.9.0 distribution

Released 2026-08-25.

- Added `radia-optuna` as a separately installable Windows x64 wheel while
  retaining one canonical monorepo source tree. `pip install radia-optuna`
  installs the 92-file `radia.optuna` MATLAB namespace, the isolated
  20-command `optuna_mex`, and the generated Optuna 4.9.0 compatibility
  contracts without Radia solver, NGSolve, or MKL dependencies. The package is
  independently versioned from Radia; `pip install "radia[optuna]"` pins the
  standalone release that passed Radia's integration gate, while
  `radia[optuna-upstream]` adds the heavy pinned Python oracle stack.
  Generic `SimulinkRunner` operation is part of the standalone contract;
  Radia-specific application models remain in Radia.
  Wheel verification rejects missing files, wrong platform tags, extra MEX
  gateways, and leaked solver/runtime binaries. An isolated installation passed
  `radia-optuna-doctor` and a 20-trial seeded MATLAB TPE study after adding only
  the wheel's MATLAB directory.
- Split native optimization from the solver gateway. The 20-command,
  151552-byte `optuna_mex` contains the checked MT19937, Pareto, Parzen, and
  fused TPE kernels without NGSolve, oneMKL, Radia-core, or Python dependencies;
  `radia_mex` now contains 363 non-Optuna commands. MATLAB loads the optimizer
  gateway only when optimization is used, and a missing or non-20-command
  `optuna_mex` fails loudly instead of redirecting through `radia_mex` or a
  silent substitute. Seven fresh MATLAB
  processes measured a 0.007793-second median first-call load; all 95 MATLAB
  Optuna tests pass.
- Added `optuna_mex` to the full Radia Simulink release bundle alongside
  `radia_mex`. The v3 bundle manifest, archive verifier, four-machine QUAD gate,
  and MATLAB release smoke test now require the standalone optimizer gateway
  and verify its complete 20-command API before accepting the package.
- Brought warmed sequential MATLAB TPE throughput past upstream Optuna 4.9.0
  on the same-host differential benchmark: 100 scalar trials now take
  0.093358 s versus 0.104030 s upstream, and grouped conditional trials take
  0.198069 s versus 0.327160 s. Public tables are now lazy views over typed
  study columns, hot-path timestamps avoid `datetime` construction, and four
  fused native TPE commands reuse the checked NumPy-compatible random-state
  handle. Both workloads preserve the exact upstream seeded checksum.
- Added incremental completed-trial history to the checked TPE random-state
  handle and one-call generation of all grouped conditional search spaces.
  The native fused path is restricted to the exact supported sequential
  in-memory contract; storage, pruning, constraints, constant liar, custom
  weighting, and categorical-distance callbacks use the high-level MATLAB
  orchestration path above the required native gateway. This removes repeated
  full-history projection without changing the upstream seed sequence.
- Made Optuna 4.9.0 complete-compatibility work finite and machine-auditable:
  sampler defaults now implement upstream `seed=None` private-entropy semantics,
  while explicit seeds retain exact proposal parity. Added a byte-stable public
  API/member inventory and generated MATLAB coverage ledger whose missing,
  partial, and unmapped counts block any complete-compatibility claim.
- Aligned the remaining core study-object lifecycle: imported WAITING and
  RUNNING trials are accepted, WAITING trials are claimed by `ask` without
  losing their number, parameters, or attributes, empty persisted studies are
  visible immediately, and study listings now return `StudySummary` objects.
  Added the upstream BaseTrial, BaseSampler, and BasePruner type hierarchy and
  the checked BasePruner `prune` interface.
- Matched QMC's public warning controls: unseeded scrambled sequences report
  the same asynchronous-worker risk, dynamic/categorical fallback reports
  independent sampling only after prior trials exist, and both warnings can be
  disabled exactly as in Optuna 4.9.0.
- Matched TPE's conditional-space controls: `Group=true` now performs the
  upstream co-occurrence decomposition and uses the global good/bad trial split
  before projecting each group, independent fallback obeys the upstream
  warning control, and `CategoricalDistanceFcn` applies Optuna 4.9.0's
  distance-weighted categorical Parzen kernels. Both proposal sequences are
  generated by the pinned upstream oracle.
- Moved the NumPy-compatible MT19937 stream behind a checked native MEX handle
  with exact snapshot/restore. Reduced in-memory TPE overhead by skipping non-persistable sampler
  snapshots and private relative-search-space attributes, avoiding empty table
  deletions, batching trial completion updates, and constructing `FrozenTrial`
  only when `tell` has an output. All 95 Optuna MATLAB tests still pass; seeded
  TPE checksums remain identical to upstream 4.9.0.
- Replaced three Optuna-shaped MATLAB-only contracts with upstream behavior:
  `Study.optimize` now catches `TrialPruned`, `tell` accepts a trial number,
  and `get_trials` / `best_trials` return `FrozenTrial` objects rather than
  tables. `FrozenTrial` now exposes the checked suggestion, report,
  should-prune, and attribute surface, and `create_trial` complements the
  camel-case factory. Public documentation now calls this a differentially
  verified Optuna 4.9.0 subset, not a drop-in implementation.
- Replaced MATLAB's sampler-local random streams with a NumPy legacy
  `RandomState`-compatible MT19937 implementation and locked explicit-seed
  proposal sequences to a regenerable upstream Optuna 4.9.0 oracle. Coverage
  includes Random, scalar/mixed/multivariate/multi-objective TPE, Grid,
  scrambled and unscrambled Sobol/Halton QMC, PartialFixed, fixed and
  conditional BruteForce, CMA-ES, NSGA-II, NSGA-III, all six built-in
  crossovers, GP acquisition after startup, pruning, distribution warnings,
  and constrained Pareto behavior. GP now defaults to a pinned Optuna 4.9.0
  Python backend so its PyTorch/SciPy LogEI proposals are exact; the previous
  toolbox-free GP remains an explicit MATLAB-integration backend. Multivariate
  TPE now uses Optuna's shared-component product
  mixture for both candidate generation and joint log-density acquisition.
  Callable TPE gamma/weights and CMA-ES independent-sampler controls now share
  the same seeded differential oracle, including the multi-objective path.
- Added `FixedTrial`, MAT-backed load/copy/delete/list study management,
  upstream fANOVA/MDI/PED-ANOVA parameter importance, maximum-trial and
  stagnation termination callbacks, constraint-aware exact GP acquisition,
  and deterministic GP history replay after MAT-file reload.
- Aligned Study defaults and ask/tell behavior with Optuna 4.9.0, including
  anonymous names, default TPE/NSGA-II selection, fixed distributions,
  PRUNED/FAIL snapshots, and infinite COMPLETE objectives. Scrambled QMC now
  uses `scipy.stats.qmc`, and evolutionary samplers persist their independent
  RandomSampler state separately from crossover/optimizer state. Enqueued
  out-of-range fixed values now warn but remain fixed, as upstream Optuna does.
  Same-kind numeric distribution changes now warn and reuse the first value,
  stepped highs are normalized in public metadata, and parameter names that
  collide after MATLAB field sanitization remain distinct public parameters.
- Added a second differential oracle generated through the official
  `optuna/optuna-mcp` 0.2.0 server over stdio. It locks the public
  Study/Trial MCP contract for fixed-distribution `ask`, `tell`, trial
  attributes, imported trials, metric names, best-trial selection, and
  multi-objective Pareto fronts while the direct Optuna oracle retains the
  seeded sampler sequences that optuna-mcp does not expose.
- Reclassified every `test_optuna*.m` function in a checked manifest as an
  upstream Python differential, official MCP differential, or MATLAB-only
  integration test. Removed handwritten sampler sequences, quality bands,
  dominance rules, pruning decisions, and private-state goldens as parity
  authorities; MATLAB storage, parallel, native, and Simulink checks remain
  explicitly non-parity integration coverage.
- Added radia-mcp compatibility/audit tools and version-3 MATLAB optimization
  code generation for every supported sampler, structured options, TPE
  callbacks, CMA-ES independent samplers, Grid/PartialFixed configuration, and
  all six NSGA-II crossovers. Sequential generated studies are marked as
  upstream differentials; parallel runs remain MATLAB integration tests.
## 4.95.61 - NGSolve 6.2.2606 ABI migration

Released 2026-08-25.

- Fixed periodic-seam folding in Cubit's high-order `.vol` export.  The
  24-HEX circle-to-rectangle loft now has zero within-element Jacobian sign
  changes at orders 1--5; a refined 14,212-HEX order-2 cross-check also has
  zero sign changes and a `0.0000301%` Cubit/NGSolve volume error.
- Strengthened the complex `.vol` validation corpus to isolate Cubit from the
  solver-side NGSolve reader and save reproducible CAD volume/area, mapping
  quality, and orientation results as a versioned JSON learning dataset.
- Pinned NGSolve and Netgen to 6.2.2606 and rebuilt every native Radia and
  Cubit integration binary against the same C++ ABI.
- Migrated programmatic two-dimensional Netgen meshes to the required
  `EdgeDescriptor` table and accepted the 6.2.2606 `edgesegmentsgi3` /
  `edgedescriptors` serialization without dropping legacy `.vol` support.
- Made mapped `MakeStructured2DMesh` / `MakeStructured3DMesh` curvature and
  `.vol` round-trips explicit about that descriptor contract.  This avoids a
  native `Curve()` access violation for curved-Q2, HEX, PRISM, and VIM source
  paths while retaining their numerical and positive-Jacobian regressions.
- Added a fast compatibility gate for the supported TET, HEX, and WEDGE
  HDiv order-2 spaces and retained the functional Pyramid tripwire.
- Kept HDiv-Pyramid explicitly unsupported: NGSolve 6.2.2606 still raises
  its upstream not-implemented guard during functional assembly.

## 4.95.60 - Exact mixed-front HDiv topology updates

Released 2026-08-23.

- Recovered exact addition and removal candidates when the low-rank material
  proposal is empty or has zero retained rank.
- Added directional Schur contraction for large mixed BDM candidate fronts,
  while retaining complete configured solves for physical acceptance.
- Added manufactured full-field evidence and focused regression coverage for
  zero-rank, removal-only, and mixed-direction topology updates.
- Completed the cubic polynomial field-evaluator dependency required by the
  native BDM path so the release builds reproducibly from a clean checkout.

## 4.95.59 - Persistent Cubit export toolbar

Released 2026-08-22.

- Replaced startup-only export menu registration with a packaged Coreform
  WorkflowToolbar definition and six durable Radia export actions.
- Added installer, cold-start, and embedded-Cubit smoke coverage so deployed
  toolbar assets and their PySide6 entry points are checked together.

## 4.95.58 - Accelerator topology optimization and native transfer-map diagnostics

Released 2026-08-22.

- Added Abe element-fill topology optimization with Python, pybind11, and
  standalone MATLAB MEX entry points, including bounded fill updates and
  manufactured-response validation.
- Extended FFAG and accelerator-magnet optimization with reclosed design-orbit
  derivatives, selected symplectic transfer-map targets, and independent
  reference-orbit-to-plane tracking.
- Added native HDiv/HACApK field-gradient and shape-derivative surfaces, plus
  MATLAB wrappers and parity checks for the new APIs.
- Added focused Python and MATLAB regression coverage for the new numerical
  kernels and transfer-map workflows.

## 4.95.57 - Exact binary clipboard payloads from EQNEDIT64

Released 2026-08-21.

- Fixed EQNEDIT64's Ctrl+C path for PowerPoint. Binary clipboard formats now
  carry their exact payload length, so the GVML OPC package no longer gains a
  trailing NUL byte that makes PowerPoint reject the paste. Text formats remain
  NUL-terminated as required.
- Added a validation test that drives the real editor window, issues Ctrl+C,
  and compares the clipboard's GVML bytes with the generated package byte for
  byte. This covers the user path that the earlier package-only test could not.

## 4.95.56 - EQNEDIT64: an equation editor, and equations that reach Office as equations

Released 2026-08-19.



## 4.95.55 - Native Lie-map pipeline and 3D reference-orbit tracker

Released 2026-08-19.

- Moved the fourth-order Lie-map construction into C++: a jet engine with
  stage RK4 builds the map tensors, `DragtFinnFactorizeFourthOrder` produces
  the factorization, and `ApplyDragtFinnMapBatch` applies it particle-parallel.
  Map construction went from 37 s to 9 s per orbit and tracking now costs about
  0.7 us per particle, so the C++ path is the single source of truth for the
  numbers the Python route used to produce.
- Added a native 3D reference-orbit tracker. Orbits are tracked in full three
  dimensions and planarity is a measured gate rather than an assumption, which
  is what lets a nominally planar lattice report its own out-of-plane error
  instead of hiding it.
- Exposed four of these kernels through the MATLAB gateway
  (`beam.lie.map_tensors_spoly`, `beam.lie.dragt_finn_factorize`,
  `beam.lie.apply_dragt_finn_batch`, `beam.orbit.track_reference_3d`), each
  sharing the C++ kernel with its pybind counterpart and locked by
  cross-language goldens at 1e-12. The gateway is now 362 commands covering 98
  public pybind names. The orbit tracker drives Radia-object sources only from
  MATLAB; the HDiv iron evaluator stays a pybind-owned handle for now.
- Retired the paraxial Yoshida split-operator route after the CanonicalHCurl
  work concluded it was unused.

## 4.95.54 - Canonical HCurl EarlyTimes and field-route verification

Released 2026-08-18.

- Added the tracking-specialized CanonicalHCurl vacuum chain with full-volume
  three-component field fitting, adaptive longitudinal grading, hard interface
  contracts, periodic ring closure, and an explicit cohomology circulation
  degree of freedom.
- Added in-segment longitudinal vector-potential polynomials to the fourth-order
  Lie-map kernel. A nonautonomous stage-jet RK4 now retains fringe variation
  within each element, while callers that do not need design derivatives can
  omit parameter Jacobians without changing the map tensors.
- Strengthened the NGSolve-owned HCurl/HDiv field boundary with exact
  equivalent-current vector-potential sources, discrete orbit-gauge handling,
  reflection-parity diagnostics, and independent Lie, canonical A-map RK, and
  projected B-map RK verification routes.
- Added fail-loud finite-value and shape checks to CanonicalHCurl fitting and
  evaluation APIs, with focused regression coverage through longitudinal order
  five.

## 4.95.53 - MATLAB Optuna 4.9 sampler parity

Released 2026-08-16.

- Added MATLAB-native Gaussian-process, NSGA-III, and finite define-by-run
  brute-force samplers with table-backed state, seeded resume, constraints,
  pending-trial handling, and multi-objective acquisition or niching where
  applicable.
- Replaced shifted scrambled QMC with seeded linear-matrix Sobol scrambling
  and per-digit Owen-style Halton permutations while retaining exact
  unscrambled Optuna/SciPy prefixes through the supported 32 Sobol dimensions.
- Extended the Simulink Optuna block with explicit GP, NSGA-III, brute-force,
  and QMC choices plus a persisted automatic-sampler decision for numeric,
  mixed, conditional, constrained, and many-objective budgets.
- Added differential quality, lifecycle, persistence, conditional-tree,
  hypervolume, and Simulink regression gates against Optuna 4.9 fixtures.

## 4.95.52 - Curvilinear EarlyTimes, electromagnetic force, and MATLAB optimization

Released 2026-08-16.

- Added the EarlyTimes design-orbit-centred Bishop/RMF loft chain and a
  conforming HCurl vector-potential workflow. The fourth-order Lie-map route
  now carries fifth-degree Hamiltonian terms and decapole response, supports
  independent reference curvature, and reports separate Lie truncation and
  A/B field-route discrepancies without constructing a regular field map.
- Added electromagnetic force and torque contracts across Python and MATLAB,
  including Lorentz volume integrals, Maxwell surface traction, air-gap shear,
  coenergy/virtual-work routes, time-average phasor forms, and application
  result integration for MagLev, Motor, and topology optimization.
- Expanded the MATLAB Optuna-compatible layer with distribution and frozen
  trial objects, NSGA-II joint sampling, grid/QMC/fixed samplers, production
  pruners, table-backed persistence, and more robust Simulink execution and
  recovery behavior.
- Migrated the native build and wheel dependency contract to the oneMKL 2026
  runtime ABI while retaining NGSolve's OpenBLAS-owned finite-element runtime.
- Preserved the refined TEAM 36 v11 induction-heating validation result and
  strengthened beam, force, MATLAB/MEX, MCP, and release-package regression
  coverage.

## 4.95.51 - Native beam dynamics, nonlinear reactor, and integrated SpiceSim

Released 2026-08-14.

- Added a C++ charged-particle foundation with SI particle/state contracts,
  inspectable field sampling, relativistic Lorentz equations, RK4 and Boris
  steps, transparent fixed-step trajectories, and distributed R/T/U transfer
  attribution. Live NGSolve `GridFunction`/`CoefficientFunction` transfer
  analysis avoids a field-map detour, and pybind11 and standalone MATLAB MEX
  call the same native kernels.
- Extended direct NGSolve `GridFunction` optics to source-free transverse
  multipoles through octupole, region-attributed `R/T/U` maps, direct native
  tracking, and shared pybind11/MEX entry points. Added canonical body-field
  Hamiltonian jets through fourth degree and formally symplectic Dragt--Finn
  `f3/f4` analysis within the declared piecewise-constant body-field scope.
- Added a production nonlinear HDiv-MMM reactor block with a readable Level-2
  MATLAB S-Function, checked native MEX object handles, snapshot/restore and
  lifecycle diagnostics, a tracked Simulink model, and registration in the
  single Radia library.
- Added cyclic N-fold HDiv-VIM rotational images so a modeled sector reproduces
  a complete ring, with Python and MATLAB/MEX parity, focused unit coverage,
  and an independent ring-validation lane.
- Added charged-particle orbit and flying-beam Gmsh post-processing together
  with electromagnetic field overlays and checked rendering contracts, and
  exposed field comparison, flux/line integrals, Maxwell force, gap harmonics,
  and Poincare reductions as first-class MCP tools.
- Strengthened HDiv-MMM topology optimization with periodic RVE,
  multi-material, volume-fraction, band-edge, sheet-metal, and FFAG
  multi-momentum workflows, including analytic transfer-map derivatives and
  whole-HEX add/remove optimization. Fixed-orbit FFAG design now relinearizes
  the optics inverse after each accepted material batch, while Cubit closure
  misses distinguish the Sculpt lattice from an under-resolved design field.

- Integrated the former source-only `radia-spice-lab` package into Radia as
  `radia.spicesim`, including its conversion APIs, CLI, MCP server, circuit
  gates, fixtures, and regression suite. The canonical commands are now
  `radia-spicesim` and `mcp-server-radia-spicesim`; former imports and command
  names remain thin compatibility aliases with no duplicate implementation.
- Replaced the broken external `radia-spice-lab` extras dependency with the
  built-in `radia[spicesim]` extra for optional schemdraw execution.
- Added an air-volume-mesh-free FFAG topology-optimization PoC: periodic
  multi-momentum soft-edge targets, sampled Enge I1/I2 diagnostics, analytic
  transfer-map Frechet Jacobians, and fused BDM1 HDiv-MMM whole-HEX
  add/remove optimization across all requested rigidities.
- Added second- and third-order Taylor and Lie-map HDiv-MMM optimization with
  analytic forward-mode derivatives, local TSVD reachability certificates,
  response-diverse connected graph fronts, exact active-system acceptance,
  and MATLAB batch entry points over the same native map kernels.

## 4.95.50 - Gmsh comparative visualization and file-series analysis

Released 2026-08-08.

- Added named Gmsh figure controls for cameras, colour scales, glyphs,
  clipping, axes, and annotations, plus shared-camera/shared-scale panel
  rendering and checked pseudo-volume and dense-streamline views.
- Added compound field selection, cross-file field ranges, and temporal
  statistics over immutable MSH file series, including per-tag peak-time
  views, aggregate histories, and optional field probes.
- Hardened the new Gmsh APIs against unsafe expression evaluation, ambiguous
  quantities, changed mesh geometry/connectivity, malformed ElementNodeData,
  non-finite values, and display options that were not propagated to generated
  slice views.
- Clarified that isosurface openness is diagnosed by outer-model-boundary
  contact; internal openings are not inferred from Gmsh's element-local view
  polygons.
- Regenerated the Simulink Agentic Toolkit library knowledge graph for the
  current Radia library.

## 4.95.49 - MATLAB Optuna native kernels, RLC resonance, VIM Hodge, PEEC views

Released 2026-08-07.

- MATLAB Optuna layer gains native MEX kernels (pareto rank/crowding, parzen
  log-pdf) with a benchmark lane; SpiceSim/Simulink RLC resonance optimization
  demos with PEEC coil AC/RLC plant models and golden-locked validation.
- radia.vim gains the H1 Hodge disk operator, hardened HCurl eddy hybrid,
  SIBC frequency routing, and nonlinear-iron x ESIM coupling with
  evidence-backed validation lanes.
- Solved PEEC topology exports first-class GMSH views (|I|, |J|, P, signed
  Re(I) arrows); reverse-strand detection in the inductance-limited regime.
- TEAM 28 CoilBuilder eddy-bubble and height-family validation lanes plus the
  dynamic Simulink lane (LUT + plant + driver).
- Fixed OCC/STEP coil pose applying the two Z Euler angles in swapped order.
- Mesh-quality studies: error-vs-dof ranking (hex wins conditioning + H1,
  not L2); min-quality shown chaotic in the size target.
- Motor MEX evidence regenerated on compute host (79/79, R2026a) for the new
  optuna kernels.

- Clarified grant-writing guidance for OSS/AI proposals: Git/GitHub provides
  versioned review and provenance, while an AI-facing execution layer such as
  MCP must expose domain semantics and validated execution without forcing a
  common solver or disclosure of institution-owned code.
- Added a grant-writing persuasion check that rejects self-negating evidence,
  abrupt displayed equations, undefined symbols, defensive core paragraphs,
  optional side branches, acronym piles, and internal memo shorthand; benchmark
  evidence now passes by connecting positive initial validation to a
  constrained real-design test.

## 4.95.48 - Gmsh mesh-origin parity and PEEC overlays

Released 2026-08-06.

- Made Gmsh volume export select orientation per element so Netgen- and
  Cubit-origin tetrahedra, hexahedra, prisms, and pyramids retain positive
  Jacobians, including mirrored high-order connectivity.
- Added checked PEEC filament magnitude, direction, and complex-current views,
  with collision-free STEP overlays and fail-fast input validation.
- Added a neutral Gmsh minSICN comparison lane for equal-size and equal-budget
  Netgen/Cubit mesh studies, with isolated per-route diagnostics.
- Recorded and hardened the release-worktree editable-install drift checks.

## 4.95.47 - NAS-safe exact-source QUAD

Released 2026-08-06.

- Scoped Git's safe-directory allowance to the configured validation host and 100-machine
  release worktree during exact-SHA checks, without changing global Git
  configuration.

## 4.95.46 - Exact-source QUAD deployment

Released 2026-08-06.

- Added a parallel-work-safe QUAD route that deploys validation host and the 100-machine
  host from one explicit clean NAS release worktree without disturbing active
  development.
- Made editable deployment fail before process shutdown or installation when
  the release source has a different Git SHA or tracked changes.

## 4.95.45 - Executed Gmsh field-visualization example

Released 2026-08-06.

- Added an executed, result-bearing electromagnetic field-line and adaptive
  isosurface notebook with saved WebGUI scenes and synchronized numerical
  evidence.
- Connected the public Gmsh post-processing knowledge to the reproducible
  notebook while keeping generated heavy rendering artifacts out of source.

## 4.95.44 - Gmsh post-processing and Cubit MCP hardening

Released 2026-08-06.

- Fixed Cubit GUI bootstrap sibling imports when Cubit executes the launcher
  as a string instead of a normal Python file.
- Made private `mode=new` sessions use a checked, fail-loud Windows Job Object
  so client termination cannot leave license-holding Cubit processes behind.
- Made snapshots verify fresh non-empty output and atomically replace the
  destination, preventing stale PNGs from being reported as new captures.
- Added ParaView-parity Gmsh post tools for derived fields, thresholding,
  symmetry expansion, affine transforms, skin extraction, resampling,
  CSV export, histograms, point histories, montages, and camera orbits.
- Added adaptive RK4 field tracing with closed-loop detection, exact equal-flux
  contours from planar or axisymmetric potentials, and Jobard-Lefer evenly
  spaced streamlines on arbitrary plane patches.
- Added bounded adaptive high-order isosurface extraction, smooth surface
  normals by default, and complete MCP passthrough for PNG/GIF view options,
  clipping, adaptation, smoothing, and linked-view controls.
- Made field-line controls fail fast on non-physical values, preserve the
  spacing contract, and stop exactly at the configured total-step budget.
- Standardized spatial Gmsh renders on a physical 1:1:1 axis scale and report
  deliberate scale exaggeration explicitly.
- Made the dependency-free MSH data reader reject inconsistent counts, tag
  ranges, duplicate or missing tags, malformed row widths, and invalid
  ElementNodeData connectivity before downstream tools consume the file.
- Completed structured MCP error-kind coverage and corrected Cubit label probes
  to count the union of direct and geometry-based block membership without
  double-counting elements.
- Added lifecycle, concurrency, annotation, call-log rotation, parser, probe,
  and live GUI plus headless Cubit regressions, including deterministic stream
  and private-directory cleanup.
- Isolated the NGSolve coil-sphere MagLev golden run in a temporary workspace
  so validation cannot rewrite the published result JSON or figure.

## 4.95.43 - Gmsh post-processing and session hardening

Released 2026-08-06.

- Made `GmshPostExport` write nodal field values for every emitted node and
  expanded round-trip checks across supported high-order volume families.
- Migrated the PEEC centerline corpus to ASCII MSH v4.1 and made specialized
  readers reject missing, legacy, or ambiguous mesh metadata instead of
  silently accepting a reduced interpretation.
- Added persistent Gmsh and Cubit MCP operating lanes with reproducible
  session diagnostics, field post-processing, artifact audits, and fail-loud
  lifecycle behavior.
- Strengthened release gates for malformed MSH sections, high-order element
  coverage, field-statistics drift, affine slivers, NaN/Inf values, and
  concurrent Cubit clients.

## 4.95.42 - Portable Simulink release verification

Released 2026-08-05.

- Made the four-machine Simulink release verifier execute electromagnet
  topology numerics when Optimization Toolbox is available and otherwise
  verify the documented fail-loud dependency gate, allowing the full library
  to be checked on MATLAB hosts with different licensed feature sets.

## 4.95.41 - Simulink MagLev and electromagnet topology

Released 2026-08-05.

- Added the generated `radia_maglev.slx` production composition and the
  `Applications/Magnetic Levitation` library block. The model advances a
  position-dependent common-basis HCurl reduced state from `-dI/dt`, height, and
  coil current and emits induced response plus three-component Lorentz force
  without per-step Python.
- Added family-file mask handling, diagnostic smoke data, MATLAB model tests,
  release-package gates, and MCP interface documentation for MagLev.
- Added `radia_electromagnet.slx` and its library subsystem for VIM
  density-topology optimization with one state solve and one adjoint solve per
  gradient, selectable MMA/SQP optimization, and complete Simulink histories.
- Corrected GMSH reference maps and high-order node ordering for tetrahedra,
  hexahedra, prisms, and pyramids, with positive-Jacobian round-trip tests.

## 4.95.40 - Native IH geometry-to-operator assembly

Released 2026-08-05.

- Added `radia-ih-assemble`, a built-in workpiece `.vol` plus coil
  STEP/BEM-A `.vol` path that runs strict versioned label contracts, the
  existing unit-current BEM-SIBC solve, H1 FEM thermal assembly, power closure,
  GMSH v4.1 export, and versioned run artifacts without a per-step Python path.
- Connected the standalone IH Geometry Update block to the built-in assembler,
  with editable physical settings, read-only `sibc/body/source/sink` labels,
  content-and-setting fingerprints, and automatic configuration naming.
- Added fail-loud cohomology gating for holed workpieces and normalized solver
  copies for CRLF `.vol.gz` inputs while retaining original-file checks and
  hashes.
- Added focused, real-physics, MATLAB-mask, MEX S-Function, and saved-model
  regressions for the complete geometry-to-Simulink path.

## 4.95.39 - IH geometry and field-display consolidation

Released 2026-08-04.

- Centralized the accepted IH `.vol`, `.vol.gz`, `.step`, `.stp`, and `.sol`
  suffixes so geometry normalization, browse dialogs, and update-time role
  checks cannot drift apart.
- Published the reusable `Utilities/Field Stats` Simulink block for compact
  `[min mean max]` display of distributed heat-density and temperature signals.
- Regenerated the standalone IH model and the Radia library from their checked
  builders, carrying the current geometry-update controls, mask callbacks,
  field reductions, and native Eddy/Thermal S-Function wiring.
- Expanded MATLAB regressions to lock the saved-model and public-library
  contracts for geometry replacement and field display.

## 4.95.38 - IH geometry-update hardening

Released 2026-08-04.

- Required absolute workpiece, coil, and configuration paths so model update
  hooks cannot resolve geometry against an unrelated MATLAB working directory.
- Made corrupted fingerprint sidecars recover by rebuilding from the real
  geometry sources instead of blocking every later model update.
- Avoided repeated loading of large IH operator configurations when the
  artifact hash and model-workspace revision prove that the accepted state is
  current, while still reloading a hand-edited configuration without assembly.
- Invalidated the geometry revision whenever `configureIHNativeModel` is called
  directly, preventing a later update from accepting a different workspace
  configuration as current.

## 4.95.37 - IH configuration and field-scope fixes

Released 2026-08-04.

- Fixed the standalone and library IH `config_file` mask callbacks to read
  literal dialog paths through `get_param(gcb, ...)`, eliminating the
  base-workspace lookup failure on every mask confirmation.
- Made the standalone heat-density and temperature scopes auto-scale and feed
  them compact `[min mean max]` field summaries while retaining the complete
  distributed vectors on the model outports.
- Regenerated both tracked Simulink artifacts and added regression coverage for
  the standalone and Radia-library mask contracts, scope settings, and wiring.

## 4.95.36 - IH geometry replacement controls

Released 2026-08-04.

- Added native `Browse...` controls to the standalone IH Geometry Update block
  for workpiece `.vol`/`.vol.gz` meshes and coil `.step`/`.stp` or
  `.vol`/`.vol.gz` geometry, with canonical absolute-path assignment and
  cancel-safe mask behavior.
- Regenerated the tracked `radia_ih.slx` model and expanded MATLAB and package
  regression coverage for mask wiring, accepted geometry roles, invalid or
  missing selections, saved-model loading, and release archive contents.

## 4.95.35 - Transient VIM and production MATLAB integration

Released 2026-08-04.

- Added an HDiv magnetic / HCurl eddy backward-Euler transient driver with
  moving-system providers, accepted-state rollback, and explicit source-work,
  motion-work, stored-energy, and dissipation ledgers.
- Strengthened HDiv-MMM topology and shape optimization with clustered native
  candidate screening, collaborative whole-element addition/removal, exact
  affine-HEX field evaluation, and expanded isochronous design constraints.
- Completed the MATLAB PySpiceSim compatibility surface and added an IH Geometry
  Update block that normalizes `.vol`/`.step` roles, fingerprints content, and
  rebuilds native Eddy/Thermal operators only when geometry changes.
- Extended standalone MEX parity with configured ChargeGram material-element
  and candidate-cluster inspection, then regenerated and tested the native IH
  and full Radia Simulink models.
- Added executable visual differential-geometry guidance to radia-mcp and made
  the local pre-push gate run the same public-boundary lint as GitHub CI.

## 4.95.34 - Stream-function and topology design workflows

Released 2026-08-03.

- Added weighted and bounded Abe/DUCAS current-potential design with checked
  TSVD modes, physical-field residuals, and shield-aware stream-function
  application integration.
- Added native candidate-Schur reduction for HDiv magnetic-material topology
  design, including rank-zero handling, signed addition/removal moves,
  through-thickness coupling groups, and checked full-solve acceptance.
- Added topology-preserving sheet-metal shape optimization, isochronous
  combined-function optics, five-momentum particle tracking, and matching
  native MATLAB tracking entry points plus explicit batch fallback APIs.
- Added GMSH topology/shape animation export and hardened coplanar panel-field
  derivatives, solver convergence checks, finite-input validation, and focused
  Python/MATLAB regression coverage.

## 4.95.33 - Native IH lifecycle and electromagnetic design bridges

Released 2026-08-02.

- Migrated the production induction-heating Eddy and Thermal blocks to
  readable Level-2 MATLAB S-Functions backed by independent checked native
  MEX object handles, with lifecycle, saved-model, library, and package tests.
- Added a Radia-to-Xsuite field bridge, a continuous-P1 electrostatic surface
  BEM solver, and an analytic rectangular-prism demagnetizing-factor reference
  with stored convergence evidence. Named MATLAB batch fallbacks cover the
  Xsuite bridge and callback-driven harmonic-balance API.
- Strengthened reduced Eddy-current modeling with physical vector-potential
  excitation, symmetric coordinate equilibration, and a finite-slab solver;
  added residual-closed harmonic balance for hysteretic periodic states.
- Added fail-closed Motor evidence gates for BDM1 HEX torque, armature
  reaction, and absolute demagnetization attribution, including malformed and
  inconsistent-artifact diagnostics.

## 4.95.32 - Accelerator topology and MATLAB parity

Released 2026-08-01.

- Added accelerator topology-optimization, particle-tracking, and coil-audit
  capabilities with corresponding MATLAB entry points and focused tests.
- Expanded the native MEX parity surface, including ChargeGram lifecycle
  support and the matching MATLAB tracking workflow.
- Added the public accelerator-fundamentals MCP knowledge layer and its
  searchable, non-redistributive textbook guide.

## 4.95.31 - Native streaming lifecycle fix

Released 2026-07-31.

- Serialized directional ChargeGram contraction streaming across deformation
  modes so one native parent instance is never reentered concurrently. This
  removes an intermittent Windows heap corruption after successive NGSolve
  TaskManager regions while preserving one-direction-at-a-time memory use and
  numerical parity with dense production gradients.

## 4.95.30 - Native Motor lifecycle and full Simulink distribution

Released 2026-07-31.

- Added periodic Motor angle-family commands to the standalone NGSolve MEX
  gateway and registered their Simulink block in the single Radia library.
  Output evaluation is non-mutating, accepted updates advance once, and native
  snapshot/restore preserves Custom SimState across repeated simulations.
- Added a production package mode for the complete Radia Simulink library,
  MATLAB support surface, MEX assets, and runtime DLLs, with content-addressed
  manifests and extracted four-machine release verification.
- Reworked the Motor dual-lane evidence as an explicitly smooth concentric-
  annular first-harmonic fixture, aligned HCurl and HDiv transverse excitation
  bases, and removed any implication that the fixture resolves slot geometry.
- Made mixed-Galerkin HDiv/HCurl solves fail loudly when an iterative solver is
  requested for the currently dense reduced Schur path, instead of silently
  ignoring the requested backend.
- Hardened MATLAB OpenMP runtime isolation, finite Motor family/model settings,
  MEX source provenance, per-TaskManager-thread NGSolve assembly scratch,
  feature-level MATLAB toolbox declarations, and fresh solver-uninstall
  dependency scans.

## 4.95.29 - Production field studies and reversible solver retirement

Released 2026-07-30.

- Added a typed Simulink Field Study workflow for electrostatic, current-flow,
  steady and transient heat, linear and nonlinear harmonic-eddy, circuit, and
  multi-conductor force studies, with checked material, winding, boundary, and
  fixed-width bus contracts.
- Added reproducible NGSolve field-study workers, post-processing artifacts,
  circuit excitation, periodic air-gap motion, and reversible FEMM/AGE
  retirement gates instead of silently depending on legacy solver installs.
- Completed native axisymmetric Q2 element and Simulink MEX paths, including
  curved-element regression coverage, nonlinear permanent-magnet loading, and
  corrected high-order Gmsh reference coordinates.
- Hardened HDiv-MMM isochronous topology optimization so filtered and projected
  iron volume, rather than raw design density, is the enforced material budget.
- Corrected harmonic magnetic power, energy, and eddy-loss accounting to use
  one RMS-phasor convention throughout the Python and validation contracts.
- Regenerated the Radia Simulink library with distinct Field Study execution
  and configuration blocks and a refreshed agent library index.
- Hardened extracted Simulink-package verification against MATLAB's mixed
  UTF-8/Windows console output so four-machine release diagnostics cannot fail
  during locale decoding or log emission.
- Made Field Study evidence hashes byte-stable across Windows and Linux, and
  kept lightweight FEM/Motor MCP startup independent of solver-only NumPy code.

## 4.95.28 - Hodograph free boundaries, exact axisymmetric sources, and PEEC hardening

Released 2026-07-29.

- Added constructive hodograph designs for a saturable pole face and a flux
  concentrator horn, with nonlinear FEM comparisons, collapse and truncation
  controls, and golden-banded result artifacts.
- Documented the method's practical scope in the electromagnet MCP knowledge:
  it supplies saturation-aware shapes and cap guarantees without nonlinear
  shape iteration, while remaining a construction rather than a general
  optimizer.
- Versioned the committed validation artifacts, recorded their numerical
  runtime, removed in-figure titles, and made iron-peak sampling fail loudly
  instead of silently underestimating a field maximum.
- Added exact mesh-vertex azimuthal ring-current loads and prescribed
  `A_phi` point constraints to the linear and nonlinear axisymmetric
  H1Henrotte solvers, including nonlinear permanent-magnet sources.
- Preserved the nonlinear solver's positional API, accepted NumPy source
  tables without ambiguous truth tests, retained generator-backed sources
  across Picard iterations, and rejected conflicting Dirichlet constraints.
- Added sparse signed-DOF reductions, mixed Robin/natural boundary terms, and
  a dual-boundary averaging helper for axisymmetric H1Henrotte models.
- Kept signed constraints active across nonlinear Picard and dual solves,
  accepted NumPy/generator inputs, and rejected non-finite phases and lossy
  fractional DOF indices before assembly.
- Preserved the STEP walker's adaptive station density for closed coils while
  reconciling local section widths against the exact conductor volume and
  rejecting partial-path coverage.
- Included the closed wrap edge in variable-section volume calibration,
  normalized the omitted PEEC excitation edge to a local cell length, and
  added fail-loud station/area contract checks.
- Replaced area-ranked STEP end-cap guessing with an OCC material-depth
  classifier, so unequal terminal sections remain open while ambiguous
  multi-segment conductors fail closed instead of being silently misrouted.

## 4.95.27 - Complete STEP coil walking and cache safety

Released 2026-07-29.

- Added true-spine walking for closed coils, sharp-corner turning,
  bidirectional completion for open coils, and fail-loud overlap and coverage
  guards for STEP-to-PEEC filament extraction.
- Applied the CAD-unit boundary consistently to STEP and in-memory shapes,
  invalidated pre-fix filament caches, and included extraction resolution in
  versioned cache keys so stale or differently discretized paths cannot be
  reused silently.

## 4.95.26 - Robust STEP filament extraction

Released 2026-07-29.

- Added an orientation-independent seed for the default STEP-to-PEEC walker,
  including oblique-coil regression coverage.
- Added fail-loud STEP extent and unit-scale diagnostics, with explicit
  boundary and invalid-input tests to prevent silent inductance scaling errors.

## 4.95.25 - Isochronous topology optimization and conducting-sphere reference

Released 2026-07-29.

- Added a staged HDiv-MMM density-adjoint topology workflow for isochronous
  magnets, including feasibility restoration, SIMP continuation, exact-void
  cleanup, an executed WebGUI notebook, and a compute-validation lane.
- Added the conducting-sphere complex polarizability reference and strengthened
  coupled VIM frequency handling and eddy-current hybrid checks.
- Added a named MATLAB fallback for the topology API and hardened finite-value,
  move-limit, volume-budget, and passive-sign validation at the release surface.

## 4.95.24 - Passive URN ladder identification and multi-region VIM

Released 2026-07-28.

- Added Y-admittance and ladder URN models with passive
  physical bases, trust-aware stopping, global objectives, and reproducible
  restart selection.
- Excluded conforming internal material interfaces from VIM exterior-boundary
  assembly and locked the coupled weak formulation against an independently
  reconstructed monolithic system.
- Selected oneMKL's supported TBB threading layer by default on Windows and
  suspended NGSolve workers around dense PEEC solves, preventing PyTorch/OpenMP
  runtime collisions without unsafe duplicate-runtime overrides.

## 4.95.23 - MATLAB optimization and induction-heating validation

Released 2026-07-24.

- Added table-persistent automatic intersection search spaces, multivariate
  TPE proposals, Optuna-style MOTPE selection, and full-covariance CMA-ES with
  resumable generation and random-stream state.
- Added analytic-adjoint MMA/SQP optimization, the native HCurl material
  adapter, and a dedicated Stream Function Simulink optimization subsystem
  with a generated standalone model and visible objective/constraint history.
- Added the retained TEAM Workshop Problem 36 axisymmetric magneto-thermal
  validation with noncoincident EM/thermal meshes, conservative power mapping,
  a complete 250 s solver gate, and an independent-reference boundary that
  cannot promote a Radia run by self-report alone.

## 4.95.22 - Simulink-only applications and checked mesh artifacts

Released 2026-07-22.

- Added a tracked MATLAB-only induction-heating Simulink sample with explicit
  current, rotation-angle, and ambient-temperature sources feeding separate
  Eddy Current, Thermal, and IH Parameters objects.
- Promoted additional cohomology documentation notebooks to executed WebGUI
  examples with saved mesh and magnetic-field scenes.

- Standardized repository CAE examples as executed `docs/**/*.ipynb`
  notebooks with synchronized result JSON and saved NGSolve/Netgen WebGUI
  scenes, added explicit `Draw(field, mesh, name=..., ...)` field-view
  arguments, and added an MCP audit for the executed widget output.
- Retired the remaining IH notebook-workbench policy exception; all production
  human application interfaces are masked Simulink blocks.
- Standardized spatial output from Simulink application runs as checked GMSH
  `.msh v4.1` artifacts owned by the run directory and indexed by `result.json`.
  Motor transient, global/full lamination, and HDiv-reduced modes now export
  their final FE or magnetization field; table-only lamination remains
  explicitly non-spatial.
- Finished the standalone `.vol` preflight with optional CAD-sidecar discovery,
  versioned strict label contracts, structured JSON reports, curved-map and
  SIBC adjacency gates, and correct handling of consistently negative Cubit
  element orientations.

## 4.95.21 - Acoustic/axifem MEX parity and MATLAB fallback hardening

Released 2026-07-21.

- Moved acoustic sphere references and CQ primitives onto one C++ kernel shared
  by pybind11 and MEX, with BDF1/BDF2 and Python/MATLAB equivalence gates.
- Added the first native axisymmetric Henrotte slice: shared Q1 stiffness and
  conductivity-mass element matrices for NGSolve BFI, pybind11, and MEX.
- Added a checked module-level Python-to-MATLAB parity manifest and explicit
  Python fallbacks for high-level capabilities that do not yet have a stable
  native array or handle boundary.
- Isolated child Python processes from MATLAB/MEX DLL-path mutation, preventing
  repeated topology and application runs from inheriting an unsafe DLL order.
- Hardened the IH Simulink block layout and feedback delay while preserving the
  temporary notebook comparison surface.

## 4.95.20 - Simulink applications and native NGSolve MATLAB parity

Released 2026-07-21.

- Made masked Simulink blocks the production human interface for
  Electromagnet, PCB PEEC, Motor, Stream Function, and Induction Heating,
  while retaining the IH notebook as the temporary comparison surface.
- Expanded the native MATLAB MEX surface for NGSolve meshes, spaces, fields,
  forms, matrices, reduced models, and HCurl topology optimization without
  reimplementing NGSolve-owned finite-element transformations.
- Added direct Python/MEX equivalence coverage for complex HCurl operators,
  directional and activation contractions, multifrequency adjoints, nonzero
  right-hand-side Jacobians, and topology gradients.
- Separated fast API/MCP contract tests from 68 Netgen/NGSolve-backed
  numerical checks, which now run from `validation_test/radia_mcp/`.
- Added Simulink state-space application paths, MATLAB reinforcement-
  learning adapters, and durable application result/log contracts.

## 4.95.19 - Production motor ROM and native C ABI

Released 2026-07-17.

- Added the angle-periodic electric-machine ROM with reciprocal inductance,
  PM flux, losses, motion, skew, temperature scaling, and stateful hysteresis,
  plus a standalone native C ABI for external time-domain consumers.
- Added HCurl-to-HDiv reduced coupling and mixed Galerkin production kernels,
  with result-bearing motor documentation and focused regression validation.
- Added curved-mesh Jacobian and conductor-face quality gates, and hardened
  accepted-step hysteresis state plus native-library wheel delivery.

## 4.95.18 - Genus-1 loop closure for coupled IH

Released 2026-07-17.

- Integrated the genus-1 workpiece loop DOF into weak and strong induction-
  heating coupling, with frozen-mode screening diagnostics and a canonical
  toroidal orientation for stable current phase reporting.
- Unified surface loop construction on the public `radia.cohomology` API and
  locked the fundamental-cycle rank, winding, and analytic ring contracts.
- Made surface-Poisson incident-field projection reject non-finite inputs and
  clarified when weak coupling should be escalated to the self-consistent
  strong route.

## 4.95.17 - Production-hardened HCurl/BDM hybrid VIM

Released 2026-07-17.

- Hardened native hybrid-VIM dense solves for empty elimination blocks and
  scale-relative pivots, and made SIBC helpers fail loud at undefined DC poles
  and non-finite Laplace frequencies.
- Locked the parent-order-six end-to-end path from 3,557 HCurl DoFs to 33
  topology-aware eddy modes and from 267 BDM1 DoFs to eight protected/response
  modes, with native mixed solves at both smoke frequencies.
- Synchronized BDM1/BDM2 terminology across runtime diagnostics, docs, MCP
  knowledge, and generated panel metadata, and removed the known-invalid IH
  incident-potential and loop-current selections from the registry contract.

## 4.95.16 - Genus-aware IH and topology-aware hybrid VIM


Released 2026-07-17.

- Fixed workpiece surface winding before scalar BIE assembly, including
  genus-1 inner walls where centroid-based orientation is invalid.
- Added Euler/genus diagnostics and a one-DOF cohomology extension for the
  flux-linked shorted-turn current, locked against the analytic ring circuit.
- Added the surface-Poisson incident-potential reconstruction with a fail-loud
  tangential-gradient residual gate and exact batched incident-field inputs.
- Corrected strong-coupling terminal-current scaling and routed volume coil
  meshes through the validated surface extractor before HDivSurface assembly.
- Made the weak P1 incident-potential route basis-determined, exposed the
  supported loop-current `auto`/`on` modes through the IH notebook workbench,
  and removed the known-invalid legacy selections.
- Added topology-aware HCurl/BDM hybrid VIM primitives, EVRS/T-method and
  Schur/SIBC native kernels, reduced HDiv multipole ports, and focused
  response-compression contracts for conductive and magnetic regions.

## 4.95.15 - Complete BDM2 HDiv-VIM production paths

Released 2026-07-16.

- Added the persistent `HDivSolver` and mutually coupled independent-body
  solves, including linear-recoil permanent magnets, nonlinear iron, and
  stateful EnergyStop/Play hysteresis bodies with geometry-operator reuse.
- Completed BDM2 nonlinear and hysteresis solves for tetrahedral, hexahedral,
  and wedge meshes, with quadrature-point constitutive state, restart
  validation, curved-field reconstruction, and deterministic native kernels.
- Routed multi-body `rad.Solve` and `rad.Fld` through the coupled HDiv result,
  preserving each body's full BDM1/BDM2 field while summing ordinary Radia
  sources, and exposed BDM1/BDM2 selection in the accelerator HDiv workbench.
- Synchronized panel registry metadata so accelerator and reduced-motor HDiv
  order controls are represented explicitly as BDM1/BDM2 settings.

## 4.95.14 - Faster affine HEX BDM2 HDiv-VIM

Released 2026-07-16.

- Accelerated affine HEX BDM2 ChargeGram construction with exact polynomial
  moments for self/near interactions and reflection-invariant tensor-product
  quadrature for smooth far interactions, while preserving the public
  topology/order contract and symmetric matrix path.
- Avoided TaskManager startup overhead for small persistent field-evaluator
  batches without changing the parallel path used for larger field maps.
- Added compute-host BDM2 cross-topology records for tetrahedral, hexahedral,
  and wedge meshes at approximately 29,000 charge DoF, plus focused field,
  entry, solve, symmetry, and curved-mesh regression coverage.

## 4.95.13 - Mapped BDM2 HDiv-VIM for hex and wedge meshes

Released 2026-07-16.

- Added production mapped BDM2 charge-basis and ChargeGram paths for curved
  hexahedral and wedge meshes, alongside the existing tetrahedral and planar
  paths, with one central topology/order capability contract.
- Moved affine HEX moments into the native C++ analytic path and retained the
  curved numerical geometry path, with symmetric direct-entry and solve
  validation for real order-2 `.vol` meshes.
- Replaced unstable scalar NGSolve `GetTrafo` lattice extraction with mapped
  integration-rule coordinate evaluation, eliminating first-touch geometry
  corruption while reducing one-time curved-geometry materialization cost.
- Updated the reduced-motor and HDiv-VIM APIs, policies, docs, MCP knowledge,
  focused tests, and compute-host validation driver for the BDM2 matrix.

- **Fix native heap corruption (0xC0000374/0xC0000005) in batch field
  evaluation on TrfOrnt-transformed containers and in RadiaField assembly** —
  three stacked thread-unsafety bugs fixed:
  - `radTGroup::B_genComp` no longer propagates the group transform by
    mutating every child's transform list (raced under the batch ParallelFor);
    groups now inherit the non-mutating `radTg3d::B_genComp` (NestedFor_B),
    which applies the same transforms via the observation point/field.
  - `RadiaField` CoefficientFunction evaluation is now GIL-free and calls the
    new serial C entries `RadFldBatchSerial` / `RadFldPhiSerial` /
    `RadFldASerial` (radentry): NGSolve assembly invokes the CF from inside a
    running TaskManager job, where both the Python round-trip and a nested
    `ParallelFor` corrupt the process.  Evaluation errors now raise instead of
    silently zero-filling.
  - `radTHandle` reference count is now `std::atomic<int>` — concurrent handle
    copies (every batch call copies the container handle) lost increments and
    deleted live objects mid-evaluation.
  - **Behavior fix**: `radTPolyhedron::B_genComp` previously IGNORED the
    element's own transform list, so `TrfOrnt` on an `ObjHexahedron` /
    tet / wedge silently evaluated the untransformed field; classic
    moved-source semantics are restored (and now value-locked in
    `tests/test_transformations.py`).
  - Regression suite: `tests/test_radiafield_transformed_container.py`
    (crash paths exercised in subprocesses; values locked against the
    rotated-reference solution and pointwise `rad.Fld`).

- **API surface reduction (Phase 0)** — per the "Reduce Proprietary API Surface"
  stock-take (`docs/api_inventory/API_SURFACE_2026-06-26.md`), removed unused
  proprietary APIs:
  - removed `MatMagFixed` / `MatMagLinear` / `MatMagCurve` (pybind) — an unused
    skeleton trio that all behaved as fixed M; use `MatPM` or direct
    `ObjHexahedron(..., M)`. The radentry C-API `RadMatMag*` is retained.
  - removed `netgen_mesh_import.create_hex_mesh_grid` — dead CplMag-era helper,
    no callers; use NGSolve `MakeStructured3DMesh` / OCC / Cubit then `.vol`.
  - `Trf*` (TrfTrsl/TrfRot/TrfInv/TrfCmbL/TrfOrnt) verified KEPT — they perform
    field-contributing symmetry replication (the stock-take's delete suggestion
    was corrected after caller verification; 23 transformation tests pass).

## 4.95.12 - Planar HDiv reduced motor analysis

Released 2026-07-15.

- Added a native planar HDiv field evaluator and a reduced motor solver that
  reuses one charge Gram factorization across the rotor-angle sweep.
- Added the `HDiv Reduced` mode to the motor notebook workbench, with dedicated
  rotor-only 2D mesh, material, excitation, and torque-sweep inputs.
- Cross-check Maxwell-stress, virtual-work, and co-energy torque routes in the
  headless CLI and lock the real `.vol` round trip in regression tests.

## 4.95.11 - HDiv production magnet model stack

Released 2026-07-15.

- Added fixed/given magnetization sources, linear-recoil permanent magnets,
  and the native energy-stop hysteresis material to the HDiv-VIM API.
- Added persistent native NGSolve matrices and field evaluators, with BDM2/IMA
  coverage and fail-loud API contracts.
- Refreshed the native-path hysteresis validation records after review.

## 4.95.2 — TaskManager thread-count import fix

Released 2026-06-26.

- **TaskManager fix**: removed the `radia.vim` import-time
  `ngsolve.SetNumThreads(4)` side effect. Benchmarks must configure
  NGSolve/RADIA thread counts through the documented mechanism and verify
  the actual `GetSolveStats()["num_threads"]` value.

## 4.89.1 — radia-ih hardening + stream_function Tikhonov/Pareto

Released 2026-06-02.

- **radia-ih**: removed the orphan `calc_heating.py` (legacy 2D-axisym
  FEM-ESIM that auto-generated its own mesh, violating the .vol-only
  Layer-4 contract; unreachable from the panel).  Verified
  `calc_fem_coilmesh --impedance-model esim` (nonlinear Karl) runs +
  converges and dropped its stale "WIP, raises" labels (calc help +
  panel combo).  Added Cubit-free axisym + esim regression goldens.
- **stream_function**: `RegularizedTSVD` folds Tikhonov (alpha)
  regularization; new Pareto-front demos (geometry / NSGA-II / cylinder)
  for the (homogeneity, peak-J) trade-off.
- Docs / radia-mcp knowledge reframed from the removed auto-mesh
  "2-Stage" path to the current EM -> q_surf -> Thermal flow.

## 4.88.0 — Cubit plugin command verb `radia_export` -> `export`

Released 2026-06-01.

The Cubit mesh-export commands now extend Cubit's native `export` verb
(`export netgen / gmsh / vtk / femeem / meg`, plus the Nastran BDF export) instead of the old `radia_export`
verb.  The radia-side panels (`radia_export_menu`) emit the new commands;
the plugin binary lives solely in the cubit-mesh-export package (Tier-2),
so the radia wheel no longer bundles the `.ccm` / `.pyd`.

**Breaking**: existing `.jou` scripts calling `radia_export ...` must be
updated to `export ...` (the old verb is removed -> Cubit reports
`Unrecognized Keyword: 'radia_export'`).  See cubit-mesh-export 0.11.0
for the full command map.

## 4.87.0 — feat(ih): thermal targets the workpiece solid only (+ 2-file qsurf input)

Released 2026-06-01.

### feat(ih): thermal analysis targets the WORKPIECE SOLID only

`calc_heat.py` and `calc_heat_axisym.py` now REQUIRE a workpiece-only
volume mesh for the radia-ih Thermal step and reject anything else with
a clear, actionable error:

- **multi-material** (`>1` volume region, e.g. a coil+workpiece EM mesh)
  → "thermal analysis targets the WORKPIECE ONLY … has N volume
  materials […]"
- **surface-only** (`ne == 0`, a SIBC / PEEC surface mesh) → "needs a
  VOLUME mesh of the workpiece solid"
- **wrong dimensionality** (3D calc fed a 2D mesh, or vice versa) →
  points at the correct script

**Why**: the thermal mesh is, by design, a SEPARATE workpiece solid (the
EM mesh carries the workpiece as a SIBC-faced hole, WP-HOLE policy).
The solve previously ran on the WHOLE input mesh with no domain
restriction, so a coil+workpiece mesh silently diffused heat through the
coil as if it were steel (keiko 2026-05-31).  This is strict-in-what-we-
accept per the No-Fallback policy.  The dead `--material-label` flag
(declared but never used to restrict the domain) is removed.

The HeatPanel also warns on Browse (wp_vol tooltip) when the selected
.vol carries more than one volume material, so the mismatch is visible
before a Run round-trip.

Tests: `tests/panels/test_heat_workpiece_only.py` (multi-material
rejected, single-material accepted).  Also fixes a `from __future__`
import-ordering SyntaxError in `tests/panels/fixtures/generate_heat_cylinder.py`.

### feat(ih): thermal spatial source = qsurf .sol + workpiece .vol (em .vol auto-fills)

The HeatPanel spatial-q_surf input is now effectively two files — the
surface heat-density `qsurf .sol` and the workpiece volume `.vol`.
Picking the `.sol` auto-fills the EM `.vol` field from its companion
`<stem>_fem.vol` (the pair `calc_fem_kelvin.py` writes), shown in the
field and overridable.  A user-supplied EM `.vol` is never clobbered; a
`.sol` with no derivable companion clears a stale auto value so the user
browses the correct mesh.  The calc script still receives `--em-vol`
explicitly — the panel auto-fill is a visible UX convenience, not a
silent fallback (calc-side No-Fallback intact).

## 4.85.3 — fix: linear-SIBC Z_s double-counted mu_r (extra sqrt(mu_r))

Released 2026-05-31.

`calc_inductance.py`'s Linear-SIBC workpiece branch multiplied
`(1+j)*rho/delta_wp` by an extra `math.sqrt(mu_r)`.  But `delta_wp`
(`EMMaterial.skin_depth`) already includes mu_r, so the surface impedance
came out proportional to mu_r instead of the standard Leontovich
sqrt(mu_r) -- i.e. sqrt(mu_r)x too large for magnetic (mu_r != 1)
workpieces.

The fix drops the extra `* math.sqrt(args.mu_r)`; the result now matches
`analytical_formulas.PlanarSurfaceImpedance` exactly.  Scope:
only mu_r != 1 (magnetic) workpieces in Linear-SIBC mode on the BEM-A /
PEEC weak-coupling inductance path.  Cu/Al (mu_r=1) were unaffected
(sqrt(1)=1); the ESIM and FEM paths use a different formula and were
unaffected.

Also in this release (panel maintenance, 2026-05-31): radia_em QSettings
restore-order fix (the launcher's .vol now wins over a stale saved
wp_vol), radia_motor Lamination "global" mode exposes --em-table, the
panel-cli-diff checker is generator-aware, and stale radia_accel /
radia_heat references were cleaned (those standalone panels were folded
into radia_em / radia_ih).

## 4.78.1 — vol/sol viewer: register via winreg (quote-mangling fix)

Released 2026-05-25.

Fixes `radia-vol-viewer --register` silently failing to install the
ftype handler on Windows.  The previous implementation passed an
`ftype` argument with embedded quotes through `subprocess.run(["cmd",
"/c", "ftype", 'Radia.VolViewer="C:private-runtime-path" "%1"'])`; the argv
→ Windows-command-line round-trip mangled the quotes so cmd.exe
received `ftype Radia.VolViewer=\C:\...\app.exe\ \%1\` and discarded
the registration.  Symptom: `--register` prints "Done", `.vol=Radia
.VolViewer` is set, but `cmd /c "ftype Radia.VolViewer"` returns
"file type not found" so double-click does nothing.

The fix replaces both `register_associations()` and
`unregister_associations()` with direct `winreg` writes to
`HKLM\SOFTWARE\Classes` (same scope as the original `assoc`/`ftype`,
no cmd.exe involvement, no quoting ambiguity).  `winreg` is stdlib;
no new dependency.

Discovered 2026-05-24 during the Stage 2 deploy to development host + historical_cpu_worker,
worked around at the time with a manual `reg add` per-machine.

## 4.76.1 — .sol viewer: colour-mapped field (scalfunction/vecfunction)

Released 2026-05-24.

Fixes the v4.76.0 .sol display path which loaded the GridFunction and
called `Draw(gfu, mesh, name)` but left the togl viewer in
`visoptions.scalfunction = 'none'` -- the mesh appeared but with no
field colour overlay (the surfaces stayed uniform-green).  The fix
adds the missing Tcl bindings inside `view_sol._show()`:

```python
if is_vector:
    g.win.tk.eval(f'set visoptions.scalfunction "{name}:0"')
    g.win.tk.eval(f'set visoptions.vecfunction "{name}"')
    g.win.tk.eval('set visoptions.evaluate "abs"')
else:
    g.win.tk.eval(f'set visoptions.scalfunction "{name}"')
    g.win.tk.eval('set visoptions.vecfunction "none"')
g.win.tk.eval('set visoptions.showsurfacesolution 1')
g.win.tk.eval('Ng_Vis_Set parameters')
g.win.tk.eval('redraw')
```

The `_infer_fes()` helper now returns `(fes, label, is_vector)` so
the show callback can pick the right Tcl bindings.  HDiv / HCurl /
H1 dim=3 are flagged vector (colour = |F|, with arrow overlay), H1
scalar is flagged scalar (colour = value directly).

Probed via inspection of `visoptions.*` Tcl globals -- both
`scalfunction` and `vecfunction` start at `'none'` until set
explicitly, even after `Draw()` registers the scene.

## 4.76.0 — .vol / .sol double-click viewer (`radia-vol-viewer`)

Released 2026-05-24.

User-side replacement for the upstream NGSolve PR
[#242](https://github.com/NGSolve/netgen/pull/242) that adds
auto-load-on-launch for `.vol` files.  PR #242 was closed by the
author (head repo deleted), NOT rejected by maintainers; the upstream
behavior remains "open Netgen GUI with a blank viewport when invoked
on a `.vol`".  This release ships the workaround inside the wheel:

* New module `radia.tools.vol_sol_viewer` and two console scripts:
  - `radia-vol-viewer` — CLI (use for `--register` / `--unregister`
    and standalone invocations).
  - `radia-vol-viewer-gui` — `gui_scripts` variant launched via
    pythonw.exe (no console flash on double-click).  This is what
    `--register` writes into the Windows `.vol` / `.sol` registry
    associations.

* The viewer replicates upstream PR #242's `_vol_handler` verbatim:

  ```python
  win.tk.eval(f'Ng_LoadMesh "{path}"')   # native loader
  win.tk.eval('set selectvisual mesh')   # *** required ***
  win.tk.eval('Ng_SetVisParameters')
  win.tk.eval('redraw')
  win.tk.eval('Ng_ReadStatus')
  ```
  inside `win.after(100, _load)` and blocks the main thread on
  `win.mainloop()`.  Two earlier wrapper drafts failed:
  `ngsolve.Mesh()`+`Draw()` (NGSolve's Tk-side draw is webgui-only,
  per PR #241 author note) and bare `Ng_LoadMesh` without
  `selectvisual mesh` (mesh loads into global scene but viewer panel
  stays in geometry mode).

* `.sol` support: NGSolve `gfu.Save()` writes a raw float64
  coefficient dump, NOT Netgen's text "solution" format -- so
  `Ng_ImportSolution` cannot read it.  The viewer instead reconstructs
  the FES by matching ndof against `sol_size/8` (real) or `/16`
  (complex), in order: HDiv o=1/2, HCurl o=1/2, H1 scalar o=1/2,
  H1 dim=3 o=1/2.  `gfu.Load(sol)` + `Draw(gfu, mesh, name)` +
  `set selectvisual solution` overlays the field on the mesh.

* Companion `.vol` discovery for `.sol`: peels trailing `_<word>`
  segments from the stem and tries both `<stem>.vol` and
  `<stem>_fem.vol` at each level (Radia panel-output convention:
  `<base>_<solver>_fem.vol` mesh paired with
  `<base>_<solver>_B.sol` / `_Jsurf.sol` / `_qsurf.sol` / `_Jvec.sol`).

Usage:
```
radia-vol-viewer --register      # install .vol/.sol file associations
radia-vol-viewer model.vol       # CLI invocation (stdout)
radia-vol-viewer field.sol       # auto-detects companion .vol + FES
```

The pre-existing top-level `tools/vol_sol_viewer.py` becomes a thin
backwards-compat shim that delegates to `radia.tools.vol_sol_viewer`.

## 4.63.0 — Thermal Method split into 3 explicit choices

Released 2026-05-21.

The single ``Method = "Thermal"`` choice (v4.59.0-v4.62.0) is
replaced by three explicit Thermal solvers in the radia-ih
Method dropdown:

* ``Thermal: 3D static (no rotation)`` -- 3D heat equation,
  rotation_rpm = 0, q_surf held azimuthally fixed.  Use for
  static one-shot heat-up, feasibility studies, non-rotating IH.
* ``Thermal: 3D + rotation (q_surf re-sampled per step)`` -- 3D
  heat equation, workpiece spins around +z axis, q_surf
  re-projected on the body frame each timestep (v4.58.0+
  feature).  Use for non-axisymmetric workpieces OR
  non-axisymmetric coils under rotation.
* ``Thermal: 2D axisymmetric (rotation implicit)`` -- axisym
  (r, z) solver, 10-100x faster than equivalent 3D.  Use for
  rotationally-symmetric workpieces (cylinder, stepped shaft,
  disk).

The Method dropdown owns the (mesh_type, rotation_rpm) pair;
the embedded HeatPanel's individual ``Mesh type`` combo and
``Rotation [rpm]`` line are HIDDEN because the parent Method
already encodes those.  HeatPanel still exposes the choice
internally for direct subprocess invocation (``calc_heat.py`` /
``calc_heat_axisym.py``).

### Breaking changes

* The constant ``radia.radia_ih.METHOD_THERMAL`` is removed.
  Use one of ``METHOD_THERMAL_3D_STATIC`` /
  ``METHOD_THERMAL_3D_ROTATING`` / ``METHOD_THERMAL_AXISYM``,
  or the ``THERMAL_METHODS`` frozenset for membership checks.
* Old scripts that did ``panel._method_combo.setCurrentText(
  METHOD_THERMAL)`` fail with ``NameError``.  Pick one of the
  three explicit methods.

panel_qa.py registry: ``ih_thermal`` replaced by three
entries: ``ih_thermal_3d_static`` / ``ih_thermal_3d_rotating`` /
``ih_thermal_axisym``.

## 4.62.0 — remove radia-heat standalone (HeatPanel moved to _heat_panel)

Released 2026-05-21.

The pre-4.59.0 standalone ``radia_heat.py`` module and its
``radia-heat`` console-script entry point are now fully removed.
Heat analysis lives exclusively as the Method = "Thermal" choice
in ``radia-ih`` (since v4.59.0).  The HeatPanel sub-widget moved
to ``src/radia/_heat_panel.py`` as an internal implementation
detail of the IH panel.

### Breaking changes

* ``from radia.radia_heat import HeatPanel, HEAT_SRC_SPATIAL, ...``
  fails with ``ModuleNotFoundError`` -- update to
  ``from radia._heat_panel import HeatPanel, HEAT_SRC_SPATIAL, ...``
* The ``radia-heat`` console script is removed.  Old shortcuts
  that launched it must be updated to launch ``radia-ih``
  instead, then pick Method = "Thermal" (and fill qsurf .sol +
  em .vol + wp .vol manually, or use the "Run thermal..." chain
  shortcut after a successful EM run).
* In 4.59.0-4.61.0 the ``radia-heat`` CLI was a deprecation stub
  that redirected to ``radia-ih`` automatically; that transitional
  redirect is gone.

Docs (``docs/IH_THERMAL_WORKFLOW.md``) and the
``radia_mcp.ih.thermal`` topic both reflect the removal.

## 4.61.0 — fix rect_united section-plane regression (task #30 close-out)

Released 2026-05-20.

Three independent bugs in ``_filaments_from_section_planes`` that
the build123d -> OCP shim (v4.56.0) surfaced are all fixed.  The
build123d era happened to mask them via offsetting effects;
post-shim the regression appeared as a ValueError or 32% L error
on the rect_torus_lofted_united test fixture.

* **Bug 1**: ``centroids_attempted`` contract violation.  The caller
  passed ``path_m[i]`` (spine point at bbox-heuristic R) where
  ``_filaments_from_per_station_faces`` requires ``face.center()``;
  ``cad_to_m = span_m / span_cad`` then recovered (R_spine /
  R_face) ~ 0.928 instead of 1.0, silently shrinking UV samples
  by ~8%.  Fix: pass ``face_center_m = face.center() /
  cad_units_per_meter``.
* **Bug 2**: ``is_open`` dispatch routed swept-cross-section coils
  to the rim tracer (right for straight LEADS, wrong for gapped-
  arc geometries with cap_a/cap_b).  Fix: when caps are detected,
  use ``_gen_spine`` (planar long-arc) instead of the rim tracer.
* **Bug 3**: ``_parallel_transport_frame`` returns ``v_hat`` aligned
  with the chord-perpendicular (~9 deg off the true radial
  direction at n_stations=20), shrinking the rect's radial extent
  by cos(9 deg).  Fix: detect planar-arc spines and override
  ``v_hat = radial direction`` at each station (non-planar spines
  still use parallel transport).

Test: ``tests/panels/test_inductance_golden.py::
test_inductance_peec_vacuum_rect_united`` now PASSES (was xfail
2026-05-20).  Golden L updated 145.3 -> 191.5 nH; the pre-fix
145.3 was a GEOMETRIC COINCIDENCE (filaments inadvertently at
bbox-spine R=45.9 instead of conductor R=50, but happened to
land near BEM-A's 153 nH).  Post-fix filaments sit at the loft's
actual interior face centroids -- the corrected-PEEC result is
locked, NOT the physically-most-accurate value (PEEC-perimeter
on rect cross-sections has known gaps vs BEM-A surface RWG
which captures rect-corner current crowding).

Production round-wire pipeline (3turncoil, ih_peec_inductance,
gapped_torus) is COMPLETELY UNAFFECTED: those geometries route
through ``_filaments_from_circle_edges_per_station``, which is
not touched by this fix.  Verified L_coil unchanged on both
round-wire fixtures.

## 4.60.0 — T .sol always saved + IH Summary closes the thermal loop

Released 2026-05-20.

Two changes that close the radia-ih thermal pipeline so users get
to the temperature distribution WITHOUT leaving the panel:

### feat(heat): T .sol always saved for later evaluation

calc_heat.py / calc_heat_axisym.py now ALWAYS save the final
temperature GridFunction as a NGSolve ``.sol`` file, symmetric
with the qsurf.sol contract on the EM side.  Two file-layout
branches:

* ``--msh-output FILE.msh`` set: writes ``FILE_T.sol`` +
  ``FILE_heat.vol`` alongside the GMSH bundle.  (Already the case
  pre-v4.60; this release just exposes the paths in JSON.)
* ``--msh-output`` not set: writes ``<wp-stem>_heat_T.sol`` next
  to the input ``wp.vol`` -- re-use ``wp.vol`` as the companion
  mesh.  (New in v4.60; previously this branch produced no .sol.)

JSON additions in both solvers:

  "T_sol_file":    absolute path to the saved T .sol
  "heat_vol_file": absolute path to the companion .vol (empty when
                   the input wp.vol is the companion)

Reload pattern (same 3-rule contract as qsurf.sol):

```python
mesh = Mesh("workpiece_thermal.vol")     # or <msh-stem>_heat.vol
gfT  = GridFunction(H1(mesh, order=1))   # MUST match solve --fes-order
gfT.Load("workpiece_thermal_heat_T.sol")
T_at = float(gfT(mesh(x, y, z)))         # sample at body point
```

Documented in ``docs/IH_THERMAL_WORKFLOW.md`` (new "Reloading the
T .sol" subsection) and in ``radia_mcp.ih.thermal`` topic (new
"Output: T .sol re-loadable for later evaluation" section).

### feat(radia-ih thermal): IH Summary + Open GMSH auto-fire

radia_ih._on_finished now pretty-prints a "--- Thermal ---" block
in the IH Summary when calc_heat / calc_heat_axisym JSON emits
T_max_C / T_min_C / Q_input_J / probe history / msh_file /
T_sol_file / heat_vol_file / vtu_files / rotation_rpm.  Block
includes Delta T from initial, time span + step count, rotation
status, probe start->end trajectory, and output file paths
(T .sol, heat .vol, GMSH .msh, VTU sequence).

Auto-launch GMSH on the T-distribution .msh after a successful
thermal run -- the same call as a manual "Open GMSH" click but
without the extra user step.  EM methods unchanged (button still
enables on msh_file present but does NOT auto-open).

Combined with the prior v4.58.0 (rotation, .sol strict contract)
and v4.59.0 (Method-dropdown integration), the radia-ih workflow
is now CLOSED for the full IH pipeline:

  1. Pick EM method, click Run -> qsurf.sol + em_vol written.
  2. "Run thermal..." button -> Method switches to Thermal +
     qsurf.sol / em_vol pre-filled.
  3. Set wp.vol + material + dt + t_end + rotation, click Run.
  4. T_max / Delta T appear in IH Summary; GMSH auto-opens on the
     T-distribution .msh; T .sol + companion .vol path also
     shown for downstream re-load.

No external tool invocations beyond the auto-opened GMSH viewer.

## 4.59.0 — heat analysis integrated into radia-ih (radia_heat standalone deprecated)

Released 2026-05-20.

Heat analysis is now a Method choice in the radia-ih panel, alongside
PEEC-Inductance / PEEC-BEM / FEM-Kelvin / FEM-coilmesh.  The
HeatPanel sub-widget (from radia_heat.py) is embedded as a section in
IHPanel and becomes visible only when ``method == "Thermal"`` is
selected.  One window for the full EM->Thermal chain.

### User-visible changes

* New method entry **"Thermal (heat transfer from saved q_surf .sol)"**
  in the radia-ih Method dropdown.  Selecting it hides the EM-side
  sections (Drive, Coil material, Coil geometry, Workpiece material,
  Workpiece impedance, Linear solver, Advanced) and shows the
  Thermal sub-panel (mesh type / heat source / qsurf .sol + em .vol
  inputs / material / convection BC / time scheme / probe /
  rotation_rpm).
* The **"Run thermal..."** chain button (active after a successful
  EM solve produced ``qsurf.sol``) now SWITCHES the method dropdown
  to Thermal and pre-fills the embedded HeatPanel's qsurf_sol /
  em_vol fields.  No new window opens; the heat analysis runs in
  the same IHWindow on the next Run click.

### Deprecation: ``radia_heat`` standalone

``radia_heat.py main()`` is now a deprecation stub.  When invoked it
emits a ``DeprecationWarning`` and redirects to ``radia-ih`` with the
Thermal method pre-selected and the CLI flags applied as panel
pre-fills.  Old shortcuts and shipped CLI integrations keep working
during the deprecation window.  The standalone HeatWindow class
remains importable but is **scheduled for removal in the next minor
release**.

### Architectural notes

* IHPanel.IsRunnable, .BuildCommand, .wp_vol_path delegate to the
  embedded HeatPanel when method == Thermal.  HeatPanel's own
  BuildCommand picks calc_heat_axisym.py vs calc_heat.py based on
  the mesh_type combo, enforces the v4.58.0 strict
  ``.sol + .vol`` contract, and inherits the v4.58.0 rotation
  feature (``--rotation-rpm > 0`` re-projects q_surf each timestep).
* Previously-unkeyed sections "Drive", "Coil material", "Linear
  solver", "Advanced" now have ``_sec_drive`` / ``_sec_coil_mat`` /
  ``_sec_solver`` / ``_sec_advanced`` keys so they collapse cleanly
  when method == Thermal.

### Test coverage

* ``tests/panels/test_heat_rotation.py``: 3 unit tests still PASS
  (rotation projection math validated against synthetic unit cube;
  unaffected by the integration since it tests calc_heat directly).
* ``tests/panels/panel_qa.py`` registry: ``heat_3d`` / ``heat_axisym``
  standalone HeatWindow entries replaced with a single ``ih_thermal``
  entry that exercises the integrated Thermal method through
  IHWindow.  Existing panel-rendering / font / layout checks now
  cover the integrated path.
* ``tests/panels/test_heat_chain_golden.py``: e2e chain test
  invokes ``calc_heat`` via subprocess directly -- unchanged
  contract, still PASSes.

### Breaking changes

* The "Run thermal..." button no longer launches a separate process.
  Workflows that programmatically detected the radia_heat window are
  now exercised through IHWindow with method=Thermal.
* The standalone ``radia-heat`` CLI continues to work but logs a
  DeprecationWarning at startup.

## 4.58.0 — 3D thermal workpiece rotation + tightened qsurf/em-vol contract

Released 2026-05-20.

### feat(heat): 3D workpiece rotation

`calc_heat.py` previously treated `--rotation-rpm` as metadata only;
q_surf was held azimuthally static so a spinning workpiece would not
actually see a moving heat source.  This release implements true
rotation for the spatial-qsurf path:

* New helper closure in `_build_qsurf_cf`: at angle theta_rad it
  re-samples q_em on the wp surface with the body rotated by
  theta_rad around the z axis -- world coords
  `(x*c - y*s, x*s + y*c, z)` at body point `(x, y, z)`.  The
  GridFunction backing q_cf is updated **in place**; mesh / FES /
  stiffness / mass remain fixed (LinearForm RHS already reassembles
  each step for the convection term, so per-step overhead = one
  re-projection ~10 ms).
* Time loop calls the resampler at start of each step with
  theta = omega_mech * t when `rotation_active` (spatial qsurf +
  positive rpm).  q_int (integrated heat input) is re-computed when
  rotation is active so Q_input_J accounting stays honest if the
  hotspot partially leaves the workpiece face at some angles.
* `--rotation-rpm > 0` with `--q-uniform` is intentionally a no-op
  (constant in space, nothing to rotate); the panel warns.
* `radia_heat.py` "Rotation [rpm]" tooltip updated to describe the
  new behaviour.

Unit tests in `tests/panels/test_heat_rotation.py` validate the
projection math on a synthetic unit cube with q_em(x,y,z)=x: at
theta=0 / pi / pi/2 the body point near (+1,0,0) reads q ~ 1 / -1 / 0.

### fix(heat): --em-vol required when --qsurf-sol is supplied

Tighten the .sol + .vol contract per "No Fallbacks" policy.  The
previous auto-locate of the sibling `<stem>_fem.vol` is removed.
NGSolve .sol is a raw coefficient vector (no embedded mesh, no
fes_order header), so requiring the companion .vol explicitly is
the only safe contract.

Both `calc_heat.py` and `calc_heat_axisym.py` now raise ValueError
when `--qsurf-sol` is given without `--em-vol`.  Error message
points the user at the typical `<stem>_fem.vol` companion.
`radia_heat.py` panel: "EM .vol (auto):" label dropped (now just
"EM .vol:"), tooltip explains the contract, `IsRunnable()`
requires both paths to exist, `BuildCommand()` raises if either
is empty (defence in depth).

`radia_ih.py`'s "Run thermal..." launch button still auto-resolves
the sibling and passes BOTH paths explicitly to `radia_heat.py` --
unaffected.

### Breaking changes

* `calc_heat.py --qsurf-sol` users who previously omitted
  `--em-vol` and relied on the `<stem>_fem.vol` auto-locate must
  now pass `--em-vol` explicitly.

## 4.57.0 — proximity-aware iterative PEEC (default ON in calc_inductance panel)

Released 2026-05-20.

New module `radia.peec_proximity.SolveProximityIterative` wraps the
existing perimeter PEEC loop-bundle solve with an outer iteration
that augments per-filament `Zs_fil` with the Leontovich surface
dissipation `½ Re(Z_s) · |H_t|² · s_k · L_k` evaluated from the
actual Biot-Savart H field at each filament's wire-surface position.
The bundle re-solves; `Zs_fil` updates with under-relaxation
(default relax=0.3) until `‖ΔZ‖/‖Z‖ < tol` (default 1e-3).

Validated against the 2-wire analytical (50.5 / 23.2 / 12.1 A/m at
three eval positions, exact match).  Critical kernel details
(debugged 2026-05-19/20):

- Biot-Savart angular sign convention: `l·r1/|r1| - l·r2/|r2|`
  (cos α₁ - cos α₂ form).
- r_min clamp must be **1e-12**, NOT 0.1·wire_radius (the latter
  over-clamps close-range contributions, giving |H_t_self| ~360×
  too small).
- Self-exclusion is per-segment only; adjacent segments of the same
  filament must contribute to |H_t| at the eval surface point.

Production result on the 3-turn pancake (Cu, 150 kHz, n_peri=16):

| Path | R | L |
|---|---|---|
| pre-2026-05-19 (R_DC only) | 0.3945 mΩ | 426.30 nH |
| 2026-05-19 v4.55.4 (Bessel self-skin) | 3.6752 mΩ | 430.14 nH |
| **v4.57.0 (+ proximity)** | **4.4793 mΩ** | **431.32 nH** |

`proximity_factor = 4.4793 / 3.6763 = 1.218` at 150 kHz; the factor
is constant ~1.20-1.22 across 1 kHz - 1 MHz on this geometry — the
**structural ceiling of perimeter PEEC**, which captures
surface-Leontovich proximity but **not** transverse eddy loops in
the wire interior.  The remaining gap to the 15 mΩ LCR hi-tester
measurement is most plausibly lead/contact resistance (5-50 mΩ
typical for 2-terminal probes at low Ω); 4-terminal Kelvin
re-measurement is the deciding test.  Volume PEEC (radial filaments
beyond perimeter) is sketched in `docs/peec/VOLUME_PEEC_DESIGN.md`
and marked DEFERRED pending that re-measurement.

`calc_inductance.py` exposes the new `--peec-proximity` /
`--no-peec-proximity` flag (default ON).  The opt-out restores
v4.55.4 self-only Bessel behaviour (R=3.6763 mΩ on the 3-turn case
to within numerical noise).

Golden tests updated:
- `tests/panels/golden/peec_inductance_3turn_150kHz_Cu.json`:
  L 426.30 -> 431.32 nH, R 0.3945 -> 4.4793 mOhm (both rate-limiters
  through the two-step lift R_DC -> Bessel -> Bessel+proximity).
- `tests/panels/golden/peec_inductance_torus_50kHz_Cu.json`:
  L 85.10 -> 87.08 nH, R 0.118 -> 0.6496 mOhm (this golden was last
  touched in v4.12.0 and missed the v4.55.4 Bessel fix; sync'd here).

Bundled performance fixes (Option B prerequisites):
- `_b3d_shim.Solid`: lazy caches for bounding_box / faces / edges /
  solids.  `BRepBndLib.AddOptimal_s` is ~0.5 s on the 3turncoil
  sample and was being re-computed 6× by independent validation
  predicates in `coil_from_cad.FilamentsFromSTEP`.
- `coil_from_cad._filaments_from_circle_edges_per_station`:
  vectorise the O(N·K) centre-proximity dedup with
  `numpy.norm(axis=1).min()`.  Drops Python any()/norm() count
  from ~199k to ~5k on the same sample (~0.9 s recovered on the
  9.4 s cold run).

Pre-existing unrelated bug (filed as separate task): `_filaments_from_section_planes`
fails on `tests/panels/golden/rect_torus_lofted_united.step` with
"spacing between cap_a and the adjacent interior station is
21.96 mm vs typical 4.60 mm".  Introduced when the OCP shim landed
in v4.56.0; the PEEC `rect_united` golden has been failing on main
since then.  Out of scope for v4.57.0; will be fixed separately.

## 4.55.0 — endpoint anchoring to cap centroids (eliminates rim-end kink at lead caps)

Released 2026-05-16.  Final fix in the keiko viz response chain.
v4.54.0 reduced corner bunching via Wang-Joe RMF + densification but
left a residual 41.6 deg kink at vertex N-1 visible in GMSH near the
cap tips (keiko's 2nd viz report image).  Root cause: the "longest
open edge" spine traces the conductor's LATERAL RIM (z=+wire_radius
on a flat coil), while interior centerline points correctly come from
midpoint sectioning -> face centroids (z=0).  The path_cad endpoints
path_cad[0] / path_cad[-1] were pinned to the rim endpoints, creating
a kink at the rim-to-centroid transition in the final segment.

Symptoms (keiko's outsideline.step):
- 41.6 deg bend at vertex N-1 (visible kink in GMSH near each cap)
- 48% spread in |I| across the 16 perimeter filaments, distorted by
  the kink coupling asymmetrically into L

Fix: replace the rim endpoints with the cap-face centroids from
`coil_topology.ExtractCoilTopology(solid).cap_a/b.center()`.  Map
each spine endpoint to its NEAREST cap centroid (handles the cap_a /
cap_b ordering automatically).

Results after fix:
- Max bend per step: 41.6 deg -> 24.9 deg (cap-end kink eliminated;
  the residual 24.9 deg is the TRUE structural lead-arc 64 deg corner
  densified by v4.54.0 to 24.9 deg per step)
- Zero bends > 30 deg (was 1)
- L_coil 91.82 -> 92.22 nH (+0.4%, the corrected geometry slightly
  changes the L matrix; the new value is more physically accurate)
- |I| distribution now reflects the TRUE inner-vs-outer asymmetry
  of a curved wire (wire_r=3mm, arc_R=30mm, ratio 0.1 -> ~55% spread
  expected from physics).  Previous distorted distribution was an
  artifact of the rim-end kink.

### Coordinated bumps

- radia 4.54.0 -> 4.55.0
- radia-mcp 0.54.0 -> 0.55.0
- cubit-mesh-export unchanged

55 passed, 1 skipped on the coil-pipeline regression suite (same
count: endpoint anchoring is a behavior change, not a new test).

## 4.54.0 — RMF (Wang-Joe) + corner densification for filament viz smoothing

Released 2026-05-16.  Follow-up to v4.53.0 addressing keiko's viz
report (filament "bunching" visible at lead-arc junction in GMSH).

### Background

Even though v4.53.0's adaptive resampling gives correct PEEC L_coil
(keiko's STEP -> 91.70 nH, physical), GMSH visualization showed the
16 perimeter filaments compressing at the corner.  Diagnosis: this
is partly FORESHORTENING (the cross-section plane rotates with the
spine bend; viewed perpendicular to the bend axis it projects to a
narrower visual extent) and partly POLYLINE COARSENESS (each
filament's polyline has a single hard kink at the corner, no
smoothing).

### What shipped

**Rotation-Minimizing Frame (RMF) replaces parallel-transport**:
`_parallel_transport_frame` now implements Wang-Joe double-reflection
(Wang et al. 2008, "Computation of rotation minimizing frames",
ACM TOG 27(1):2) instead of incremental Rodrigues rotations.  The
double-reflection method minimizes the integral of squared angular
velocity along the curve -- provably-minimum accumulated twist on
polylines with kinks.  Function name retained for backward compat.

On the keiko fixture, RMF gives L_coil = 91.82 nH vs v4.53.0
parallel-transport's 91.70 nH -- 0.13% difference, within numerical
noise (both methods agree on circular cross-section; only differ on
twist accumulation which is a secondary effect).  Tests added:
- `test_rmf_orthogonality`: strict (t, u, v) orthonormal at every
  vertex including sharp kinks.
- `test_rmf_twist_minimization_vs_pt_on_straight_path`: zero twist
  on straight path (frame must NOT rotate).

**Corner densification** in `_centerline_from_open_spine`: after
adaptive resampling, insert intermediate spine points ON THE OCC
CURVE near sharp bends until the per-segment bend angle <=
`max_bend_per_step_deg` (default 20 deg).  Each insertion bisects
the LARGER of the worst vertex's two neighbours to balance segment
lengths.  Hard cap at 500 total points to prevent infinite blowup
on numerical jitter.

On the keiko fixture, the spine densifies from 68 -> 80 stations
(+12 inserted near the lead-arc corners), reducing max bend per
step from 64 -> 41.6 deg with mean bend 6.3 deg / median 5.6 deg.
The 41.6 deg residual is the TRUE polyline kink at the lead-arc
junction -- bisecting a linear segment around it gives the same
bend at the bisection midpoint, so the kink itself cannot be
softened.  But the SURROUNDING bends are smoothed, which is what
the viz needs.

### Performance

RMF: ~same cost as PT (both O(N) per vertex).  Corner densification:
adds a few iterations of segment scanning + OCC `spine @ t` queries
near corners -- typically +5-20 stations on coil geometries, ~10-50
extra ms.

### Coordinated bumps

- radia 4.53.0 -> 4.54.0
- radia-mcp 0.53.0 -> 0.54.0
- cubit-mesh-export unchanged

55 passed, 1 skipped on the coil-pipeline regression suite (was 52/1
in v4.53.0: +3 RMF + densification tests).

## 4.53.0 — keiko's "arc + leads" 1-turn coil now works end-to-end (CCW winding + adaptive resampling)

Released 2026-05-16.  Responds to keiko's patch report
(`private-runtime-path
which documents 3 patches she applied locally to get her
`1turn_coil_loft_outsideline.step` PEEC-solvable.  v4.53.0
integrates her bug fix verbatim (CCW winding) and replaces her
spine-thinning workaround with a design-level adaptive sampling
that is policy-compliant (CLAUDE.md "No Fallbacks").

### Fix 1: CCW winding in `_sample_face_perimeter_in_pt_frame`

**Bug**: per-segment Cubit lofts produce shared cross-section faces
whose outer-wire orientation alternates between adjacent volumes.
The unmodified sampler returns CW samples at alternating stations;
the downstream parallel-bundle solver assumes consistent orientation
and connects sample k at station i to sample k at station i+1.
With orientation flip, adjacent stations zigzag in opposite
directions around the cross-section -- filament paths self-intersect
and the Ruehli L matrix degenerates to NaN.

**Fix** (keiko's patch verbatim): after projecting samples to (u, v)
in the parallel-transport frame, compute the signed polygon area
(`sum(u[i]*v[i+1] - u[i+1]*v[i])`) and reverse the array if
negative.  Idempotent on already-CCW samples.

### Fix 2: Adaptive resampling in `_centerline_from_open_spine`

**Background**: keiko reported that hardcoded `n_segments=100` on
her 208 mm spine gives 2.08 mm segments -- with 2.9 mm wire radius
the ratio is 0.72 (below the 1.0 threshold), and the
lead-arc 64 deg bend tripped `_check_spine_no_singular_corner`
even though the geometry is physically fine.

**Her proposed workaround** (Fix 2/3 in the README): iteratively
delete the shortest segment until ratio >= 1.  This is a SILENT
geometry modification -- conflicts with CLAUDE.md "No Fallbacks"
(she acknowledged this in the README).

**v4.53.0 alternative**: adaptive resampling UPFRONT.  Before the
spine sampling loop, probe one OCC section at the midpoint to
estimate the wire radius, then cap `n_segments` at
`floor(spine_length / (1.10 * wire_radius_estimate))`.  Result:
keiko's 208 mm spine resamples to 65 segments (3.2 mm each, ratio
1.10), which clears the singular-corner check by design.  The
check still fires on genuinely degenerate geometries (caller-
supplied path with literal overlap, etc.).

This is NOT a fallback -- the design contract is "adjacent stations
are at least 1 wire-radius apart so parallel transport is stable".
The caller's `n_segments` is interpreted as an upper bound, not an
absolute count (the function already takes liberties with the
caller's request to satisfy other constraints).

### Test: keiko's STEP now produces L_coil = 91.70 nH

Replaced the v4.49.0 `test_keiko_outsideline_filaments_raises_on_singular_L`
with `test_keiko_outsideline_succeeds_with_adaptive_resampling`,
asserting `np.isfinite(L).all()` and `50 < L_coil_nH < 300`.

On the synthetic vertex-aligned replica (Predicate 1 UV path,
unchanged from v4.49.0), L_coil = 142 nH.  On keiko's actual
non-vertex-aligned STEP (Predicate 4 + adaptive resampling),
L_coil = 91.70 nH.  Different by 35% because the spine traces a
slightly different path through the lead-arc junction; both are in
the physical range for a 1-turn 30 mm-radius coil + leads.

### Coordinated bumps

- radia 4.52.0 -> 4.53.0
- radia-mcp 0.52.0 -> 0.53.0
- cubit-mesh-export unchanged

52 passed, 1 skipped on the coil-pipeline regression suite (same
count as v4.52.0; -1 raises-on-singular test, +1 succeeds-with-
adaptive test).

## 4.52.0 — final magic-number pins + negative-confidence tests

Released 2026-05-16.  Closes the PEEC STEP-loading magic-number
audit by pinning the remaining load-bearing factors that the
v4.49.0/v4.50.1 boundary tests did not cover.  No functional
changes; +6 tests.

### Magic-number pins added (4)

- `test_dedup_tol_circle_edges_pinned_at_0_1_median_r`
  (`coil_from_cad.py:843` / `:1064`, semicircle pair dedup tolerance
  on Cubit unite-split CIRCLE edges)
- `test_dedup_tol_loft_cross_sections_pinned_at_0_1_eq_radius`
  (`coil_from_cad.py:1205`, shared-end-cap merge on NON-united loft
  STEPs)
- `test_detect_lead_bars_radius_spread_pinned_at_0_1`
  (`coil_from_cad.py:497`, CYLINDER face radius / median tolerance
  for lead-bar acceptance)
- `test_detect_lead_bars_length_factor_pinned_at_5_0`
  (`coil_from_cad.py:515`, lead length >= 5.0 * wire_radius
  threshold)

### Negative-confidence tests added (2)

- `test_predicate_3_does_not_fire_on_keiko_no_revolution_faces`:
  keiko's 2-BSPLINE + 2-PLANE STEP must NOT match Predicate 3
  (which requires a revolution-type face); dispatch must reach
  Predicate 4.
- `test_predicate_5_does_not_fire_on_open_coil`: keiko's STEP has
  2 cap faces so `ExtractCoilTopology` returns `is_open=True`;
  Predicate 5 (CLOSED-only) must NOT fire.

### Coordinated bumps

- radia 4.51.0 -> 4.52.0
- radia-mcp 0.51.0 -> 0.52.0
- cubit-mesh-export unchanged

52 passed, 1 skipped on the coil-pipeline regression suite (was
46/1 before this release: +6 pin + negative tests).

### PEEC STEP-loading sweep -- audit complete

Across v4.48.2 / v4.49.0 / v4.50.0 / v4.50.1 / v4.51.0 / v4.52.0,
every layer of the pipeline now has fail-fast positive proof:

| Layer | Check |
|-------|-------|
| CAD entry | multi-solid raise |
| Centerline dispatch | classification single dispatch |
| Centerline result | bbox-containment + per-point distance |
| Filament construction | corner detect (pre-Ruehli, covers HACApK) |
| Filament topology | bbox-cover + inside-bbox + near-surface |
| Solver assembly | finite-L safety net (post-Ruehli) |

19 load-bearing magic numbers pinned by boundary/source tests.

## 4.51.0 — Strong Tier C: per-point distance-to-solid via BRepExtrema

Released 2026-05-16.  Strengthens the v4.50.0 centerline-inside-bbox
check with an additional STRONG positive proof: each centerline
point's distance to the solid boundary (via `BRepExtrema_DistShapeShape`)
must not exceed `1.10 * wire_radius`.  This catches the failure modes
that bbox-containment misses:

- Predicate 4 picking a surface-rim edge whose centerline lies ON the
  solid surface but INSIDE the bbox.
- Predicate 5 racetrack-as-circle where the circle's diameter is
  inside the racetrack bbox but the circle exits the conductor's
  cross-section at the corners.
- Wrong-radius spine that stays within bbox but escapes the wire tube.

### Design notes

- **BRepExtrema_DistShapeShape works on BSpline solids** (verified
  2026-05-16 against the v4.50.0 `BRepClass3d_SolidClassifier`
  reliability issue): points INSIDE return d=0, points OUTSIDE return
  the actual distance to the nearest surface.  This is a per-point
  computation, not a topological classification, so the BSpline
  classifier's geometric edge-case failures do NOT apply.
- **Subsampling**: BRepExtrema is O(face_count) per point, ~17 ms/pt
  on a 4-face STEP -> ~17 s on 100 pts of a 700-face STEP.
  Sub-sampling to 20 evenly-distributed points keeps the check
  bounded at ~2 s on a 700-face STEP.  Sub-sampling is sufficient
  because the wrong-location failure modes affect contiguous regions,
  not isolated points.
- **Distance tolerance 1.10 * wire_radius**: empirically 100% of
  per-station-mean centerlines on a smooth build123d sweep coil fall
  within `wire_radius` of the lateral surface (parallel-transport
  displacement is bounded).  10% slack covers numerical noise on
  the tube boundary.
- **Three-layer orthogonal verification** (NOT a fallback chain):
  bbox-cover (filaments under-coverage) + inside-bbox (gross
  wrong-location) + near-surface (per-point envelope).  All three
  must pass.

### Tests added (4)

- `test_check_near_solid_surface_accepts_wire_axis`: cylinder axis
  centerline passes.
- `test_check_near_solid_surface_rejects_far_off_axis_spine`:
  spine 10mm outside a 5mm-radius cylinder fails (= 10mm exit > 5.5
  mm tolerance).
- `test_check_near_solid_surface_distance_tolerance_pinned`: pins
  the 1.10 factor against drift.
- `test_predicate_1_does_not_fire_on_keiko_split_lateral`: negative
  confidence -- the keiko 50/50 split-lateral STEP must NOT match
  Predicate 1, so dispatch reaches Predicate 4 where the
  singular-corner check fires.

### Coordinated bumps

- radia 4.50.1 -> 4.51.0
- radia-mcp 0.50.1 -> 0.51.0
- cubit-mesh-export unchanged

46 passed, 1 skipped on the coil-pipeline regression suite (was 42/1
before this release: +4 strong-Tier-C + negative-confidence tests).

## 4.50.1 — doc lies cleanup + readability + magic-number pin tests

Released 2026-05-16.  Polish pass after the v4.48.2/v4.49.0/v4.50.0
PEEC STEP-loading sweep.  No functional changes; addresses the
remaining review smells.

### Doc lies removed (cascade-era residue)

- `FilamentsFromSTEP` docstring no longer claims "Falls back to
  legacy path if CoilBuilder reconstruction fails" -- the two paths
  are SEPARATE caller-chosen entries per CLAUDE.md "No Fallbacks";
  failures propagate.
- `_centerline_from_open_spine` docstring no longer says "Caller
  should fall back to `_centerline_from_cross_sections`" -- a failure
  here means the dispatcher's positive predicate was wrong, not that
  another extractor should be tried.
- `_collect_circle_edge_centers` docstring no longer claims "lets
  the caller fall through to other extractors" -- returning None is
  a predicate-style negative match, not a fallback signal.
- `_check_filaments_cover_solid_bbox` setup comment rewritten to
  describe the orthogonal-pair check policy (bbox-cover + inside-
  bbox), removing the historical "v4.38.0 Tier-2c check did NOT
  cover Tier 1/2/2b" wording.

### Readability

- `peec_bundle.py:176` `diag_bad` calculation replaced the
  convoluted `int(np.isfinite(np.diag(L)).sum() - L.shape[0]) * -1`
  with the equivalent `int((~np.isfinite(np.diag(L))).sum())`.

### Magic-number pin tests added (4)

- `test_detect_cap_faces_area_ratio_threshold_accepts_clear_caps`
  (`coil_topology.py:107`, area_ratio_threshold=2.0)
- `test_R_spine_0_85_factor_at_coil_topology_py_149`
  (R_spine = 0.85 * R_outer; load-bearing for Predicate 5 spine)
- `test_check_filaments_cover_solid_bbox_slack_factor_1_5_pinned`
  (slack = 1.5 * wire_radius; load-bearing for under-coverage catch)
- `test_check_centerline_inside_solid_slack_0_05_pinned`
  (slack = 0.05 * bbox diagonal; load-bearing for racetrack catch)

42 passed, 1 skipped on the coil-pipeline regression suite (was 38/1
before this release: +4 pin tests).

### Coordinated bumps

- radia 4.50.0 -> 4.50.1
- radia-mcp 0.50.0 -> 0.50.1
- cubit-mesh-export unchanged

## 4.50.0 — Tier C: universal centerline-inside-bbox positive proof on all 5 predicates

Released 2026-05-16.  Completes the PEEC STEP-loading weakness
campaign started in v4.48.2.  The bbox-cover check
(`_check_filaments_cover_solid_bbox`) has been ORTHOGONALLY paired
with a new `_check_centerline_inside_solid` check that runs on the
centerline (not the filaments) at every extractor's return.  Both
checks must pass -- they catch disjoint failure modes:

- **bbox-cover** (filaments): under-coverage (lead missed, spine
  too short).  Existing since v4.47.x.
- **inside-bbox** (centerline, NEW v4.50.0): wrong-location spine
  (e.g. Predicate 5 mapping a racetrack to a planar circle whose
  diagonal corners exit the racetrack's narrower-axis bbox).

### What shipped

- **`_check_centerline_inside_solid`** in `coil_from_cad.py`:
  verifies every centerline point lies within solid bbox + 5% of
  bbox diagonal slack.  Raises ValueError with the worst-offending
  point coordinates, the bbox extents, and a HINT on supported
  topologies.
- **`_centerline_from_filament_paths`** helper: derives an effective
  centerline from `filament_paths` (per-station mean of n_peri
  filaments) for the Path 1/2/2b/2c entry points that build
  filaments without an explicit centerline.
- **Universal wiring** in `ExtractCenterlineFromSTEP`: a small
  `_dispatch_and_verify` wrapper runs the inside-bbox check after
  every Predicate 1-5 extractor.
- **Universal wiring** in `FilamentsFromSTEP`: a small
  `_verify_topo` helper runs BOTH checks (bbox-cover + inside-bbox)
  after every Path 1/2/2b/2c.

### Design decision: bbox-containment, not SolidClassifier

The original review recommended `BRepClass3d_SolidClassifier` for
a strong "point is inside the BREP solid" test.  Empirical probing
2026-05-16 showed the classifier produces unacceptable
false-positives on BSpline-lateral solids: 78% of true-interior
centerline points on a smooth vertex-aligned sweep coil classified
as OUT (including the wire axis along a straight lead).  This
would have broken every existing BSpline PEEC test case.

The weaker bbox-containment check has:
- ZERO false-positives across the regression suite (38 passed,
  was 35).
- Sufficient strength to catch the racetrack-as-circle Predicate 5
  failure that motivated the review (proven by a synthetic
  boundary test).
- O(N) cost vs O(N * face_count) for the classifier.

A stronger per-point distance-to-surface check is deferred until
a reliable OCC inside-test API surfaces (radia issue tracker
entry pending).

### Boundary tests added

- `test_check_centerline_inside_solid_accepts_centerline_inside_bbox`:
  pins the happy path.
- `test_check_centerline_inside_solid_rejects_racetrack_as_circle`:
  builds a thin rectangular ring + a 28 mm circle centerline,
  asserts ValueError "extends beyond solid bbox".
- `test_check_centerline_inside_solid_slack_accommodates_cap`:
  pins the 5% slack -- cylinder caps with centerline endpoints
  on the bbox extreme must NOT raise.

### Coordinated bumps

- radia 4.49.0 -> 4.50.0
- radia-mcp 0.49.0 -> 0.50.0
- cubit-mesh-export unchanged

38 passed, 1 skipped on the coil-pipeline regression suite (was 35/1
before this release: +3 Tier C boundary tests).

This **completes the PEEC STEP-loading weakness sweep**: Tier A
(silent fallbacks), Tier B (corner detect at construction), Tier C
(centerline positive proof), Tier D (entry guards), Tier E (magic
number tests).  The pipeline is now fail-fast at every layer with
actionable diagnostics, covering both dense and HACApK paths.

## 4.49.0 — Tier A+B+D+E weakness sweep (no-fallback hardening)

Released 2026-05-16.  Multi-front improvement pass after the PEEC
STEP-loading review identified silent fallbacks, layer-violations,
and absent entry guards that the v4.48.x classification dispatch
left in place.  All fixes obey CLAUDE.md "No Fallbacks - Fail
Fast, Fail Loud" -- there is no automatic recovery; the user gets
a hard error with a HINT.

### Tier A: silent fallbacks removed in `_centerline_from_open_spine`

- **`coil_from_cad.py:1255`**: `max(open_edges, key=length)` was
  non-deterministic on equal-length BSPLINE rim halves (Cubit/OCC
  listing-order tie).  Replaced with deterministic
  `(length, centroid_x, centroid_y, centroid_z)` lex sort.
- **`:1278-1281`** `try: section() except: cross = None`: removed,
  raises ValueError with station index, midpoint, tangent, and the
  underlying OCC exception name.
- **`:1294-1297`** "use previous width on section fail": removed.
  Section failure is hard (the open-spine assumption is broken on
  this geometry).
- **`:1295` bug**: `widths_cad[max(0, i-1)]` at i=0 copied 0.0
  (uninitialized).  Now unreachable -- the only path that hit it was
  the silent fallback above.

### Tier B: corner detection moved to filament construction layer

- **New `_check_spine_no_singular_corner`** in `coil_from_cad.py`:
  scans interior spine vertices, raises if `bend > 60 deg AND
  adj_min_segment_length < wire_radius` (the keiko condition,
  captured exactly).  Runs as the first step inside
  `FilamentsFromPolyline` BEFORE the O(N^2) Ruehli build.
- **HACApK path coverage**: because the check runs before solver
  assembly, both dense-L and HACApK paths are protected by the
  same single check.  v4.48.2's
  `peec_bundle._assert_solver_L_finite` (post-assembly safety net)
  remains as belt-and-suspenders.
- **Diagnostic improvement**: error names the offending spine vertex
  in mm coordinates, the bend angle, and the seg/radius ratio --
  far more actionable than v4.48.2's "non-finite entries at L[395,396]".

### Tier D: entry guards

- **Multi-solid STEP raise** in `ExtractCenterlineFromSTEP`: a
  STEP containing more than one solid raises ValueError with bbox
  summary (single-coil PEEC handles one solid).
- **`cad_to_m` silent 1.0/0 bug fix** at
  `coil_from_cad.py:_filaments_from_per_station_faces` (line ~2692):
  the previous `norm(c0_m) / norm(c0_cad)` form silently degenerated
  to 1.0 when c0 happened to lie near the origin (quarter-symmetry
  coil with cap at (0, +y, 0)).  Replaced with station-spacing-based
  recovery (`norm(c1 - c0)`), which is origin-independent.  Raises
  if the spacing itself is degenerate (single-station path).

### Tier E: magic number boundary tests

- **New `tests/coil_from_cad/test_predicate_boundaries.py`**:
  - `dominance >= 0.8` accept (clean torus) / reject (keiko 50/50 split)
  - `_check_spine_no_singular_corner` accepts smooth (30 deg, long
    segs), accepts below-threshold (59.9 deg short segs), accepts
    long-seg sharp (90 deg, 5x wire_r), rejects keiko-class
    (64 deg, 0.17x wire_r), rejects zero-length segments
  - multi-solid STEP raises

### What this DOES NOT include (deferred to v4.50.0)

- **Tier C** (universal positive proof, "centerline-inside-solid"):
  requires `BRepClass3d_SolidClassifier` integration + broad-fixture
  validation (rect_torus_lofted_united, ih_closed_torus_coil,
  3turncoil united + non-united, etc.) to confirm no behavior shift
  on existing passing geometries.  Rolling separately so it can be
  reverted if a fixture regresses.

### Coordinated bumps

- radia 4.48.2 -> 4.49.0
- radia-mcp 0.48.5 -> 0.49.0
- cubit-mesh-export unchanged

35 passed, 1 skipped on the coil-pipeline regression suite (was 27/1
before this release: +8 boundary tests).

## 4.48.2 — PEEC bundle solver fail-fast on non-finite L (silent NaN -> ValueError)

Released 2026-05-16.  Hot-fix for the symptom that surfaced AFTER
v4.48.1 routed keiko's `1turn_coil_loft_outsideline.step` through the
correct OPEN longest-edge predicate: the build succeeded, the bbox
covered the leads, but `ComputePortImpedance` returned
`L_coil_nH = NaN` -- a "successful" run with garbage numbers (CLAUDE.md
"No Fallbacks - Fail Fast, Fail Loud" violation).

### Why

The OPEN longest-edge path samples the 16 cross-section perimeter
filaments via parallel transport of the spine's tangent frame.  At
the lead-cap junction (a 64 deg corner in keiko's spine), parallel
transport places adjacent segments on the SAME filament near-coincident
(verified: `fil1.seg195 <-> fil1.seg196`, `fil5.seg0 <-> fil5.seg4`,
`fil9.seg195 <-> fil9.seg196`, `fil13.seg0 <-> fil13.seg4`).  The
Ruehli mutual-inductance kernel is singular on coincident segment
pairs and the dense kernel returned NaN / Inf silently.  Downstream
`np.linalg.solve` propagated the NaN into the port impedance.

The user saw `exit_code: 0`, `n_filaments: 16`, `L_coil_nH: NaN` --
the worst possible failure mode (silently wrong "OK" output).

### What shipped

1. **`peec_bundle.BuildBundleSolver` now calls
   `_assert_solver_L_finite`** immediately after constructing
   `PEECCircuitSolver`.  If `solver.L` has any non-finite entries,
   raises `ValueError` with: NaN count, diagonal-NaN count, sample
   degenerate filament/segment pairs (first 8), and a HINT pointing
   at the v4.48.1 vertex-aligned-loft fix path (Predicate 1 UV
   sampling, which does NOT use parallel transport).
2. **Regression test rewrite** in
   `tests/coil_from_cad/test_keiko_outsideline_centerline.py`:
   - `test_keiko_outsideline_filaments_raises_on_singular_L`:
     asserts that the keiko fixture now raises ValueError instead of
     returning a NaN-laden topo.
   - `test_vertex_aligned_replica_routes_predicate_1_uv` (new):
     builds a vertex-aligned synthetic STEP via build123d
     `sweep(circle, smooth_spline)`, asserts Predicate 1 UV path is
     hit, asserts `np.isfinite(L).all()`, asserts L_coil in
     [50, 300] nH (physical band for 1-turn 30 mm coil + leads).
3. **`radia-mcp` 0.48.5** coordinated bump.

`cubit-mesh-export` unchanged.

## 4.48.1 — STEP centerline classification dispatch + path_points_m removal

Released 2026-05-15.  Hot-fix for keiko's `1turn_coil_loft_outsideline.step`
on historical_cpu_worker (4 PEEC runs FAIL with "Filament path does not match the
conductor solid bbox").

### Why

The STEP file is a BSPLINE-lofted "arc + 2 lead-bars" coil: 4 faces
(2 BSPLINE lateral halves + 2 PLANE caps), bbox y=[-33, +50] mm with
the leads extending out to y=+50 mm.  The pre-v4.48.1 dispatcher in
`ExtractCenterlineFromSTEP` was a try/except cascade
`revolution_sweep -> topology_spine -> open_spine`.  The middle path
`_centerline_from_topology_spine` "succeeded" with a planar arc at
R = 0.85 * bbox_max = 42.5 mm that overshot the conductor in x
(12 mm) AND missed the lead bar in y (6 mm), and the longest-edge
fallback `_centerline_from_open_spine` (which produces the CORRECT
spine for this geometry, x=+-30 mm + lead at y=+50 mm) was shadowed.
The downstream `_check_filaments_cover_solid_bbox` sanity check fired
and told the user to pass `--path-points-m` -- but the auto-detect
path that handled their geometry already existed; it was the eager
upstream branch that was wrong.

### What shipped

1. **Classification-based dispatch** in `ExtractCenterlineFromSTEP`
   (No-Fallback policy, CLAUDE.md "No Fallbacks - Fail Fast, Fail
   Loud").  Five positive-match predicates instead of a try/except
   cascade: multi-station loft -> `_cross_sections`; united multi-
   turn -> `_circle_edge_centers`; revolution+plane -> `_revolution_
   sweep`; OPEN -> `_open_spine`; CLOSED -> `_topology_spine`.
2. **`_centerline_from_topology_spine` is now CLOSED-only** and raises
   if called on an OPEN coil (programming-error indicator, not a
   soft-fallback signal).
3. **`path_points_m` parameter removed** from `FilamentsFromSTEP`.
   STEP files are now the single source of truth for the centerline.
   If auto-detection cannot recover a covering spine the user fixes
   the CAD rather than papering over breakage with a hand-crafted
   JSON.  The HINT in `_check_filaments_cover_solid_bbox` was updated
   to drop the `--path-points-m` reference.
4. **Regression fixture + tests** at
   `tests/coil_from_cad/fixtures/keiko_outsideline.step` exercising
   lead-bar coverage, x-bbox no-overshoot, equiv wire radius
   recovery, and the API contract (`path_points_m` removed).
5. **`radia-mcp` 0.48.3** coordinated patch bump per release-triple
   policy.

`cubit-mesh-export` is unchanged this release.

## 4.28.1 — radia_ih Run button stays disabled after Browse... fix

Released 2026-05-08.  Hot-fix for kubota's report on historical_cpu_worker + development host.

### Why

When `radia_ih` was launched directly (`python -m radia.radia_ih` /
console entry, no `--vol` arg) and the user picked a `.vol` via the
"Browse..." dialog, the Run button stayed grayed out for every non-
vacuum method (PEEC+BEM, BEM-A+BEM, PEEC+FEM+Kelvin, Full FEM A-V).
Two parallel bugs:

1. `AnalysisWindow._browse_vol()` updated the `.vol` line edit text but
   never re-inspected the file.  `IHPanel._vol_mats` stayed `None`,
   `IsRunnable()` returned `False`, the Run button never enabled.
2. `IHWindow.__init__` called `_reload_vol_info(vol_path)` using the
   constructor argument, so even when `_restore_settings()` repopulated
   the line edit from saved `radia_ih.json`, the QSettings-restored
   path was never inspected.

### What changed

* `radia_gui_base.AnalysisWindow` — added overridable
  `_on_vol_changed(path)` hook, invoked from `_browse_vol()` and from
  `QLineEdit.editingFinished` (manual edits).  Default no-op so panels
  that do not depend on `.vol` contents (radia_em, radia_pcb,
  radia_heat) are unaffected.
* `radia_ih.IHWindow._on_vol_changed` — re-runs `_reload_vol_info` +
  `_update_run_state`.
* `radia_ih.IHWindow.__init__` — now passes `self._vol_edit.text()`
  (post-restore) to the initial `_reload_vol_info` instead of the
  stale arg.

Headless QApplication test confirms: fresh launch with empty `vol_path`
leaves Run disabled (expected); Browse... to a valid `.vol` with `sibc`
boundary now enables Run for PEEC+BEM and PEEC+FEM+Kelvin.

## 4.26.0 — BEM-A coil migrated from intree (Python) to ngsolve.bem; intree code retired

Released 2026-05-03.  Strategic pivot after benchmarking.

### Why

The intree BEM-A assembler shipped in 4.25.0
(`radia.bem.efie_rwg.solve_inductance_source_sink_intree`) was a pure-
Python double loop over N² triangle pairs with no C++ acceleration.
Benchmarking on `tests/panels/golden/rect_torus_lofted_united.step`
across N=302..1014 triangles showed ngsolve.bem (`use_fmm=False` +
`mat.COO()` extract) is **50-60x faster at every measured N** with no
crossover.  L values agree to 0.025-0.05 %, so the methods are
numerically equivalent — only speed differs.

| maxh (mm) | n_tris | intree (Python) | ngsolve.bem | speedup |
|-----------|-------|-----|-----|-----|
| 12        | 302   | 23.5 s | 0.39 s | 60x |
| 8         | 340   | 28.8 s | 0.47 s | 61x |
| 6         | 436   | 44.2 s | 0.81 s | 55x |
| 4         | 1014  | 209 s  | 5.91 s | 35x |

### What changed

* `src/radia/bem/coil_inductance_ngsolve.py` — new (promoted from
  `examples/induction_heating/bem_reference/bem_inductance.py`).
  Adds:
    * `ComputeInductanceSourceSink(mesh, ..., Z_s_re=...)` — returns
      `L`, `R` (AC SIBC), `J`, `gf_J`, etc.  ngsolve.bem LaplaceSL on
      HDivSurface, dense extract via `_to_dense(mat) = mat.COO()`.
    * `ComputeCentroidsAreasCurrentDensity(mesh, gf_J)` — per-tri J sampling
      via NGSolve `Integrate(..., element_wise=True)`, ready for the
      workpiece weak-coupling bridge.
* `src/radia/panels/calc_inductance.py:_solve_coil_bem_a` rewritten
  to call `ComputeInductanceSourceSink` + `ComputeCentroidsAreasCurrentDensity`.
  At maxh=0.005 the coil layer time dropped from 99.7 s to 2.3 s
  (43x faster) on the full weak-coupled IH pipeline.

### Files retired

* `src/radia/bem/efie_rwg.py` (-996 LOC; intree assembler + verification helpers)
* `tests/bem/test_coil_bem_a_dc_resistance.py` (-3 tests)
* `tests/bem/test_coil_bem_a_efie_golden.py` (-2 tests)
* `tests/bem/test_coil_bem_a_intree_match.py` (-3 tests)
* `tests/bem/test_coil_bem_a_order_convergence.py` (-2 tests)
* `tests/bem/test_coil_bem_a_rect_torus_loft.py` (-3 tests)
* `examples/coil_bem_a/` (entire directory — build123d demo, GMSH viz,
  PEEC-vs-BEM comparison scripts; the production path no longer needs
  these as showcase / orientation material)

### What was kept

* **Scalar BEM intree (Phase 1.9 C++ + 1.11 HACApK)** — kept and
  unchanged.  At N=595 intree scalar is 7x faster than ngsolve.bem
  with the COO fix, and supports HACApK ACA compression for large N.
  The HDiv asymmetry doesn't apply: H1 P1 has higher per-pair
  Galerkin product cost, which Phase 1.9's TaskManager parallel
  + admissibility cutoff offsets.
* **PEEC** path on `--coil-solver peec` — unchanged.

### Lesson learned

Benchmark new implementations against the alternative BEFORE shipping.
4.25.0 shipped intree BEM-A based on a single ngsolve.bem timing
(104 s @ N_J=5064) measured at a problem size 5x larger than the
panel uses.  At production N (300-1500), ngsolve.bem is ~0.4-6 s, not
slow.

### Future Phase 6 (radia-mcp 0.39.x or radia 4.27.x)

Add curved-element support (`mesh.Curve(p)`) to the intree C++ scalar
BEM (`rad_bem_galerkin.cpp`).  ngsolve.bem already provides curved
geometry for the coil; only the workpiece (intree) needs the
extension.  Estimated 1.5-2 weeks: ~400 LOC C++ for isoparametric
Jacobian + Sauter-Schwab on curved triangles, ~50 LOC Python for
high-order node extraction, ~200 LOC tests.

## 4.25.1 — radia-heat console entry-point + Cubit-bypass launch documented

Released 2026-05-03.  Patch release.

### `radia-heat` console entry-point

The 4 standalone PySide6 panels (radia_ih, radia_em, radia_pcb,
radia_heat) are designed to run **without Cubit** — bring your own
`.vol` mesh (Cubit, Netgen-OCC, anywhere) and the panel runs
end-to-end.  Three of the four had `[project.scripts]` console
entry-points (`radia-ih`, `radia-em`, `radia-pcb`); `radia-heat` was
missing.  Now added: `pip install radia[gui]` registers all four
`radia-*.exe` launchers in `Scripts/`.

README "Standalone GUI Panels (no Cubit required)" section updated to
list all four launchers explicitly.

## 4.25.0 — BEM-A coil + unified inductance CLI + 6-method IH panel

Released 2026-05-02.  Surface-current coil solver lands as a peer of
PEEC; three scoped CLIs collapse into one.

### BEM-A coil solver (Phase C.1-C.5 shipped)

`radia.bem.efie_rwg` (~1 kLOC) — Weggler stabilized EFIE saddle on
HDivSurface RWG (= Lucy decomposition implicit), in-tree Sauter-Schwab
Duffy 4-D Galerkin assembler, source/sink port-driven self-inductance,
DC + AC SIBC closure for R extraction.  Tested against ngsolve.bem
oracle to 0.025-0.004 % on standard fixtures (5 test files, 13 cases).

Cross-method validation against PEEC golden on
`rect_torus_lofted_united.step` (8x6 mm rect, 50 kHz Cu):
- BEM-A converged 153.5 nH vs PEEC asymptote ~149 nH (n_peri → ∞)
- ~3.5 % residual gap is real modeling difference (BEM-A surface RWG
  resolves rect-corner current crowding; PEEC perimeter filaments do
  not).  Both methods are SIBC; both converge correctly within their
  discretisation classes.

### Unified `calc_inductance.py` (Refactor A1+B+C)

Single CLI replaces three scoped predecessors:

| OLD | NEW |
|-----|-----|
| `calc_peec_inductance.py` | `calc_inductance.py --coil-solver peec` |
| `calc_peec_bem.py` | `calc_inductance.py --coil-solver peec --vol …` |
| `calc_coil_bem_a_workpiece.py` | `calc_inductance.py --coil-solver bem-a --vol …` |

Dispatch on `--coil-solver {peec, bem-a}` × `--vol {present, absent}`
gives 4 modes (vacuum or weak-coupled, PEEC or BEM-A coil).  All
share the workpiece scalar BEM-SIBC block.

**Coupling terminology corrected**: previous "1-way forward" was
misleading because Telegen φ·(n·B) ΔL IS computed, capturing port-level
back-reaction even though coil J is fixed.  Renamed to **weak coupling**
throughout (CLI flag, panel labels, docstrings).  Strict one-way
(no ΔL) and strong coupling (coil J recomputed iteratively, FEM A-V)
remain distinct.

### IH panel: 6-method dropdown

`radia_ih.py` adds two BEM-A counterparts to the existing PEEC modes:

| Method | Coil | Workpiece | Notes |
|--------|------|-----------|-------|
| PEEC inductance (vacuum) | PEEC filament | — | existing |
| **BEM-A inductance (vacuum)** | BEM-A surface RWG | — | new |
| PEEC + BEM weak coupling | PEEC | scalar BEM-SIBC | renamed (was "1-way") |
| **BEM-A + BEM weak coupling** | BEM-A | scalar BEM-SIBC | new |
| PEEC coil + FEM Kelvin | PEEC | volumetric FEM-SIBC | unchanged |
| FEM A-V full | volumetric coil | volumetric FEM-SIBC | unchanged |

`coil_maxh` widget added (visible only for BEM-A modes).  19/19
`tests/panels/test_ih_panel_qt.py` PASS; 36/36 combined panel +
inductance + coil_topology golden tests PASS.

### PEEC unified OPEN/CLOSED cap-aware spine

New `radia.coil_topology` module (~280 LOC) — single source of truth
for OPEN vs CLOSED coil classification (cap detection, spine arc
parameters).  Consumed by:
- Path 2c (`_filaments_from_section_planes`) — `rect_torus_lofted_united`
  PEEC L 138.16 → 145.30 nH (filament was clipping ~14° off the 355°
  arc due to a `linspace(0, 2π)` fallback).
- Path 2b (`_filaments_from_circle_edges_per_station`) — single-turn
  coils now use topology spine; multi-turn helix guard
  (z_extent > 2 · median_r) keeps 3turncoil 422 nH on legacy NN-chain.
- Path 3 fallback — new `_centerline_from_topology_spine` helper
  inserted between `_centerline_from_torus_sweep` and
  `_centerline_from_open_spine`: closed-torus filament sweep
  178° → 358° (was tracing one half-arc seam edge).

Golden update: `peec_inductance_rect_united_50kHz_Cu.json`
138.16 → 145.30 nH, `regression_guard.min_L_nH` 120 → 130.

### Files

| Action | Path |
|--------|------|
| New | `src/radia/bem/efie_rwg.py` |
| New | `src/radia/coil_topology.py` |
| New | `src/radia/panels/calc_inductance.py` |
| Removed | `src/radia/panels/calc_peec_inductance.py` |
| Removed | `src/radia/panels/calc_peec_bem.py` |
| Removed | `src/radia/panels/calc_coil_bem_a_workpiece.py` |
| New | `tests/panels/test_inductance_golden.py` (6 tests) |
| New | `tests/test_coil_topology.py` (11 tests) |
| New | `tests/bem/test_coil_bem_a_*.py` (5 files, 13 tests) |
| Removed | `tests/panels/test_peec_inductance_golden.py` |
| Removed | `tests/panels/test_peec_bem_golden.py` |
| New | `examples/coil_bem_a/` (build123d demo + GMSH viz) |
| Updated | `src/radia/radia_ih.py` (6-method dropdown + dispatch) |
| Updated | `src/radia/panels/sync_registry.py` + `panel_registry.json` |

## 4.10.0 — Panel UX overhaul: font baseline, base-class unification, CoilBuilder wizards

Released 2026-04-26.  All-Python release; no C++ rebuild needed.
Focus is the panel runtime that EM, IH, and PCB share.

### Font baseline (readable on 2K)

The Qt OS default of 9pt Segoe UI was unreadable on the lab's 2K
displays (per `feedback_panel_vertical_space.md`).  After three turns
of bracketing with the user (9pt unreadable -> 11pt stingy -> 13pt
overshoot -> **12pt chosen**), `apply_panel_base_font(app)` is now
called from `run_app()` and from the test fixture; it inherits the OS
default family (Segoe UI on Windows, system sans-serif on Linux/macOS)
and bumps only the point size.

Hardcoded smaller fonts removed:
  - output text area: 9pt -> 12pt (Consolas)
  - status label (IH): "font-size: 11px" deleted -- de-emphasis is
    now colour-only (#888), font size inherits the baseline.

Regression guard: new `panel_qa.check_font_size_min` walks every
visible widget and fails if any renders below 10pt.  Width / height
thresholds rebudgeted (1400 RED / 1350 RED) for the larger glyphs.

### Panel base-class unification

EM and IH carried two identical 9-line copies of the section-header
helper.  One source of truth in `ModePanel`:

  - `_add_section(title, key=None)`           hoisted to base
  - `add_status_label(key=None)`              hoisted to base
  - `_method_combo` attribute convention      adopted by EM
                                              (was `_form_combo`)
  - `add_browse_action(key, label, callback)` new helper -- attach
                                              extra buttons to an
                                              existing browse row

PCB combo extraction `"0 (LU)".split()[0]` replaced with an explicit
`PCB_SOLVERS = {"LU": 0, "BiCGSTAB": 1, "HACApK": 2}` map.

### PEEC-inductance Window merged into IH

`radia_peec_inductance.py` (95-line wrapper) deleted.  The same
analysis is reached by selecting Method = "PEEC inductance (coil
only, STEP)" in the IH window.  IH's `__init__` auto-fills the STEP
field from the newest `*.step` / `*.stp` / `*.jou` in cwd when the
field is empty -- behaviour previously specific to the wrapper
window now applies to any IH launch in PEEC-inductance mode.

The Cubit launcher (`RadiaComp.cpp`) discovers panels by globbing
`radia_*.py` so the merged entry disappears from the menu without
any .ccl change.

### "New..." coil wizards (EM + IH)

Both panels expose a [New...] button next to the coil-source field:

  - **EM** -> writes a self-contained `.py` template (CoilBuilder
    racetrack with EDIT BLOCK at the top).  The user picks the save
    path, edits the 6 numbers (NI / START / WIDTH / HEIGHT /
    STRAIGHT / ARC_R), and points the panel's Coil script at it.
  - **IH** -> writes the same `.py` AND immediately runs it in-process
    to materialise a sibling `.step` (the format the IH PEEC modes
    consume).  User can later edit the `.py` and re-run
    `python coil.py` to refresh the `.step`.

Single COIL_TEMPLATE constant in `radia_gui_base.py` powers both.
Verified end-to-end: 84-segment closed racetrack, 2000 A, gap=1e-17 m,
.step = 125 KB OCC swept solid.

## 4.9.0 — EM canonical trio + 1/2 Kelvin Benchmark

Released 2026-04-26.

### Kelvin Benchmark — 1/2 sample joins 1/4

The EM panel's Kelvin Benchmark mode now ships **two** verification
samples (was 1/4 only):

| sample (frac) | reduction | error @ p=2 |
|---|---|---|
| `kelvin_benchmark_sphere_1_2.vol` | `{"y":"bn=0"}` | +1.07% |
| `kelvin_benchmark_sphere_1_4.vol` | `{"x":"bn=0","y":"bn=0"}` | +0.71% |

Build scripts refactored: parameterized core
`kelvin_benchmark_sphere_build.py` with `--frac 1_2|1_4|1_8` plus three
thin wrappers.  1/8 sphere build script ships for research only — the
.vol is **not** shipped because the magnetic-sphere-in-uniform-Hz BVP
fundamentally lacks 1/8 symmetry (z=0 mirror reverses Hzẑ source).
Realistic 1/8 EM workloads (C-yokes, dipoles) use the existing
`em/em_1-8_eighth.jou` C-yoke sample with the `-x-y+z` mirror convention.

Surprise (rho_min sweep): for compact-geometry Kelvin samples
(offset = 3R), the Periodic + sym BCs do most of the open-boundary
work — the `(R/r')^2` reluctivity is a small correction.  Capping
`Mu = mu_0` everywhere still gives 1/2 +0.34% / 1/4 -0.02% error.

### EM panel canonical trio (coil + .vol + BH)

Added two missing artifacts so the EM panel runs end-to-end on a
fresh checkout / pip install without requiring local Cubit
regeneration of every sample:

  - `src/radia/panels/samples/em_sample.vol` — half-z C-type dipole
    with auto-Kelvin (456k tets / 83k nodes).
  - `src/radia/panels/samples/em_sample_bh.txt` — 100-point steel
    BH curve (CEFC 2020 reference, 0..318 kA/m / 0..2.61 T).
    Full-precision source of the rounded built-in `STEEL_BH` table;
    functionally equivalent (relative diff < 2e-5).

Coil was already shipped as `em_sample_coil.py`.  Sub-second smoke
tests in `tests/panels/test_em_sample_artifacts.py` (8 tests) lock
ship-presence + parse-correctness for the trio.

### IH panel test refresh (4 stale test files repaired)

The 2026-04-19 IH panel restructure (4-method combo, separate
coil/wp material sections) left the test suite stale.  Rewrites:

  - `tests/panels/test_ih_panel_qt.py` — was 14/15 failing, now 17/17
    passing (method combo, per-method widget visibility, solver
    items, SIBC vs ESIM toggle, BuildCommand roundtrip).
  - `tests/panels/test_panel_state_restore.py` — 6 tests rewritten
    from the obsolete 2-method labels to the canonical METHOD_*
    constants.  Round-trip widgets updated from retired
    `workpiece_mode` to surviving `impedance_model`.
  - `tests/panels/test_calc_inductance.py` — was failing at
    collection (ModuleNotFoundError on retired `bem_inductance`).
    `bem_inductance.py` now lives at
    `examples/induction_heating/bem_reference/`; tests `importorskip`
    cleanly when that dir is missing.
  - `tests/panels/test_ih_solvers.py` — same fix pattern as
    test_calc_inductance for the BEM precondition guard.

Also: `tests/panels/golden/em_eighth_mu1000.json` topology lock
refreshed for the post-2026-04-25 deterministic-anchor mesh
(ne 56289 → 56369, ndof 11695 → 11708; physics unchanged).
Slow physics regressions (`test_peec_bem_matches_2d_ref_coarse` 174s,
`test_fem_coilmesh_matches_2d_ref_gapped` 510s) both pass on the
shipped IH samples.

### Sample matrix documentation

Added `src/radia/panels/samples/README.md` indexing the canonical
samples per panel/method, identifying stale/research-only artifacts
that don't ship in CI-built wheels (gitignored .vol files).

### New panel logo

`src/radia/resources/2026_04_26.png` replaces the deleted
`radia_icon.png`.  `_icon_path()` now falls back to the most-recent
.ico/.png in `resources/` so future logo refreshes drop in without
a code change.

### radia-mcp 0.33.2

Updates `radia_ngsolve.kelvin_knowledge.benchmark_panel` topic to
document the 1/2 + 1/4 sphere samples + the rho_min sweep insight.
No API change.

## 4.7.0 — PEEC-inductance full geometry coverage + Japanese path + daemon speedup

Released 2026-04-22.

### PEEC-inductance — 4 coil topologies all STEP-only

The `radia_peec_inductance` panel mode ("PEEC inductance (coil only,
STEP)") can now extract a correct centerline from every coil topology
the lab uses, without requiring the user to supply an explicit `.jou`:

| Coil topology | Before 4.7.0 | After 4.7.0 |
|---|---|---|
| Circular gapped torus (single loop) | walker spine broken, L off 100× | ✅ TORUS analytical sweep, L = 85.10 nH (analytical 88.55, -3.9 %) |
| Rect 6 × 4 mm gapped torus | walker failed | ✅ CYLINDER analytical sweep, L = 88.15 nH |
| Multi-turn pancake loft (e.g. Kubota `3turncoil.stp`) | walker hung > 5 min, native crash | ✅ cross-section centroid NN chain with tangent continuity, L = 430.86 nH (matches `.jou` 426.25 nH to +1.1 %) in 12.9 s |
| `.jou` explicit centerline | | ✅ unchanged, fastest path |

New support code in `src/radia/coil_from_cad.py`:

- `_centerline_from_revolution_sweep()` — OCP `BRepAdaptor_Surface`
  extraction of TORUS / CYLINDER / CONE / REVOLUTION parameters,
  union of U-intervals = sweep angle, centroid of smallest PLANE
  face = spine radius.
- `_centerline_from_cross_sections()` — `GeomType.PLANE` face
  enumeration + dedupe near-duplicates + NN chain with tangent-
  continuity bias.
- `_auto_detect_cad_units()` — bbox-diagonal heuristic; handles
  Cubit STEPs that are sometimes mm-unit (values 10 – 1000) and
  sometimes m-unit (values 0.01 – 1) despite declaring
  `CONVERSION_BASED_UNIT('MILLIMETRE')`.

### Sibling `.jou` auto-preference (with format guard)

When `calc_peec_inductance.py --peec-step foo.step` is called and a
`foo.jou` sibling exists in the same directory, check whether the
`.jou` contains explicit `move Surface N x Y y Y z Z` lines before
switching to it.  A generic Cubit .jou (rect-sweep, brick setup)
no longer crashes the parser.

### Golden regression tests for PEEC-inductance

`tests/panels/test_peec_inductance_golden.py` — 3 tests locking in
the 3 canonical paths (TORUS analytical / cross-section centroid /
sibling .jou), each with a hard band + golden tolerance.

### IH panel workflows

PEEC+BEM (`calc_peec_bem.py`) and FEM A-V (`calc_fem_coilmesh.py`)
unchanged; verified on validation host + development host that no regression.

### Packaging / deployment / documentation

- Cubit MCP daemon speedup (via `radia-mcp` 0.32.0 — see its CHANGELOG):
  cold start 30 – 60 s → 3 s.  VSCode restart 6 s → 0.01 s attach.
- `CLAUDE.md`: new Panel Samples Quality Policy + MCP Knowledge
  Placement Policy sections.
- `tests/panels/panel_qa.py`: 7 checks × every panel mode (deploy
  skill enforces).
- Deploy skill: per-mode Panel Mode Matrix + golden-range numeric
  assertions replace `status: "ok"` as the definition of "works".

### Known issues / non-goals

- Daemon auto-start across user logoff: Phase 2 deferred — Cubit
  GUI is desktop-bound so logoff-survival has no practical value.
- MCP server Python module hot-reload: still requires VSCode
  restart (OS-level limit, not addressable by daemon decoupling).

## 4.6.x — Panel QA + PEEC-inductance initial drop

(See git log before v4.7.0.  Adds the PEEC-inductance panel as a
new mode of the Radia-NGSolve launcher, plus Panel QA automated
layout checks.)
