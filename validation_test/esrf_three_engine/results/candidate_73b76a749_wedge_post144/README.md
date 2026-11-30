# WEDGE2 frozen tangent for the prism HDiv space

This baseline supersedes candidate_d0d0bc4b5 for the native true-residual test. The historical 141-DOF data remains in its original directory.

The upstream NGSolve prism HDiv update reduced the interior basis from 36 to 30 DOFs per element. The two-element mesh now has 129 DOFs, with 69 trace DOFs and 60 interior DOFs. Radia still requests the space through ngsolve.HDiv(mesh, order=2).

The original strong-drive WEDGE2 production solve at 300,000 A/m converged at true nonlinear relative residual 5.86239e-7 against its existing 2e-5 criterion. The captured tangent was the accepted Jacobi solve with the highest iteration count in that run. The production-requested inner tolerance for that state was 0.001. The test uses the user-kept true-residual threshold of 0.0002744577167396936 (2026-11-30, “Keep 2.74e-4”). The production forcing tolerance is recorded separately for provenance. The 4000-iteration cap and the one-iteration nonconvergence check remain in force.
