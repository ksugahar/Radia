# Analytic sphere geometry refit reproduction

This reproducer compares Netgen's `Curve(p)` with `Curve(p)` followed by
`GeometricRefit`, for p=1–5 at two fixed mesh sizes. It includes a tetrahedral
sphere and a sphere with a prism boundary layer. It generates both meshes
locally. The volume reference is 4π/3 and the exact-field energy integral for
u=x²/2 is 4π/15.

Use one released matching Netgen and NGSolve SDK with the curving APIs, Python, CSG and OpenCASCADE.

    python refit-sphere.py --scratch refit-results --report refit-results/tet.json
    python refit-mixed-sphere-rebound.py refit-results refit-results/tet-prism.json

The detached mixed mesh binds its sole spherical boundary descriptor to the
native analytic sphere and its meridian seam before curving. This preserves the connectivity. Signed
Jacobians use the corresponding reference orientation for tets and prisms.
The reports contain relative errors and sampled mesh-quality measures.
