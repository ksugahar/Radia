# AMS CUDA validation

The toolbox qualification workflow runs the shipped linear and nonlinear
HCurl routes on the shared CUDA MEX. The build job generates checked
unit-cube fixtures. The qualification job compares the first and reused
linear solutions and the nonlinear solution with independent NGSolve
references on the same meshes.

The shipped check is in `run_shipped_route.py`, with reference assembly
in `shipped_oracle.py`. The dated campaign documents and JSON results
record the earlier validation-only harnesses.

The FMM physics check is independent of the AMS qualification workflow.
