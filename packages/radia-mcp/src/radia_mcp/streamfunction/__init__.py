"""radia_mcp.streamfunction -- Stream-Function (SF) coil-design MCP server.

SF-focused server over the kernel-agnostic (ACA+)+TSVD least-norm solver,
FE-direct psi, regularisation in a general metric / folded-Tikhonov Pareto
front, single-stroke chain, and sheet-metal levers.  ``coil_design`` holds the
manufacturable-winding workflow (p-norm reweighting, target correction,
strength bounds, gap and bend checks).  The detailed knowledge lives in
``radia_mcp.streamfunction.knowledge.aca_tsvd`` (moved from
``radia_mcp.radia_ngsolve`` in 2026-06: SF is not a general NGSolve usage).
"""
