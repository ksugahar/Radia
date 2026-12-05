"""Cubit MCP server and the curved ``.vol`` export route.

The export worker (:mod:`radia_mcp.cubit.vol_export`) runs in an isolated
external CPython: it loads the fork NGSolve, Cubit's Python API and
``radia.cubit_to_netgen`` from the Radia wheel, then saves the mesh with
Netgen's ``Mesh.Save``.

Nothing is installed into Cubit and there is no Cubit menu or toolbar.
``python -m radia_mcp.cubit.smoke_test`` is the
export smoke test.  Kelvin helpers live in :mod:`radia_mcp.cubit.kelvin`.  This package
initializer imports nothing.
"""
