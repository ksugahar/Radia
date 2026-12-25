"""Tests for radia.equivalence_source.NearFieldSource (NFS extraction).

Focused on the No-Fallback contract of NearFieldSource.ExtractFromNGSolve: an
unimplemented quadrature_order > 1 (Gauss quadrature) must RAISE rather than
silently sample at order 1 and only warn.
"""
import pytest


def test_extract_ngsolve_quadrature_order_raises():
    """No-Fallback: quadrature_order > 1 (Gauss quadrature) is not implemented,
    so ExtractFromNGSolve RAISES NotImplementedError instead of silently sampling
    at order 1 with a warning (the caller asked for higher accuracy and would
    otherwise get a different, lower-order computation).  The guard fires before
    any mesh work, so a dummy non-None gf_H is enough to exercise it."""
    pytest.importorskip("ngsolve")
    from radia.equivalence_source import NearFieldSource

    with pytest.raises(NotImplementedError, match="quadrature_order"):
        NearFieldSource.ExtractFromNGSolve(
            mesh=None, gf_H=object(), quadrature_order=2)


def test_extract_ngsolve_requires_gf_H():
    """gf_H is mandatory -- a missing magnetic field raises ValueError, not a
    silent zero source."""
    pytest.importorskip("ngsolve")
    from radia.equivalence_source import NearFieldSource

    with pytest.raises(ValueError, match="gf_H"):
        NearFieldSource.ExtractFromNGSolve(mesh=None, gf_H=None)


if __name__ == "__main__":
    pytest.main([__file__, "-v"])


def test_solution_from_another_space_is_rejected(tmp_path):
    """Guards: a .sol whose size does not fit the declared space stops the export and the near-field extraction.

    GridFunction.Load itself accepts such a file and gives a wrong field.
    """
    import os
    import subprocess
    import sys

    import numpy as np
    from ngsolve import CF, GridFunction, HDiv, TaskManager, VectorH1, x, y, z
    from ngsolve.meshes import MakeStructured3DMesh

    from radia.gmsh_post_export import ConvertNetgenVolumeMeshToGmshMesh, LoadGridFunction

    mesh = MakeStructured3DMesh(hexes=False, nx=2, ny=2, nz=2)
    vol, sol, msh = (str(tmp_path / name) for name in ("m.vol", "m.sol", "m.msh"))
    mesh.ngmesh.Save(vol)
    saved = GridFunction(HDiv(mesh, order=2))
    with TaskManager():
        saved.Set(CF((x * y, z, x)))
    saved.Save(sol)
    loaded = GridFunction(HDiv(mesh, order=2))
    LoadGridFunction(loaded, sol)
    assert np.array_equal(loaded.vec.FV().NumPy(), saved.vec.FV().NumPy())

    field = {"sol": sol, "fes": "HDiv", "fes_order": 1, "name": "B", "ncomp": 3}
    with pytest.raises(ValueError, match="saved on another space or mesh"):
        ConvertNetgenVolumeMeshToGmshMesh(msh, vol, [field])
    assert not os.path.exists(msh)
    with pytest.raises(ValueError, match="VectorH1"):
        LoadGridFunction(GridFunction(VectorH1(mesh, order=1)), sol)

    import radia
    script = os.path.join(os.path.dirname(radia.__file__), "panels", "calc_equivalence_source.py")
    for component in ("a", "h"):
        run = subprocess.run(
            [sys.executable, script, "--vol", vol, "--sol", sol, "--surface", mesh.GetBoundaries()[0],
             "--field-component", component, "--output", str(tmp_path / "source.json")],
            capture_output=True, text=True, timeout=120)
        assert run.returncode != 0 and "saved on another space or mesh" in run.stdout + run.stderr, run.stderr[-500:]
