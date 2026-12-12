"""The demag-backend API: Radia soft iron uses FEEC HDiv-VIM.

Default is "auto": mesh-BACKED pure TET / HEX / WEDGE soft iron
(radia.SoftIron) is eligible for FEEC HDiv-VIM BDM1. Permanent-magnet
field-only objects are unaffected. The
mesh-backed HDiv routing is locked by validation_test/feec/test_hdiv_radsolve_dispatch.py."""
import math

from pathlib import Path

import pytest
import radia

MU0 = 4.0e-7 * math.pi


def test_backend_default_is_auto():
    radia.SetDemagnetizationBackend("auto")
    assert radia.GetDemagnetizationBackend() == "auto"


def test_set_hdiv_accepted():
    assert radia.SetDemagnetizationBackend("hdiv") == "hdiv"
    assert radia.GetDemagnetizationBackend() == "hdiv"
    assert radia.SetDemagnetizationBackend("auto") == "auto"
    radia.SetDemagnetizationBackend("auto")


def test_invalid_backend_raises():
    with pytest.raises(ValueError):
        radia.SetDemagnetizationBackend("bogus")
    radia.SetDemagnetizationBackend("auto")


def test_invalid_per_call_backend_raises_before_cpp_dispatch():
    with pytest.raises(ValueError):
        radia.Solve(0, demag_backend="bogus")
    radia.SetDemagnetizationBackend("auto")


def test_legacy_cpp_solve_defaults_to_supported_lu(monkeypatch):
    calls = []

    def fake_cpp_solve(*args, **kwargs):
        calls.append((args, kwargs))
        return (0.0, 0.0, 0.0, 0.0)

    monkeypatch.setattr(radia, "_cpp_Solve", fake_cpp_solve)
    assert radia.Solve(123, 1.0e-6, 20) == (0.0, 0.0, 0.0, 0.0)
    assert calls == [((123, 1.0e-6, 20), {"method": 0})]


def test_legacy_solver_default_matches_native_and_matlab_surfaces():
    root = Path(__file__).resolve().parents[1]
    native_doc = radia._radia_pybind.Solve.__doc__ or ""
    matlab_source = (root / "packages/radia-simulink/matlab" / "+radia" / "Solve.m").read_text(
        encoding="utf-8"
    )

    assert "method: typing.SupportsInt | typing.SupportsIndex = 0" in native_doc
    assert "method = 0;" in matlab_source
    assert "method = 1;" not in matlab_source


def test_solverconfig_hdiv_and_auto_ok():
    radia.SolverConfig(demag_backend="hdiv")
    radia.SolverConfig(demag_backend="auto")
    radia.SetDemagnetizationBackend("auto")


def test_meshless_hex_soft_iron_rejected():
    """Hexahedron + LinearMaterial soft iron must use a mesh-backed HDiv route."""
    radia.SetDemagnetizationBackend("auto")
    radia._test_reset_registry()
    L = 0.01
    hexv = [[-L, -L, -L], [L, -L, -L], [L, L, -L], [-L, L, -L],
            [-L, -L, L], [L, -L, L], [L, L, L], [-L, L, L]]
    h = radia.Hexahedron(hexv, [0, 0, 0])
    h.mat = radia.LinearMaterial(1000.0)
    H0 = 1000.0
    bkg = radia.BackgroundField(lambda p: [0.0, 0.0, MU0 * H0])   # uniform Bz = mu0*H0
    cont = radia.Compound([h, bkg])
    with pytest.raises(RuntimeError, match="[Mm]esh-less soft iron"):
        radia.Solve(cont, 1e-6, 1000, 0)
    radia._test_reset_registry()
    radia.SetDemagnetizationBackend("auto")


def _mesh_backed_top(mesh, ng):
    import radia

    radia._test_reset_registry()
    with ng.TaskManager():
        iron = radia.SoftIron(mesh, mu_r=20.0).container
    return radia.Compound([iron])


def test_mesh_backed_hex_is_hdiv_auto_eligible():
    """Fast routing contract: a mesh-backed pure HEX iron is now an HDiv-VIM auto candidate.

    This stays in tests/ rather than validation_test/ because it does not solve; it only guards the cheap
    dispatch predicate that decides whether ``radia.Solve(..., demag_backend=None)`` enters the HDiv bridge.
    The numerical solve parity lives in validation_test/feec.
    """
    ng = pytest.importorskip("ngsolve")
    from ngsolve.meshes import MakeStructured3DMesh
    from radia.vim import _radsolve

    mp = lambda x, y, z: (0.01 * (x - 0.5), 0.01 * (y - 0.5), 0.01 * (z - 0.5))  # noqa: E731
    with ng.TaskManager():
        hex_mesh = MakeStructured3DMesh(hexes=True, nx=1, ny=1, nz=1, mapping=mp)
    assert _radsolve.is_hdiv_eligible(_mesh_backed_top(hex_mesh, ng))

    radia._test_reset_registry()
    radia.SetDemagnetizationBackend("auto")


def test_mesh_backed_wedge_is_hdiv_auto_eligible():
    """Fast routing contract: a mesh-backed pure WEDGE iron is now an HDiv-VIM auto candidate."""
    ng = pytest.importorskip("ngsolve")
    from ngsolve.meshes import MakeStructured3DMesh
    from radia.vim import _radsolve

    mp = lambda x, y, z: (0.01 * (x - 0.5), 0.01 * (y - 0.5), 0.01 * (z - 0.5))  # noqa: E731
    try:
        with ng.TaskManager():
            wedge_mesh = MakeStructured3DMesh(prism=True, nx=1, ny=1, nz=1, mapping=mp)
    except TypeError:
        pytest.skip("this NGSolve MakeStructured3DMesh has no prism= kwarg")
    if {len(el.vertices) for el in wedge_mesh.Elements(ng.VOL)} != {6}:
        pytest.skip("prism mesh did not produce pure wedges")
    assert _radsolve.is_hdiv_eligible(_mesh_backed_top(wedge_mesh, ng))

    radia._test_reset_registry()
    radia.SetDemagnetizationBackend("auto")


def test_multiple_mesh_backed_irons_are_hdiv_auto_eligible():
    ng = pytest.importorskip("ngsolve")
    from ngsolve.meshes import MakeStructured3DMesh
    from radia.vim import _radsolve

    radia._test_reset_registry()
    meshes = [
        MakeStructured3DMesh(
            hexes=True, nx=1, ny=1, nz=1,
            mapping=lambda x, y, z, shift=shift: (
                0.01*(x-0.5)+shift, 0.01*(y-0.5), 0.01*(z-0.5)))
        for shift in (-0.02, 0.02)
    ]
    with ng.TaskManager():
        irons = [radia.SoftIron(mesh, mu_r=20.0).container for mesh in meshes]
    top = radia.Compound(irons)

    assert _radsolve.registered_iron_count(top) == 2
    assert _radsolve.is_hdiv_eligible(top)

    radia._test_reset_registry()
    radia.SetDemagnetizationBackend("auto")
