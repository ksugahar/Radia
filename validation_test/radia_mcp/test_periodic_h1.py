"""Guards: real anti-periodic H1 constraints. Assumes: matching seam meshes."""

import pytest

ng = pytest.importorskip("ngsolve")

from radia_mcp.radia_ngsolve.solve import identify_rotated_seam_nodes, periodic_h1


def _solve(fes, source):
    u, v = fes.TnT()
    a = ng.BilinearForm(fes, symmetric=True)
    a += (ng.grad(u) * ng.grad(v) + u * v) * ng.dx
    f = ng.LinearForm(fes)
    f += source * v * ng.dx
    a.Assemble()
    f.Assemble()
    solution = ng.GridFunction(fes)
    solution.vec.data = a.mat.Inverse(fes.FreeDofs(), inverse="sparsecholesky") * f.vec
    return solution


def test_real_antiperiodic_strip():
    from ngsolve.meshes import MakeStructured2DMesh

    with ng.TaskManager():
        mesh = MakeStructured2DMesh(nx=8, ny=6, periodic_x=True)
        fes = periodic_h1(mesh, antiperiodic=True)
        assert fes.is_complex is False
        solution = _solve(fes, 1 - 2 * ng.x)
    left = solution(mesh(0, 0.5))
    right = solution(mesh(1, 0.5))
    assert abs(left) > 1e-3
    assert left == pytest.approx(-right, abs=1e-12)


def _sector_mesh():
    from netgen.meshing import Element1D, Element2D, Mesh, MeshPoint, Pnt

    mesh = Mesh(dim=2)
    points = [
        mesh.Add(MeshPoint(Pnt(x, y, 0)))
        for x, y in ((4, 2), (5, 2), (3, 4), (3, 3))
    ]
    for i, label in enumerate(("master", "outer", "slave", "inner")):
        boundary = mesh.AddRegion(label, dim=1)
        mesh.Add(Element1D([points[i], points[(i + 1) % 4]], index=boundary, edgenr=boundary))
    domain = mesh.AddRegion("sector", dim=2)
    for a, b, c in ((0, 1, 2), (0, 2, 3)):
        mesh.Add(Element2D(domain, [points[a], points[b], points[c]]))
    return mesh


def test_imported_rotated_seam():
    from math import pi

    native = _sector_mesh()
    pairs = identify_rotated_seam_nodes(
        native, pi / 2, master_boundary="master", slave_boundary="slave", axis_origin=(3, 2),
    )
    assert pairs == 2
    with ng.TaskManager():
        mesh = ng.Mesh(native)
        fes = periodic_h1(mesh, order=1, antiperiodic=True)
        assert fes.is_complex is False
        assert ng.Compress(fes).ndof == ng.H1(mesh, order=1).ndof - pairs
        solution = _solve(fes, ng.x - 3 - (ng.y - 2))
    master = solution(mesh(4.5, 2))
    slave = solution(mesh(3, 3.5))
    assert abs(master) > 1e-3
    assert master == pytest.approx(-slave, abs=1e-12)


def test_unmatched_rotated_seam_leaves_mesh_unchanged():
    from math import pi

    native = _sector_mesh()
    with pytest.raises(ValueError, match="0 partners within tol"):
        identify_rotated_seam_nodes(
            native, pi / 2, master_boundary="master", slave_boundary="slave",
        )
    assert not native.GetIdentifications()
