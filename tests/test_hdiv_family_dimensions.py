"""Lock the NGSolve HDiv family convention used by the Mathematica study."""

import pytest

ng = pytest.importorskip("ngsolve")
from netgen.csg import unit_cube
from netgen.geom2d import unit_square
from ngsolve.meshes import MakeStructured2DMesh, MakeStructured3DMesh


@pytest.fixture(scope="module", autouse=True)
def _taskmanager():
    with ng.TaskManager():
        yield


def test_local_hdiv_family_dimensions_match_the_symbolic_ledgers():
    meshes = {
        "trig": ng.Mesh(unit_square.GenerateMesh(maxh=2.0)),
        "tet": ng.Mesh(unit_cube.GenerateMesh(maxh=2.0)),
        "quad": MakeStructured2DMesh(quads=True, nx=1, ny=1),
        "hex": MakeStructured3DMesh(hexes=True, nx=1, ny=1, nz=1),
    }
    orders = (1, 2, 3)
    # Add normal-trace, divergence-free interior, and divergence-image
    # dimensions. The interior divergence has zero mean, and its tensor
    # product degree is order for RT and order - 1 for explicit non-RT.
    def quad_count(order, divergence_degree):
        return 4 * (order + 1) + order**2 + (divergence_degree + 1)**2 - 1

    def hex_count(order, divergence_degree):
        return (6 * (order + 1)**2 + 2 * order**3 + 3 * order**2
                + (divergence_degree + 1)**3 - 1)

    expected = {
        "trig": {False: [6, 12, 20], True: [8, 15, 24]},
        "tet": {False: [12, 30, 60], True: [15, 36, 70]},
        "quad": {
            rt: [quad_count(order, order - int(not rt)) for order in orders]
            for rt in (False, True)
        },
        "hex": {
            rt: [hex_count(order, order - int(not rt)) for order in orders]
            for rt in (False, True)
        },
    }
    default_rt = {"trig": False, "tet": False, "quad": True, "hex": True}

    for name, mesh in meshes.items():
        element = next(iter(mesh.Elements(ng.VOL)))
        for rt in (False, True):
            local_dofs = [
                len(ng.HDiv(mesh, order=order, RT=rt).GetDofNrs(element))
                for order in orders
            ]
            assert local_dofs == expected[name][rt], f"{name}, RT={rt}, orders={orders}"

        bare_dofs = [
            len(ng.HDiv(mesh, order=order).GetDofNrs(element))
            for order in orders
        ]
        assert bare_dofs == expected[name][default_rt[name]], f"{name}, RT omitted, orders={orders}"
