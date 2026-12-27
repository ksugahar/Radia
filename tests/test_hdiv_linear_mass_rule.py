"""The mass matrix of the linear HDiv solve on elements whose map is not affine.

Guards: the integration rule of the volume mass of HEX, curved TET and WEDGE meshes and of the mass weighted by 1/chi
per region. The integrand divides by the Jacobian determinant, so the default rule leaves 1e-5 on
these HEX and 5e-3 on these TET. The WEDGE cells have no such error and only hold the route.
Assumes: a rule of order 30 is exact here; this checks quadrature only, not the formulation.
"""

import math

import ngsolve as ng
import numpy as np
import pytest
from ngsolve.meshes import MakeStructured3DMesh

import radia  # noqa: F401
from radia.vim import _solve, _vim

LIMIT = 1e-7


def _sector(prism=False):
    """An annular sector of 60 degrees with straight cells."""
    return MakeStructured3DMesh(hexes=not prism, prism=prism, nx=1, ny=2, nz=1, mapping=lambda x, y, z: (
        (1 + x)*math.cos(math.pi/3*y), (1 + x)*math.sin(math.pi/3*y), z))


def _curved_tets():
    """A hollow ball: no tetrahedron has all four vertices on the curved surface, which would flatten it."""
    from netgen.occ import OCCGeometry, Pnt, Sphere
    shell = Sphere(Pnt(0, 0, 0), 1.0) - Sphere(Pnt(0, 0, 0), 0.5)
    shell.mat("iron")
    return ng.Mesh(OCCGeometry(shell).GenerateMesh(maxh=0.6)).Curve(2)


def _dense(matrix):
    rows, cols, values = matrix.COO()
    dense = np.zeros((matrix.height, matrix.width))
    np.add.at(dense, (np.asarray(rows), np.asarray(cols)), np.asarray(values))
    return dense


def _exact(fes):
    u, v = fes.TnT()
    form = ng.BilinearForm(fes)
    form += u*v*ng.dx(intrules={kind: ng.IntegrationRule(kind, 30) for kind in (ng.TET, ng.PRISM, ng.HEX)})
    return _dense(form.Assemble().mat)


CASES = {"hex": (_sector, lambda fes: _vim._charge_basis_hex(fes)),
         "wedge": (lambda: _sector(prism=True), lambda fes: _vim._charge_basis_wedge(fes)),
         "curved tet": (_curved_tets, lambda fes: _vim._charge_basis_curved(fes, 3))}


@pytest.mark.parametrize("order", [1, 2])
@pytest.mark.parametrize("name", CASES)
def test_the_linear_mass_is_integrated_on_elements_that_are_not_affine(name, order):
    make, basis = CASES[name]
    with ng.TaskManager():
        fes = ng.HDiv(make(), order=order)
        exact = _exact(fes)
        mass = _dense(basis(fes)["M_mass_ngsolve"])
        regions = {material: 500.0 for material in fes.mesh.GetMaterials()}
        weighted = _dense(_solve._build_invchi_mass(fes.mesh, fes, regions, None))
    errors = {"mass": np.linalg.norm(mass - exact)/np.linalg.norm(exact),
              "1/chi mass": np.linalg.norm(499.0*weighted - exact)/np.linalg.norm(exact)}
    print(name, order, errors)
    assert max(errors.values()) <= LIMIT, f"{name} order {order}: actual {errors} limit {LIMIT}"
