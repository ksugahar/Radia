"""Compare the production P2 triangle with an independent s-isoparametric oracle."""
from __future__ import annotations

import sys


import numpy as np
import pytest

from netgen.meshing import Mesh as NetgenMesh, MeshPoint, Pnt, Element2D, Element1D, FaceDescriptor, EdgeDescriptor
from ngsolve import Mesh, GridFunction, grad
from radia.axifem import H1Henrotte

def _lagrange(coordinates):
    a, b = coordinates
    c = 1 - a - b
    return np.array([a*(2*a-1), b*(2*b-1), c*(2*c-1), 4*a*b, 4*b*c, 4*c*a])


class _SIsoparametricTriangle:
    # Element definition and edge midnode rule in docs/axifem/FORMULATION.md, §6.
    def __init__(self, r, z):
        self.affine = np.array([r[:3], z[:3], np.ones(3)])
        self.nodes = np.array([r**2, z])
        self.axial_shift = np.zeros(6)
        for edge, (i, j) in enumerate(((0, 1), (1, 2), (2, 0)), 3):
            touches_axis = (r[i] == 0) != (r[j] == 0)
            if z[i] == z[j] or touches_axis:
                self.nodes[0, edge] = (r[i]**2 + r[j]**2) / 2
            if touches_axis:
                axis, other = (i, j) if r[i] == 0 else (j, i)
                self.axial_shift[edge] = (z[axis] - z[other]) / 4

    def shape(self, r, z):
        coordinates = np.linalg.solve(self.affine, [r, z, 1])[:2]
        target = np.array([r*r, z + self.axial_shift @ _lagrange(coordinates)])
        for _ in range(14):
            # Centered differences give the exact derivative of a quadratic map.
            jacobian = self.nodes @ np.column_stack([
                (_lagrange(coordinates + d) - _lagrange(coordinates - d)) / 2
                for d in np.eye(2)
            ])
            residual = self.nodes @ _lagrange(coordinates) - target
            coordinates -= np.linalg.solve(jacobian, residual)
        # The nodal unknown is A_phi, while the interpolated flux is r*A_phi.
        return np.sqrt(self.nodes[0]) * _lagrange(coordinates) / r

    def shape_grad(self, r, z):
        step = 1e-22
        return np.column_stack([
            self.shape(r + 1j*step, z).imag,
            self.shape(r, z + 1j*step).imag,
        ]) / step


def _make_p2_triangle_nodes(r0, z0, r1, z1, r2, z2):
    rn = [r0, r1, r2,
          0.5 * (r0 + r1), 0.5 * (r1 + r2), 0.5 * (r2 + r0)]
    zn = [z0, z1, z2,
          0.5 * (z0 + z1), 0.5 * (z1 + z2), 0.5 * (z2 + z0)]
    return rn, zn


def _check_triangle(label, r0, z0, r1, z1, r2, z2):
    print(f"\n[{label}]  vertices: "
          f"({r0:.4g}, {z0:.4g}), ({r1:.4g}, {z1:.4g}), ({r2:.4g}, {z2:.4g})")
    rn, zn = _make_p2_triangle_nodes(r0, z0, r1, z1, r2, z2)
    py_tri = _SIsoparametricTriangle(np.array(rn), np.array(zn))
    ngmesh = NetgenMesh(dim=2)
    ngmesh.Add(FaceDescriptor(surfnr=1, domin=1, bc=1))
    ngmesh.SetBCName(0, "outer")
    boundary = EdgeDescriptor()
    boundary.edgenr = 1
    boundary.surfnr = (1, -1)
    boundary.domin = 1
    boundary.domout = 0
    boundary.name = "outer"
    ngmesh.Add(boundary)
    points = [ngmesh.Add(MeshPoint(Pnt(rn[i], zn[i], 0))) for i in range(3)]
    ngmesh.Add(Element2D(1, points))
    for a, b in ((0, 1), (1, 2), (2, 0)):
        ngmesh.Add(Element1D([points[a], points[b]], index=1))
    mesh = Mesh(ngmesh)
    fes = H1Henrotte(mesh, order=2)
    field = GridFunction(fes)
    gradient = grad(field)
    # Match the reference's physical node order to the space's vertex/edge DOFs.
    dofs = [fes.GetDofNrs(v)[0] for v in mesh.vertices]
    for a, b in ((0, 1), (1, 2), (2, 0)):
        edge = next(e for e in mesh.edges if {v.nr for v in mesh[e].vertices} == {a, b})
        dofs.append(fes.GetDofNrs(edge)[0])

    # Sample at 5 random interior points in reference triangle T_0
    rng = np.random.default_rng(seed=42)
    n_samples = 5
    max_shape_err = 0.0
    max_grad_err = 0.0

    for k in range(n_samples):
        # Random (xi, eta) inside reference triangle
        xi = rng.uniform(0, 1)
        eta = rng.uniform(0, 1 - xi)

        # Physical (r, z) via affine map
        rp = rn[0] + (rn[1] - rn[0]) * xi + (rn[2] - rn[0]) * eta
        zp = zn[0] + (zn[1] - zn[0]) * xi + (zn[2] - zn[0]) * eta

        # Python evaluation
        phi_py = py_tri.shape(rp, zp)
        grad_py = py_tri.shape_grad(rp, zp)  # (6, 2) d phi / d(r, z)
        # Convert to d/d(xi, eta) like C++ does:
        # d phi / dxi = d phi/dr * dr/dxi + d phi/dz * dz/dxi
        dr_dxi = rn[1] - rn[0]
        dr_deta = rn[2] - rn[0]
        dz_dxi = zn[1] - zn[0]
        dz_deta = zn[2] - zn[0]
        grad_py_xi = np.column_stack([
            grad_py[:, 0] * dr_dxi + grad_py[:, 1] * dz_dxi,
            grad_py[:, 0] * dr_deta + grad_py[:, 1] * dz_deta,
        ])

        # Use the production NGSolve evaluators; raw FE CalcShape/CalcDShape
        # are C++ methods, not exported Python methods.
        phi_cpp = np.zeros(6)
        grad_cpp = np.zeros((6, 2))
        point = mesh(rp, zp)
        for i, dof in enumerate(dofs):
            field.vec[:] = 0.0
            field.vec[dof] = 1.0
            phi_cpp[i] = field(point)
            dr, dz = gradient(point)
            grad_cpp[i] = (dr * dr_dxi + dz * dz_dxi,
                           dr * dr_deta + dz * dz_deta)

        shape_err = np.linalg.norm(phi_py - phi_cpp) / max(
            np.linalg.norm(phi_py), 1e-30)
        grad_err = np.linalg.norm(grad_py_xi - grad_cpp) / max(
            np.linalg.norm(grad_py_xi), 1e-30)
        max_shape_err = max(max_shape_err, shape_err)
        max_grad_err = max(max_grad_err, grad_err)

    tag_shape = "OK" if max_shape_err < 1e-10 else "FAIL"
    tag_grad = "OK" if max_grad_err < 1e-8 else "FAIL"
    print(f"  shape max rel err: {max_shape_err:.2e} [{tag_shape}]")
    print(f"  grad max rel err: {max_grad_err:.2e} [{tag_grad}]")
    return max_shape_err < 1e-10 and max_grad_err < 1e-8


TRIANGLES = [
    ("general", 1e-3, 0.0, 5e-3, 0.0, 3e-3, 2e-3),
    ("axis-touch-vertex0", 0.0, 0.0, 4e-3, 0.0, 2e-3, 3e-3),
    ("axis-both-vertex01", 0.0, 0.0, 0.0, 2e-3, 5e-3, 1e-3),
    ("skew-general", 2e-3, 1e-3, 6e-3, 0.5e-3, 4e-3, 4e-3),
]

@pytest.mark.parametrize("triangle", TRIANGLES, ids=[tri[0] for tri in TRIANGLES])
def test_cpp_matches_python_triangle(triangle):
    assert _check_triangle(*triangle)

def main():
    print("=" * 64)
    print("Phase B2 build smoke test: C++ P2 vs Python P2 reference")
    print("=" * 64)
    all_ok = True
    for tri_args in TRIANGLES:
        ok = _check_triangle(*tri_args)
        if not ok:
            all_ok = False
    print()
    print("PASS — C++ P2 matches Python P2 at machine precision"
          if all_ok else "FAIL — see above")


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    main()
