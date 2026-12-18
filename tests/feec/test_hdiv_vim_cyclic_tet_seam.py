"""Guards: touching rotation images use the near rule in both directions.

Assumes: an affine BDM1 wedge-shaped sector meshed with tetrahedra.
"""
import os
from pathlib import Path
import subprocess
import sys

import numpy as np


def _sector_action(check_spd):
    import ngsolve as ng
    from netgen.occ import OCCGeometry, WorkPlane
    from scipy.sparse.linalg import LinearOperator, cg

    from radia import vim
    from radia.vim._image import cyclic_image_terms

    ng.SetNumThreads(8)
    corner = 2 ** -0.5
    profile = (WorkPlane().MoveTo(1, 0).LineTo(2, 0)
               .LineTo(2 * corner, 2 * corner).LineTo(corner, corner).Close().Face())
    sector = profile.Extrude(0.5)
    for face in sector.faces:
        x, y, _ = face.center
        if abs(y) < 1e-12 or abs(x - y) < 1e-12:
            face.name = "cyclic_cut"
    mesh = ng.Mesh(OCCGeometry(sector).GenerateMesh(maxh=0.27))
    masks, signs, angles = cyclic_image_terms([], 8)
    with ng.TaskManager():
        fes = ng.HDiv(mesh, order=1)
        charge_map, gram, _ = vim.ChargeGram(
            fes, eps=1e-10, image_masks=masks, image_signs=signs, image_rot_angle=angles)
        size = gram.ndof()
        rhs = np.random.default_rng(0).standard_normal(size)
        action = np.asarray(gram.ApplySymmetric(rhs))
        if check_spd:
            diagonal = np.array([gram.entry(i, i) for i in range(size)])
            assert np.all(diagonal > 0)
            # Independent cut traces can represent identical charge on the
            # folded seam. Test CG on the subspace without those traces.
            cut_dofs = np.asarray(fes.GetDofs(mesh.Boundaries("cyclic_cut")), dtype=bool)
            active = np.asarray(abs(charge_map.tocsr()[:, ~cut_dofs]).sum(axis=1)).ravel() > 0
            n_active = int(active.sum())
            assert 0 < n_active < size

            def apply(x):
                full = np.zeros(size)
                full[active] = x
                return np.asarray(gram.ApplySymmetric(full))[active]

            matrix = LinearOperator((n_active, n_active), matvec=apply)
            jacobi = LinearOperator(matrix.shape, matvec=lambda x: x / diagonal[active])
            reduced_rhs = rhs[active]
            solution, info = cg(matrix, reduced_rhs, M=jacobi, rtol=1e-8, maxiter=n_active)
            assert info == 0, f"CG returned {info}"
            np.testing.assert_allclose(
                np.linalg.norm(matrix @ solution - reduced_rhs) / np.linalg.norm(reduced_rhs),
                0.0, atol=1e-8)
            assert rhs @ action > 0
    return action


def test_touching_cyclic_tet_image_gram(tmp_path):
    result = tmp_path / "action.npy"
    environment = os.environ.copy()
    switches = ("RADIA_HDIV_DISABLE_HO_IMAGE_BLOCK", "RADIA_HDIV_DISABLE_HO_IMAGE_FAR")
    for switch in switches:
        environment.pop(switch, None)
    command = [sys.executable, str(Path(__file__).resolve()), str(result)]
    subprocess.run([*command, "production"], env=environment, check=True)
    action = np.load(result)
    environment.update(dict.fromkeys(switches, "1"))
    subprocess.run([*command, "legacy"], env=environment, check=True)
    reference = np.load(result)
    assert np.linalg.norm(action - reference) <= 1e-6 * np.linalg.norm(reference)


if __name__ == "__main__":
    np.save(sys.argv[1], _sector_action(check_spd=sys.argv[2] == "production"))
