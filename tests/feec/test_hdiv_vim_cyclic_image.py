"""Cyclic (N-fold rotational) images in the HDiv-VIM charge Gram.

The image method historically folded MIRROR images (a 1/2, 1/4, 1/8 reduced model reproduces the full
model).  A cyclic image instead maps the source body by a ROTATION about +z, so one sector of a
rotationally symmetric machine reproduces the whole ring.  Two things make it work:

* charges are SCALARS under a rotation that carries the magnetization along with the geometry
  (sigma(R x) = R M . R n = M . n), so a cyclic image needs no factor of its own and an alternating
  N/S pole pattern is just the sign (-1)^k on the existing image_signs;
* the eval point takes the INVERSE transform (|x - T(y)| = |T^-1(x) - y|).  A mirror is an involution
  so the historical code could not distinguish the two; a rotation is not.

ANCHOR (test_pi_rotation_matches_mirror_pair): a rotation by pi about +z is exactly the composition of
the x- and y-mirrors, i.e. the existing IMA mask 3.  The new rotation path must therefore reproduce the
already-golden mirror path to round-off on the same mesh -- a direct kernel-vs-kernel check that needs no
new reference geometry.

Why the physical ring lives in validation_test/: the reduced-vs-full RING comparison needs two meshes and
a real solve; see validation_test/feec/test_hdiv_vim_cyclic_ring.py.
"""
import math
import os
from pathlib import Path
import subprocess
import sys

import numpy as np
import pytest

pytest.importorskip("ngsolve")
import radia  # noqa: E402
import radia.vim as vim  # noqa: E402
import ngsolve as ng  # noqa: E402
from ngsolve.meshes import MakeStructured3DMesh  # noqa: E402

A = 0.01
MU_R = 50.0
H0 = 1.0e4
HCF = ng.CoefficientFunction((0.0, 0.0, H0))


def _offset_box(n=2):
    """A small hex block OFF the z axis, so a rotation about z genuinely moves it."""
    return MakeStructured3DMesh(
        hexes=True, nx=n, ny=n, nz=n,
        mapping=lambda X, Y, Z: (1.2*A + A*X, -0.5*A + A*Y, -0.5*A + A*Z))


def _mean_magnetization(image_masks, image_signs, image_rot_angle, *, order=1):
    radia._test_reset_registry()
    with ng.TaskManager():
        mesh = _offset_box()
        fes = ng.HDiv(mesh, order=int(order))
        B, G, M_mass = vim.ChargeGram(
            fes, image_masks=image_masks, image_signs=image_signs,
            image_rot_angle=image_rot_angle)
        # The Gram entries are what the image path changes; probe them through the demag operator
        # applied to a fixed unit charge vector so the comparison needs no solve.
        rng = np.random.default_rng(20260811)
        x = rng.standard_normal(B.shape[1])
        return np.asarray(G.apply_configured_demag(x))


@pytest.mark.parametrize("order", (1, 2))
def test_pi_rotation_matches_mirror_pair(order):
    """R_pi about +z == the x-mirror composed with the y-mirror (IMA mask 3), to round-off.

    This pins the cyclic rotation kernel to the already-golden mirror kernel: same mesh, same sign,
    two different code paths through ImageEvalPoint.
    """
    mirror = _mean_magnetization([3], [1.0], [], order=order)
    rotate = _mean_magnetization([0], [1.0], [math.pi], order=order)
    scale = float(np.linalg.norm(mirror))
    assert scale > 0.0
    rel = float(np.linalg.norm(rotate - mirror) / scale)
    assert rel < 1e-10, f"pi-rotation image != mask-3 mirror image (rel {rel:.3e})"


def test_pi_rotation_matches_mirror_pair_negative_sign():
    """Same anchor with the antisymmetric sign -- the sign rides the image unchanged."""
    mirror = _mean_magnetization([3], [-1.0], [])
    rotate = _mean_magnetization([0], [-1.0], [math.pi])
    rel = float(np.linalg.norm(rotate - mirror) / float(np.linalg.norm(mirror)))
    assert rel < 1e-10, f"antisymmetric pi-rotation != mask-3 mirror (rel {rel:.3e})"


def test_rotation_changes_the_gram():
    """Guard against a no-op: a non-involutive rotation must NOT equal the direct Gram."""
    direct = _mean_magnetization([], [], [])
    quarter = _mean_magnetization(
        [0, 0, 0], [1.0, 1.0, 1.0],
        [0.5*math.pi, math.pi, 1.5*math.pi])
    rel = float(np.linalg.norm(quarter - direct) / float(np.linalg.norm(direct)))
    assert rel > 1e-3, "4-fold cyclic images left the Gram unchanged -- the fold is a no-op"


def test_unclosed_rotation_list_is_rejected():
    """The Gram symmetrizes each image with its transpose, so a list that is not closed under
    inversion would be silently symmetrized into different physics.  Fail loud instead."""
    with pytest.raises(Exception) as excinfo:
        _mean_magnetization([0], [1.0], [0.5*math.pi])       # +90 deg without its -90 deg partner
    assert "inver" in str(excinfo.value).lower()


def test_identity_image_is_rejected():
    """mask 0 with angle 0 is the identity -- it would silently double the direct term."""
    with pytest.raises(Exception) as excinfo:
        _mean_magnetization([0], [1.0], [0.0])
    assert "identity" in str(excinfo.value).lower()


def test_length_mismatch_is_rejected():
    with pytest.raises(Exception):
        _mean_magnetization([0, 0], [1.0, 1.0], [math.pi])


def test_solve_cyclic_alternating_requires_even_pole_count():
    radia._test_reset_registry()
    with ng.TaskManager():
        mesh = _offset_box()
        with pytest.raises(ValueError) as excinfo:
            radia.Solve(mesh, mu_r=MU_R, H_ext=HCF, order=1,
                      image_cyclic=5, image_cyclic_alternating=True)
    assert "EVEN" in str(excinfo.value)


def _sector_action(check_spd):
    from netgen.occ import OCCGeometry, WorkPlane
    from scipy.sparse.linalg import LinearOperator, cg

    from radia.vim._image import cyclic_image_terms

    # This file also runs as a script, without the tests package.
    ng.SetNumThreads(int(os.environ.get("RADIA_TEST_NGSOLVE_THREADS", "8")))
    corner = 2 ** -0.5
    profile = (WorkPlane().MoveTo(1, 0).LineTo(2, 0)
               .LineTo(2 * corner, 2 * corner).LineTo(corner, corner).Close().Face())
    sector = profile.Extrude(0.5)
    for face in sector.faces:
        x, y, _ = face.center
        if abs(y) < 1e-12 or abs(x - y) < 1e-12:
            face.name = "cyclic_cut"
    mesh = ng.Mesh(OCCGeometry(sector).GenerateMesh(maxh=0.35))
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
    """Guards: touching rotation images use the near rule in the symmetric fold."""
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


@pytest.mark.parametrize("order,limit", [(0, 1e-7), (2, 1e-11)])
def test_folded_tet_entries_equal_the_explicit_ring(tmp_path, order, limit):
    """Guards: each direction of a rotated pair takes the quadrature rule of its own distance, as the pair does in the full ring.

    Assumes: charges are numbered cells before faces, host by host in mesh order, with the same modes in every host.
    """
    from radia.vim._image import cyclic_image_terms
    from tests.test_hdiv_gpu_images_tet_device import _tet_ring, _tet_sector
    fold, far_factor = 8, 2.0

    def gram(path, copies):
        masks, signs, angles = cyclic_image_terms([], copies)
        with ng.TaskManager():
            return vim.ChargeGram(ng.HDiv(ng.Mesh(str(path)), order=order), image_masks=masks, image_signs=signs,
                                  image_rot_angle=angles, ho_far_factor=far_factor, _build_hmatrix=False)[1]

    def hosts(path):
        mesh = ng.Mesh(str(path))
        return [[np.array([mesh[v].point for v in element.vertices]) for element in mesh.Elements(kind)] for kind in (ng.VOL, ng.BND)]

    turns = []
    for k in range(fold):
        c, sn = math.cos(2*math.pi*k/fold), math.sin(2*math.pi*k/fold)
        turns.append(np.array([[c, -sn, 0.0], [sn, c, 0.0], [0.0, 0.0, 1.0]]))
    sector, ring_path = _tet_sector(tmp_path/"sector.vol", 1, fold), _tet_ring(tmp_path/"ring.vol", 1, fold)
    parts, copies = hosts(sector), hosts(ring_path)
    centre_order = lambda points: points[np.lexsort(np.round(points, 9).T)]
    for part, copy in zip(parts, copies):
        assert len(copy) == fold*len(part)
        for k in range(fold):
            for host, points in enumerate(part):
                np.testing.assert_allclose(centre_order(points @ turns[k].T), centre_order(copy[k*len(part) + host]), atol=1e-10)

    plain, folded, ring = gram(sector, 1), gram(sector, fold), gram(ring_path, 1)
    size, cells = plain.ndof(), len(parts[0])
    cell_modes, face_modes = {0: (1, 1), 2: (4, 6)}[order]
    assert size == cells*cell_modes + len(parts[1])*face_modes
    host_of = np.r_[np.repeat(np.arange(cells), cell_modes), cells + np.repeat(np.arange(len(parts[1])), face_modes)]
    first_face = cells*cell_modes
    index = np.array([[k*first_face + a if a < first_face else fold*first_face + k*(size - first_face) + a - first_face
                       for a in range(size)] for k in range(fold)])
    scale = np.sqrt([plain.entry(a, a) for a in range(size)])
    np.testing.assert_allclose([ring.entry(int(i), int(i)) for i in index.ravel()], np.tile(scale**2, fold), rtol=1e-9)

    points = parts[0] + parts[1]
    centre = np.array([p.mean(axis=0) for p in points])
    radius = np.array([np.linalg.norm(p - p.mean(axis=0), axis=1).max() for p in points])
    far = np.array([np.linalg.norm(centre[:, None] - centre[None] @ turn.T, axis=2) > far_factor*(radius[:, None] + radius[None])
                    for turn in turns])
    mixed = (far != far.transpose(0, 2, 1)).any(axis=0)
    pairs = [(a, b) for a in range(size) for b in range(a, size)]
    one_sided = [pair for pair in pairs if mixed[host_of[pair[0]], host_of[pair[1]]]]
    assert one_sided, "no pair has one far and one near direction, so the case cannot detect the rule choice"
    pairs = pairs[::max(1, len(pairs)//500)] + one_sided[::max(1, len(one_sided)//300)]
    worst = max((abs(folded.entry(a, b) - 0.5*sum(ring.entry(int(index[0, a]), int(index[k, b])) + ring.entry(int(index[0, b]), int(index[k, a]))
                                                  for k in range(fold)))/(scale[a]*scale[b]), a, b) for a, b in pairs)
    assert worst[0] <= limit, (f"relative={worst[0]:.3e} at pair {worst[1:]}, one far direction only: "
                               f"{bool(mixed[host_of[worst[1]], host_of[worst[2]]])}, limit={limit:.0e}")


def _gram(mapping=None, images=1):
    from ngsolve.meshes import MakeStructured3DMesh
    from radia import vim
    from radia.vim._image import cyclic_image_terms

    mesh = MakeStructured3DMesh(hexes=False, nx=1, ny=1, nz=1, mapping=mapping)
    masks, signs, angles = cyclic_image_terms([], images)
    with ng.TaskManager():
        _, gram, _ = vim.ChargeGram(
            ng.HDiv(mesh, order=1), image_masks=masks, image_signs=signs,
            image_rot_angle=angles, _build_hmatrix=False,
        )
    return mesh, gram


def test_touching_pair_entries_are_bitwise_symmetric():
    """Guards: both entry orders use the same touching evaluation direction.

    Assumes: tetrahedral cell and face charges with touching rotation images.
    """
    mesh, gram = _gram(images=4)
    pairs = [(i, j) for i in range(mesh.ne) for j in range(mesh.ne, mesh.ne + 3)]
    forward = np.array([gram.entry(i, j) for i, j in pairs]).view(np.uint64)
    reverse = np.array([gram.entry(j, i) for i, j in pairs]).view(np.uint64)
    np.testing.assert_array_equal(forward, reverse)


def test_touching_pair_translation_cache(monkeypatch):
    """Guards: exact translations hit the memo and a deformed pair misses.

    Assumes: dyadic displacement and affine stretch of a structured cube.
    """
    monkeypatch.setenv("RADIA_HDIV_BLOCK_CACHE_STATS", "1")
    _, direct = _gram(lambda x, y, z: (x * 0.125, y * 0.125, z * 0.125))
    _, translated = _gram(lambda x, y, z: (x * 0.125 + 4, y * 0.125, z * 0.125))
    _, perturbed = _gram(lambda x, y, z: (x * 0.131 + 4, y * 0.125, z * 0.125))

    expected = direct.entry(0, 1)
    actual = translated.entry(0, 1)
    assert dict(translated.stats())["p1_touch_memo_hits"] == 1
    np.testing.assert_allclose(actual, expected, rtol=1e-14, atol=0)
    perturbed.entry(0, 1)
    assert dict(perturbed.stats())["p1_touch_memo_hits"] == 0


if __name__ == "__main__":
    np.save(sys.argv[1], _sector_action(check_spd=sys.argv[2] == "production"))
