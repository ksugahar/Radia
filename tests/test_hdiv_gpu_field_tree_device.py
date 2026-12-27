"""The field tree on the device: far hosts from expansions, near hosts exactly, for every host family and with images."""
import contextlib
import math
from pathlib import Path

import numpy as np
import pytest

pytestmark = pytest.mark.gpu_device
_RECEIPT = dict(label_contract="unused.json", mesh_check_receipt="unused.receipt", mesh_check_receipt_sha256="0"*64,
                mesh_check_provenance={})
_FP64 = dict(**_RECEIPT, Precision="fp64")   # the tests against the CPU at its own precision


@contextlib.contextmanager
def _unchecked_snapshot(path, *_):
    yield Path(path), "0"*64, "0"*64


@pytest.fixture
def prepared(monkeypatch):
    import os
    if not os.environ.get("RADIA_HDIV_NATIVE_TEST_DIR"):
        pytest.skip("Optional GPU lane requires RADIA_HDIV_NATIVE_TEST_DIR")
    from radia._gpu import hdiv_gpu
    monkeypatch.setattr(hdiv_gpu, "_checked_mesh_snapshot", _unchecked_snapshot)
    return hdiv_gpu


def _warp(x, y, z):
    return x*(1 + 8*y), y*(1 + 6*z), z*(1 + 5*x)


def _mesh(family, path):
    """A block 0.04 <= x <= 0.06 with a few hundred hosts."""
    if family.endswith("hex"):
        from .test_hdiv_gpu_images_device import _box
        return _box(path, (.04, -.01, -.01), (.06, .01, .01), (4, 4, 4), _warp if family == "warped-hex" else None)
    if family == "mixed":
        from validation_test.hmatrix_cuda.hdiv_mixed_meshes import mixed_grid
        mixed_grid((3, 3, 3), lengths=(.02, .02, .02), origin=(.04, -.01, -.01)).ngmesh.Save(str(path))
        return path
    from netgen.occ import Box, OCCGeometry, Pnt
    shape = Box(Pnt(.04, -.01, -.01), Pnt(.06, .01, .01))
    shape.mat("iron")
    OCCGeometry(shape).GenerateMesh(maxh=.007).Save(str(path))
    return path


def _turn(k, fold):
    c, s = math.cos(2*math.pi*k/fold), math.sin(2*math.pi*k/fold)
    return np.array([[c, -s, 0.], [s, c, 0.], [0., 0., 1.]])


_IMAGES = {"none": ({}, [(1., np.eye(3))]),
           "mirror": (dict(image="-x"), [(1., np.eye(3)), (-1., np.diag((-1., 1., 1.)))]),
           "cyclic": (dict(image_cyclic=6), [(1., _turn(k, 6)) for k in range(6)])}


@pytest.mark.parametrize("images", tuple(_IMAGES))
@pytest.mark.parametrize("family", ("tet", "straight-hex", "warped-hex", "mixed"))
def test_tree_field_and_gradient_match_the_direct_cpu_sum(tmp_path, request, prepared, family, images):
    """Guards: moments of every host family on the device, their sums up the tree, the walk per image, the near lists, and probes
    that are far from every host.

    Assumes: the direct CPU sum of the same charges without images, summed here over the images, sign T E(T^-1 x).
    The limits detect a CPU/GPU difference. They are not acceptance criteria.
    """
    import ngsolve as ng
    from radia.vim._field_batch import field_from_solution
    from radia.vim._vim import build_charge_gram

    options, maps = _IMAGES[images]
    path = _mesh(family, tmp_path/"iron.vol")
    rng = np.random.default_rng(5)
    side = rng.uniform(-.009, .009, (8, 2))
    near = np.c_[.05 + side[:, 0], side[:, 1], .013 + .002*rng.uniform(size=8)]
    distant = np.c_[.05 + side[:, 0], side[:, 1], .08 + .02*rng.uniform(size=8)]
    points = np.vstack((near, distant, [[.0501, .0013, -.0021]]))
    with ng.TaskManager():
        space = ng.HDiv(ng.Mesh(str(path)), order=1, discontinuous=False)
        magnetization = ng.GridFunction(space)
        magnetization.Set(ng.CF((ng.y*ng.z*1e4, ng.sin(50*ng.x), 1 + 2e3*ng.z*ng.x)))
        _, gram, _ = build_charge_gram(space, _build_hmatrix=False)
        state = np.array(magnetization.vec.FV().NumPy())
        cpu = {"gfM": magnetization, "order": 1, "_charge_gram": gram, "_m_coefficients": state}
        field, gradient = np.zeros((len(points), 3)), np.zeros((len(points), 3, 3))
        for sign, turn in maps:
            field += sign*np.asarray(field_from_solution(cpu, points @ turn, "direct")) @ turn.T
            if family != "tet":   # a TET mesh has no gradient route on the device
                gradient += sign*turn @ np.asarray(cpu["_field_evaluator"].field_gradient(points @ turn, "direct")).reshape(
                    -1, 3, 3) @ turn.T/(4*np.pi)
    with prepared.PreparedHDivLinear(path, backend="gpu", order=1, gram_compression="dense", **_FP64, **options) as device:
        tree = device.Field(state, points)
        far = device.Field(state, distant)   # no host is left to integrate
        found = [("field", tree["field"], field, 1e-7)]
        if family != "tet":
            found.append(("gradient", device.FieldGradient(state, points)["gradient"], gradient, 2e-7))
    share = tree["exact_pairs"]/(tree["exact_pairs"] + tree["far_pairs"])
    request.node.user_properties += [("near_share", share), ("distant_exact_pairs", far["exact_pairs"])]
    assert tree["field_rule"] == "multipole" and 0 < share <= .3, share
    assert far["exact_pairs"] == 0, far["exact_pairs"]
    for what, actual, expected, limit in found:
        axes = tuple(range(1, expected.ndim))
        relative = np.sqrt(((actual - expected)**2).sum(axis=axes)/(expected**2).sum(axis=axes))
        print(family, images, what, f"{relative.max():.2e}", f"near share {share:.3f}")
        assert relative.max() <= limit, f"{family} {images} {what} relative={relative.tolist()} limit={limit:.0e}"
