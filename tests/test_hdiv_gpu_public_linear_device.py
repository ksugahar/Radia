"""The public linear solves of the CPU and the device on elements whose map is not affine.

Guards: both routes integrate the mass with a rule that is fine enough for a straight HEX sector and curved TET. With the
default rule on the CPU the total field outside the iron differed by 1.4e-5 (sector) and 2.5e-5 (half ball).
Assumes: this is agreement of one discretization, not independent accuracy; test_hdiv_linear_mass_rule.py checks the rule.
The limits are the adopted agreement limits of the device against the CPU in FP64: 1e-4 linear M, 1e-5 B.
The checked-mesh receipt gate is not under test and is bypassed for scratch meshes. Optional GPU lane: skips visibly unless
RADIA_HDIV_NATIVE_TEST_DIR is set.
"""

import radia
import contextlib
import importlib.util
import os
from pathlib import Path

import numpy as np
import pytest

MAGNETIZATION, FIELD = 1e-4, 1e-5
POINTS = np.array([[0.0483, 0.003, 0.002], [0.02, 0.03, 0.014], [0.03, -0.02, 0.021], [0.001, 0.002, 0.03], [0.0633, 0.001, 0.0]])
_RECEIPT = dict(label_contract="unused.json", mesh_check_receipt="unused.receipt", mesh_check_receipt_sha256="0"*64,
                mesh_check_provenance={}, backend="gpu")


@contextlib.contextmanager
def _unchecked_snapshot(path, *_):
    yield Path(path), "0"*64, "0"*64


def _sector(path):
    spec = importlib.util.spec_from_file_location("connected_sector", Path(__file__).with_name("test_hdiv_gpu_images_connected_device.py"))
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    module._yoke(1, 12).Save(str(path))
    return module._applied(), dict(image_cyclic=12, cyclic_periodic_boundaries=module.SEAM), 1


def _half_ball(path):
    import ngsolve as ng
    from netgen.occ import Box, OCCGeometry, Pnt, Sphere
    ball = Sphere(Pnt(0, 0, 0), 0.02)*Box(Pnt(0, -1, -1), Pnt(1, 1, 1))
    mesh = ng.Mesh(OCCGeometry(ball).GenerateMesh(maxh=0.01))
    mesh.Curve(2)
    mesh.ngmesh.Save(str(path))
    return ng.CF((0.0, 0.0, 1e5)), dict(image="-x"), 2


@pytest.mark.gpu_device
@pytest.mark.parametrize("precision", ({}, {"Precision": "fp64"}), ids=("default", "fp64"))
@pytest.mark.parametrize("make", (_sector, _half_ball), ids=("hex sector", "curved half ball"))
def test_the_public_linear_solves_agree(tmp_path, monkeypatch, request, make, precision):
    if not os.environ.get("RADIA_HDIV_NATIVE_TEST_DIR"):
        pytest.skip("Optional GPU lane requires RADIA_HDIV_NATIVE_TEST_DIR")
    import ngsolve as ng
    from radia._gpu import hdiv_gpu
    from radia.mesh_curve import LoadNetgenVolumeMesh
    monkeypatch.setattr(hdiv_gpu, "_checked_mesh_snapshot", _unchecked_snapshot)
    path = tmp_path/"iron.vol"
    source, images, curve = make(path)
    with ng.TaskManager():
        mesh = LoadNetgenVolumeMesh(path)
        cpu = radia.Solve(mesh, mu_r=500.0, H_ext=source, order=1, tol=1e-11, gram_eps=1e-10, **images)
        expected = np.asarray(radia.Field(cpu, "h", POINTS))
        with hdiv_gpu.PreparedHDivLinear(path, order=1, curve_order=curve, gram_compression="aca", **images, **_RECEIPT, **precision) as device:
            x = device.Solve(source, 1/499.0, tolerance=1e-10, max_iterations=4000)["x"]
            field = np.asarray(device.Field(x, POINTS, algorithm="direct")["field"])
    if make is _sector:   # the applied field at the points
        applied = 1e5*np.column_stack((-POINTS[:, 1], POINTS[:, 0], 0*POINTS[:, 0]))/np.hypot(POINTS[:, 0], POINTS[:, 1])[:, None]
    else:
        applied = np.array([0.0, 0.0, 1e5])
    coefficients = cpu["gfM"].vec.FV().NumPy()
    errors = dict(M=float(np.linalg.norm(x - coefficients)/np.linalg.norm(coefficients)),
                  B=float(np.linalg.norm(field - expected)/np.linalg.norm(expected + applied)))
    print(make.__name__, mesh.ne, precision, errors)
    request.node.user_properties += list(errors.items())
    assert errors["M"] <= MAGNETIZATION and errors["B"] <= FIELD, f"actual {errors} limits M {MAGNETIZATION}, B {FIELD}"
