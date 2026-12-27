"""A quarter of one magnet with two mirrors and rotations: the device, with its default precision and in FP64, against the CPU.

Guards: `image="+y-z"` with `image_cyclic` on the device, the removed normal trace on y=0 together with rotations, linear and
saturated, BDM1 and BDM2, the field and its gradient after the solve, and `FieldSource` for the CPU field derivatives.
Assumes: separate HEX poles and a field with the symmetry of the ring. The CPU route is checked against the whole ring in
test_hdiv_cyclic_midplane.py. This is parity of one discretization, not independent accuracy.
The limits are the adopted agreement limits of the device against the CPU in FP64: 1e-4 linear M, 1e-3 nonlinear M, 1e-5 B,
relative to the total field and also to the field of the iron alone.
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

MU0 = 4e-7*np.pi
LINEAR_M, NONLINEAR_M, FIELD = 1e-4, 1e-3, 1e-5
_RECEIPT = dict(label_contract="unused.json", mesh_check_receipt="unused.receipt", mesh_check_receipt_sha256="0"*64,
                mesh_check_provenance={}, backend="gpu")
_H = np.r_[0.0, np.geomspace(1.0, 1e7, 60)]
BH_TABLE = np.column_stack((_H, MU0*(_H + 1.6e6*2/np.pi*np.arctan(_H/800.0))))


@contextlib.contextmanager
def _unchecked_snapshot(path, *_):
    yield Path(path), "0"*64, "0"*64


@pytest.fixture
def prepared(monkeypatch):
    if not os.environ.get("RADIA_HDIV_NATIVE_TEST_DIR"):
        pytest.skip("Optional GPU lane requires RADIA_HDIV_NATIVE_TEST_DIR")
    from radia._gpu import hdiv_gpu
    monkeypatch.setattr(hdiv_gpu, "_checked_mesh_snapshot", _unchecked_snapshot)
    return hdiv_gpu


@pytest.fixture(scope="module")
def cpu():
    spec = importlib.util.spec_from_file_location("hdiv_cyclic_midplane", Path(__file__).with_name("test_hdiv_cyclic_midplane.py"))
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@pytest.mark.gpu_device
@pytest.mark.parametrize("precision", ({}, {"Precision": "fp64"}), ids=("default", "fp64"))
@pytest.mark.parametrize("nonlinear", (False, True), ids=("linear", "saturated"))
@pytest.mark.parametrize("order", (1, 2))
def test_the_quarter_sector_matches_the_cpu(tmp_path, request, prepared, cpu, order, nonlinear, precision):
    import ngsolve as ng
    path = tmp_path/"quarter.vol"
    mesh = cpu.poles(path, 6, quarter=True)
    source = (10.0 if nonlinear else 1.0)*cpu.POLE_FIELD
    with ng.TaskManager():
        material = dict(bh_table=BH_TABLE.tolist(), nl_tol=1e-10) if nonlinear else dict(mu_r=500.0)
        reference = radia.Solve(mesh, H_ext=source, order=order, gram_eps=1e-10, tol=1e-11, **material, **cpu.POLES)
        if nonlinear:
            device = prepared.PreparedHDivNonlinear.FromBHTable(path, BH_TABLE, order=order, **_RECEIPT, **precision, **cpu.POLES)
        else:
            device = prepared.PreparedHDivLinear(path, order=order, gram_compression="aca", **_RECEIPT, **precision, **cpu.POLES)
        with device:
            state = device.Solve(source, *(() if nonlinear else (1/499.0,)), tolerance=1e-10)
            x, arithmetic = state["x"], state["arithmetic"]
            field = np.asarray(device.Field(x, cpu.OUTSIDE)["field"])
            gradient = np.asarray(device.FieldGradient(x, cpu.OUTSIDE)["gradient"])
            solved = device.FieldSource(x)
            pairs = (device.GetStatistics()["assembly"].get("pair_precision_counts") or {}).get("fp32_pairs", 0)
        expected = dict(M=np.array([reference["gfM"](mesh(*point)) for point in cpu.INSIDE]),
                        H=np.asarray(radia.Field(reference, "h", cpu.OUTSIDE)))
        potential = [np.array(radia.FieldCoefficient(result, "a", integration_order=6)(mesh(0.045, 0.004, 0.005))) for result in (solved, reference)]
        derivatives = radia.FieldDerivatives(solved, "h", cpu.OUTSIDE, 1)["derivatives"]
        magnetization = np.array([solved["gfM"](solved["gfM"].space.mesh(*point)) for point in cpu.INSIDE])
    x_, y_, z_ = cpu.OUTSIDE.T   # cpu.POLE_FIELD at the observation points
    applied = (10.0 if nonlinear else 1.0)*np.stack([3e6*x_*z_, 3e6*y_*z_, 1e5 + 2e6*np.hypot(x_, y_)], axis=1)
    def relative(value, exact):
        return float(np.linalg.norm(value - exact)/np.linalg.norm(exact))
    errors = dict(M=relative(magnetization, expected["M"]), iron_B=relative(field, expected["H"]),
                  B=relative(field + applied, expected["H"] + applied),
                  source=relative(derivatives[0], field), gradient=relative(gradient, derivatives[1]), potential=relative(*potential))
    request.node.user_properties += [(name, value) for name, value in errors.items()]
    print("order", order, "saturated" if nonlinear else "linear", precision, errors)
    assert set(arithmetic.values()) == {precision.get("Precision", "fp32")}, arithmetic
    assert (pairs > 0) == (not precision), f"FP32 pair products {pairs} with {precision or 'the default'}"
    limits = dict(M=NONLINEAR_M if nonlinear else LINEAR_M, iron_B=FIELD, B=FIELD, source=1e-6, gradient=1e-6, potential=FIELD)
    assert all(errors[name] <= limits[name] for name in limits), f"actual {errors} limits {limits}"
    if nonlinear:
        assert np.linalg.norm(magnetization, axis=1).max() > 1.2e6, f"not saturated: {magnetization}"
