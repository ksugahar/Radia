"""Acceptance of the resident HDiv FP32 dispatch and its assembly report."""

import os

import pytest


def test_pair_precision_counts_describe_materialized_tet_products(tmp_path):
    if not os.environ.get("RADIA_HDIV_NATIVE_TEST_DIR"):
        pytest.skip("Optional GPU lane requires RADIA_HDIV_NATIVE_TEST_DIR")

    import ngsolve as ng
    from netgen.csg import unit_cube
    from radia._gpu.gpu import _native
    from radia._gpu.hdiv_gpu import _prepare_device_components

    cuda = _native("_hdiv_cuda")
    mesh = tmp_path / "cube.vol"
    unit_cube.GenerateMesh(maxh=.6).Save(str(mesh))
    with ng.TaskManager():
        setup = _prepare_device_components(mesh, 1, cuda, aca=None, compression="aca", precision="fp32")
    operator = cuda._ResidentHDiv.from_flat_charges(
        **setup["charge_gram"], dofs=setup["dofs"], backend="gpu")
    try:
        counts = operator.assembly()["pair_precision_counts"]
        assert counts["fp32_tet_pairs"] > 0, counts
        assert counts["fp64_hex_mixed_pairs"] == 0, counts
    finally:
        operator.close()
