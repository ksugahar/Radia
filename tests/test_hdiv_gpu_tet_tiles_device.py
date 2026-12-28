"""Guards: ACA tetrahedra store the requested width and apply the correct tile addresses.

Assumes: a single dense leaf and a sphere with retained ACA factors. The CPU computes its own charge map
and exact normalized Gram. The action detector is the existing tetrahedral ACA limit.
"""
import os

import numpy as np
import pytest

pytestmark = pytest.mark.gpu_device


@pytest.mark.parametrize("curve_order", [1, 2])
def test_tet_tile_storage_and_action(tmp_path, curve_order, request):
    if not os.environ.get("RADIA_HDIV_NATIVE_TEST_DIR"):
        pytest.skip("Optional GPU lane requires RADIA_HDIV_NATIVE_TEST_DIR")
    from radia._gpu.gpu import _native

    cuda = _native("_hdiv_cuda")
    _check_tile_action(request, tmp_path / "ball.vol", cuda, 1, curve_order)
    if curve_order == 1:
        _check_tile_action(request, tmp_path / "compressed.vol", cuda, 2, curve_order)


def _check_tile_action(request, path, cuda, order, curve_order):
    from .test_hdiv_gpu_images_tet_device import ACA_OPERATOR_REL, _plain
    import ngsolve as ng
    from netgen.occ import OCCGeometry, Pnt, Sphere
    from radia._gpu import hdiv_gpu

    dense = order == 1
    radius, maxh = (.05, .04) if dense else (.02, .01)
    mesh = ng.Mesh(OCCGeometry(Sphere(Pnt(0, 0, 0), radius)).GenerateMesh(maxh=maxh))
    with ng.TaskManager():
        if curve_order == 2:
            mesh.Curve(2)
        mesh.ngmesh.Save(str(path))
    table, mapping, gram = _plain(path, order, curve_order, cuda)
    corners = table["cell_vertices"].reshape(-1, 4 if curve_order == 1 else 10, 3)[:, :4]
    volumes = np.abs(np.linalg.det(corners[:, 1:] - corners[:, :1]))
    assert volumes.min() < volumes.max()
    asymmetric = []
    gram.build_exact_dense_normalized_gram(maximum_memory_mb=2048)
    x = np.random.default_rng(129).standard_normal(mapping.shape[1])
    expected = mapping.T @ np.asarray(gram.ApplySymmetric(np.ascontiguousarray(mapping @ x)))
    for precision, width in (("fp32", 4), ("fp64", 8)):
        with ng.TaskManager():
            setup = hdiv_gpu._prepare_device_components(
                path, order, cuda, aca=dict(hdiv_gpu.GRAM_ACA_PRESET, leaf_size=4096) if dense else None,
                curve_order=curve_order, precision=precision)
        args = setup["charge_gram"]
        assert "patch_dofs" in args
        assert hdiv_gpu._gram_arithmetic(args)["matrix"] == precision
        operator = cuda._ResidentHDiv.from_flat_charges(**args, dofs=setup["dofs"], backend="gpu")
        try:
            stats = hdiv_gpu._checked_device_assembly(operator.assembly(), args)["hmatrix"]
            n = mapping.shape[0]
            assert stats["tiled"] == 1
            if dense:
                assert stats["dense_leaves"] == 1
                assert stats["coefficient_bytes"] == width * n * ((n + 31) // 32 * 32)
                if not operator._single_leaf_symmetric():
                    asymmetric.append(precision)
            else:
                assert stats["lowrank_leaves"] > 0
            relative = np.linalg.norm(operator.apply(x) - expected) / np.linalg.norm(expected)
            request.node.user_properties.append((f"action_{order}_{precision}", float(relative)))
            request.node.user_properties.append((f"lowrank_{order}_{precision}", stats["lowrank_leaves"]))
            assert relative <= ACA_OPERATOR_REL, (precision, curve_order, relative)
        finally:
            operator.close()
    assert not asymmetric, (curve_order, asymmetric)


@pytest.mark.parametrize("nonlinear", [False, True, "ball", "ball2", "curved2"],
                         ids=["mirror", "saturated", "ball", "ball2", "curved2"])
def test_tet_patch_solve_matches_cpu(tmp_path, monkeypatch, request, nonlinear):
    """Compare mean M and external B, and count patch solves at the native boundary."""
    if not os.environ.get("RADIA_HDIV_NATIVE_TEST_DIR"):
        pytest.skip("Optional GPU lane requires RADIA_HDIV_NATIVE_TEST_DIR")
    import json
    from unittest.mock import Mock

    import ngsolve as ng
    import radia
    from netgen.occ import Box, Pnt, Sphere
    from radia._gpu import hdiv_gpu
    from radia.mesh_curve import LoadNetgenVolumeMesh

    from . import test_hdiv_gpu_images_tet_device as tet

    monkeypatch.setattr(hdiv_gpu, "_checked_mesh_snapshot", tet._unchecked_snapshot)
    ball = nonlinear in ("ball", "ball2", "curved2")
    curve = 2 if nonlinear == "curved2" else 1
    if ball:
        path = tet._occ(tmp_path / "ball.vol", Sphere(Pnt(0, 0, 0), .02), .014 if curve == 2 else .01, curve=curve)
        order = 1 if nonlinear == "ball" else 2
    else:
        shape = Box(Pnt(.004, -.01, -.01), Pnt(.024, .01, .01))
        path = tet._occ(tmp_path / "box.vol", shape, .012)
        order = 2 if nonlinear else 1
    images = {} if nonlinear else dict(image="-x")
    applied = np.array([0., 0., 2e6 if nonlinear else 1e5])
    probes = np.array([[.031, .003, .007], [.002, .04, .003], [.005, .005, .028], [-.033, .01, .016]])
    if curve == 2:
        images["curve_order"] = curve
    material = dict(bh_table=tet._BH, nl_tol=1e-6) if nonlinear else dict(mu_r=500.)
    radia._test_reset_registry()
    with ng.TaskManager():
        cpu = radia.Solve(LoadNetgenVolumeMesh(path), H_ext=ng.CF(tuple(applied)), order=order,
                          gram_eps=1e-10, tol=1e-11, **material, **images)
        h_cpu = np.asarray(radia.Field(cpu, "h", probes, algorithm="direct"))
    options = dict(backend="gpu", Precision="fp32", order=order, **images, **tet._RECEIPT,
                   gram_aca=None if ball else dict(hdiv_gpu.GRAM_ACA_PRESET, leaf_size=4096))
    context = (hdiv_gpu.PreparedHDivNonlinear.FromBHTable(path, tet._BH, **options) if nonlinear
               else hdiv_gpu.PreparedHDivLinear(path, gram_compression="aca", **options))
    with context as device:
        stats = device.GetStatistics()
        assembly = stats["assembly"]
        n = assembly["charges"]
        assert stats["arithmetic"]["matrix"] == "fp32" and assembly["compression"] == "aca"
        matrix = assembly["hmatrix"]
        assert matrix["tiled"] == 1
        if images.get("image"):
            assert device._operator._single_leaf_symmetric()
        if ball:
            # The tetrahedral builder uses this flag for both tiles and patch factors.
            args = dict(device._gram_arguments)
            assert args["fp32_pairs"] and matrix["dense_leaves"] > 1
            patches = args.pop("patch_dofs")
            if order == 2:
                # The central vertex needs several rows of whole tetrahedra.
                assert 384 < patches.shape[1] <= 512
            # Isolate patch storage by rebuilding the same operator without patches.
            bare = type(device._operator).from_flat_charges(**args, dofs=device.dofs, backend="gpu")
            try:
                extra = stats["operator"]["owned_device_bytes"] - bare.stats()["owned_device_bytes"]
            finally:
                bare.close()
            used = np.count_nonzero(patches >= 0, axis=1)
            groups = np.array([8, 16, 24, 32, 48, 64, 96, 128, 192, 256, 384, 512])
            widths = groups[np.searchsorted(groups, used)]
            slots, entries = int(widths.sum()), int(widths @ widths)
            indices = slots + device.dofs + 2 + int(used.sum())
            # FP64 Gram, bounded factor workspace and partial sums, then integer tables.
            overhead = 8 * (entries + min(entries, 1 << 22) + slots) + 4 * indices
            assert extra - overhead == 4 * entries > 0
        else:
            assert matrix["dense_leaves"] == 1
            assert matrix["coefficient_bytes"] == 4 * n * ((n + 31) // 32 * 32)
        assert any(r["payload"] == "patch_tables" and r["bytes"] > 0 for r in assembly["transfer_ledger"])
        # Observe actual calls while forwarding every operation to the resident device.
        native = Mock(wraps=device._operator)
        with monkeypatch.context() as spy:
            spy.setattr(device, "_operator", native)
            if nonlinear:
                solved = device.Solve(applied, tolerance=1e-6, linear_tolerance=1e-10, preconditioner="patch")
                calls = native._solve_stage_step.call_args_list
                assert sum(step["linear_iterations"] for step in solved["history"]) > 0
            else:
                solved = device.Solve(applied, tet.INV_CHI, tolerance=1e-10, max_iterations=4000, preconditioner="patch")
                calls = native.solve_linear.call_args_list
                assert solved["iterations"] > 0
        assert calls and all(call.args[5] == "patch" for call in calls)
        request.node.user_properties.append(("patch_solve_count", len(calls)))
        mean = device._mean @ np.asarray(cpu["_m_coefficients"])
        if nonlinear:
            assert np.linalg.norm(mean) >= .95 * device._material_cap
        field = device.Field(solved["x"], probes, algorithm="direct")["field"]

    # In air the common mu0 cancels from the relative norm of total B.
    comparisons = []
    for quantity, actual, reference, limit in (
        ("nonlinear_M" if nonlinear else "linear_M", solved["mean_magnetization"], mean, 1e-3 if nonlinear else 1e-4),
        ("B", np.asarray(field) + applied, h_cpu + applied, 1e-5),
    ):
        relative = float(np.linalg.norm(actual - reference) / np.linalg.norm(reference))
        assert relative <= limit, (quantity, relative, limit)
        comparisons.append(dict(quantity=quantity, relative=relative, limit=limit))
    request.node.user_properties.append(("agreement_comparisons", json.dumps(comparisons)))
