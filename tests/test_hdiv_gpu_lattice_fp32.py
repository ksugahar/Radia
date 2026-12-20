"""Agreement checks for the opt-in CUDA lattice FFT precision."""

import json
import os

import numpy as np
import pytest


@pytest.mark.gpu_device
@pytest.mark.parametrize("masked", [False, True], ids=["full", "masked"])
def test_fp32_lattice_matches_cpu_action(masked, request):
    if not os.environ.get("RADIA_HDIV_NATIVE_TEST_DIR"):
        pytest.skip("Select the installed CUDA HDiv lane")
    import ngsolve as ng
    import radia.vim
    from radia_gpu.hdiv_gpu import LatticeChargeGram
    from validation_test.feec.validate_lattice_charge_gram import _mesh

    fes = ng.HDiv(_mesh(2, masked=masked), order=1)
    with ng.TaskManager():
        mapping, device_action, _ = LatticeChargeGram(fes, ByteLimit=1 << 30, Precision="fp32")
        cpu_mapping, cpu_gram, _ = radia.vim.ChargeGram(
            fes, _build_hmatrix=False, _materialize_mass=False
        )
        assert (mapping - cpu_mapping).nnz == 0
        vector = np.ascontiguousarray(cpu_mapping @ np.random.default_rng(0).normal(size=fes.ndof))
        result = device_action.matvec_sym(vector)
        reference = np.zeros_like(vector)
        for i in range(len(vector)):
            for j in range(i, len(vector)):
                entry = cpu_gram.entry(i, j)
                reference[i] += entry * vector[j]
                if j != i:
                    reference[j] += entry * vector[i]
    relative = np.linalg.norm(result - reference) / np.linalg.norm(reference)
    assert relative <= 1e-4, relative
    request.node.user_properties.append(("agreement_comparisons", json.dumps([
        {"quantity": "lattice_fp32_charge_action", "relative": relative, "limit": 1e-4}
    ])))


@pytest.mark.gpu_device
def test_fp32_resident_lattice_newton_satisfies_cpu_aca_equation(tmp_path, request):
    """Check the device solution in the CPU-assembled nonlinear equation."""
    if not os.environ.get("RADIA_HDIV_NATIVE_TEST_DIR"):
        pytest.skip("Select the installed CUDA HDiv lane")
    import ngsolve as ng
    from radia.vim._nonlinear import _EnergyMaterialQuadrature
    from radia.vim._solve import hdiv_demag_solve
    from radia_gpu.hdiv_gpu import PreparedHDivNonlinear
    from tools.prepare_hdiv_mesh_receipt import prepare
    from validation_test.feec.validate_lattice_charge_gram import _mesh

    mesh = _mesh(2, masked=True)
    path = tmp_path / "masked.vol"
    mesh.ngmesh.Save(str(path))
    contract = tmp_path / "labels.json"
    labels = {"materials": ["iron"], "boundaries": ["skin"]}
    contract.write_text(json.dumps({
        "schema": "radia.vol-label-contract.v1",
        "application": "lattice_resident_agreement",
        "metadata": {"length_unit": "m", "unit_source": "Synthetic SI fixture"},
        "strict_labels": True,
        "required": labels,
        "allowed": labels,
    }), encoding="utf-8")
    receipt_path = tmp_path / "checked-mesh.json"
    receipt = prepare(path, contract, receipt_path)
    h = np.linspace(0, 12000, 61)
    table = np.column_stack((h, 4 * np.pi * 1e-7 * (h + 1.5e6 * np.tanh(h / 2500))))
    applied = ng.CoefficientFunction((0.0, 0.0, 2500.0))
    # Keep the tolerances and fixture from the existing resident lattice witness.
    limit = 2e-8
    with ng.TaskManager():
        cpu = hdiv_demag_solve(mesh, H_ext=applied, bh_table=table, order=1, tol=1e-9, nl_tol=limit)
        with PreparedHDivNonlinear.FromBHTable(
            path, table, backend="gpu", order=1, lattice_byte_limit=1 << 30, Precision="fp32",
            label_contract=contract, mesh_check_receipt=receipt_path,
            mesh_check_receipt_sha256=receipt["receipt_sha256"],
            mesh_check_provenance=receipt["provenance"],
        ) as prepared:
            excitation = prepared.PrepareExcitation(applied)
            rhs = np.frombuffer(excitation.coefficients, dtype=np.float64)
            result = prepared.Solve(excitation, tolerance=limit, linear_tolerance=1e-8)
            assert prepared.GetStatistics()["gram_compression"] == "lattice-fft"
        fes = cpu["gfM"].space
        material = _EnergyMaterialQuadrature(fes, table)
        material.update(result["x"])
        internal = ng.LinearForm(fes)
        internal += material.field * fes.TestFunction() * material.measure
        internal.Assemble()
        residual = (internal.vec.FV().NumPy()
                    + cpu["_charge_gram"].apply_configured_demag(result["x"]) - rhs)
    cpu_relative = float(np.linalg.norm(residual) / np.linalg.norm(rhs))
    state_relative = float(np.linalg.norm(result["x"] - cpu["_m_coefficients"])
                           / np.linalg.norm(cpu["_m_coefficients"]))
    assert state_relative <= 1e-3
    assert result["x"].dtype == np.float64
    assert result["relative_residual"] <= limit
    assert cpu_relative <= limit, (cpu_relative, limit, state_relative)
    request.node.user_properties.extend([
        ("state_relative_l2", state_relative),
        ("agreement_comparisons", json.dumps([
            {"quantity": "lattice_fp32_newton_cpu_aca_residual", "relative": cpu_relative, "limit": limit},
            {"quantity": "lattice_fp32_newton_m", "relative": state_relative, "limit": 1e-3}
        ])),
    ])
