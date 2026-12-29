"""Device linear material solve against the CPU-assembled equation.

Covers conforming RT0 (order 0), BDM1 and BDM2, with ACA and the explicit
exact dense device Gram. Guards: ``_ResidentHDiv.solve_linear`` with a ``_ResidentMass`` solves
(B^T G B + inv_chi M) x = f with the device-built charge Gram, charge map and
reference mass, for every mass preconditioner: the solution matches a dense
solve of the same equation assembled from the CPU charge map, the CPU exact
dense normalized Gram and the NGSolve mass. Dropping or rescaling the
inv_chi M term, or a wrong device mass, moves the solution far beyond the
detector. Chebyshev settings without a Chebyshev mode are rejected.
Assumes: the CPU pieces are the reference on identical staged inputs; this is
parity of one discretization, not independent accuracy. LINEAR_REL is a
PROPOSED detector, not an adopted criterion. Optional GPU lane: skips visibly
unless RADIA_HDIV_NATIVE_TEST_DIR is set; a configured lane loads the binding
through the provenance-checked loader and fails if it cannot.
"""

import json
import os

import numpy as np
import pytest

LINEAR_REL = 1e-8
INV_CHI = 0.1
PRECONDITIONERS = ("mass-diagonal", "mass-cholesky", "mass-polynomial", "mass-polynomial-graph",
                   "mass-chebyshev", "mass-chebyshev-graph")


@pytest.fixture(scope="module")
def cuda():
    if not os.environ.get("RADIA_HDIV_NATIVE_TEST_DIR"):
        pytest.skip("Optional GPU lane requires RADIA_HDIV_NATIVE_TEST_DIR")
    from radia._gpu.gpu import _native
    return _native("_hdiv_cuda")


def _case(tmp_path, order, cuda, compression="aca", geometry=None, precision="fp64"):
    import ngsolve as ng
    from scipy.sparse import coo_matrix
    from netgen.csg import unit_cube
    import radia._radia_pybind as rp
    from radia._gpu import hdiv_gpu
    from radia.vim._vim import _prepare_gpu_charge_inputs
    path = tmp_path / f"cube-{order}.vol"
    if geometry is None:
        unit_cube.GenerateMesh(maxh=.5).Save(str(path))
    else:
        geometry.GenerateMesh(maxh=.04).Save(str(path))
    with ng.TaskManager():
        mesh = ng.Mesh(str(path))
        fes = ng.HDiv(mesh, order=order)
        setup = hdiv_gpu._prepare_device_components(
            path, order, cuda, aca=None, compression=compression, precision=precision)
        B, inputs = _prepare_gpu_charge_inputs(fes, backend="gpu")
        gram = rp._ChargeGramHMatrix(**inputs, build=False)
        gram.build_exact_dense_normalized_gram(maximum_memory_mb=256)
        u, v = fes.TnT()
        form = ng.BilinearForm(fes, symmetric=True)
        form += ng.InnerProduct(u, v)*ng.dx
        form.Assemble()
        rows, columns, values = form.mat.COO()
        mass = coo_matrix((values, (rows, columns)), shape=(fes.ndof, fes.ndof)).tocsr()
    nd = fes.ndof
    columns = [B.T @ np.asarray(gram.ApplySymmetric(np.ascontiguousarray(B[:, k].toarray().ravel())))
               for k in range(nd)]
    system = np.column_stack(columns) + INV_CHI*mass.toarray()
    rhs = setup["rhs_operator"] @ np.array([0., 0., 1e5])
    return setup, np.linalg.solve(system, rhs), rhs


@pytest.mark.parametrize("order,compression", [(0, "aca"), (0, "dense"), (1, "aca"), (2, "aca"), (2, "dense")])
def test_device_linear_solve_matches_cpu_assembled_equation(tmp_path, request, cuda, order, compression):
    setup, expected, rhs = _case(tmp_path, order, cuda, compression)
    nd = setup["dofs"]
    mass = cuda._ResidentMass.from_flat_tables(**setup["evaluation_tables"], dofs=nd, backend="gpu")
    operator = cuda._ResidentHDiv.from_flat_charges(**setup["charge_gram"], dofs=nd, backend="gpu")
    try:
        worst = {}
        for preconditioner in PRECONDITIONERS:
            result = operator.solve_linear(mass, np.ascontiguousarray(rhs), INV_CHI, 1e-11, 2000, preconditioner)
            relative = np.linalg.norm(result["x"] - expected)/np.linalg.norm(expected)
            worst[preconditioner] = float(relative)
            assert result["relative_residual"] <= 1e-11 and result["preconditioner"] == preconditioner
            assert (result["preconditioner_graph_launches"] > 0) == preconditioner.endswith("-graph")
            assert relative <= LINEAR_REL, (
                f"order={order} {compression} preconditioner={preconditioner} relative={relative:.3e} limit={LINEAR_REL:.0e} "
                f"iterations={result['iterations']}")
        assert operator.assembly()["compression"] == compression
        comparisons = [
            {"quantity": "hdiv_solution_coefficients", "relative": max(worst.values()), "limit": LINEAR_REL},
        ]
        request.node.user_properties += [
            ("dofs", nd), ("max_relative", max(worst.values())),
            ("agreement_comparisons", json.dumps(comparisons)),
        ]
        with pytest.raises(ValueError, match="Chebyshev"):
            operator.solve_linear(mass, np.ascontiguousarray(rhs), INV_CHI, 1e-11, 2000, "mass-diagonal", degree=8)
        with pytest.raises(ValueError, match="preconditioner"):
            operator.solve_linear(mass, np.ascontiguousarray(rhs), INV_CHI, 1e-11, 2000, "reference-diagonal")
        mass.close()
        with pytest.raises((ValueError, RuntimeError), match="closed"):
            operator.solve_linear(mass, np.ascontiguousarray(rhs), INV_CHI, 1e-11, 2000, "mass-diagonal")
    finally:
        mass.close()
        operator.close()


def test_device_solve_reuses_its_operator_across_rhs_scalings(tmp_path, request, cuda):
    """Guards: one prepared operator stays linear in the right-hand side, including its sign and zero."""
    setup, expected, rhs = _case(tmp_path, 1, cuda)
    nd = setup["dofs"]
    mass = cuda._ResidentMass.from_flat_tables(**setup["evaluation_tables"], dofs=nd, backend="gpu")
    operator = cuda._ResidentHDiv.from_flat_charges(**setup["charge_gram"], dofs=nd, backend="gpu")
    try:
        worst = 0.
        for scale in (1., .5, -1., 0.):
            result = operator.solve_linear(mass, np.ascontiguousarray(scale*rhs), INV_CHI, 1e-11, 2000, "mass-polynomial")
            relative = np.linalg.norm(result["x"] - scale*expected)/np.linalg.norm(expected)
            worst = max(worst, float(relative))
            assert relative <= LINEAR_REL, f"scale={scale} relative={relative:.3e} limit={LINEAR_REL:.0e}"
        request.node.user_properties += [("max_relative", worst)]
    finally:
        mass.close()
        operator.close()


def test_device_entries_refuse_a_missing_or_unknown_family(tmp_path, cuda):
    """Guards: the geometry family is never defaulted by the native entries.

    Assumes: the staged arguments of an affine mesh are otherwise valid.
    """
    setup, _, _ = _case(tmp_path, 1, cuda)
    arguments = dict(setup["charge_gram"], dofs=setup["dofs"], backend="gpu")
    assert arguments.pop("family") == "affine-tet"
    with pytest.raises(TypeError):
        cuda._ResidentHDiv.from_flat_charges(**arguments)
    with pytest.raises(ValueError, match="family must be explicit"):
        cuda._ResidentHDiv.from_flat_charges(**arguments, family="unknown")
    entries = {key: arguments[key] for key in (
        "cell_vertices", "face_vertices", "charge_host", "charge_kind", "charge_exponents", "tet_rule",
        "tri_rule", "tet_low_rule", "tri_low_rule", "far_factor")}
    rows = np.zeros(1, dtype=np.uint64)
    with pytest.raises(TypeError):
        cuda._diagnostic_flat_charge_entries(**entries, rows=rows, cols=rows, backend="gpu")
    with pytest.raises(ValueError, match="family must be explicit"):
        cuda._diagnostic_flat_charge_entries(**entries, rows=rows, cols=rows, backend="gpu", family="unknown")

@pytest.mark.gpu_device
def test_cuda_lattice_matches_native_cpu_entries(request):
    """Compare the CUDA FFT action with native CPU HEX entries on the same mesh."""
    import json
    import os

    if not os.environ.get("RADIA_HDIV_NATIVE_TEST_DIR"):
        pytest.skip("Select the installed CUDA HDiv lane")
    import ngsolve as ng
    import numpy as np
    import radia.vim
    from radia._gpu.hdiv_gpu import LatticeChargeGram
    from validation_test.feec.validate_lattice_charge_gram import _mesh

    limit = 1e-12  # Existing lattice M6 operator parity criterion.
    fes = ng.HDiv(_mesh(2, masked=False), order=1)
    with ng.TaskManager():
        device_mapping, device_action, _ = LatticeChargeGram(fes, ByteLimit=1024**3, Precision="fp64")
        cpu_mapping, cpu_gram, _ = radia.vim.ChargeGram(
            fes, _build_hmatrix=False, _materialize_mass=False
        )
    assert (device_mapping - cpu_mapping).nnz == 0
    vector = np.ascontiguousarray(cpu_mapping @ np.random.default_rng(0).normal(size=fes.ndof))
    result = device_action.matvec_sym(vector)
    row = np.empty(len(vector), dtype=np.float64)
    reference = np.empty_like(row)
    for index in range(len(row)):
        for column in range(len(row)):
            row[column] = cpu_gram.entry(min(index, column), max(index, column))
        reference[index] = row @ vector
    relative = float(np.linalg.norm(result - reference) / np.linalg.norm(reference))
    assert relative <= limit, (relative, limit)
    request.node.user_properties.append(("agreement_comparisons", json.dumps([
        {"quantity": "lattice_gram_action", "relative": relative, "limit": limit}
    ])))

@pytest.mark.gpu_device
def test_resident_lattice_newton_satisfies_cpu_aca_equation(tmp_path, request, cuda):
    """Check the device solution in the CPU-assembled nonlinear equation."""
    import ngsolve as ng
    from radia.vim._nonlinear import _EnergyMaterialQuadrature
    from radia.vim._solve import hdiv_demag_solve
    from radia._gpu.hdiv_gpu import PreparedHDivNonlinear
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
            path, table, backend="gpu", order=1, lattice_byte_limit=1 << 30, Precision="fp64",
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
    assert result["relative_residual"] <= limit
    assert cpu_relative <= limit, (cpu_relative, limit, state_relative)
    request.node.user_properties.extend([
        ("state_relative_l2", state_relative),
        ("agreement_comparisons", json.dumps([
            {"quantity": "lattice_newton_cpu_aca_residual", "relative": cpu_relative, "limit": limit}
        ])),
    ])


@pytest.mark.gpu_device
@pytest.mark.parametrize("masked", [False, True], ids=["full", "masked"])
def test_fp32_lattice_matches_cpu_action(masked, request):
    if not os.environ.get("RADIA_HDIV_NATIVE_TEST_DIR"):
        pytest.skip("Select the installed CUDA HDiv lane")
    import ngsolve as ng
    import radia.vim
    from radia._gpu.hdiv_gpu import LatticeChargeGram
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
    from radia._gpu.hdiv_gpu import PreparedHDivNonlinear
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


@pytest.mark.parametrize("compression", ["dense", "aca"])
def test_tet_pair_products_match_cpu_linear_magnetization(tmp_path, request, cuda, compression):
    from netgen.occ import OCCGeometry, Pnt, Sphere

    sphere = OCCGeometry(Sphere(Pnt(0, 0, 0), 0.05))
    precision = "fp32" if compression == "aca" else "fp64"
    setup, reference, rhs = _case(tmp_path, 1, cuda, compression, geometry=sphere, precision=precision)
    dofs = setup["dofs"]
    mass = cuda._ResidentMass.from_flat_tables(**setup["evaluation_tables"], dofs=dofs, backend="gpu")
    try:
        fp64_arguments = {name: value for name, value in setup["charge_gram"].items() if name != "fp32_pairs"}
        fp64 = cuda._ResidentHDiv.from_flat_charges(**fp64_arguments, dofs=dofs, backend="gpu")
        try:
            default = fp64.solve_linear(mass, np.ascontiguousarray(rhs), INV_CHI, 1e-11, 2000, "mass-diagonal")["x"]
        finally:
            fp64.close()
        operator = cuda._ResidentHDiv.from_flat_charges(
            **setup["charge_gram"], dofs=dofs, backend="gpu")
        try:
            result = operator.solve_linear(mass, np.ascontiguousarray(rhs), INV_CHI, 1e-11, 2000, "mass-diagonal")
        finally:
            operator.close()
    finally:
        mass.close()

    if precision == "fp32":
        assert not np.array_equal(result["x"], default), "FP32 pair route produced the exact FP64 solution"
    else:
        assert not setup["charge_gram"].get("fp32_pairs", False)
    mean = setup["mean_operator"]
    expected = mean @ reference
    actual = mean @ result["x"]
    relative = float(np.linalg.norm(actual - expected) / np.linalg.norm(expected))
    limit = 1e-4
    assert relative <= limit, f"{precision} {compression} linear M relative error {relative:.9g}, limit {limit:.9g}"
    request.node.user_properties.append(("agreement_comparisons", json.dumps([
        {"quantity": "linear_M", "relative": relative, "limit": limit},
    ])))
