"""Headless HDiv-MMM workflow over the shared CUDA material/Newton core.

NGSolve owns FE assembly; Radia owns charge-Gram preparation. The caller owns
the TaskManager region. Construction prepares operators, never a CPU solution.
The charge Gram, the charge map B/B^T, the material evaluation map and the
Newton reference mass are generated on the device from affine or P2-curved TET
or Q2-lattice HEX geometry and NGSolve reference tables; no host-built sparse
operator is uploaded.
"""
from __future__ import annotations

__all__ = ["PreparedHDivLinear", "PreparedHDivNonlinear", "PrepareHDivDeviceSetup", "LatticeChargeGram"]

import base64
from importlib import metadata
from pathlib import PureWindowsPath
import re
import hashlib
import json
from pathlib import Path
import threading
import tempfile
import math
import numbers
from contextlib import contextmanager
from typing import NamedTuple


class _PreparedExcitation(NamedTuple):
    owner: object
    coefficients: bytes


def _solve_energy_newton(owner, rhs, initial, tolerance, linear_tolerance, max_iterations,
                         max_linear_iterations, preconditioner, degree, lower_fraction):
    import numpy as np
    from radia._radia_pybind import _HDivInverseMaterialLaw
    from radia.vim._planar_energy import _PlanarEnergy, _ProximalSites

    volume = owner._material
    vertices = None if owner._vertex_factory is None else owner._vertex_factory()
    rules = [volume] if vertices is None else [volume, vertices]
    resident = owner._operator
    cap = owner._material_cap
    law = _HDivInverseMaterialLaw(owner._native_law)
    empty = np.empty(0, dtype=np.float64)

    class DeviceCone(_PlanarEnergy):
        """The shared proximal solver; the device evaluates the law and assembles."""

        def __init__(self):
            self.rule_weights = [rule._point_weights() for rule in rules]
            self.caps = [np.full(weights.size, cap) for weights in self.rule_weights]
            self.multiplier = self.previous_rhs = self.accepted = None
            self.penalty = 0.
            self.mass = self
            self.mat = True
            self.bytes_in = self.scalar_bytes = 0
            self.bytes_out = sum(weights.nbytes for weights in self.rule_weights)

        def _change(self, state):
            values = [rule.evaluation_apply(np.ascontiguousarray(state), False).reshape(3, -1).T for rule in rules]
            self.bytes_in += len(rules) * state.nbytes
            self.bytes_out += sum(value.nbytes for value in values)
            return values

        def _radial(self, amplitude, points):
            result = law.evaluate(np.ascontiguousarray(amplitude))[:, 1:].T.copy()
            result[0] *= amplitude
            return result

        def _stage(self, state, multiplier, penalty, margin):
            multiplier = multiplier or [None] * len(rules)
            return [_ProximalSites(sites, caps, weights, held, penalty, margin, self._radial if rule is volume else None)
                    for rule, sites, caps, weights, held
                    in zip(rules, self._change(state), self.caps, self.rule_weights, multiplier)]

        def evaluate(self, state, stage=None, change=None, fraction=0.):
            if stage is None:
                result = volume.evaluate(np.ascontiguousarray(state), empty)
                self.bytes_in += state.nbytes
                self.bytes_out += result["gradient"].nbytes
                self.scalar_bytes += np.dtype(np.float64).itemsize
                return result["energy"], result["gradient"]
            energy, force = 0., 0.
            for index, (rule, sites) in enumerate(zip(rules, stage)):
                offset = sites.offset if change is None else sites.offset + fraction * change[index]
                shifted, _, over = sites.shift(offset)
                value, gradient, secant = rule._stage_response(
                    np.ascontiguousarray(shifted.T).ravel(), np.ascontiguousarray(over),
                    float(sites.limit[0]), sites.penalty, rule is not volume)
                sites.field = secant[:, None] * shifted
                energy += value
                force = force + gradient
                self.bytes_in += shifted.nbytes + over.nbytes
                self.bytes_out += gradient.nbytes + secant.nbytes
                self.scalar_bytes += np.dtype(np.float64).itemsize
            return energy, force

        def Assemble(self):
            for rule in rules:
                rule._assemble_tangent()

    class DeviceBody:
        ndof = owner.dofs

        def __init__(self, energy):
            self.energy = energy
            self.last_solve_timings = {}
            self.history = []
            self.graph_launches = 0

        def apply_demag(self, state):
            result = resident.apply(np.ascontiguousarray(state))
            self.energy.bytes_in += state.nbytes
            self.energy.bytes_out += result.nbytes
            return result

        def _solve_mass_preconditioned_tangent(self, mass, right):
            if mass is not None:
                self.last_solve_timings["tangent_factorizations"] += 1
            result, residual, iterations, launches = resident._solve_stage_step(
                volume, vertices, np.ascontiguousarray(right),
                min(linear_tolerance, 1e-6), max_linear_iterations, preconditioner, degree, lower_fraction)
            self.graph_launches += launches
            self.linear_result = residual, iterations
            self.energy.bytes_in += right.nbytes
            self.energy.bytes_out += result.nbytes
            return result, self.apply_demag(result)

        def accepted(self, residual, total_energy, step, backtracks, certified):
            linear_residual, iterations = self.linear_result
            self.history.append(dict(relative_residual=residual, energy=total_energy, alpha=step,
                                     linear_relative_residual=linear_residual, linear_iterations=iterations,
                                     backtracks=backtracks,
                                     original_residual_certified=certified))

    try:
        energy = DeviceCone()
        body = DeviceBody(energy)
        state, iterations, _ = energy.solve(
            body, rhs, tolerance, max_iterations, initial, on_step=body.accepted)
        total = energy.evaluate(state)[0] + .5 * float(state @ body.apply_demag(state)) - float(state @ rhs)
        return dict(x=state, relative_residual=body.last_solve_timings["stationarity"],
                    energy=total, newton_iterations=iterations, history=body.history,
                    preconditioner_graph_launches=body.graph_launches,
                    solver_transfers=dict(input_h2d_bytes=energy.bytes_in,
                                          requested_output_d2h_bytes=state.nbytes,
                                          intermediate_d2h_bytes=energy.bytes_out,
                                          scalar_result_d2h_bytes=energy.scalar_bytes))
    finally:
        if vertices is not None:
            vertices.close()

class PreparedHDivNonlinear:
    """Persistent GPU solve for a checked body mesh and explicit inverse-BH law.

    ``law`` is the shared inverse-BH polynomial payload, not a new table fit.
    Only the explicit GPU route is implemented here. CPU workflows remain in
    radia.vim; unsupported geometry or a missing native binding raises.

    ``gram_aca`` holds the device ACA parameters of the charge Gram
    (eps, eta, leaf_size, max_rank, rank_cap). ``leaf_size`` counts charges, as
    the CPU cluster tree does, and a host is never split. Leaf size and admissibility
    are problem dependent and are never chosen automatically; ``None``
    selects the documented CPU charge-Gram preset ``GRAM_ACA_PRESET``.
    ``stats()`` reports the parameters actually used.

    Supported domain (every bound fails loudly before device allocation):

    - affine tetrahedra (``curve_order=1``) or NGSolve ``Curve(2)``
      isoparametric P2 tetrahedra (``curve_order=2``), or pure hexahedra
      (linear or ``Curve(2)``, family ``hex``, detected from the mesh, with the
      CPU graded near family on thin and non-conforming BDM1 pairs), HDiv
      order 1 or 2, one soft-iron law with at most 65536 table rows;
    - material rule: NGSolve ``IntegrationRule(TET or HEX, 2*max(6, 2*order+2))``
      (343 points per TET element), shared with the CPU route and never reduced;
    - material: no fixed element, DOF or point cap. Numbering is int32, and
      the mass triples ``elements*local**2`` are at most 2**31-1 (CUB item
      count). The
      device bytes in ``stats()["material_budget"]`` (resident element
      tables, DOF incidence and its sort, mass triples, mass CSR and frozen
      tangent values, material point state) plus CUB scratch must fit the live
      free memory above the reserve max(2 GiB, total/5); the error names the
      limiting term. E and E^T act matrix-free; each linearization builds the
      Newton tangent on the device on the mass pattern; the 343-point material
      state remains;
    - charge Gram and charge map: no fixed charge, cell or DOF cap. Charge,
      cell, face and DOF numbering is int32, and the charge-map nonzeros are
      at most 2**31-1 (CUB item count). The device bytes in
      ``stats()["charge_budget"]`` (prepared charges, B and B^T, the map
      build scratch, resident O(n) vectors, and the dense n**2 Gram or the
      ACA batch scratch) must fit the live free memory above the same
      reserve; the error names the limiting term. ACA factor storage is
      known only after compression and is checked live where it is
      allocated. ACA leaf_size <= 4096 and max_rank <= 1024;
    - Python material tables are read through borrowed contiguous arrays and uploaded in
      bounded chunks. The charge-map binding retains its snapshot checks.

    ``Precision="fp32"`` is the default. On a pure HEX mesh (order 1 or 2) the
    pair products and the matrix coefficients are FP32. On pure tetrahedral
    meshes ACA stores FP32 tiles and uses FP64 for sensitive integrals.
    Dense tetrahedral and mixed meshes keep FP64 coefficients. Sums and inner products are always FP64. A mesh that FP32 does not
    take raises and is never computed in FP64 instead: select
    ``Precision="fp64"``.
    """

    @classmethod
    def FromBHTable(cls, mesh_path, bh_table, *, backend, label_contract, mesh_check_receipt,
                      mesh_check_receipt_sha256, mesh_check_provenance, order=1, gram_aca=None, curve_order=1,
                      image=None, image_cyclic=None, image_cyclic_alternating=False, cyclic_periodic_boundaries=(),
                      q2_deformation=None, lattice_byte_limit=None, Precision="fp32"):
        """Use the existing Radia CPU polynomial construction, without a CPU solve.

        Rows are [H in A/m, B in tesla]; one uniform soft-iron law is supported.
        """
        if backend != "gpu":
            raise ValueError("This workflow requires explicit backend='gpu'")
        if isinstance(order, bool) or order not in (1, 2):
            raise ValueError("HDiv order must be 1 or 2")
        curve_order = _checked_curve_order(curve_order, order)
        aca = _nonlinear_gram_parameters(gram_aca, lattice_byte_limit)
        if lattice_byte_limit is not None:
            _validate_lattice_precision(Precision, lattice_byte_limit)
        else:
            _validate_pair_precision(Precision)
        with _checked_mesh_snapshot(mesh_path, label_contract, mesh_check_receipt,
                                    mesh_check_receipt_sha256, mesh_check_provenance) as (snapshot, mesh_hash, contract_hash):
            import numpy as np
            from radia.vim._nonlinear import _validate_bh_table, _bh_inverse_payload
            table = np.asarray(bh_table, dtype=np.float64)
            _validate_bh_table(table, context="shared HDiv GPU")
            if table.shape[0] > 65536:
                raise ValueError("BH table exceeds the shared material budget")
            law, capacity = _bh_inverse_payload(table[:, 0], table[:, 1], with_capacity=True)
            prepared = cls.__new__(cls)
            prepared._material_cap = float(capacity)
            prepared.mesh_sha256 = mesh_hash
            prepared.label_contract_sha256 = contract_hash
            prepared._initialize(snapshot, law, order, aca, curve_order,
                                 _DeviceImages(image, image_cyclic, image_cyclic_alternating, cyclic_periodic_boundaries),
                                 q2_deformation, lattice_byte_limit, Precision)
            return prepared

    def __init__(self, mesh_path, law, *, backend, label_contract, mesh_check_receipt,
                 mesh_check_receipt_sha256, mesh_check_provenance, order=1, gram_aca=None, curve_order=1,
                 image=None, image_cyclic=None, image_cyclic_alternating=False, cyclic_periodic_boundaries=(),
                 q2_deformation=None, lattice_byte_limit=None, Precision="fp32"):
        if backend != "gpu":
            raise ValueError("This workflow requires explicit backend='gpu'; CPU uses radia.vim")
        if isinstance(order, bool) or order not in (1, 2):
            raise ValueError("HDiv order must be 1 or 2")
        curve_order = _checked_curve_order(curve_order, order)
        aca = _nonlinear_gram_parameters(gram_aca, lattice_byte_limit)
        if lattice_byte_limit is not None:
            _validate_lattice_precision(Precision, lattice_byte_limit)
        else:
            _validate_pair_precision(Precision)
        with _checked_mesh_snapshot(mesh_path, label_contract, mesh_check_receipt,
                                    mesh_check_receipt_sha256, mesh_check_provenance) as (snapshot, mesh_hash, contract_hash):
            self.mesh_sha256 = mesh_hash
            self.label_contract_sha256 = contract_hash
            self._initialize(snapshot, law, order, aca, curve_order,
                             _DeviceImages(image, image_cyclic, image_cyclic_alternating, cyclic_periodic_boundaries),
                             q2_deformation, lattice_byte_limit, Precision)

    def _initialize(self, path, law, order, aca, curve_order, images=None, q2_deformation=None,
                    lattice_byte_limit=None, precision="fp64"):
        import numpy as np
        from .gpu import _native
        if images is not None and images.image is not None:
            from . import _require_release_route
            _require_release_route("hdiv-nonlinear-mirror")
        if lattice_byte_limit is not None and (
                order != 1 or curve_order != 1 or q2_deformation is not None
                or (images is not None and (images.terms is not None or images.periodic))):
            raise ValueError("Resident lattice FFT requires direct, straight order-one HEX geometry")
        _hdiv_cuda = _native("_hdiv_cuda")
        self._excitation_owner = object()
        self._lock = threading.RLock()
        self._operator = self._material = None
        self._closed = False
        self.order = order
        self._images = images
        self.family = None
        self.gram_aca = None if aca is None else dict(aca)
        self.gram_compression = "lattice-fft" if lattice_byte_limit is not None else _GRAM_COMPRESSION
        try:
            setup = _prepare_device_components(
                path, order, _hdiv_cuda, aca=aca,
                compression="dense" if lattice_byte_limit is not None else _GRAM_COMPRESSION,
                curve_order=curve_order, images=images, q2_deformation=q2_deformation,
                precision=precision if lattice_byte_limit is None else "fp64",
            )
            self._gram_arguments = setup["charge_gram"]
            self.arithmetic = _gram_arithmetic(self._gram_arguments, lattice_byte_limit is not None and precision == "fp32")
            self.family = setup["family"]
            self.dofs = setup["dofs"]
            self.fespace, self._fe_owner = setup["fespace"], setup["fe_owner"]
            self._rhs = setup["rhs_operator"]
            self._mean = setup["mean_operator"]
            self.material_budget = setup["material_budget"]
            native_law = dict(law)
            for name in ("knots", "coefficients", "integral_base"):
                native_law[name] = np.ascontiguousarray(native_law[name], dtype=np.float64).ravel()
            self._native_law = native_law
            # The material is built first: its live device budget check runs before the Gram.
            self._material = _hdiv_cuda._ResidentBHMaterial.from_flat_tables(
                **setup["evaluation_tables"], dofs=self.dofs, law=native_law, backend="gpu")
            self.material_assembly = _checked_material_assembly(self._material.assembly(),
                                                                setup["evaluation_tables"])
            _require_budget_cover(self.material_assembly, self._material.stats())
            if not hasattr(self, "_material_cap"):
                self._material_cap = float(native_law["cap"])
            self._vertex_factory = None
            if self.family == "affine-tet" and order == 1:
                vertex_tables = _device_evaluation_tables(path, self.fespace, _hdiv_cuda, curve_order,
                                                        self.family, vertex_rule=True)
                dofs = self.dofs
                self._vertex_factory = lambda: _hdiv_cuda._ResidentBHMaterial.from_flat_tables(
                    **vertex_tables, dofs=dofs, law=native_law, backend="gpu")
            if lattice_byte_limit is None:
                self._operator = _hdiv_cuda._ResidentHDiv.from_flat_charges(
                    **self._gram_arguments, dofs=self.dofs, backend="gpu")
                self.assembly = _checked_device_assembly(self._operator.assembly(), self._gram_arguments)
            else:
                lattice = _resident_lattice_charge_gram(self._gram_arguments, lattice_byte_limit, precision)
                self._operator = _hdiv_cuda._ResidentHDiv.from_flat_charges(
                    **self._gram_arguments, dofs=self.dofs, backend="gpu", lattice=lattice)
                self.assembly = _checked_lattice_assembly(
                    self._operator.assembly(), self._gram_arguments, lattice.setup_transfers(),
                )
        except BaseException:
            self.Close()
            raise

    def PrepareExcitation(self, applied_field):
        """Assemble a fixed field once and capture its weak RHS in this FE space.

        Pass the result to this object's solve with excitation_scale for changes
        in amplitude. Assemble again if the field's shape or coil geometry
        changes. The caller owns the NGSolve TaskManager region.
        """
        with self._lock:
            if self._closed:
                raise RuntimeError("Prepared HDiv workflow has been closed")
            source = _applied_source(self.fespace, self._rhs, applied_field)
            return _PreparedExcitation(self._excitation_owner, source.tobytes())

    def Solve(self, applied_field, *, excitation_scale=1.0, initial=None, tolerance=1e-11,
              linear_tolerance=1e-4, max_iterations=300, max_linear_iterations=30000,
              preconditioner="reference-diagonal", degree=32, lower_fraction=.01):
        """Solve an applied H (A/m) and return coefficients, history and mean magnetization.

        Accept a uniform field, a CoefficientFunction or the result of
        PrepareExcitation. A non-unit excitation_scale requires a prepared
        excitation and scales the RHS only, with the same nonlinear B-H law.

        The shared cone Newton driver certifies stationarity and the magnetization cap.
        """
        if (isinstance(excitation_scale, bool) or not isinstance(excitation_scale, numbers.Real)
                or not math.isfinite(excitation_scale)):
            raise ValueError("excitation_scale must be a finite real scalar")
        if excitation_scale != 1.0 and not isinstance(applied_field, _PreparedExcitation):
            raise ValueError("excitation_scale requires PrepareExcitation")
        if preconditioner not in ("reference-diagonal", "reference-chebyshev", "reference-chebyshev-graph", "patch"):
            raise ValueError("Unsupported explicit shared Newton preconditioner")
        for value, limit in ((tolerance, 1e-6), (linear_tolerance, 1e-4)):
            if isinstance(value, bool) or not isinstance(value, numbers.Real) or not math.isfinite(value) or not 0 < value <= limit:
                raise ValueError("Nonlinear and inner tolerances must be finite and at most 1e-6 and 1e-4, respectively")
        for value in (degree, max_iterations, max_linear_iterations):
            if isinstance(value, bool) or not isinstance(value, numbers.Integral) or value < 1:
                raise ValueError("Iteration limits and degree must be positive integers")
        if degree > 64 or isinstance(lower_fraction, bool) or not isinstance(lower_fraction, numbers.Real) or not math.isfinite(lower_fraction) or not 0 < lower_fraction < 1:
            raise ValueError("Invalid shared Newton polynomial settings")
        import numpy as np
        with self._lock:
            if self._closed:
                raise RuntimeError("Prepared HDiv workflow has been closed")
            if isinstance(applied_field, _PreparedExcitation):
                if applied_field.owner is not self._excitation_owner:
                    raise ValueError("Prepared excitation belongs to a different HDiv workflow")
                source = np.frombuffer(applied_field.coefficients, dtype=np.float64)
                if excitation_scale != 1.0:
                    with np.errstate(over="ignore", invalid="ignore"):
                        source = float(excitation_scale) * source
                if source.shape != (self.dofs,) or not np.isfinite(source).all():
                    raise ValueError("Prepared excitation must have a finite RHS in the prepared FE numbering")
            else:
                source = _applied_source(self.fespace, self._rhs, applied_field)
            x = np.zeros(self.dofs) if initial is None else np.asarray(initial)
            if x.dtype != np.float64 or x.shape != (self.dofs,) or not np.isfinite(x).all():
                raise ValueError("initial must be finite FP64 in the prepared FE numbering")
            result = _solve_energy_newton(self, source, np.ascontiguousarray(x), tolerance,
                                          linear_tolerance, max_iterations, max_linear_iterations,
                                          preconditioner, degree, lower_fraction)
            return dict(result, mean_magnetization=self._mean @ result["x"], backend="gpu",
                        mesh_sha256=self.mesh_sha256, order=self.order, dofs=self.dofs, field_units="A/m",
                        arithmetic=dict(self.arithmetic))

    def Field(self, x, points, *, algorithm="multipole", Backend="gpu", Precision="fp64"):
        """H in A/m of a solved state at (points, 3) probes, images folded.

        ``algorithm="direct"`` sums every host without expansions: closed forms on affine HEX and TET meshes, integration to
        1e-7 on warped HEX and mixed meshes, where a probe on the surface of the iron raises. The charges
        are the resident charge map's product and only the state, geometry and probes cross.
        """
        with self._lock:
            state, probes = _field_arguments(self, x, points)
            result = _evaluate_device_field(self._operator, state, probes, algorithm, Backend, Precision)
            return _checked_device_field(result, self._gram_arguments, state, probes)

    def FieldGradient(self, x, points, *, Backend="gpu"):
        """dH_i/dx_j in A/m^2 of a solved state at (points, 3) probes, images folded, in FP64.

        HEX and mixed meshes, inside and outside the iron. It raises where the gradient does not exist: on the surface of
        the iron, and on a face where the charge density jumps. TET meshes have no device route: use the CPU evaluator.
        """
        if Backend != "gpu":
            raise ValueError("Prepared HDiv FieldGradient requires Backend='gpu'")
        with self._lock:
            state, probes = _field_arguments(self, x, points)
            return _checked_device_field(self._operator.field_gradient(state, probes), self._gram_arguments, state, probes)

    def FieldSource(self, x):
        """A solved state as a ``radia.Solve`` result for the CPU field functions, such as ``radia.FieldDerivatives``,
        ``radia.FieldCoefficient`` and beam tracking. Images are included; no charge matrix is built.
        Order 1 or 2. It stays usable after ``Close``."""
        with self._lock:
            state, _ = _field_arguments(self, x, [[0.0, 0.0, 0.0]])
            return _cpu_field_source(self.fespace, self._images, state)

    def SolveAdjoint(self, state, rhs, *, tolerance=1e-10, max_iterations=30000):
        """Solve the resident symmetric material tangent at a supplied state."""
        from . import _require_release_route
        _require_release_route('hdiv-adjoint')
        import numpy as np
        from radia._residual_gate import RELATIVE_LIMIT

        if not 0 < tolerance <= RELATIVE_LIMIT or isinstance(max_iterations, bool) or (
                not isinstance(max_iterations, numbers.Integral) or max_iterations < 1):
            raise ValueError("Invalid adjoint tolerance or iteration limit")
        with self._lock:
            if self._closed:
                raise RuntimeError("Prepared HDiv workflow has been closed")
            vectors = [np.asarray(x) for x in (state, rhs)]
            if any(x.dtype != np.float64 or x.shape != (self.dofs,)
                   or not np.isfinite(x).all() for x in vectors):
                raise ValueError("Adjoint inputs must be finite FP64 in the prepared FE numbering")
            result = self._operator.solve_adjoint(
                self._material, *(np.ascontiguousarray(x) for x in vectors),
                tolerance, max_iterations, "reference-diagonal",
            )
            residual = result["relative_residual"]
            if not math.isfinite(residual) or residual > RELATIVE_LIMIT:
                raise RuntimeError(f"Resident adjoint true relative residual {residual:g} exceeds {RELATIVE_LIMIT:g}")
            return result

    def GetStatistics(self):
        with self._lock:
            return dict(closed=self._closed, backend="gpu", dofs=getattr(self, "dofs", None),
                family=getattr(self, "family", None), arithmetic=dict(getattr(self, "arithmetic", {})), gram_route=_gram_route(getattr(self, "family", None)),
                gram_compression=getattr(self, "gram_compression", _GRAM_COMPRESSION),
                gram_aca=None if getattr(self, "gram_aca", None) is None else dict(self.gram_aca),
                assembly=getattr(self, "assembly", None),
                material_assembly=getattr(self, "material_assembly", None),
                material_budget=getattr(self, "material_budget", None),
                charge_budget=self.assembly["charge_budget"] if getattr(self, "assembly", None) else None,
                operator=self._operator.stats() if self._operator is not None else None,
                material=self._material.stats() if self._material is not None else None)

    def Close(self):
        with self._lock:
            try:
                if self._material is not None:
                    self._material.close()
            finally:
                if self._operator is not None:
                    self._operator.close()
                self._vertex_factory = None
                self._closed = True

    def __enter__(self):
        return self

    def __exit__(self, *_):
        self.Close()


class PreparedHDivLinear:
    """Persistent GPU linear isotropic material solve on a checked body mesh.

    Solves (B^T G B + inv_chi M) x = f(H0) with the device-built charge Gram,
    charge map and reference mass M (the material quadrature mass of
    ``PreparedHDivNonlinear``); only vectors cross. The supported domain and
    the ``gram_aca`` contract are those of ``PreparedHDivNonlinear`` without
    the inverse-BH law, plus conforming RT0 (``order=0``) and an explicit
    exact ``gram_compression="dense"``. RT0 is affine TET only. ``inv_chi`` is
    per solve, so one prepared operator serves several susceptibilities.
    ``Precision`` is that of ``PreparedHDivNonlinear``: ``"fp32"`` by default.
    FP32 takes ``gram_compression="aca"``, and ``"dense"`` on a mesh with
    tetrahedra; the other cases need ``Precision="fp64"``.
    """

    def __init__(self, mesh_path, *, backend, label_contract, mesh_check_receipt,
                 mesh_check_receipt_sha256, mesh_check_provenance, order=1, gram_aca=None,
                 gram_compression="aca", curve_order=1, image=None, image_cyclic=None,
                 image_cyclic_alternating=False, cyclic_periodic_boundaries=(), q2_deformation=None, Precision="fp32"):
        if backend != "gpu":
            raise ValueError("This workflow requires explicit backend='gpu'; CPU uses radia.vim")
        if isinstance(order, bool) or order not in (0, 1, 2):
            raise ValueError("HDiv linear order must be 0 (RT0), 1 or 2")
        curve_order = _checked_curve_order(curve_order, order)
        aca = _checked_gram_compression(gram_compression, gram_aca)
        _validate_pair_precision(Precision)
        import numpy as np
        from .gpu import _native
        _hdiv_cuda = _native("_hdiv_cuda")
        self._lock = threading.RLock()
        self._operator = self._mass = None
        self._closed = False
        self.order = order
        self._images = _DeviceImages(image, image_cyclic, image_cyclic_alternating, cyclic_periodic_boundaries)
        self.family = None
        self.gram_compression = gram_compression
        self.gram_aca = None if aca is None else dict(aca)
        with _checked_mesh_snapshot(mesh_path, label_contract, mesh_check_receipt,
                                    mesh_check_receipt_sha256, mesh_check_provenance) as (path, mesh_hash, contract_hash):
            self.mesh_sha256 = mesh_hash
            self.label_contract_sha256 = contract_hash
            try:
                setup = _prepare_device_components(path, order, _hdiv_cuda, aca=aca, compression=gram_compression,
                                                   curve_order=curve_order, q2_deformation=q2_deformation,
                                                   precision=Precision, images=self._images)
                self._gram_arguments = setup["charge_gram"]
                self.arithmetic = _gram_arithmetic(self._gram_arguments)
                self.family = setup["family"]
                self.dofs = setup["dofs"]
                self.fespace, self._fe_owner = setup["fespace"], setup["fe_owner"]
                self._rhs = setup["rhs_operator"]
                self._mean = setup["mean_operator"]
                # The mass is built first: its live device budget check runs before the Gram.
                self._mass = _hdiv_cuda._ResidentMass.from_flat_tables(
                    **setup["evaluation_tables"], dofs=self.dofs, backend="gpu")
                self.mass_assembly = _checked_material_assembly(self._mass.assembly(), setup["evaluation_tables"],
                                                                mass=True)
                self._operator = _hdiv_cuda._ResidentHDiv.from_flat_charges(
                    **setup["charge_gram"], dofs=self.dofs, backend="gpu")
                self.assembly = _checked_device_assembly(self._operator.assembly(), setup["charge_gram"])
            except BaseException:
                self.Close()
                raise

    def Solve(self, applied_field, inv_chi, *, tolerance=1e-10, max_iterations=1000,
              preconditioner="mass-diagonal", degree=None, lower_fraction=None):
        """Solve an applied H (A/m), uniform or a CoefficientFunction; return owned coefficients and the mean magnetization.

        The native PCG recertifies the true residual of the original linear
        equation; Chebyshev settings are accepted only with a Chebyshev mode.
        """
        if preconditioner not in _LINEAR_PRECONDITIONERS:
            raise ValueError("Unsupported explicit linear material preconditioner")
        for value in (inv_chi, tolerance):
            if isinstance(value, bool) or not isinstance(value, numbers.Real) or not math.isfinite(value) or value <= 0:
                raise ValueError("inv_chi and tolerance must be finite and positive")
        if tolerance > 1e-6:
            raise ValueError("True residual tolerance must be at most 1e-6")
        if isinstance(max_iterations, bool) or not isinstance(max_iterations, numbers.Integral) or max_iterations < 1:
            raise ValueError("max_iterations must be a positive integer")
        import numpy as np
        with self._lock:
            if self._closed:
                raise RuntimeError("Prepared HDiv workflow has been closed")
            result = self._operator.solve_linear(self._mass, _applied_source(self.fespace, self._rhs, applied_field), float(inv_chi),
                                                 float(tolerance), int(max_iterations), preconditioner,
                                                 degree, lower_fraction)
            return dict(result, mean_magnetization=self._mean @ result["x"], backend="gpu",
                        mesh_sha256=self.mesh_sha256, order=self.order, dofs=self.dofs, field_units="A/m",
                        arithmetic=dict(self.arithmetic))

    def Field(self, x, points, *, algorithm="multipole", Backend="gpu", Precision="fp64"):
        """H in A/m of a solved state at (points, 3) probes, images folded.

        ``algorithm="direct"`` sums every host without expansions: closed forms on affine HEX and TET meshes, integration to
        1e-7 on warped HEX and mixed meshes, where a probe on the surface of the iron raises. The charges
        are the resident charge map's product and only the state, geometry and probes cross.
        """
        with self._lock:
            state, probes = _field_arguments(self, x, points)
            result = _evaluate_device_field(self._operator, state, probes, algorithm, Backend, Precision)
            return _checked_device_field(result, self._gram_arguments, state, probes)

    def FieldGradient(self, x, points, *, Backend="gpu"):
        """dH_i/dx_j in A/m^2 of a solved state at (points, 3) probes, images folded, in FP64.

        HEX and mixed meshes, inside and outside the iron. It raises where the gradient does not exist: on the surface of
        the iron, and on a face where the charge density jumps. TET meshes have no device route: use the CPU evaluator.
        """
        if Backend != "gpu":
            raise ValueError("Prepared HDiv FieldGradient requires Backend='gpu'")
        with self._lock:
            state, probes = _field_arguments(self, x, points)
            return _checked_device_field(self._operator.field_gradient(state, probes), self._gram_arguments, state, probes)

    def FieldSource(self, x):
        """A solved state as a ``radia.Solve`` result for the CPU field functions, such as ``radia.FieldDerivatives``,
        ``radia.FieldCoefficient`` and beam tracking. Images are included; no charge matrix is built.
        Order 1 or 2. It stays usable after ``Close``."""
        with self._lock:
            state, _ = _field_arguments(self, x, [[0.0, 0.0, 0.0]])
            return _cpu_field_source(self.fespace, self._images, state)

    def GetStatistics(self):
        with self._lock:
            return dict(closed=self._closed, backend="gpu", dofs=getattr(self, "dofs", None),
                family=self.family, arithmetic=dict(getattr(self, "arithmetic", {})), gram_route=_gram_route(self.family), gram_compression=self.gram_compression,
                gram_aca=None if self.gram_aca is None else dict(self.gram_aca),
                assembly=getattr(self, "assembly", None), mass_assembly=getattr(self, "mass_assembly", None),
                charge_budget=self.assembly["charge_budget"] if getattr(self, "assembly", None) else None,
                operator=self._operator.stats() if self._operator is not None else None,
                mass=self._mass.stats() if self._mass is not None else None)

    def Close(self):
        with self._lock:
            try:
                if self._mass is not None:
                    self._mass.close()
            finally:
                if self._operator is not None:
                    self._operator.close()
                self._closed = True

    def __enter__(self):
        return self

    def __exit__(self, *_):
        self.Close()


_LINEAR_PRECONDITIONERS = ("mass-diagonal", "mass-cholesky", "mass-polynomial", "mass-polynomial-graph",
                           "mass-chebyshev", "mass-chebyshev-graph", "patch")
# TET geometry family per NGSolve curve order: affine TET, or isoparametric P2 TET
# (Mesh.Curve(2), the CPU curved route's geometry). A pure-HEX mesh is the
# family "hex" at either curve order: its Q2 lattice carries linear and Curve(2) maps.
_FAMILIES = {1: "affine-tet", 2: "curved-tet"}
_HEX = "hex"
_MIXED = "mixed"
_GRAM_ROUTES = {"affine-tet": "device-flat-tet", "curved-tet": "device-curved-tet", _HEX: "device-hex",
                _MIXED: "device-mixed"}


def _checked_curve_order(curve_order, order):
    """Explicit curve order; curved geometry carries HDiv orders 1 and 2 only, as the CPU curved routes."""
    if isinstance(curve_order, bool) or curve_order not in _FAMILIES:
        raise ValueError("curve_order must be 1 (linear geometry) or 2 (NGSolve Curve(2)): %r" % (curve_order,))
    if curve_order == 2 and order not in (1, 2):
        raise ValueError("Curved geometry requires HDiv order 1 or 2")
    return int(curve_order)


def _mesh_family(mesh, curve_order, order):
    """Device geometry family of a loaded TET, HEX or straight tet, pyramid and hex mesh; anything else fails loudly."""
    from radia.vim._vim import _volume_vertex_counts
    counts = _volume_vertex_counts(mesh)
    if counts == {4}:
        return _FAMILIES[curve_order]
    if counts == {8}:
        if order not in (1, 2):
            raise NotImplementedError("Device HEX route requires HDiv order 1 or 2; RT0 is affine TET only")
        return _HEX
    if counts <= {4, 5, 8}:
        if order not in (1, 2) or curve_order != 1:
            raise NotImplementedError("Device tet, pyramid and hex route requires HDiv order 1 or 2 on straight geometry")
        return _MIXED
    raise NotImplementedError("Device HDiv route requires TET, pyramid and HEX elements: element vertex counts %r"
                              % (sorted(counts),))


def _gram_route(family):
    return None if family is None else _GRAM_ROUTES[family]


def _strict_json(data):
    def pairs(items):
        result = {}
        for key, value in items:
            if key in result:
                raise ValueError("Duplicate checked-mesh JSON key: " + key)
            result[key] = value
        return result
    def constant(value):
        raise ValueError("Nonfinite checked-mesh JSON: " + value)
    return json.loads(data, object_pairs_hook=pairs, parse_constant=constant)


def _verify_mesh_receipt(mesh_bytes, contract_bytes, receipt_bytes, expected_sha256, provenance):
    """Check pinned producer evidence, not repeat geometry analysis or authenticate consent.

    The caller obtains both pins from an independently approved artifact manifest.
    Package bootstrap may have loaded CPU libraries already. This gate precedes
    workflow-owned FE/native/GPU entry, not the import of the parent package.
    """
    if (not isinstance(expected_sha256, str) or not re.fullmatch(r"[0-9a-f]{64}", expected_sha256)
            or hashlib.sha256(receipt_bytes).hexdigest() != expected_sha256):
        raise ValueError("Checked-mesh external receipt SHA256 mismatch")
    value = _strict_json(receipt_bytes)
    if value.get("schema") != "radia.checked-vol-receipt.v1":
        raise ValueError("Unsupported checked-mesh receipt schema")
    if not isinstance(provenance, dict) or set(provenance) != {"checker", "argv", "ngsolve_version"}:
        raise ValueError("Externally approved checker provenance is required")
    for key in provenance:
        if value.get(key) != provenance[key]:
            raise ValueError("Checked-mesh approved provenance mismatch: " + key)
    checker = value["checker"]
    if (not isinstance(checker, dict) or set(checker) != {"distribution", "version", "record_sha256"}
            or checker["distribution"] != "radia"
            or not isinstance(checker["version"], str) or checker["version"].lower() in ("", "unknown")
            or not re.fullmatch(r"[0-9a-f]{64}", checker["record_sha256"])):
        raise ValueError("Checked-mesh distribution identity is incomplete")
    argv = value["argv"]
    if (not isinstance(argv, list) or len(argv) != 9 or not all(isinstance(x, str) for x in argv)
            or argv[1:3] != ["-m", "radia.vol_check"]
            or argv[4:6] != ["--strict-labels", "--contract"] or argv[7:] != ["--format", "json"]
            or PureWindowsPath(argv[3]).name not in ("mesh.vol", "mesh.vol.gz")
            or PureWindowsPath(argv[6]).name != "labels.json"
            or PureWindowsPath(argv[3]).parent != PureWindowsPath(argv[6]).parent):
        raise ValueError("Checked-mesh canonical argv/default options mismatch")
    if value.get("returncode") != 0 or type(value.get("returncode")) is not int:
        raise ValueError("Checked-mesh checker execution failed")
    for key, data in (("mesh_sha256", mesh_bytes), ("contract_sha256", contract_bytes)):
        if value.get(key) != hashlib.sha256(data).hexdigest():
            raise ValueError("Checked-mesh content mismatch: " + key)
    try:
        raw_report = base64.b64decode(value["report_base64"], validate=True)
    except (KeyError, TypeError, ValueError) as error:
        raise ValueError("Checked-mesh raw report is invalid") from error
    if value.get("report_sha256") != hashlib.sha256(raw_report).hexdigest():
        raise ValueError("Checked-mesh raw report SHA256 mismatch")
    report = _strict_json(raw_report)
    if (report.get("schema") != "radia.vol-check.v1" or report.get("passed") is not True
            or report.get("warnings") != [] or report.get("vol_file") != argv[3]):
        raise ValueError("Checked-mesh authoritative report did not pass")
    cad = report.get("cad_reference", {})
    if cad.get("available") is not False or cad.get("auto_discovered") is not False or report.get("json_file") is not None:
        raise ValueError("Checked-mesh receipt must not use unbound sibling CAD")
    for name in ("labels", "quality"):
        part = report.get(name)
        if not isinstance(part, dict) or part.get("passed") is not True or part.get("warnings") != []:
            raise ValueError("Checked-mesh authoritative component failed: " + name)
    labels = report["labels"]
    if labels.get("schema") != "radia.vol-label-contract.v1" or labels.get("strict_labels") is not True:
        raise ValueError("Checked-mesh strict label contract was not executed")
    contract = _strict_json(contract_bytes)
    if contract.get("schema") != "radia.vol-label-contract.v1":
        raise ValueError("Unsupported mesh label contract schema")
    # This compares the declared label sets; only the producer analyzes geometry.
    for category in ("required", "allowed"):
        for kind, names in contract.get(category, {}).items():
            expected = names.split(",") if isinstance(names, str) else names
            if not isinstance(expected, list) or {str(x).strip() for x in expected} != set(labels.get(category, {}).get(kind, [])):
                raise ValueError("Checked-mesh semantic contract mismatch: " + category + "/" + kind)
    ownership = report.get("boundary_domain_ownership")
    if not isinstance(ownership, dict) or ownership.get("issues") != []:
        raise ValueError("Checked-mesh boundary/domain ownership did not pass")
    runtime_ngsolve = metadata.version("ngsolve-radia")  # Metadata only, no FE/native import.
    if (value["ngsolve_version"] != runtime_ngsolve
            or report.get("versions", {}).get("ngsolve") != runtime_ngsolve
            or report.get("versions", {}).get("radia") != checker["version"]):
        raise ValueError("Checked-mesh checker/runtime ABI mismatch")
    return value


@contextmanager
def _checked_mesh_snapshot(mesh_path, label_contract, mesh_check_receipt,
                           mesh_check_receipt_sha256, mesh_check_provenance):
    path = Path(mesh_path).resolve(strict=True)
    contract = Path(label_contract).resolve(strict=True)
    mesh_bytes, contract_bytes = path.read_bytes(), contract.read_bytes()
    suffix = ".vol.gz" if path.name.lower().endswith(".vol.gz") else ".vol"
    if not path.name.lower().endswith((".vol", ".vol.gz")):
        raise ValueError("HDiv mesh input must be .vol or .vol.gz")
    receipt_bytes = Path(mesh_check_receipt).read_bytes()
    _verify_mesh_receipt(mesh_bytes, contract_bytes, receipt_bytes,
                         mesh_check_receipt_sha256, mesh_check_provenance)
    with tempfile.TemporaryDirectory(prefix="radia-hdiv-mesh-") as directory:
        snapshot = Path(directory) / ("mesh" + suffix)
        snapshot.write_bytes(mesh_bytes)  # Never re-read mutable caller files after verification.
        yield snapshot, hashlib.sha256(mesh_bytes).hexdigest(), hashlib.sha256(contract_bytes).hexdigest()


# Device-generated Gram and charge-map ledger: primitives and NGSolve tables
# in, three validity flags out.
_DEVICE_GRAM_UPLOADS = ("cell_vertices_m", "face_vertices_m", "charge_host", "charge_kind",
                        "charge_exponents", "tet_rule", "tri_rule", "tet_low_rule",
                        "tri_low_rule", "invalid_flag", "charge_map_cell_vertices_m",
                        "charge_map_face_vertices_m", "charge_cell_tables", "charge_face_tables",
                        "charge_cell_class", "charge_cell_dofs", "charge_face_class",
                        "charge_face_dofs", "charge_map_invalid_flag")
_CHARGE_TABLE_KEYS = ("cell_class", "cell_dofs", "cell_tables", "cell_exponents",
                      "face_class", "face_dofs", "face_tables", "face_exponents")
# Curved P2 additions: corner numbers for touching, and the mass rules of the
# per-host device Gram solve of the charge map.
_CURVED_CHARGE_KEYS = ("cell_numbers", "face_numbers", "cell_mass_rule", "face_mass_rule")
# Mixed mesh: charge map tables per class and DOFs per host, in host order.
_MIXED_CHARGE_KEYS = ("host_class", "class_info", "host_dofs", "class_tables")
_CURVED_GRAM_UPLOADS = ("curve_gauss_points", "curve_gauss_weights", "cell_vertex_numbers", "face_vertex_numbers",
                        "charge_cell_mass_rule", "charge_face_mass_rule", "charge_cell_exponents",
                        "charge_face_exponents")
_RULE_ROW_BYTES = 32  # FlatRulePoint: xi[3], weight as float64.
# Device ACA of the charge Gram. The preset carries the CPU charge-Gram H-matrix
# parameters (radia.vim build_charge_gram eps, leaf size, eta); it is a starting
# point, not a tuned choice. eps is the ACA stopping parameter, not an operator
# error bound. A leaf reaching max_rank unconverged is stored as an exact dense
# leaf of the same operator and counted (rank_cap="dense") or raises ("fail").
_GRAM_COMPRESSION = "aca"
GRAM_ACA_PRESET = dict(eps=1e-7, eta=2.0, leaf_size=64, max_rank=200, rank_cap="dense")
# Metadata rows that exist only when the partition has admissible blocks.
_ACA_OPTIONAL_ROWS = (("aca_leaf_spans", "H2D"), ("aca_leaf_status", "D2H"), ("aca_active_count", "D2H"),
                      ("aca_factor_pack_spans", "H2D"))
_ACA_COUNTERS = ("elements", "clusters", "dense_leaves", "lowrank_leaves", "admissible_blocks",
                 "rank_cap_promotions", "storage_promotions", "zero_rank_leaves", "rank_sum", "max_rank", "aca_steps",
                 "aca_batches", "factor_coefficients", "dense_coefficients", "far_pairs", "mid_pairs", "graded_pairs",
                 "far_microseconds", "mid_microseconds", "graded_microseconds", "aca_microseconds", "dense_microseconds")
# The explicit kernel expansion route of mixed meshes: far blocks from the Laplace kernel at Chebyshev nodes of their
# clusters, recompressed by ACA. Its parameters have no preset; the order and tolerance are the caller's measured choice.
_GRAM_EXPANSION = "hca"
# Pure HEX in BDM2, or in BDM1 with FP32: the pair kernel shared with the CPU, far leaves by ACA on 1/r between quadrature points.
_TWO_STAGE_OPTIONAL_ROWS = tuple((name, "H2D") for name in (
    "far_points", "far_weights", "far_images", "far_rules", "host_dimensions", "leaf_exponents",
    "far_leaves", "far_leaf_hosts", "far_leaf_charges", "aca_factor_moves", "dense_spans", "closed_form_maps")) + (("aca_rank_status", "D2H"),)


def _two_stage_gram(arguments):
    return (arguments["family"] == _HEX and arguments["compression"] in ("dense", "aca")
            and (arguments.get("fp32_pairs", False) or int(arguments["charge_exponents"].max()) == 2))


def _tet_aca(arguments):
    return arguments["family"] in ("affine-tet", "curved-tet") and arguments["compression"] == "aca"


def _gram_arithmetic(arguments, lattice_fp32=False):
    """Precision of the near pair products and of the stored matrix. Sums and inner products are always FP64."""
    products = lattice_fp32 or bool(arguments.get("fp32_pairs", False))
    matrix = lattice_fp32 or products and (_two_stage_gram(arguments) or _tet_aca(arguments))
    return dict(pair_products="fp32" if products else "fp64", matrix="fp32" if matrix else "fp64")


_HCA_COUNTERS = _ACA_COUNTERS + ("expansion_order", "kernel_rank_sum", "moment_coefficients", "moment_microseconds")
_HCA_OPTIONAL_ROWS = (("hca_boxes", "H2D"), ("hca_moment_items", "H2D"), ("hca_moment_flag", "D2H"), ("hca_product_spans", "H2D"))


def _checked_gram_compression(compression, aca):
    """Return the checked ACA parameters, or ``None`` for the explicit exact dense Gram."""
    if compression == "dense":
        if aca is not None:
            raise ValueError("gram_aca is rejected for gram_compression='dense'")
        return None
    if compression == _GRAM_EXPANSION:
        if not isinstance(aca, dict) or "expansion_order" not in aca:
            raise ValueError("gram_compression='hca' requires gram_aca with its expansion_order: %r" % (aca,))
        order = aca["expansion_order"]
        if isinstance(order, bool) or not isinstance(order, numbers.Integral) or not 3 <= order <= 8:
            raise ValueError("gram_aca expansion_order must be an integer in [3,8]: %r" % (order,))
        checked = _checked_gram_aca({key: value for key, value in aca.items() if key != "expansion_order"})
        return dict(checked, expansion_order=int(order))
    if compression != _GRAM_COMPRESSION:
        raise ValueError("gram_compression must be explicit 'aca', 'hca' or 'dense': %r" % (compression,))
    return _checked_gram_aca(aca)


def _checked_gram_aca(aca):
    """Return an owned copy of explicit device ACA parameters; ``None`` is the preset.

    Ranges match the native partition and compression checks, so a bad value
    fails before any mesh staging or device work.
    """
    if aca is None:
        return dict(GRAM_ACA_PRESET)
    if not isinstance(aca, dict) or set(aca) != set(GRAM_ACA_PRESET):
        raise ValueError("gram_aca requires exactly eps, eta, leaf_size, max_rank, rank_cap: %r" % (aca,))

    def real(name, valid):
        value = aca[name]
        if isinstance(value, bool) or not isinstance(value, numbers.Real) or not math.isfinite(value) or not valid(value):
            raise ValueError("gram_aca %s out of range: %r" % (name, value))
        return float(value)

    def integer(name, upper):
        value = aca[name]
        if isinstance(value, bool) or not isinstance(value, numbers.Integral) or not 1 <= value <= upper:
            raise ValueError("gram_aca %s must be an integer in [1,%d]: %r" % (name, upper, value))
        return int(value)
    if aca["rank_cap"] not in ("dense", "fail"):
        raise ValueError("gram_aca rank_cap must be 'dense' or 'fail': %r" % (aca["rank_cap"],))
    return dict(eps=real("eps", lambda v: 0 < v < 1), eta=real("eta", lambda v: v > 0),
                leaf_size=integer("leaf_size", 4096), max_rank=integer("max_rank", 1024),
                rank_cap=str(aca["rank_cap"]))


def _expected_device_ledger(arguments):
    """Exact (payload, direction) -> bytes of the Gram-construction ledger.

    Covers the Gram and the device charge map only; mass, evaluation and
    preconditioner uploads of the full workflow are outside this ledger.
    Empty low rules (far split disabled) are absent rows, never zero-byte rows.
    The charge map crosses as NGSolve tables, classes and DOF numbers; its
    exponents are host-side layout checks and never uploaded. The resident
    plan size is owned by the native side and required positive. The ACA
    route adds its charge permutation, dense-leaf spans and integer leaf
    rank/status and step counts; no Gram, sigma or factor value crosses.
    The curved P2 family uploads P2 nodes in place of vertices, plus its
    Duffy rule, corner numbers, charge mass rules and exponents. The HEX
    family uploads Q2 lattices, host spans, host-grouped charges and
    exponents (its 1D rules are kernel arguments, its charge map takes no
    geometry) and reads back its pair-table sizes and block flags.
    """
    if arguments.get("family") == _MIXED:
        return _expected_mixed_ledger(arguments)
    if arguments.get("family") == _HEX:
        return _expected_hex_ledger(arguments)
    curved = arguments.get("family") == "curved-tet"
    sizes = {"cell_vertices_m": arguments["cell_vertices"].nbytes,
             "face_vertices_m": arguments["face_vertices"].nbytes,
             "charge_host": arguments["charge_host"].nbytes,
             "charge_kind": arguments["charge_kind"].nbytes,
             "charge_exponents": arguments["charge_exponents"].nbytes,
             "tet_rule": len(arguments["tet_rule"])*_RULE_ROW_BYTES,
             "tri_rule": len(arguments["tri_rule"])*_RULE_ROW_BYTES,
             "tet_low_rule": len(arguments["tet_low_rule"])*_RULE_ROW_BYTES,
             "tri_low_rule": len(arguments["tri_low_rule"])*_RULE_ROW_BYTES,
             "invalid_flag": 4,
             "charge_map_cell_vertices_m": arguments["cell_vertices"].nbytes,
             "charge_map_face_vertices_m": arguments["face_vertices"].nbytes,
             "charge_map_invalid_flag": 4}
    sizes.update(("charge_" + name, arguments[name].nbytes) for name in _CHARGE_TABLE_KEYS
                 if curved or not name.endswith("exponents"))
    uploads = _DEVICE_GRAM_UPLOADS
    if curved:
        sizes.update(cell_p2_nodes_m=sizes.pop("cell_vertices_m"), face_p2_nodes_m=sizes.pop("face_vertices_m"),
                     curve_gauss_points=arguments["curve_gl"].nbytes, curve_gauss_weights=arguments["curve_gw"].nbytes,
                     cell_vertex_numbers=arguments["cell_numbers"].nbytes,
                     face_vertex_numbers=arguments["face_numbers"].nbytes,
                     charge_cell_mass_rule=arguments["cell_mass_rule"].nbytes,
                     charge_face_mass_rule=arguments["face_mass_rule"].nbytes)
        uploads = ("cell_p2_nodes_m", "face_p2_nodes_m") + uploads[2:] + _CURVED_GRAM_UPLOADS
    expected = {(name, "H2D"): sizes[name] for name in uploads if sizes[name]}
    expected.update({("prepare_flag", "D2H"): 4, ("energy_flag", "D2H"): 4,
                     ("charge_map_flag", "D2H"): 4, ("resident_plan", "H2D"): None})
    if arguments.get("image_masks") is not None:
        expected[("image_transforms", "H2D")] = _IMAGE_ROW_BYTES*arguments["image_masks"].size
    if arguments["compression"] == "aca":
        expected.update({("aca_permutation", "H2D"): 8*arguments["charge_host"].size,
                         ("aca_host_starts", "H2D"): None, ("aca_dense_pair_spans", "H2D"): None,
                         ("aca_pair_queue_counts", "D2H"): None, ("dense_flag", "D2H"): 4,
                         ("matrix_tiles", "H2D"): None})
    if "patch_dofs" in arguments:
        expected.update({("patch_tables", "H2D"): None, ("patch_charge_indices", "D2H"): None})
    return expected


# One native HexImage row: flips, forward and inverse rotation, sign and flag, all float64.
_IMAGE_ROW_BYTES = 72


def _expected_hex_ledger(arguments):
    hosts = arguments["cell_class"].size + arguments["face_class"].size
    if _two_stage_gram(arguments):
        images = 1 + (0 if arguments.get("image_masks") is None else arguments["image_masks"].size)
        charges = arguments["charge_host"].size
        expected = {(name, "H2D"): size for name, size in (
            ("host_nodes", 648*hosts*images), ("image_signs", 8*images), ("quadrature", 1792), ("charge_first", 4*(hosts + 1)),
            ("charge_exponents", 12*charges), ("charge_positions", 4*charges), ("host_pairs", None), ("matrix_tiles", None),
            ("charge_map_invalid_flag", 4), ("charge_basis", 8*sum(arguments[name].shape[0]**2 for name in ("cell_exponents", "face_exponents"))), ("resident_plan", None))}
        expected.update((("charge_" + name, "H2D"), arguments[name].nbytes) for name in _CHARGE_TABLE_KEYS
                        if not name.endswith("exponents"))
        expected.update({(name, "D2H"): 4 for name in ("energy_flag", "dense_flag", "charge_map_flag")})
        if "patch_dofs" in arguments:
            expected.update({("patch_tables", "H2D"): None, ("patch_charge_indices", "D2H"): None})
        return expected
    expected = {(name, "H2D"): size for name, size in (
        ("cell_q2_nodes_m", arguments["cell_vertices"].nbytes), ("face_q2_nodes_m", arguments["face_vertices"].nbytes),
        ("hex_host_first", 4*hosts), ("hex_host_count", 4*hosts), ("charge_host", arguments["charge_host"].nbytes),
        ("charge_exponents", arguments["charge_exponents"].nbytes), ("hex_invalid_flag", 4), ("invalid_flag", 4),
        ("charge_map_invalid_flag", 4))}
    expected.update((("charge_" + name, "H2D"), arguments[name].nbytes) for name in _CHARGE_TABLE_KEYS
                    if not name.endswith("exponents"))
    expected.update({("prepare_flag", "D2H"): 4, ("hex_pair_count", "D2H"): 16, ("hex_block_values", "D2H"): 16,
                     ("hex_cost_classes", "D2H"): 48, ("hex_block_flag", "D2H"): 4, ("hex_symmetrize_flag", "D2H"): 4,
                     ("energy_flag", "D2H"): 4, ("charge_map_flag", "D2H"): 4, ("resident_plan", "H2D"): None})
    if arguments.get("image_masks") is not None:
        expected[("image_transforms", "H2D")] = _IMAGE_ROW_BYTES*arguments["image_masks"].size
    if arguments["compression"] == "aca":
        expected.update({("aca_permutation", "H2D"): 8*arguments["charge_host"].size,
                         ("aca_host_starts", "H2D"): None, ("aca_dense_pair_spans", "H2D"): None,
                         ("dense_flag", "D2H"): 4})
    return expected


def _expected_mixed_ledger(arguments):
    """The HEX route's lattices, spans and flags, plus host types and the per-class charge map tables."""
    tables = arguments["mixed_charges"]
    hosts = arguments["host_types"].size
    expected = {(name, "H2D"): size for name, size in (
        ("cell_q2_nodes_m", arguments["cell_vertices"].nbytes), ("face_q2_nodes_m", arguments["face_vertices"].nbytes),
        ("hex_host_first", 4*hosts), ("hex_host_count", 4*hosts), ("charge_host", arguments["charge_host"].nbytes),
        ("charge_exponents", arguments["charge_exponents"].nbytes), ("host_types", arguments["host_types"].nbytes),
        ("hex_invalid_flag", 4), ("invalid_flag", 4), ("charge_map_invalid_flag", 4),
        ("charge_class_tables", tables["class_tables"].nbytes), ("charge_class_info", tables["class_info"].nbytes),
        ("charge_host_class", tables["host_class"].nbytes), ("charge_host_dofs", tables["host_dofs"].nbytes),
        ("charge_row_host", 4*arguments["charge_host"].size), ("charge_host_first", 4*hosts),
        ("charge_host_dof_start", 4*hosts), ("charge_host_entry", 8*hosts))}
    expected.update({("prepare_flag", "D2H"): 4, ("hex_pair_count", "D2H"): 16, ("hex_block_values", "D2H"): 16,
                     ("hex_cost_classes", "D2H"): 48, ("hex_block_flag", "D2H"): 4, ("hex_symmetrize_flag", "D2H"): 4,
                     ("energy_flag", "D2H"): 4, ("charge_map_flag", "D2H"): 4, ("resident_plan", "H2D"): None})
    if arguments.get("image_masks") is not None:
        expected[("image_transforms", "H2D")] = _IMAGE_ROW_BYTES*arguments["image_masks"].size
    if arguments["compression"] == "aca":
        expected.update({("aca_permutation", "H2D"): 8*arguments["charge_host"].size,
                         ("aca_host_starts", "H2D"): None, ("aca_dense_pair_spans", "H2D"): None,
                         ("dense_flag", "D2H"): 4})
    if arguments["compression"] == _GRAM_EXPANSION:
        expected.update({("aca_host_starts", "H2D"): None, ("aca_dense_pair_spans", "H2D"): None, ("dense_flag", "D2H"): 4})
    return expected


def _checked_device_assembly(assembly, arguments):
    """Reject any Gram assembly ledger other than the exact primitive-only device route.

    A host-built charge-map row is rejected like any other unexpected payload.
    """
    charges = int(arguments["charge_host"].size)
    if assembly.get("route") != _gram_route(arguments["family"]) \
            or assembly.get("charges") != charges:
        raise RuntimeError("Unexpected HDiv Gram assembly route: %r" % (assembly.get("route"),))
    if assembly.get("compression") != arguments["compression"]:
        raise RuntimeError("HDiv Gram compression %r, requested %r"
                           % (assembly.get("compression"), arguments["compression"]))
    counters = assembly.get("hmatrix")
    two_stage = _two_stage_gram(arguments)
    tiles = two_stage or _tet_aca(arguments)
    extra = (("kernel_rank_sum",) if two_stage else ()) + (("coefficient_bytes", "tiled") if tiles else ())
    want_counters = {"aca": _ACA_COUNTERS + extra,
                     _GRAM_EXPANSION: _HCA_COUNTERS}.get(arguments["compression"])
    if want_counters is not None and (set(counters) != set(want_counters) or not all(
            type(v) is int and v >= 0 for v in counters.values())):
        raise RuntimeError("HDiv ACA Gram counters rejected: %r" % (counters,))
    assembly["charge_budget"] = _checked_charge_budget(assembly.get("charge_budget"), arguments["compression"])
    expected = _expected_device_ledger(arguments)
    if tiles and arguments["compression"] == "aca" and (counters["tiled"] > 1 or not counters["coefficient_bytes"]):
        raise RuntimeError("Invalid HDiv matrix storage counters")
    if tiles and arguments["compression"] == "aca" and not counters["tiled"]:   # FP64 coefficients stayed packed
        if arguments.get("fp32_pairs"):
            raise RuntimeError("FP32 HDiv coefficients were not stored as tiles")
        del expected["matrix_tiles", "H2D"]
    if arguments.get("fp32_pairs"):
        if not two_stage:   # the two-stage route counts its pairs on the host
            expected["pair_precision_counts", "D2H"] = 16
        pairs = assembly.get("pair_precision_counts")
        if (not isinstance(pairs, dict) or set(pairs) != {"fp32_pairs", "fp64_pairs"}
                or not all(type(value) is int and value >= 0 for value in pairs.values())):
            raise RuntimeError("HDiv pair precision counts rejected: %r" % (pairs,))
    optional = (set(_TWO_STAGE_OPTIONAL_ROWS) if two_stage else set(_ACA_OPTIONAL_ROWS) if arguments["compression"] == "aca"
                else set(_ACA_OPTIONAL_ROWS + _HCA_OPTIONAL_ROWS) if arguments["compression"] == _GRAM_EXPANSION else set())
    masks = arguments.get("image_masks")
    closed_maps = _IMAGE_ROW_BYTES*(1 + (0 if masks is None else masks.size))   # the identity and the images
    seen = {}
    for row in assembly["transfer_ledger"]:
        key, size = (row["payload"], row["direction"]), row["bytes"]
        if key in optional and key not in seen and type(size) is int and size > 0:
            if key[0] == "closed_form_maps" and size != closed_maps:
                raise RuntimeError("HDiv device Gram ledger bytes for %r: actual %r, expected %r" % (key, size, closed_maps))
            seen[key] = size
            continue
        if key in seen or key not in expected or type(size) is not int or size < 0:
            raise RuntimeError("HDiv device Gram transfer ledger row rejected: %r" % (row,))
        want = expected[key]
        if (want is None and size <= 0) or (want is not None and size != want):
            raise RuntimeError("HDiv device Gram ledger bytes for %r: actual %r, expected %r"
                               % (key, size, "positive" if want is None else want))
        seen[key] = size
    if set(seen) - optional != set(expected):
        raise RuntimeError("HDiv device Gram transfer ledger missing rows: %r"
                           % (sorted(set(expected) - set(seen)),))
    return assembly


# The Gram-construction rows a TET field evaluation repeats: geometry, charge layout and rules, never a matrix.
_FIELD_GRAM_ROWS = ("cell_vertices_m", "face_vertices_m", "cell_p2_nodes_m", "face_p2_nodes_m", "charge_host", "charge_kind",
                    "charge_exponents", "tet_rule", "tri_rule", "tet_low_rule", "tri_low_rule", "invalid_flag",
                    "curve_gauss_points", "curve_gauss_weights", "cell_vertex_numbers", "face_vertex_numbers", "image_transforms")


def _expected_tet_field_ledger(result, arguments):
    curved = arguments["family"] == "curved-tet"
    if result["route"] != ("device-curved-tet-direct" if curved else "device-flat-tet-polynomial"):
        raise RuntimeError("Unexpected device field route: %r" % (result["route"],))
    expected = {key: size for key, size in _expected_device_ledger(arguments).items() if key[1] == "H2D" and key[0] in _FIELD_GRAM_ROWS}
    hosts = (arguments["cell_vertices"].size//(30 if curved else 12)) + (arguments["face_vertices"].size//(18 if curved else 9))
    expected.update({("field_host_first", "H2D"): 8*(hosts + 1), ("field_host_order", "H2D"): 4*arguments["charge_host"].size,
                     ("field_polynomial_flag", "D2H"): 4})
    if curved:
        expected.update({("field_cell_mass_rule", "H2D"): arguments["cell_mass_rule"].nbytes,
                         ("field_face_mass_rule", "H2D"): arguments["face_mass_rule"].nbytes})
    return expected


def _field_arguments(prepared, x, points):
    import numpy as np
    if prepared._closed:
        raise RuntimeError("Prepared HDiv workflow has been closed")
    state = np.ascontiguousarray(x, dtype=np.float64)
    probes = np.ascontiguousarray(points, dtype=np.float64)
    if state.shape != (prepared.dofs,) or probes.ndim != 2 or probes.shape[1] != 3:
        raise ValueError("field requires the prepared state and (points, 3) probes: %r, %r" % (state.shape, probes.shape))
    return state, probes


# Bytes of one host of the shared integration (rad_hdiv::MappedHost<3> and <4>) and of its Gauss rules.
_MAPPED_HOST_BYTES = {"device-hex-mapped": 1552, "device-mixed-mapped": 2736}
_MAPPED_RULE_BYTES = 960


def _expected_hex_field_ledger(result, arguments):
    hosts = arguments["host_types"].size if arguments["family"] == _MIXED else arguments["cell_class"].size + arguments["face_class"].size
    expected = {(name, "H2D"): size for name, size in (
        ("cell_q2_nodes_m", arguments["cell_vertices"].nbytes), ("face_q2_nodes_m", arguments["face_vertices"].nbytes),
        ("hex_host_first", 4*hosts), ("hex_host_count", 4*hosts), ("charge_host", arguments["charge_host"].nbytes),
        ("charge_exponents", arguments["charge_exponents"].nbytes), ("hex_invalid_flag", 4))}
    if arguments.get("image_masks") is not None:
        expected[("image_transforms", "H2D")] = _IMAGE_ROW_BYTES*arguments["image_masks"].size
    route, gradient = result["route"], "gradient" in result
    if arguments["family"] == _MIXED:
        expected[("host_types", "H2D")] = 4*hosts
    elif not gradient:
        expected[("field_host_affine", "D2H")] = hosts
    if route == "device-hex-polynomial" and arguments["family"] == _HEX and not gradient:
        expected[("field_polynomial_flag", "D2H")] = 4
    elif route == ("device-mixed-mapped" if arguments["family"] == _MIXED else "device-hex-mapped"):
        expected.update({("field_rules", "H2D"): _MAPPED_RULE_BYTES, ("field_host_state", "H2D"): 4*hosts,
                         ("field_host_geometry", "H2D"): _MAPPED_HOST_BYTES[route]*hosts,
                         # The count of near pairs is read back only in a pass that has hosts to integrate.
                         ("field_near_pairs", "D2H"): 0 if result["exact_pairs"] == 0 else None})
    else:
        raise RuntimeError("Unexpected device field route: %r" % (result["route"],))
    return expected


def _cpu_field_source(space, images, state):
    """The ``radia.Solve`` result fields that the CPU evaluators read, for coefficients solved on the device."""
    import ngsolve as ng
    import numpy as np
    from radia.vim._vim import build_charge_gram

    if space.globalorder not in (1, 2):
        raise NotImplementedError("FieldSource takes order 1 or 2, like the CPU field functions, not order %d" % space.globalorder)
    terms = images.terms if images is not None and images.terms is not None else {}
    masks, signs = (np.asarray(terms.get(name, ())).tolist() for name in ("image_masks", "image_signs"))
    angles = np.asarray(terms.get("image_rotations", ())).tolist()
    _, gram, _ = build_charge_gram(space, image_masks=masks, image_signs=signs, image_rot_angle=angles,
                                   excluded_boundaries=images.periodic if images is not None else (),
                                   _materialize_mass=False, _build_hmatrix=False)
    magnetization = ng.GridFunction(space)
    magnetization.vec.FV().NumPy()[:] = state
    return dict(gfM=magnetization, order=int(space.globalorder), ndof=space.ndof, _charge_gram=gram,
                _m_coefficients=np.array(state, dtype=np.float64),
                _images=tuple(zip(masks, signs, angles or [0.0]*len(masks), strict=True)), _magnetization_sources=())


def _evaluate_device_field(operator, state, probes, algorithm, backend, precision):
    if backend != "gpu":
        raise ValueError("Prepared HDiv Field requires Backend='gpu'")
    if precision == "fp64":
        return operator.field(state, probes, algorithm)
    if precision in ("mixed", "fp32"):
        return operator.field(state, probes, algorithm, precision)
    raise ValueError("Precision must be fp64, mixed or fp32")


# Bytes of one node of the shared field tree (rad_hdiv::FieldTreeNode) and the (probe, image) rows of one pass.
_FIELD_TREE_NODE_BYTES = 3696
_FIELD_TREE_ROWS = 1 << 14


def _expected_field_tree(result, arguments, probes):
    """The tree has one leaf per host. Its lists stay on the device; each pass returns their length."""
    if arguments["family"] == _MIXED:
        hosts = arguments["host_types"].size
    elif arguments["family"] == _HEX:
        hosts = arguments["cell_class"].size + arguments["face_class"].size
    else:
        hosts = arguments["cell_vertices"].size//12 + arguments["face_vertices"].size//9
    masks = arguments.get("image_masks")
    terms = 1 + (0 if masks is None else masks.size)
    mapped = result["route"] in _MAPPED_HOST_BYTES
    if mapped:   # whole probes per pass
        passes = -(-probes//max(1, min(_FIELD_TREE_ROWS//terms, (2**31 - 1)//(terms*hosts))))
    else:
        passes = -(-probes*terms//_FIELD_TREE_ROWS)
    expected = {("field_tree_nodes", "H2D"): _FIELD_TREE_NODE_BYTES*(2*hosts - 1), ("field_tree_order", "H2D"): 4*(3*hosts - 1),
                ("field_tree_pairs", "D2H"): 4*passes}
    if not mapped:
        expected[("field_multipole_flag", "D2H")] = 4
    return expected


def _checked_device_field(result, arguments, state, probes):
    """Reject a field evaluation whose ledger holds anything but geometry, the state, probes and values."""
    expected = (_expected_hex_field_ledger if arguments["family"] in (_HEX, _MIXED) else _expected_tet_field_ledger)(result, arguments)
    expected.update({("field_state", "H2D"): state.nbytes, ("field_probes", "H2D"): probes.nbytes,
                     ("prepare_flag", "D2H"): 4, ("field_flag", "D2H"): 4,
                     ("field_values", "D2H"): (3 if "gradient" in result else 1)*probes.nbytes})
    if result["route"] not in _MAPPED_HOST_BYTES:
        expected[("field_far_gauss", "H2D")] = None
    if result.get("field_rule") == "multipole":
        expected.update(_expected_field_tree(result, arguments, len(probes)))
    seen = {}
    for row in result["transfer_ledger"]:
        key, size = (row["payload"], row["direction"]), row["bytes"]
        want = expected.get(key, -1)
        if key in seen or want == -1 or type(size) is not int or (want is None and size <= 0) \
                or (want is not None and size != want):
            raise RuntimeError("Device field ledger row rejected: %r" % (row,))
        seen[key] = size
    if set(expected) - set(seen):
        raise RuntimeError("Device field ledger missing rows: %r" % (sorted(set(expected) - set(seen)),))
    return result


def _checked_charge_exponents(kind, exponents, family):
    """Bound every exponent before any degree sum (face z = 0).

    TET: total degree, cell <= 1 and face <= 2. HEX and mixed: per-axis exponents <= 2,
    and on mixed meshes the rational pyramid monomial coded (1, 1, -1).
    """
    import numpy as np
    if exponents.shape != (3*kind.size,) or not np.isin(kind, (0, 1)).all():
        raise ValueError("Charge kinds/exponents disagree: kinds %r, exponents %r"
                         % (kind.shape, exponents.shape))
    expo = exponents.reshape(-1, 3).astype(np.int64)
    axis = family in (_HEX, _MIXED)
    limit = np.full((kind.size, 1), 2) if axis else np.where(kind == 0, 1, 2)[:, None]
    bad = (expo < 0) | (expo > limit)
    if family == _MIXED:
        bad[(kind == 0) & (expo == (1, 1, -1)).all(axis=1)] = False
    bad[:, 2] |= (kind == 1) & (expo[:, 2] != 0)
    bad = bad.any(axis=1)
    if not axis:
        bad |= expo.sum(axis=1) > limit[:, 0]
    if bad.any():
        first = int(np.flatnonzero(bad)[0])
        raise ValueError("Device charge Gram supports TET cell degree <= 1, TET face degree <= 2 and HEX axis "
                         "degree <= 2: charge %d kind %d exponents %r" % (first, int(kind[first]), expo[first].tolist()))


def _rule_rows(points, weights, width):
    """(points, 4) rows of xi and weight, the native FlatRulePoint layout."""
    import numpy as np
    points = np.asarray(points, dtype=np.float64).reshape(-1, width)
    weights = np.asarray(weights, dtype=np.float64).reshape(-1)
    if len(points) != len(weights):
        raise ValueError("Reference rule points and weights disagree")
    rows = np.zeros((len(points), 4))
    rows[:, :width], rows[:, 3] = points, weights
    return rows


# Two evaluations of the same NGSolve P2 map (vectorized CPU-route trafo and the
# native staging's mapped points) agree to roundoff, never to a modelling error.
_P2_GEOMETRY_ROUNDOFF = 1e-12


class _DeviceImages:
    """The caller's image request, checked against the mesh with the CPU contract before any staging."""

    def __init__(self, image=None, image_cyclic=None, image_cyclic_alternating=False, cyclic_periodic_boundaries=()):
        self.image, self.cyclic = image, image_cyclic
        self.terms = _device_image_terms(image, image_cyclic, image_cyclic_alternating)
        if isinstance(cyclic_periodic_boundaries, str):
            raise ValueError("cyclic_periodic_boundaries must be a pair of labels: %r" % (cyclic_periodic_boundaries,))
        self.periodic = tuple(str(name) for name in (cyclic_periodic_boundaries or ()))
        if self.periodic:
            if image_cyclic is None:
                raise ValueError("cyclic_periodic_boundaries requires image_cyclic=N")
            if len(self.periodic) != 2 or self.periodic[0] == self.periodic[1]:
                raise ValueError("cyclic_periodic_boundaries must name two distinct rotation-related sector faces")
            if image_cyclic_alternating:
                raise NotImplementedError("Device connected antiperiodic HDiv sectors are not wired")

    def reduced_space(self, mesh, order):
        """The CPU route's space after its mesh checks: identified sector faces joined, or the normal trace on the
        '+' mirror planes removed."""
        from radia.vim._solve import _hdiv_space_with_image_constraints
        return _hdiv_space_with_image_constraints(mesh, order, self.planes(), self.periodic)[0]

    def planes(self):
        from radia.vim import _image
        return list(_image.parse_image_string(self.image)) if self.image is not None else []

    def check_sector(self, mesh):
        if self.cyclic is not None:
            from radia.vim._image import check_half_sector
            check_half_sector(mesh, self.planes(), int(self.cyclic))

    def checked_terms(self, mesh, order, family):
        """Native Gram terms, or ``None``, after the ``radia.Solve`` mesh checks. Sets ``removed``: whether a '+' mirror
        plane cuts the iron, so that its normal trace leaves the unknowns."""
        self.removed = False
        if self.terms is None:
            return None
        if self.periodic and family != _HEX:
            raise NotImplementedError("A connected periodic sector needs the pure HEX family, not %r" % (family,))
        from radia.vim._solve import _hdiv_space_with_image_constraints
        self.check_sector(mesh)
        if self.cyclic is not None and not self.periodic:
            labels = [name for name in mesh.GetBoundaries() if "periodic" in name.lower() or "cyclic" in name.lower()]
            if labels:
                raise NotImplementedError("Device cyclic route has an unidentified azimuthal seam: the mesh has "
                                          "boundary labels %r; pass cyclic_periodic_boundaries" % (labels,))
        _, constrained, _ = _hdiv_space_with_image_constraints(mesh, order, self.planes(), self.periodic)
        self.removed = len(constrained) > 0
        if self.removed and family != _HEX:
            raise NotImplementedError("Device solve with a '+' mirror plane through the iron needs the pure HEX family, not %r"
                                      % (family,))
        return self.terms


def _device_image_terms(image=None, image_cyclic=None, image_cyclic_alternating=False):
    """Mirror and cyclic terms of the device Gram, in the ``radia.Solve`` order and semantics.

    Returns ``None`` without images, else the int32 masks (bits 1 x, 2 y, 4 z), float64 signs
    and, for a cyclic list, the float64 rotation angles about +z. A cyclic list combines with the
    same mirrors as on the CPU route; the native binding repeats the closure checks.
    """
    import numpy as np
    from radia.vim import _image
    n_fold = _image.check_cyclic_images(image_cyclic, image_cyclic_alternating)
    if image is None and n_fold is None:
        return None
    masks, signs, angles = [], [], None
    if image is not None:
        for axes, sign in _image.image_group(_image.parse_image_string(image)):
            masks.append(int(sum(1 << axis for axis in axes)))
            signs.append(float(sign))
    if n_fold is not None:
        planes = _image.parse_image_string(image) if image is not None else []
        masks, signs, angles = _image.cyclic_image_terms(planes, n_fold, bool(image_cyclic_alternating))
    if not masks:
        return None
    terms = dict(image_masks=np.ascontiguousarray(masks, dtype=np.int32),
                 image_signs=np.ascontiguousarray(signs, dtype=np.float64))
    if angles is not None:
        terms["image_rotations"] = np.ascontiguousarray(angles, dtype=np.float64)
    return terms


def _device_gram_arguments(tables, inputs, geometry, aca, compression=_GRAM_COMPRESSION, images=None):
    """Map the staged TET charge inputs and NGSolve tables to the device binding.

    The Gram is compressed by device ACA with the caller's checked parameters
    (``_checked_gram_aca``); only the geometric partition is built on the
    host. The inner subtraction rule is unused by the exact analytic BDM1/BDM2
    potentials, as on the CPU; higher degrees fail loudly on the device.
    The table staging must reproduce the Gram geometry and charge order
    (``geometry`` is its cell and exterior-face coordinates): exactly for
    affine vertices; for curved P2 nodes to roundoff, with identical corner
    numbers. The curved family carries the CPU curved route's rules
    (``_curved_gram_rules``), far factor and Duffy rule, and the device
    consumes the staged P2 nodes that also build its charge map. The HEX
    family carries the CPU hex route's 1D rules and bands
    (``_prepare_gpu_hex_charge_inputs``) and consumes the staged Q2
    lattices, which must equal the CPU lattices to roundoff. The mixed
    family (``_prepare_gpu_mixed_charge_inputs``) consumes the staged host
    lattices the same way, with their host types and per-class charge tables.
    ``images`` (``_device_image_terms``) folds mirror and cyclic terms on every family.
    """
    import numpy as np
    family = inputs.get("family", "affine-tet")
    if len(inputs.get("image_masks", ())):
        raise NotImplementedError("Device charge Gram takes its image terms from the request, not the CPU inputs: family %r" % (family,))
    curved = family == "curved-tet"
    common = dict(charge_host=np.ascontiguousarray(inputs["charge_host"], dtype=np.int32),
                  charge_kind=np.ascontiguousarray(inputs["charge_kind"], dtype=np.int32),
                  charge_exponents=np.ascontiguousarray(inputs["charge_expo"], dtype=np.int32),
                  compression=compression, aca=_checked_gram_compression(compression, aca))
    cells_m, faces_m = geometry
    if curved or family in (_HEX, _MIXED):
        cells_py = np.ascontiguousarray(inputs["cell_nodes"], dtype=np.float64).reshape(-1)
        faces_py = np.ascontiguousarray(inputs["face_nodes"], dtype=np.float64).reshape(-1)
        if cells_py.size != (30 if curved else 81)*int(inputs["n_el"]) or cells_m.shape != cells_py.shape \
                or faces_m.shape != faces_py.shape:
            raise ValueError("Staged and CPU %s charge geometry disagree in size" % family)
        scale = max(float(np.abs(cells_py).max()), float(np.abs(faces_py).max()), np.finfo(float).tiny)
        deviation = max(float(np.abs(cells_m - cells_py).max()), float(np.abs(faces_m - faces_py).max()))
        if deviation > _P2_GEOMETRY_ROUNDOFF*scale:
            raise ValueError("Staged %s geometry and the CPU route disagree: %r m at scale %r m"
                             % (family, deviation, scale))
    if family in (_HEX, _MIXED):
        rules = inputs["rules"]
        rows = np.concatenate([np.c_[np.full(len(rules[name][0]), index, dtype=np.float64),
                                     np.asarray(rules[name][0], dtype=np.float64),
                                     np.asarray(rules[name][1], dtype=np.float64)]
                               for index, name in enumerate(("out", "inner", "pair", "pair_affine", "near", "inner_self", "near_cell", "far_1", "far_2", "far_3", "tangent"))
                               if name in rules])
        empty = np.zeros((0, 4))
        ratios = list(inputs["far_ratios"]) + [0.]*(3 - len(inputs["far_ratios"]))
        arguments = dict(common, cell_vertices=cells_m, face_vertices=faces_m, tet_rule=empty, tri_rule=empty,
                         tet_low_rule=empty, tri_low_rule=empty, far_factor=1e30, family=family,
                         hex_rules=np.ascontiguousarray(rows),
                         hex_bands=np.array([inputs["near_grade"], inputs["far_inner"], inputs["inner_switch"], *ratios], dtype=np.float64))
    elif curved:
        numbers = (np.ravel(tables["cell_numbers"]), np.ravel(tables["face_numbers"]))
        if not (np.array_equal(numbers[0], inputs["cell_vertices"]) and np.array_equal(numbers[1], inputs["face_vertices"])):
            raise ValueError("Staged and CPU curved corner numbers disagree")
        rules = inputs["rules"]
        arguments = dict(common, cell_vertices=cells_m, face_vertices=faces_m,
                         tet_rule=_rule_rows(*rules["tet"], 3), tri_rule=_rule_rows(*rules["tri"], 2),
                         tet_low_rule=_rule_rows(*rules["tet_lo"], 3), tri_low_rule=_rule_rows(*rules["tri_lo"], 2),
                         far_factor=float(inputs["ho_far_factor"]), family="curved-tet",
                         cell_numbers=np.ascontiguousarray(numbers[0], dtype=np.int32),
                         face_numbers=np.ascontiguousarray(numbers[1], dtype=np.int32),
                         curve_gl=np.ascontiguousarray(rules["gl"], dtype=np.float64),
                         curve_gw=np.ascontiguousarray(rules["gw"], dtype=np.float64),
                         cell_mass_rule=tables["cell_mass_rule"], face_mass_rule=tables["face_mass_rule"])
    else:
        cells = np.ascontiguousarray(inputs["cell_verts"], dtype=np.float64).reshape(-1)
        faces = np.ascontiguousarray(inputs["face_verts"], dtype=np.float64).reshape(-1)
        if cells.size != 12*int(inputs["n_el"]):
            raise ValueError("Charge cell geometry does not match n_el")

        def rule(kind, suffix, width):
            return _rule_rows(inputs["ref_%s_pts%s" % (kind, suffix)], inputs["ref_%s_w%s" % (kind, suffix)], width)

        far = "ho_far_factor" in inputs and bool(np.isfinite(inputs["ho_far_factor"]))
        arguments = dict(common, cell_vertices=cells, face_vertices=faces, family=family,
                         tet_rule=rule("tet", "", 3), tri_rule=rule("tri", "", 2),
                         tet_low_rule=rule("tet", "_lo", 3) if far else np.zeros((0, 4)),
                         tri_low_rule=rule("tri", "_lo", 2) if far else np.zeros((0, 4)),
                         far_factor=float(inputs["ho_far_factor"]) if far else 1e30)
        if not (np.array_equal(cells_m, cells) and np.array_equal(faces_m, faces)):
            raise ValueError("Charge tables and Gram geometry disagree")
    _checked_charge_exponents(arguments["charge_kind"], arguments["charge_exponents"], family)
    if images is not None:
        arguments.update(images)
    if family == _MIXED:
        staged = (tables["charge_host"], tables["charge_kind"], tables["charge_exponents"], tables["host_types"])
        cpu = (arguments["charge_host"], arguments["charge_kind"], arguments["charge_exponents"], inputs["host_types"])
        if not all(np.array_equal(a, b) for a, b in zip(staged, cpu)):
            raise ValueError("Charge tables and Gram charge order disagree")
        arguments.update(_EMPTY_CHARGE_TABLES(), host_types=tables["host_types"],
                         mixed_charges={name: tables[name] for name in _MIXED_CHARGE_KEYS})
        return arguments
    ne, nf = tables["cell_class"].size, tables["face_class"].size
    cm, fm = len(tables["cell_exponents"]), len(tables["face_exponents"])
    face_expo = np.c_[tables["face_exponents"], np.zeros(fm, dtype=np.int32)]
    layout = (np.r_[np.repeat(np.arange(ne), cm), np.repeat(np.arange(nf), fm)],
              np.r_[np.zeros(ne*cm, dtype=np.int32), np.ones(nf*fm, dtype=np.int32)],
              np.r_[np.tile(np.ravel(tables["cell_exponents"]), ne), np.tile(face_expo.ravel(), nf)])
    staged = (arguments["charge_host"], arguments["charge_kind"], arguments["charge_exponents"])
    if not all(np.array_equal(a, b) for a, b in zip(layout, staged)):
        raise ValueError("Charge tables and Gram charge order disagree")
    arguments.update((name, tables[name]) for name in _CHARGE_TABLE_KEYS)
    return arguments


def _EMPTY_CHARGE_TABLES():
    """Uniform-host tables, unused on a mixed mesh: its hosts take the per-class tables."""
    import numpy as np
    return dict(cell_class=np.zeros(0, dtype=np.int32), cell_dofs=np.zeros((0, 0), dtype=np.int32),
                cell_tables=np.zeros((0, 0, 0)), cell_exponents=np.zeros((0, 3), dtype=np.int32),
                face_class=np.zeros(0, dtype=np.int32), face_dofs=np.zeros((0, 0), dtype=np.int32),
                face_tables=np.zeros((0, 0, 0)), face_exponents=np.zeros((0, 2), dtype=np.int32))


def _prepare_device_components(path, order, native, *, aca, compression=_GRAM_COMPRESSION, curve_order=1, images=None,
                               q2_deformation=None, precision="fp64"):
    """FE operators plus the primitive device-Gram payload; no CPU Gram or H-matrix.

    ``curve_order=2`` requires a ``.vol`` stored at geometry order 2 (a Cubit
    export at order 2, a Netgen mesh saved after ``Curve(2)``); a loaded mesh is
    never curved here. Sources, mean field, tables and geometry then all refer
    to the stored curved map. The geometry family (``family``) follows from
    the mesh: pure TET by curve order, pure HEX as ``hex``, and a straight mesh
    with pyramids, or with both tets and hexes, as ``mixed``.

    ``native`` is the caller's verified ``_hdiv_cuda`` module: one preparation
    verifies the native and CUDA library closure once, not per staging helper.
    The material tables pass the native host-only scope check before any
    charge staging or Gram construction, so an unsupported material rule
    fails before the costly device work. The check returns the material
    device byte budget (``material_budget``); the live free-memory check
    runs when the material context is constructed.

    ``images`` carries the mirror and cyclic terms and, for a connected sector,
    the labels of its identified faces: the tables then take the periodic
    wrapper's element orientation and the ``Compress(Periodic(HDiv))`` numbering,
    and those faces leave the charge skin. ``q2_deformation`` maps a HEX mesh
    with the caller's Curve(2) + SetDeformation; its lattices replace the
    staged ones and sources and mean field refer to the deformed mesh.
    """
    _validate_pair_precision(precision)
    import ngsolve as ng
    from radia.mesh_curve import LoadNetgenVolumeMesh
    from radia.vim._vim import (_prepare_gpu_charge_inputs, _require_curve_order, _prepare_gpu_curved_charge_inputs,
                                _prepare_gpu_hex_charge_inputs, _prepare_gpu_mixed_charge_inputs)
    aca = _checked_gram_compression(compression, aca)
    if compression == _GRAM_EXPANSION and images is not None and images.terms is not None:
        raise NotImplementedError("gram_compression='hca' has no image route: the kernel expansion reads the direct term only")
    curve_order = _checked_curve_order(curve_order, order)
    mesh = LoadNetgenVolumeMesh(path)
    family = _mesh_family(mesh, curve_order, order)
    if precision == "fp32":
        has_tets = family in ("affine-tet", "curved-tet") or (
            family == "mixed" and any(element.type == ng.TET for element in mesh.Elements()))
        if not (has_tets and compression in ("dense", "aca") or family == _HEX and compression == "aca"):
            raise ValueError("Precision='fp32' takes meshes with tetrahedra (gram_compression 'aca' or 'dense') and pure HEX meshes ('aca'), "
                             "not family %r%s with %r: use Precision='fp64'" % (family, "" if has_tets or family == _HEX else " without tetrahedra", compression))
    image_terms = None if images is None else images.checked_terms(mesh, order, family)
    periodic = () if images is None else images.periodic
    if q2_deformation is not None and (family != _HEX or curve_order != 2):
        raise NotImplementedError("A Q2 deformation requires the pure HEX family and curve_order=2")
    # A deformed mesh stages on its straight lattices: only the geometry is replaced below.
    staged_curve = 1 if q2_deformation is not None else curve_order
    if staged_curve == 2:
        _require_curve_order(mesh, 2, "HDiv device prepare")
    fes = ng.HDiv(mesh, order=order)
    evaluation = _device_evaluation_tables(path, fes, native, staged_curve, family, periodic)
    removed = images is not None and images.removed
    numbering = _reduced_numbering(fes, images.reduced_space(mesh, order), mesh, removed) if periodic or removed else None
    if periodic:
        for group in evaluation["tables"]:
            group.update(element_dofs=numbering[group["element_dofs"]], periodic_trace=True)
    if removed:
        for group in evaluation["tables"]:
            group.update(zip(("element_class", "element_dofs", "reference_shapes"), _without_removed_dofs(
                group["element_class"], group["element_dofs"], group["reference_shapes"], numbering)))
    budget = _checked_material_budget(native._ResidentBHMaterial.validate_flat_tables(
        **evaluation, dofs=fes.ndof if numbering is None else int(numbering.max()) + 1))
    if family == _MIXED:
        inputs = _prepare_gpu_mixed_charge_inputs(fes, backend="gpu")
    elif family == _HEX:
        inputs = _prepare_gpu_hex_charge_inputs(fes, backend="gpu", excluded_boundaries=periodic)
        from radia.vim._vim import _warn_narrow_hex_gaps
        terms = image_terms or {}
        _warn_narrow_hex_gaps(order, inputs["cell_nodes"], terms.get("image_masks"), terms.get("image_rotations"))
    elif curve_order == 2:
        inputs = _prepare_gpu_curved_charge_inputs(fes, backend="gpu")
    else:
        _, inputs = _prepare_gpu_charge_inputs(fes, backend="gpu")
    tables, geometry = _device_charge_tables(path, fes, native, staged_curve, family, periodic)
    arguments = _device_gram_arguments(tables, inputs, geometry, aca, compression, image_terms)
    if precision == "fp32":
        arguments["fp32_pairs"] = True
    if periodic:
        arguments.update(cell_dofs=numbering[arguments["cell_dofs"]], face_dofs=numbering[arguments["face_dofs"]],
                         periodic_trace=True)
    if removed:
        for host in ("cell", "face"):
            keys = [host + suffix for suffix in ("_class", "_dofs", "_tables")]
            arguments.update(zip(keys, _without_removed_dofs(*(arguments[key] for key in keys), numbering)))
    deformation = None if q2_deformation is None else _deformed_lattices(mesh, order, periodic, q2_deformation, arguments, evaluation)
    if deformation is not None and images is not None:
        images.check_sector(mesh)
    space = images.reduced_space(mesh, order) if periodic or removed else (fes if deformation is None else ng.HDiv(mesh, order=order))
    if _two_stage_gram(arguments) or family in ("affine-tet", "curved-tet"):
        arguments["patch_dofs"] = _preconditioner_patches(
            mesh, space, periodic, quadratic_tet=order == 2 and family in ("affine-tet", "curved-tet"))
    if compression == _GRAM_COMPRESSION:
        from radia.vim._vim import build_charge_gram
        # Images change the clusters of mapped HEX hosts only; the other families keep one plan with and without them.
        plan_images = {} if image_terms is None or family != _HEX else {
            "image_masks": image_terms["image_masks"],
            "image_signs": image_terms["image_signs"],
            "image_rot_angle": image_terms.get("image_rotations", ()),
        }
        if family == "affine-tet" and not (periodic or removed):
            # The ACA partition needs only the host geometry. Reuse the staged
            # inputs so the CPU does not construct the same charge basis twice.
            from radia import _radia_pybind
            gram = _radia_pybind._ChargeGramHMatrix(**dict(inputs, build=False, eps=1e-7))
        else:
            _, gram, _ = build_charge_gram(
                fes if periodic or removed else space, curve_order=curve_order if curve_order == 2 or deformation is not None else None,
                excluded_boundaries=periodic, _materialize_mass=False, _build_hmatrix=False,
                **plan_images,
            )
        permutation, blocks = gram._aca_geometry(aca["leaf_size"], aca["eta"])
        if not _two_stage_gram(arguments):   # only ACA on the matrix entries needs the tighter tolerance
            arguments["aca"]["eps"] = gram._effective_aca_tolerance(aca["eps"])
        if len(permutation) != len(arguments["charge_host"]):
            raise ValueError("CPU and GPU ACA charge dimensions differ")
        digest = hashlib.sha256()
        for name in ("cell_vertices", "face_vertices", "charge_host", "charge_kind", "charge_exponents"):
            array = arguments[name]
            digest.update(f"{array.nbytes}:".encode("ascii"))
            digest.update(memoryview(array))
        arguments["aca_partition"] = (aca["leaf_size"], aca["eta"], permutation, blocks, digest.hexdigest())
    return dict(_fe_sources(mesh, space), family=family, evaluation_tables=evaluation, material_budget=budget,
                charge_gram=arguments, fespace=space, fe_owner=(mesh, deformation))


def _require_budget_cover(assembly, stats):
    """Exact persistent plus setup-transient allocations must not exceed the native preflight bound."""
    used = assembly["persistent_device_bytes"] + assembly["setup_transient_device_bytes"]
    bound = stats.get("device_payload_bound_bytes")
    if type(bound) is not int or used > bound:
        raise RuntimeError("HDiv material allocations %r bytes exceed the preflight budget %r bytes" % (used, bound))


_CHARGE_BUDGET_TERMS = ("charge_prepare", "charge_map", "charge_map_scratch", "resident_vectors", "gram_dense",
                        "aca_batch_scratch")


def _checked_charge_budget(budget, compression):
    """Owned copy of the native pre-allocation charge budget; exactly one Gram storage term is nonzero."""
    terms = budget.get("terms") if isinstance(budget, dict) else None
    if (budget.get("schema") if isinstance(budget, dict) else None) != "radia.hdiv-flat-charge-budget.v1" \
            or not isinstance(terms, dict) or tuple(terms) != _CHARGE_BUDGET_TERMS:
        raise RuntimeError("Unexpected HDiv charge budget: %r" % (budget,))
    values = {name: terms[name] for name in _CHARGE_BUDGET_TERMS}
    storage = "gram_dense" if compression == "dense" else "aca_batch_scratch"
    if any(isinstance(v, bool) or not isinstance(v, int) or v < 0 for v in values.values()) \
            or any(values[name] <= 0 for name in _CHARGE_BUDGET_TERMS[:4] + (storage,)) \
            or values["aca_batch_scratch" if storage == "gram_dense" else "gram_dense"] != 0 \
            or budget.get("total_bytes") != sum(values.values()) \
            or budget.get("limiting_term") != max(values, key=values.get):
        raise RuntimeError("Inconsistent HDiv charge budget: %r" % (budget,))
    return dict(terms=values, total_bytes=budget["total_bytes"], limiting_term=budget["limiting_term"],
                excludes=budget.get("excludes"))


_MATERIAL_BUDGET_TERMS = ("reference_tables", "incidence", "incidence_sort", "mass_triples", "mass_csr",
                          "material_state")


def _checked_material_budget(budget):
    """Owned copy of the native material byte budget; the limiting term is the largest."""
    terms = budget.get("terms") if isinstance(budget, dict) else None
    if (budget.get("schema") if isinstance(budget, dict) else None) != "radia.hdiv-flat-material-budget.v1" \
            or not isinstance(terms, dict) or tuple(terms) != _MATERIAL_BUDGET_TERMS:
        raise RuntimeError("Unexpected HDiv material budget: %r" % (budget,))
    values = {name: terms[name] for name in _MATERIAL_BUDGET_TERMS}
    if any(isinstance(v, bool) or not isinstance(v, int) or v <= 0 for v in values.values()) \
            or budget.get("total_bytes") != sum(values.values()) \
            or budget.get("limiting_term") != max(values, key=values.get):
        raise RuntimeError("Inconsistent HDiv material budget: %r" % (budget,))
    return dict(terms=values, total_bytes=budget["total_bytes"], limiting_term=budget["limiting_term"],
                excludes=budget.get("excludes"))


def _fe_sources(mesh, fes):
    """NG-owned uniform-source and mean-field operators (vectors, not matrices)."""
    import numpy as np
    import ngsolve as ng
    nd = fes.ndof
    v = fes.TestFunction()
    rhs = np.empty((nd, 3), dtype=np.float64)
    for component in range(3):
        direction = tuple(float(i == component) for i in range(3))
        source = ng.LinearForm(fes)
        source += ng.InnerProduct(ng.CF(direction), v)*ng.dx
        source.Assemble()
        rhs[:, component] = source.vec.FV().NumPy()
    # Same declared NG default volume rule as the existing CPU mean field.
    volume = float(ng.Integrate(1, mesh))
    if not math.isfinite(volume) or volume <= 0:
        raise ValueError("Invalid mesh volume")
    return dict(dofs=nd, rhs_operator=rhs, mean_operator=rhs.T/volume)


def _applied_source(fespace, uniform, applied_field):
    """The weak source: ``uniform @ H`` of a constant H in A/m, or the ``radia.Solve`` form of a CoefficientFunction."""
    import sys
    import numpy as np
    # A CoefficientFunction exists only once NGSolve is loaded; a constant field needs no NGSolve.
    ng = sys.modules.get("ngsolve")
    if ng is not None and isinstance(applied_field, ng.CoefficientFunction):
        if applied_field.dim != 3:
            raise ValueError("applied_field must be a 3-component CoefficientFunction: dim %r" % (applied_field.dim,))
        source = ng.LinearForm(fespace)
        source += applied_field*fespace.TestFunction()*ng.dx
        source.Assemble()
        vector = np.array(source.vec.FV().NumPy(), dtype=np.float64)
    else:
        field = np.asarray(applied_field, dtype=np.float64)
        if field.shape != (3,) or not np.isfinite(field).all():
            raise ValueError("applied_field must contain three finite H components in A/m or be a CoefficientFunction")
        vector = uniform @ field
    if not np.isfinite(vector).all():
        raise ValueError("applied_field must be finite")
    return np.ascontiguousarray(vector)


def _reduced_numbering(plain, reduced, mesh, removed=False):
    """Plain HDiv DOF -> DOF of the compressed space, read element by element from NGSolve; fails on any conflict.

    ``removed`` allows DOFs that left the space; they map to -1.
    """
    import numpy as np
    import ngsolve as ng
    numbering = np.full(plain.ndof, -1, dtype=np.int32)
    for region in (ng.VOL, ng.BND):
        for element in mesh.Elements(region):
            source, target = plain.GetDofNrs(element), reduced.GetDofNrs(element)
            if len(source) != len(target) or min(target) < 0 and not removed:
                raise NotImplementedError("Device tables carry no removed DOF: element %r maps %r to %r" % (element, source, target))
            for a, b in zip(source, target):
                if numbering[a] not in (-1, b):
                    raise RuntimeError("NGSolve reduced numbering is not a map: DOF %d to %d and %d" % (a, numbering[a], b))
                numbering[a] = b
    kept = numbering[numbering >= 0] if removed else numbering
    if not np.array_equal(np.unique(kept), np.arange(reduced.ndof)):
        raise RuntimeError("Reduced numbering does not cover the %d reduced DOFs" % (reduced.ndof,))
    return numbering


def _without_removed_dofs(classes, dofs, tables, numbering):
    """Class, DOF and table arrays without the DOFs that ``numbering`` maps to -1.

    The device tables have a fixed width, so a removed slot stays with zero values: hosts that lose slots get classes of
    their own. Its number must still be a DOF that the host does not list; the slots are spread over the DOFs with the
    fewest hosts, so that no row of the device tangent grows long.
    """
    import numpy as np
    target = numbering[dofs]
    gone = target < 0
    if not gone.any():
        return classes, np.ascontiguousarray(target, dtype=np.int32), tables
    keys, renumbered = np.unique(np.column_stack((classes, gone)), axis=0, return_inverse=True)
    zeroed = tables[keys[:, 0]].copy()
    for table, mask in zip(zeroed, keys[:, 1:] != 0):
        table[:, mask] = 0.0
    hosts = np.bincount(target[~gone], minlength=numbering.max() + 1)
    spare = np.flatnonzero(hosts == hosts.min())
    at = 0
    for host, slot in zip(*np.nonzero(gone)):
        for _ in range(target.shape[1] + 1):
            number, at = spare[at], (at + 1) % len(spare)
            if number not in target[host]:
                target[host, slot] = number
                break
        else:
            raise RuntimeError("No spare DOF for a removed slot of host %d" % (host,))
    return (np.ascontiguousarray(renumbered.reshape(-1), dtype=np.int32), np.ascontiguousarray(target, dtype=np.int32),
            np.ascontiguousarray(zeroed))


def _vertex_patches(around):
    """Split oversized stars in DOF order into the fewest balanced rows the GPU can factor."""
    for dofs in around.values():
        if dofs:
            ordered = sorted(dofs)
            count = (len(ordered) + 511) // 512
            for i in range(count):
                yield ordered[i*len(ordered)//count:(i+1)*len(ordered)//count]


def _element_stars(mesh, space, root):
    """Group whole tetrahedra at each merged vertex, preferring neighbours that share DOFs."""
    import ngsolve as ng
    stars = {}
    for element in mesh.Elements(ng.VOL):
        cell = frozenset(d for d in space.GetDofNrs(element) if d >= 0)
        if cell:
            for vertex in dict.fromkeys(root(v.nr) for v in element.vertices):
                stars.setdefault(vertex, []).append(cell)
    for cells in stars.values():
        while cells:
            block = set(cells.pop(0))
            while cells:
                # The mesh traversal order breaks ties deterministically.
                k = max(range(len(cells)), key=lambda j: len(block & cells[j]))
                if len(block | cells[k]) > 512:
                    break
                block.update(cells.pop(k))
            yield block


def _preconditioner_patches(mesh, space, periodic, *, quadratic_tet=False):
    """Degrees of freedom of the additive patch preconditioner, one row per patch, -1 in unused slots.

    A patch holds the face DOFs around one vertex, or all DOFs of one cell. Vertices at one point, as on the two sides
    of a material interface, and the two images of a periodic vertex share their patch: split there, the PCG needs
    several times more iterations. Stars above 512 DOFs are split after merging. For quadratic tetrahedra with
    such stars, use whole elements throughout the mesh so the face and interior modes stay coupled even at
    patch boundaries during saturation. These stars already include every cell.
    """
    import numpy as np
    import ngsolve as ng
    points = np.array([vertex.point for vertex in mesh.vertices])
    parent = np.arange(len(points))

    def root(vertex):
        while parent[vertex] != vertex:
            parent[vertex] = vertex = parent[parent[vertex]]
        return vertex

    from scipy.spatial import cKDTree
    pairs = cKDTree(points).query_pairs(1e-9*np.linalg.norm(np.ptp(points, axis=0)), output_type="ndarray").tolist()
    if periodic:
        pairs += [pair for pair, _ in mesh.GetPeriodicNodePairs(ng.VERTEX)]
    for a, b in pairs:
        parent[root(a)] = root(b)
    face_dofs = [[dof for dof in space.GetDofNrs(ng.NodeId(ng.FACE, k)) if dof >= 0] for k in range(mesh.nface)]
    around = {}
    for face in mesh.faces:
        for vertex in face.vertices:
            around.setdefault(root(vertex.nr), set()).update(face_dofs[face.nr])
    if quadratic_tet and any(len(dofs) > 512 for dofs in around.values()):
        patches = list(_element_stars(mesh, space, root))
    else:
        patches = list(_vertex_patches(around))
        patches += [{dof for dof in space.GetDofNrs(element) if dof >= 0} for element in mesh.Elements(ng.VOL)]
    width = max(map(len, patches))
    table = np.full((len(patches), width + width%2), -1, dtype=np.int32)
    for row, dofs in zip(table, patches):
        row[:len(dofs)] = sorted(dofs)
    return table


def _hex_lattice_signs(nodes):
    """Sign of det J at each Q2 cell centre (node ix + 3 iy + 9 iz)."""
    import numpy as np
    ex, ey, ez = nodes[:, 14] - nodes[:, 12], nodes[:, 16] - nodes[:, 10], nodes[:, 22] - nodes[:, 4]
    return np.sign(np.einsum("ij,ij->i", ex, np.cross(ey, ez)))


def _deformed_lattices(mesh, order, periodic, q2_deformation, arguments, evaluation):
    """Replace the staged straight lattices by those of the caller's Curve(2) + SetDeformation map.

    Geometry is a non-matrix input: B rows do not depend on it beyond the sign of det J, which must hold, and the
    device builds E, the mass and the Gram from these nodes. Returns the deformation for its owner to keep alive.
    """
    import numpy as np
    import ngsolve as ng
    from radia.vim._vim import _prepare_gpu_hex_charge_inputs
    if not callable(q2_deformation):
        raise ValueError("q2_deformation must be a callable applied to the loaded NGSolve mesh")
    deformation = q2_deformation(mesh)
    if mesh.deformation is None or mesh.GetCurveOrder() != 2:
        raise ValueError("q2_deformation must leave a Curve(2) mesh with a live deformation")
    moved = _prepare_gpu_hex_charge_inputs(ng.HDiv(mesh, order=order), backend="gpu", excluded_boundaries=periodic,
                                           live_deformation=True)
    cells = np.ascontiguousarray(moved["cell_nodes"], dtype=np.float64).reshape(-1)
    faces = np.ascontiguousarray(moved["face_nodes"], dtype=np.float64).reshape(-1)
    if cells.shape != arguments["cell_vertices"].shape or faces.shape != arguments["face_vertices"].shape:
        raise ValueError("Deformed and staged HEX lattices disagree in size")
    if not np.array_equal(_hex_lattice_signs(cells.reshape(-1, 27, 3)), _hex_lattice_signs(arguments["cell_vertices"].reshape(-1, 27, 3))):
        raise ValueError("q2_deformation changes the sign of a cell Jacobian")
    arguments.update(cell_vertices=cells, face_vertices=faces)
    evaluation["tables"][0]["vertices"] = cells.reshape(-1, 81)
    return deformation


def _device_evaluation_tables(path, fes, native, curve_order, family, periodic=(), *, vertex_rule=False):
    """NGSolve reference-shape tables for device E construction; no evaluation matrix.

    ``tables`` holds one table set per element type, a single one on a pure mesh.
    """
    import numpy as np
    staging = native._MaterialStagingContext(str(path), fes.globalorder, curve_order, list(periodic))
    try:
        if vertex_rule:
            staged = [staging._cone_vertex_tables()]
        else:
            staged = list(staging.mixed_tables()) if family == _MIXED else [staging.flat_tables()]
    finally:
        staging.close()
    groups = []
    for tables in staged:
        if tables.get("schema") != "radia.hdiv-flat-evaluation-tables.v1" or tables["dofs"] != fes.ndof:
            raise ValueError("Material and charge FE numbering mismatch")
        if tables.get("family") != family:
            raise ValueError("Evaluation tables family %r, requested %r" % (tables.get("family"), family))
        groups.append(dict(rule=np.ascontiguousarray(tables["rule"], dtype=np.float64),
                           reference_shapes=np.ascontiguousarray(tables["reference_shapes"], dtype=np.float64),
                           vertices=np.ascontiguousarray(tables["vertices"], dtype=np.float64),
                           element_class=np.ascontiguousarray(tables["element_class"], dtype=np.int32),
                           element_dofs=np.ascontiguousarray(tables["element_dofs"], dtype=np.int32),
                           element_points=np.ascontiguousarray(tables["element_points"], dtype=np.int32)))
    if sum(group["element_points"].size for group in groups) != staged[0]["total_points"]:
        raise ValueError("Device evaluation tables do not cover every material point")
    return dict(tables=groups)


def _device_charge_tables(path, fes, native, curve_order, family, periodic=()):
    """NGSolve charge tables for device B construction; no charge map.

    Returns the binding tables and the staged cell and exterior-face
    geometry: affine vertices (host-side consistency check only), curved P2
    nodes or HEX Q2 lattices, which the curved and HEX device Grams consume.
    Curved tables add the corner numbers and the charge mass rules.
    """
    import numpy as np
    staging = native._MaterialStagingContext(str(path), fes.globalorder, curve_order, list(periodic))
    try:
        staged = staging.charge_tables()
    finally:
        staging.close()
    if staged.get("schema") != "radia.hdiv-flat-charge-tables.v1" or staged["dofs"] != fes.ndof:
        raise ValueError("Charge tables and charge FE numbering mismatch")
    if staged.get("family") != family:
        raise ValueError("Charge tables family %r, requested %r" % (staged.get("family"), family))
    keys = _CHARGE_TABLE_KEYS + (_CURVED_CHARGE_KEYS if family == "curved-tet" else ())
    if family == _MIXED:
        keys = _MIXED_CHARGE_KEYS + ("host_types", "charge_host", "charge_kind", "charge_exponents")
    tables = {name: np.ascontiguousarray(staged[name], dtype=np.float64
                                         if name.endswith(("tables", "rule")) else np.int32)
              for name in keys}
    geometry = tuple(np.ascontiguousarray(staged[name], dtype=np.float64).reshape(-1)
                     for name in ("cell_vertices", "face_vertices"))
    return tables, geometry


# Device-generated evaluation and mass ledger: reference tables in; validity flags,
# the mass sparsity count and its Jacobi bound out.

def _checked_material_assembly(assembly, tables, *, mass=False):
    """Reject any material ledger other than the exact device-built evaluation route.

    Covers material setup only; per-solve state uploads are outside this ledger.
    Persistent and setup-transient device bytes must be reported as positive integers.
    The mass-only context (``mass=True``) runs the same build without the
    inverse-BH law. Curved P2 tables (10 nodes per element) upload P2 nodes
    and HEX tables (27-node Q2 lattices) their lattices in place of vertices,
    and report their own routes. The element-type groups of a mixed mesh add
    up per payload, with pyramid vertices as their own payload.
    """
    groups = tables["tables"]
    names = {12: "element_vertices_m", 15: "element_pyramid_vertices_m", 30: "element_p2_nodes_m", 81: "element_q2_nodes_m"}
    family = {30: "curved-tet", 81: "hex", 12: "flat-tet"}.get(groups[0]["vertices"].shape[-1])
    if len(groups) > 1 or groups[0]["vertices"].shape[-1] == 15:
        family = _MIXED
    route = "device-%s-%s" % (family, "mass" if mass else "matrix-free")
    if assembly.get("route") != route:
        raise RuntimeError("Unexpected HDiv material assembly route: %r" % (assembly.get("route"),))
    expected = {("evaluation_invalid_flag", "H2D"): 4}
    for group in groups:
        for name, size in ((names[group["vertices"].shape[-1]], group["vertices"].nbytes),
                           ("reference_shapes", group["reference_shapes"].nbytes), ("material_rule", group["rule"].nbytes),
                           ("element_class", group["element_class"].nbytes), ("element_dofs", group["element_dofs"].nbytes),
                           ("element_points", group["element_points"].nbytes)):
            expected[(name, "H2D")] = expected.get((name, "H2D"), 0) + size
    expected.update({("evaluation_flag", "D2H"): 4, ("mass_nonzeros", "D2H"): 4, ("mass_flag", "D2H"): 4,
                     ("mass_spectral_bound", "D2H"): 8})
    if not mass:
        expected[("inverse_bh_law", "H2D")] = None
    for name in ("persistent_device_bytes", "setup_transient_device_bytes"):
        value = assembly.get(name)
        if type(value) is not int or value <= 0:
            raise RuntimeError("HDiv material %s rejected: %r" % (name, value))
    seen = {}
    for row in assembly["transfer_ledger"]:
        key, size = (row["payload"], row["direction"]), row["bytes"]
        if key in seen or key not in expected or type(size) is not int or size < 0:
            raise RuntimeError("HDiv material transfer ledger row rejected: %r" % (row,))
        want = expected[key]
        if (want is None and size <= 0) or (want is not None and size != want):
            raise RuntimeError("HDiv material ledger bytes for %r: actual %r, expected %r"
                               % (key, size, "positive" if want is None else want))
        seen[key] = size
    if set(seen) != set(expected):
        raise RuntimeError("HDiv material transfer ledger missing rows: %r" % (sorted(set(expected) - set(seen)),))
    return assembly


def PrepareHDivDeviceSetup(mesh_path, *, backend, label_contract, mesh_check_receipt,
                              mesh_check_receipt_sha256, mesh_check_provenance, order=1, gram_aca=None,
                              gram_compression="aca", curve_order=1):
    """Return the owned primitive device-construction payload of a checked mesh.

    Schema ``radia.hdiv-device-setup.v1``: NGSolve reference tables and charge
    geometry for the device Gram, charge map, evaluation map and reference
    mass, plus the NG-assembled source and mean-field vectors. No matrix and
    no resident GPU object is created; the binding consumers (nanobind and
    the plain MEX) build every operator on the device from these arrays.
    Order 0 is conforming RT0 (affine TET, linear consumers only).
    ``curve_order=2`` selects the isoparametric P2 family ``curved-tet``
    (orders 1 and 2); its payload adds the curved Gram and charge-map tables.
    A pure-HEX mesh is the family ``hex`` (orders 1 and 2, linear or
    ``Curve(2)``); its payload adds the 1D Gram rules and bands. The caller
    owns TaskManager.
    """
    if backend != "gpu":
        raise ValueError("Device setup requires explicit backend='gpu'")
    from . import _require_release_route
    _require_release_route("hdiv-prepared-setup")
    if isinstance(order, bool) or order not in (0, 1, 2):
        raise ValueError("HDiv device setup order must be 0 (RT0), 1 or 2")
    curve_order = _checked_curve_order(curve_order, order)
    aca = _checked_gram_compression(gram_compression, gram_aca)
    with _checked_mesh_snapshot(mesh_path, label_contract, mesh_check_receipt,
                                mesh_check_receipt_sha256, mesh_check_provenance) as (path, mesh_hash, contract_hash):
        from .gpu import _native
        native = _native("_hdiv_cuda")
        setup = _prepare_device_components(path, order, native, aca=aca, compression=gram_compression,
                                           curve_order=curve_order, precision="fp64")
    return dict(schema="radia.hdiv-device-setup.v1", backend="gpu", family=setup["family"], order=order,
                dofs=setup["dofs"], mesh_sha256=mesh_hash, label_contract_sha256=contract_hash,
                evaluation_tables=setup["evaluation_tables"], charge_gram=setup["charge_gram"],
                material_budget=setup["material_budget"], rhs_operator=setup["rhs_operator"],
                mean_operator=setup["mean_operator"])


def _nonlinear_gram_parameters(aca, lattice_byte_limit):
    if lattice_byte_limit is None:
        return _checked_gram_aca(aca)
    if (aca is not None or isinstance(lattice_byte_limit, bool)
            or not isinstance(lattice_byte_limit, numbers.Integral) or lattice_byte_limit <= 0):
        raise ValueError("Resident lattice FFT takes a positive integer byte limit and no ACA parameters")
    return None


def _checked_lattice_assembly(assembly, arguments, lattice_transfers):
    from collections import Counter

    if (assembly["route"] != "device-hex" or assembly["compression"] != "lattice-fft"
            or assembly["charges"] != arguments["charge_host"].size):
        raise RuntimeError("Unexpected resident lattice FFT assembly")
    expected = Counter({
        ("charge_" + name, "H2D", arguments[name].nbytes): 1
        for name in _CHARGE_TABLE_KEYS if not name.endswith("exponents")
    })
    expected.update([("charge_map_invalid_flag", "H2D", 4), ("charge_map_flag", "D2H", 4)])
    for row in lattice_transfers:
        expected[(row["payload"], row["direction"], row["bytes"])] += 1
    observed = Counter((row["payload"], row["direction"], row["bytes"])
                       for row in assembly["transfer_ledger"])
    if observed != expected:
        raise RuntimeError("Resident lattice FFT reported unexpected device transfers")
    return assembly


def _validate_pair_precision(precision):
    if precision not in ("fp64", "fp32"):
        raise ValueError("Precision must be 'fp64' or 'fp32'")


def _validate_lattice_precision(precision, byte_limit):
    if precision not in ("fp64", "fp32"):
        raise ValueError("Precision must be 'fp64' or 'fp32'")
    if precision == "fp32" and byte_limit is None:
        raise ValueError("FP32 requires a resident lattice FFT")


def _resident_lattice_charge_gram(arguments, byte_limit, precision):
    from math import prod
    from radia.vim._lattice import ClassifyLatticeGeometry, _scatter

    if arguments["family"] != _HEX:
        raise ValueError("Resident lattice FFT requires pure HEX charge geometry")
    lattice = ClassifyLatticeGeometry(
        arguments["cell_vertices"], arguments["face_vertices"], order=1, curved=False,
    )
    padded = tuple(2 * side + 1 for side in lattice.shape)
    width = prod(padded)
    if width * 20 >= 2**31:
        raise ValueError("Lattice generator exceeds the native charge index range")
    frequencies = padded[0] * padded[1] * (padded[2] // 2 + 1)
    if 250 * 16 * frequencies + 4096 * width > byte_limit:
        raise MemoryError("Lattice charge Gram exceeds its setup byte budget")
    basis = dict(host=arguments["charge_host"], kind=arguments["charge_kind"],
                 expo=arguments["charge_exponents"])
    indices, weights = _scatter(basis, lattice)
    return _build_cuda_lattice(lattice.pitch, padded, len(basis["host"]), byte_limit,
                               arguments["hex_rules"].ravel(), indices, weights, precision, certify=True)


def _lattice_charge_gram(fes, byte_limit, precision):
    import numpy as np
    from radia.vim._lattice import _prepare_lattice
    from radia.vim._vim import _g01

    basis, lattice, _, padded, indices, weights, rule = _prepare_lattice(fes, byte_limit)
    quadrature = np.ascontiguousarray(np.concatenate([
        np.column_stack((np.full(count, index), *_g01(count)))
        for index, count in enumerate((
            rule["glout_n"], rule["glin_n"], rule["glpair_n"], rule["glpair_affine_n"],
            rule["glnear_n"], rule["glin_self_n"],
        ))
    ])).ravel()
    operator = _build_cuda_lattice(lattice.pitch, padded, basis["B"].shape[0], byte_limit,
                                   quadrature, indices, weights, precision)
    return basis["B"], operator, basis["M_mass"]


def _build_cuda_lattice(pitch, padded, charge_count, byte_limit, quadrature, indices, weights,
                        precision="fp64", *, certify=False):
    import numpy as np
    from .gpu import _native

    terms = np.asarray(indices, dtype=np.int32)
    anchors = np.ravel_multi_index(terms[:, 2:].T, padded)
    scatter = np.column_stack((terms[:, :2], anchors)).astype(np.int32)
    return _native("_hdiv_cuda")._LatticeChargeGram(
        padded, charge_count, byte_limit, pitch, quadrature, scatter,
        np.asarray(weights, dtype=np.float64), precision == "fp32", certify,
    )


def LatticeChargeGram(fes, *, ByteLimit, Precision="fp32"):
    """Prepare the CUDA Cartesian HEX Gram from Radia charge coordinates."""
    _validate_lattice_precision(Precision, ByteLimit)
    return _lattice_charge_gram(fes, ByteLimit, Precision)
