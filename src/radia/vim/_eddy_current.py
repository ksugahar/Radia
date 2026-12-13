"""Conductor-restricted tetrahedral currents for fixed-step CPU solves."""

import numpy as np
from scipy.sparse import csr_matrix, diags
from scipy.sparse.csgraph import connected_components
from scipy.sparse.linalg import LinearOperator, gmres

from radia._residual_gate import RELATIVE_LIMIT
from radia.ngsolve_sparse import RealSparseMatrixType
from radia.peec_tet import _face_basis
from radia.peec_matrices import tet_inductance


def _csr(matrix):
    rows, columns, values = matrix.COO()
    return csr_matrix((values, (rows, columns)), shape=(matrix.height, matrix.width))


class TetrahedralCurrentSpace:
    """RT0 face currents with a cell constraint and one gauge per component.

    Restricting faces by conducting-cell ownership enforces zero wall flux
    without discarding currents linked through handles.
    """

    def __init__(self, mesh, conductivity):
        import ngsolve as ng

        labels = set(mesh.GetMaterials())
        if set(conductivity) != labels:
            raise ValueError("conductivity must cover exactly the mesh materials")
        sigma = {label: float(value) for label, value in conductivity.items()}
        if any(not np.isfinite(value) or value < 0 for value in sigma.values()):
            raise ValueError("conductivity must be finite and nonnegative")
        cells = list(mesh.Elements(ng.VOL))
        conducting = np.array([sigma[cell.mat] > 0 for cell in cells])
        if not conducting.any():
            raise ValueError("no conducting cells")

        space = ng.HDiv(mesh, order=0, RT=True)
        points, tets, face_dofs, coefficients = _face_basis(mesh, space)
        counts = np.bincount(face_dofs[conducting].ravel(), minlength=space.ndof)
        if np.any(counts > 2):
            raise ValueError("nonmanifold conducting face")
        active = np.flatnonzero(counts == 2)
        compact = np.full(space.ndof, -1, dtype=np.int32)
        compact[active] = np.arange(len(active), dtype=np.int32)

        pressure = ng.L2(mesh, order=0)
        u, v = space.TnT()
        q = pressure.TestFunction()
        rho = mesh.MaterialCF({label: 1/value if value else 0 for label, value in sigma.items()})
        resistance = ng.BilinearForm(space)
        resistance += rho * ng.InnerProduct(u, v) * ng.dx
        resistance.Assemble()
        divergence = ng.BilinearForm(trialspace=space, testspace=pressure)
        divergence += ng.div(u) * q * ng.dx
        divergence.Assemble()
        rows = [pressure.GetDofNrs(cell)[0] for cell, keep in zip(cells, conducting) if keep]
        incidence = _csr(divergence.mat)[rows][:, active].tocsr()
        incidence.eliminate_zeros()
        if np.any(np.diff(incidence.tocsc().indptr) != 2):
            raise RuntimeError("interior face must have two conducting owners")
        count, components = connected_components(incidence @ incidence.T)
        _, gauges = np.unique(components, return_index=True)
        free = np.ones(len(rows), dtype=bool)
        free[gauges] = False

        self.Mesh = mesh
        self.Space = space
        self.ActiveDofs = active
        self.Incidence = incidence
        self.Divergence = incidence[free]
        self.Resistance = _csr(resistance.mat)[active][:, active].tocsr()
        if self.Resistance.shape[0] == 0:
            raise ValueError("mesh has no interior conductor faces")
        self.Components = count
        self.Dimension = len(active) - self.Divergence.shape[0]
        self._geometry = (points, tets[conducting], coefficients[conducting],
                          compact[face_dofs[conducting]], len(active))

    def Inductance(self, *, Backend, Compression, Tolerance=1e-8, LeafSize=64, Eta=2.0):
        """Construct the requested CPU inductance with the tetrahedral Green kernel."""
        if Backend != "cpu":
            raise ValueError("only the CPU backend is supported")
        if self.Dimension == 0:
            raise ValueError("mesh has no discrete closed current paths")
        if Compression == "dense":
            if len(self.ActiveDofs) > 1024:
                raise ValueError("dense inductance is limited to 1024 face DOFs")
            return tet_inductance(*self._geometry, 3.0, 10.0, 3)
        if Compression == "hmatrix":
            from radia._radia_pybind import TetPEECHMatrix

            return TetPEECHMatrix(*self._geometry, 3.0, 10.0, 3, Tolerance, LeafSize, Eta, 400)
        raise ValueError("Compression must be dense or hmatrix")


    def MagnetizationCoupling(self, space, *, Backend, quadrature_order,
                              Tolerance=1e-8, LeafSize=64, Eta=2.0):
        """Build the H-field coupling for an affine BDM1 magnetization space.

        Returns the entry kernel with a resident HACApK product and its
        transpose. The native source integral includes overlapping tetrahedra.
        """
        import ngsolve as ng
        from radia._radia_pybind import _HDivCurrentCoupling

        if Backend != "cpu":
            raise ValueError("only the CPU backend is supported")
        if (space.mesh is not self.Mesh or space.type not in {"hdivho", "wrapped-hdivho"}
                or space.globalorder != 1):
            raise ValueError("coupling requires BDM1 on the same affine tetrahedral mesh")
        if not isinstance(quadrature_order, int) or quadrature_order < 1:
            raise ValueError("quadrature order must be positive")

        rule = ng.IntegrationRule(ng.ET.TET, quadrature_order)
        indices, targets, shapes = [], [], []
        for cell in self.Mesh.Elements(ng.VOL):
            dofs = np.array(space.GetDofNrs(cell))
            active = dofs >= 0
            if not active.any():
                continue
            trafo = self.Mesh.GetTrafo(cell)
            fe = space.GetFE(cell)
            jacobian = np.asarray(trafo(0.25, 0.25, 0.25).jacobi)
            orientation = np.linalg.slogdet(jacobian)[0]
            for ip in rule:
                mapped = trafo(*ip.point)
                reference = np.asarray(fe.CalcShape(*ip.point))[active]
                # The signed Piola denominator leaves the orientation sign
                # when multiplied by the unsigned volume Jacobian.
                values = (reference @ jacobian.T) * (orientation * ip.weight)
                indices.append(dofs[active])
                targets.append(np.broadcast_to(tuple(mapped.point), values.shape))
                shapes.append(values)

        if not indices:
            raise ValueError("magnetization space has no active tetrahedra")
        indices = np.concatenate(indices)
        order = np.argsort(indices, kind="stable")
        counts = np.bincount(indices, minlength=space.ndof)
        offsets = np.concatenate(([0], np.cumsum(counts)))
        points, tets, coefficients, face_dofs, count = self._geometry
        coupling = _HDivCurrentCoupling(
            offsets, np.concatenate(targets)[order].ravel(), np.concatenate(shapes)[order].ravel(),
            points.ravel(), tets.ravel(), coefficients.ravel(), face_dofs.ravel(), count,
        )
        coupling.Build(tolerance=Tolerance, leaf_size=LeafSize, eta=Eta)
        return coupling


class CurrentStepOperator:
    """Apply D and its divergence-constrained inverse for a fixed time step."""

    def __init__(self, space, inductance, step):
        if not np.isfinite(step) or step <= 0:
            raise ValueError("step must be finite and positive")
        if space.Dimension <= 0:
            raise ValueError("mesh has no discrete closed current paths")
        self._space = space
        self._step = step
        n = len(space.ActiveDofs)
        if isinstance(inductance, np.ndarray):
            if inductance.shape != (n, n):
                raise ValueError("inductance shape does not match the current space")
            self._apply_inductance = inductance.__matmul__
            diagonal = inductance.diagonal()
        else:
            if inductance.n_dof != n:
                raise ValueError("inductance shape does not match the current space")
            self._apply_inductance = lambda x: np.asarray(inductance.Apply(x)).real
            diagonal = np.asarray(inductance.GetDiagonal()).real
        self._metric = space.Resistance.diagonal() + diagonal / step
        if np.any(~np.isfinite(self._metric) | (self._metric <= 0)):
            raise RuntimeError("current step diagonal must be finite and positive")
        divergence = space.Divergence
        schur = (divergence @ diags(1/self._metric) @ divergence.T).tocoo()
        self._pressure_matrix = None
        if schur.shape[0]:
            self._pressure_matrix = RealSparseMatrixType().CreateFromCOO(
                schur.row.tolist(), schur.col.tolist(), schur.data.tolist(), *schur.shape
            )
            self._pressure_inverse = self._pressure_matrix.Inverse(inverse="sparsecholesky")

    def Apply(self, values):
        return self._space.Resistance @ values + self._apply_inductance(values) / self._step

    def Solve(self, rhs, *, tolerance=1e-8):
        """Return the currents and diagnostics for the original mixed equations."""
        space = self._space
        n = len(space.ActiveDofs)
        if np.iscomplexobj(rhs):
            raise ValueError("current load must be real")
        rhs = np.asarray(rhs, dtype=float)
        if rhs.shape != (n,) or not np.isfinite(rhs).all():
            raise ValueError("current load must be a finite face vector")
        if not 0 < tolerance <= RELATIVE_LIMIT:
            raise ValueError("invalid current residual tolerance")
        divergence = space.Divergence
        transpose = divergence.T.tocsr()
        # Scale the constraint rows/columns to the units of the current block.
        scale = np.median(self._metric) / np.max(np.abs(divergence.data), initial=1.0)

        def apply(x):
            return np.concatenate((self.Apply(x[:n]) + scale * (transpose @ x[n:]),
                                   scale * (divergence @ x[:n])))

        def precondition(y):
            diagonal_solution = y[:n] / self._metric
            if self._pressure_matrix is None:
                return diagonal_solution
            source = self._pressure_matrix.CreateColVector()
            result = self._pressure_matrix.CreateRowVector()
            source.FV().NumPy()[:] = divergence @ diagonal_solution - y[n:] / scale
            result.data = self._pressure_inverse * source
            p = result.FV().NumPy()
            return np.concatenate((diagonal_solution - (transpose @ p) / self._metric, p / scale))

        b = np.concatenate((rhs, np.zeros(divergence.shape[0])))
        shape = (len(b), len(b))
        operator = LinearOperator(shape, matvec=lambda y: apply(precondition(y)), dtype=float)
        history = []
        y, info = gmres(operator, b, rtol=tolerance / 10, atol=0, restart=80,
                        maxiter=12, callback=history.append, callback_type="pr_norm")
        x = precondition(y)
        relative = np.linalg.norm(apply(x) - b) / max(np.linalg.norm(b), np.finfo(float).tiny)
        balance = scale * np.linalg.norm(space.Incidence @ x[:n]) / max(
            np.linalg.norm(b), np.finfo(float).tiny
        )
        if info or not (relative <= tolerance and balance <= tolerance):
            raise RuntimeError(
                f"current solve failed: info={info}, iterations={len(history)}, "
                f"true residual={relative:.3e}, divergence residual={balance:.3e}"
            )
        return x[:n], {"iterations": len(history), "true_relative_residual": float(relative),
                       "divergence_residual": float(balance)}
