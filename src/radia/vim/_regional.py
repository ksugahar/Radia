"""HDiv normal traces shared within each constitutive region."""

import ngsolve as ng
import numpy as np
from scipy.sparse import csr_matrix

from radia.ngsolve_sparse import RealSparseMatrixType


def _csr(matrix):
    rows, columns, values = matrix.COO()
    return csr_matrix((values, (rows, columns)), shape=(matrix.height, matrix.width))


class _RegionalCoordinates:
    """Identify broken BDM1 trace coefficients inside each constitutive region."""

    def __init__(self, conforming, broken, region):
        self.groups = region
        cells = broken.mesh.Elements(ng.VOL)
        indices = np.full(broken.ndof, -1, dtype=np.intp)
        columns = {}
        for cell in cells:
            if cell.mat not in region:
                continue
            # NGSolve supplies the same oriented cell basis in both spaces.
            for local, shared in zip(broken.GetDofNrs(cell), conforming.GetDofNrs(cell), strict=True):
                key = (region[cell.mat], shared)
                indices[local] = columns.setdefault(key, len(columns))
        if np.any(indices < 0):
            raise RuntimeError("Incomplete regional HDiv trace ownership")
        self.ndof = len(columns)
        self.lift = csr_matrix((np.ones(broken.ndof), (np.arange(broken.ndof), indices)),
                               shape=(broken.ndof, self.ndof))
        self.restrict = self.lift.T.tocsr()

    def FreeDofs(self):
        free = ng.BitArray(self.ndof)
        free.Set()
        return free

    def project_matrix(self, matrix):
        projected = (self.restrict @ _csr(matrix) @ self.lift).tocoo()
        return RealSparseMatrixType().CreateFromCOO(
            projected.row.tolist(), projected.col.tolist(), projected.data.tolist(), self.ndof, self.ndof)


def _regional_hdiv(conforming, laws, labels, *, rt=False):
    mesh = conforming.mesh
    broken = ng.HDiv(mesh, order=conforming.globalorder, RT=rt, discontinuous=True)
    if set(labels) != set(mesh.GetMaterials()):
        active = ng.BitArray(broken.ndof)
        active.Clear()
        for cell in mesh.Elements(ng.VOL):
            if cell.mat in labels:
                for dof in broken.GetDofNrs(cell):
                    active[dof] = True
        broken = ng.Compress(broken, active_dofs=active)
    return broken, _RegionalCoordinates(conforming, broken, _law_groups(laws, labels))


def _law_groups(laws, labels):
    representatives = []
    region = {}
    for label in labels:
        law = laws[label]
        group = next((i for i, previous in enumerate(representatives)
                      if np.array_equal(previous, law)), len(representatives))
        if group == len(representatives):
            representatives.append(law)
        region[label] = group
    return region
