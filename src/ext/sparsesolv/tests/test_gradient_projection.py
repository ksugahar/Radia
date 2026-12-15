import numpy as np


def test_gradient_projection_passes_sparse_amg_range_check():
    """Guards: cancellation in the gradient Galerkin product preserves symmetry.

    Assumes: the directed edge differences and face circulations of a tetrahedron
    satisfy curl(grad) = 0. The projected operator is exactly the graph Laplacian
    from the edge mass, even with a much larger curl coefficient.
    """
    from radia.ngsolve_sparse import RealSparseMatrixType
    from radia.sparsesolv_ngsolve import (
        CompactAMGPreconditioner,
        HypreBasedAMSPreconditioner,
    )

    create = RealSparseMatrixType().CreateFromCOO

    def sparse(values):
        rows, cols = values.nonzero()
        return create(rows.tolist(), cols.tolist(), values[rows, cols].tolist(), *values.shape)

    gradient = np.array([
        [-1, 1, 0, 0], [-1, 0, 1, 0], [-1, 0, 0, 1],
        [0, -1, 1, 0], [0, -1, 0, 1], [0, 0, -1, 1],
    ])
    circulation = np.array([
        [1, -1, 0, 1, 0, 0], [1, 0, -1, 0, 1, 0],
        [0, 1, -1, 0, 0, 1], [0, 0, 0, 1, -1, 1],
    ])
    np.testing.assert_array_equal(circulation @ gradient, 0)
    weight = 2.4e9 * np.array([0.435128498174, 1.196538067, 0.649192381, 0.9535498368])
    edge_matrix = sparse(circulation.T @ (weight[:, None] * circulation) + np.eye(6))
    ams = HypreBasedAMSPreconditioner(
        edge_matrix, sparse(gradient), None,
        [0., 1., 0., 0.], [0., 0., 1., 0.], [0., 0., 0., 1.],
    )
    csr = ams._accelerator_snapshot()["spaces"][0]["levels"][0]["A"]
    auxiliary = np.zeros((4, 4))
    for i in range(4):
        row = slice(csr["rowptr"][i], csr["rowptr"][i + 1])
        auxiliary[i, csr["columns"][row]] = csr["values"][row]

    # Ground one vertex and pad with independent diagonal rows to force the
    # sparse coarsest range check beyond the dense pseudo-inverse limit.
    size = 1100
    rows, cols = np.indices((3, 3)).reshape(2, -1).tolist()
    diagonal = list(range(3, size))
    values = auxiliary[1:, 1:].ravel().tolist() + [1e-6] * len(diagonal)
    coarse = create(rows + diagonal, cols + diagonal, values, size, size)
    pre = CompactAMGPreconditioner(coarse, max_levels=1, min_coarse=500)
    probe = coarse.CreateRowVector()
    rhs = coarse.CreateColVector()
    solution = coarse.CreateRowVector()
    probe.FV().NumPy()[:] = np.sin(1 + .7 * np.arange(size))
    rhs.data = coarse * probe
    solution.data = pre * rhs
    error = coarse.CreateColVector()
    error.data = coarse * solution - rhs
    relative = np.linalg.norm(error.FV().NumPy()) / np.linalg.norm(rhs.FV().NumPy())
    assert relative <= 1e-8, relative
