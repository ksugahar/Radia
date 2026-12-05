"""Test-side Python adapters returning arrays and scalars to MATLAB."""

import numpy as np
import ngsolve as ng
import radia as rad
from radia import _radia_pybind as native


def rectangular_current_volume(container_depth):
    handles = [rad.ObjRecCur([0, 0, 0], [1, 2, 3], [0, 0, 1])]
    try:
        for _ in range(container_depth):
            handles.append(rad.ObjCnt([handles[-1]]))
        return float(rad.ObjGeoVol(handles[-1]))
    finally:
        for handle in reversed(handles):
            rad.UtiDel(handle)


def bem_matvec(coordinates, entries, x):
    oracle = native.HACApKBEMManager(
        np.ascontiguousarray(coordinates), np.ascontiguousarray(entries)
    )
    built = oracle.BuildHMatrix(1e-10, 2, 2.0, 20, 0)
    return bool(built), oracle.MatVec(np.ascontiguousarray(x))


def peec_matvec(centers, directions, lengths, widths, heights, sigmas, x):
    oracle = native.HACApKPEECManager(
        np.ascontiguousarray(centers), np.ascontiguousarray(directions),
        np.ascontiguousarray(lengths), np.ascontiguousarray(widths),
        np.ascontiguousarray(heights), np.ascontiguousarray(sigmas),
    )
    built = oracle.BuildHMatrix(1e-10, 2, 3.0, 20, 0)
    return bool(built), oracle.MatVec(np.ascontiguousarray(x))


def hdiv_cloud_field(positions, charges, observations):
    oracle = native._HDivFieldEvaluator.from_cloud(
        np.ascontiguousarray(positions), np.ascontiguousarray(charges)
    )
    return oracle.field(np.ascontiguousarray(observations), "direct")


def hdiv_tet_field(volume, observations):
    oracle = native._HDivFieldEvaluator.from_tet(
        np.ascontiguousarray(volume).reshape(1, 16), np.empty((0, 22))
    )
    return oracle.field(np.ascontiguousarray(observations), "direct")


def sibc_values(real, imag, sigma, mu, surface_measure, k_sibc, d):
    s = complex(real, imag)
    values = (
        native._SkinImpedance(s, sigma, mu),
        native._SIBCAdmittanceTail(s, surface_measure, sigma, mu),
        native._SIBCSchurTerminationImpedance(s, k_sibc, d),
        native._SIBCSchurTerminationAdmittance(s, k_sibc, d),
    )
    return np.array([(z.real, z.imag) for z in values], dtype=float)


def hybrid_dense(a, b, keep_eliminate, eliminate_keep):
    a, b, ke, ek = map(np.ascontiguousarray, (a, b, keep_eliminate, eliminate_keep))
    solution = native._HybridVIMSolve(a, b)
    schur = native._HybridVIMSchurComplement(b, ke, ek, a)
    return tuple(np.ascontiguousarray(part)
                 for part in (solution.real, solution.imag, schur.real, schur.imag))


def energy_stop(b, states):
    oracle = native._EnergyStopMaterial(
        np.array([0.2]), np.array([0.0, 0.2]), np.array([0.0, 1000.0]),
        np.array([0, 2], dtype=np.int32), np.array([0.0]), 5.0, 1.0,
    )
    b, states = map(np.ascontiguousarray, (b, states))
    return (oracle.state0(), oracle.forward_batch(b, states),
            oracle.commit_batch(b, states), oracle.stored_energy_batch(b, states))


def boundary_forms(path, space, order):
    mesh = ng.Mesh(path)
    if space == "hcurl":
        fes = ng.HCurl(mesh, order=order, nograds=True)
    else:
        fes = {"h1": ng.H1, "hdiv": ng.HDiv}[space](mesh, order=order)
    u, v = fes.TnT()
    coefficient = ng.CF(2.5 if space == "h1" else (1, 2, 3))
    bf = ng.BilinearForm(fes)
    bf += ng.InnerProduct(2.5 * u.Trace(), v.Trace()) * ng.ds
    lf = ng.LinearForm(fes)
    lf += ng.InnerProduct(coefficient, v.Trace()) * ng.ds
    with ng.TaskManager():
        bf.Assemble()
        lf.Assemble()
    rows, cols, values = bf.mat.COO()
    matrix = np.zeros((fes.ndof, fes.ndof))
    np.add.at(matrix, (np.asarray(rows, dtype=np.intp), np.asarray(cols, dtype=np.intp)), values)
    return matrix, lf.vec.FV().NumPy().copy()
