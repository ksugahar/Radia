"""Guards: Python argument conversion and array ownership at native bindings."""
from __future__ import annotations

import gc

import ngsolve as ng
import numpy as np
import pytest

from radia import _radia_pybind as native, ams, axifem, peec_matrices as peec


VERTICES = np.array([[0., 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]])
POINT = (2, 2, 2)


def readonly(vertices):
    vertices = vertices.copy()
    vertices.setflags(write=False)
    return vertices


@pytest.mark.parametrize("convert", [
    np.ndarray.tolist,
    lambda a: tuple(map(tuple, a)),
    lambda a: a.astype(np.int32),
    lambda a: a.astype(np.float32),
    np.asfortranarray,
    lambda a: np.repeat(a, 2, axis=1)[:, ::2],
    readonly,
])
def test_peec_array_arguments(convert):
    assert peec.tet_potential(x=POINT, verts=convert(VERTICES)) == peec.tet_potential(
        POINT, VERTICES
    )


@pytest.mark.parametrize(("point", "error"), [
    (None, TypeError),
    (2, ValueError),
    ([1, 2], ValueError),
    (["bad", 2, 3], TypeError),
])
def test_peec_rejects_invalid_point(point, error):
    with pytest.raises(error):
        peec.tet_potential(point, VERTICES)


def test_peec_owned_output_and_released_gil_errors():
    def inductance(points=VERTICES, dofs=((0, 1, 2, 3),)):
        return peec.tet_inductance(
            points=points, tets=[[0, 1, 2, 3]], face_coef=[[1., 1., 1., 1.]],
            face_dof=dofs, n_dof=4,
        )

    result = inductance()
    assert result.shape == (4, 4)
    assert result.dtype == np.float64
    assert result.flags.c_contiguous and result.flags.writeable
    np.testing.assert_array_equal(result, inductance(VERTICES.copy()))
    result[0, 0] = -1
    assert inductance()[0, 0] != -1

    with pytest.raises(ValueError, match="out of range"):
        inductance(dofs=((0, 1, 2, 4),))
    with pytest.raises(ValueError, match="empty mesh"):
        peec.tet_inductance(
            np.empty((0, 3)), np.empty((0, 4), np.int32),
            np.empty((0, 4)), np.empty((0, 4), np.int32), 0,
        )


def test_ngsolve_coupled_interfaces():
    element = axifem.q1_magnetic_element_matrices(ra=1, rb=2, za=0, zb=1, mu=1, sigma=2)
    expected = axifem.q1_magnetic_element_matrices(1., 2., 0., 1., 1., 2.)
    for key in expected:
        np.testing.assert_array_equal(element[key], expected[key])

    with pytest.raises(TypeError):
        ams.LowestOrderGradient("not a finite element space")

    with pytest.raises((TypeError, ValueError)):
        axifem.q1_magnetic_element_matrices(None, 2, 0, 1, 1, 2)

    source = native.BackgroundField(lambda point: (1., 2., 3.))
    single = native.Field(obj=source, field_type="b", points=POINT)
    batch = native.Field(source, "b", [POINT])
    assert single.shape == (3,)
    assert batch.shape == (1, 3)
    np.testing.assert_array_equal(single, batch[0])


@pytest.mark.parametrize("from_ngsolve", [False, True])
def test_cubit_mesh_identity_tracks_native_lifetime(from_ngsolve):
    from netgen.meshing import Mesh

    if from_ngsolve:
        owner = ng.Mesh(ng.unit_cube.GenerateMesh(maxh=0.8))
        mesh = owner.ngmesh
    else:
        owner = None
        mesh = Mesh()
    address, alive = native._cubit_mesh_identity(mesh)
    assert address and alive()
    del mesh
    gc.collect()
    if from_ngsolve:
        assert alive()
        assert native._cubit_mesh_identity(owner.ngmesh)[0] == address
        del owner
        gc.collect()
    assert not alive()


@pytest.mark.parametrize("name", [
    "FieldCoefficient",
    "KelvinRadiaVectorPotential",
    "KelvinRadiaFluxDensity",
    "KelvinRadiaFieldStrength",
    "KelvinRadiaScalarPotential",
])
def test_coefficient_releases_source_with_last_owner(name):
    import radia

    gc.collect()
    before = native._test_registry_size()
    magnet = radia.Hexahedron(
        [[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0],
         [0, 0, 1], [1, 0, 1], [1, 1, 1], [0, 1, 1]],
        [0, 0, 1e5],
    )
    args = ("b",) if name == "FieldCoefficient" else ((3., 3., 3.), 1.)
    coefficient = getattr(radia, name)(magnet, *args)
    del magnet
    gc.collect()
    assert native._test_registry_size() > before
    del coefficient
    gc.collect()
    assert native._test_registry_size() == before


@pytest.mark.parametrize("convert", [
    lambda a: a.astype(np.float32),
    np.asfortranarray,
    lambda a: np.repeat(a, 2, axis=1)[:, ::2],
    readonly,
])
def test_lattice_kernel_output_requires_writable_contiguous_float64(convert):
    from radia.vim import _lattice, _vim

    shape = (3, 1, 1)
    reference = _vim._new_hex_gram(
        _lattice._canonical_geometry(1., shape), glout_n=2, glin_n=2,
        glnear_n=2, glin_self_n=2, glpair_n=2, glpair_affine_n=2,
    )
    output = np.full((210, 3), np.nan)
    with pytest.raises(TypeError, match="incompatible"):
        reference._FillLatticeKernels(shape, convert(output))
    with ng.TaskManager():
        reference._FillLatticeKernels(shape, output)
    assert np.isfinite(output).all()
