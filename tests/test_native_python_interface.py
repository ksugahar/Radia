"""Guards: Python argument conversion and array ownership at native bindings."""
from __future__ import annotations

from importlib.machinery import EXTENSION_SUFFIXES
import importlib.metadata
import importlib.util
from pathlib import Path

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
    (None, ValueError),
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

def cuda_binding(name):
    """Skip only when this installation has no GPU parts or no CUDA runtime."""
    if importlib.util.find_spec("radia._gpu") is None:
        pytest.skip("this radia build has no GPU parts")
    from radia._gpu import gpu

    if not list(Path(gpu.__file__).parent.glob(f"{name}.*{EXTENSION_SUFFIXES[-1]}")):
        pytest.skip(f"this radia build does not contain {name}")
    try:
        importlib.metadata.version("nvidia-cuda-runtime-cu12")
    except importlib.metadata.PackageNotFoundError:
        pytest.skip("the pinned CUDA runtime packages are not installed")
    # A present module that does not load is a defect, not a missing option.
    return gpu._native(name)


@pytest.mark.parametrize(("convert", "error", "message"), [
    (lambda _: None, TypeError, "incompatible"),
    (lambda _: "invalid", TypeError, "incompatible"),
    (lambda a: a.reshape(1, -1), ValueError, "one-dimensional"),
    (lambda a: a.astype(np.int32), TypeError, "incompatible"),
    (lambda a: a.astype(np.float32), TypeError, "incompatible"),
    (lambda a: a.astype(np.complex128), TypeError, "incompatible"),
    (lambda a: np.repeat(a, 2)[::2], TypeError, "incompatible"),
    (readonly, ValueError, "lengths disagree"),
])
def test_cuda_csr_argument_contract(convert, error, message):
    csr = cuda_binding('_gpu_csr')
    # The intentionally short row pointer array makes every accepted RHS
    # fail host validation before device allocation.
    with pytest.raises(error, match=message):
        csr.solve(np.array([0], dtype=np.int32), np.array([0], dtype=np.int32),
                  np.array([1.0]), convert(np.array([1.0, 2.0])),
                  np.array([1.0, 1.0]), 1e-8, 5)


@pytest.mark.parametrize(("module", "call", "error"), [
    ("_gpu_ams", lambda m: m.Resident(None), TypeError),
    ("_gpu_ams", lambda m: m.Resident({"invalid": np.array([1j])}), ValueError),
    ("_gpu_ams", lambda m: m.Resident({"invalid": np.ones((1, 1))}), ValueError),
    ("_gpu_resident_amg", lambda m: m.Resident([], np.ones((1, 1))), ValueError),
    ("_gpu_resident_amg", lambda m: m.Resident(None, np.ones((1, 1))), TypeError),
    ("_peec_fin_cuda", lambda m: m.energy_gate(None), TypeError),
    ("_peec_fin_cuda", lambda m: m.energy_gate(np.array([1.])), ValueError),
    ("_peec_fin_cuda", lambda m: m.energy_gate(np.array([[1]], dtype=np.int32)), TypeError),
    ("_peec_fin_cuda", lambda m: m.energy_gate(readonly(np.array([[np.nan]]))), ValueError),
])
def test_cuda_host_refusals(module, call, error):
    with pytest.raises(error):
        call(cuda_binding(module))

def test_cuda_hacapk_checks_geometry_before_device_use():
    resident = cuda_binding("_peec_hacapk_cuda").ResidentPEEC
    with pytest.raises(ValueError, match="three-dimensional center"):
        resident([0, 0, 0], [[1, 0, 0]], [1], [1], [1], [1], 8, 1e-6)


def test_cuda_bem_checks_geometry_before_device_use():
    bem = cuda_binding("_peec_bem_cuda")
    with pytest.raises(ValueError, match="vertices has the wrong shape"):
        bem.solve_weak([0, 0, 0], [], [], [], [], [], [], [],
                       bem.Excitation(), 1, np.empty(0, dtype=np.complex128))

@pytest.mark.parametrize("name, dtype", [
    ("row", np.int64), ("col", np.float64), ("val", np.float32), ("smoother", np.float32),
])
def test_cuda_amg_does_not_convert_a_hierarchy(name, dtype):
    """Guards: a cast would wrap 64-bit or truncate float indices without a message."""
    level = {"a": {"n": 1, "m": 1, "row": np.array([0, 1], np.int32),
                   "col": np.array([0], np.int32), "val": np.ones(1)}, "smoother": np.ones(1)}
    owner = level if name in level else level["a"]
    owner[name] = owner[name].astype(dtype)
    with pytest.raises(ValueError, match="exact dtype"):
        cuda_binding("_gpu_resident_amg").Resident([level], np.ones((1, 1)))


@pytest.mark.parametrize("integer, real, boolean", [
    (1, 1.0, False),
    (np.int64(1), np.float64(1), True),
])
def test_cuda_hdiv_optional_and_scalar_arguments(integer, real, boolean):
    binding = cuda_binding("_hdiv_cuda")
    floats = np.empty(0, dtype=np.float64)
    integers = np.empty(0, dtype=np.int32)
    # The backend guard runs after argument conversion and before any CUDA work.
    with pytest.raises(ValueError, match="explicit backend"):
        binding._ResidentHDiv.from_flat_charges(
            floats, floats, integers, integers, integers, floats, floats, floats,
            floats, real, integer, integers, integers, floats, integers, integers,
            integers, floats, integers, "dense", None, "cpu", "affine-tet",
            cell_numbers=None, face_numbers=None, curve_gl=None, curve_gw=None,
            cell_mass_rule=None, face_mass_rule=None, hex_rules=None, hex_bands=None,
            host_types=None, mixed_charges=None, image_masks=None, image_signs=None,
            image_rotations=None, periodic_trace=boolean, point_fmm=None,
            aca_partition=None, lattice=None, fp32_pairs=boolean, patch_dofs=None,
        )


@pytest.mark.parametrize("ndof, complex_values, nv", [(1, False, 1), (np.int64(1), True, np.int32(1))])
def test_cuda_fem_optional_and_scalar_arguments(ndof, complex_values, nv):
    binding = cuda_binding("_fem_cuda")
    with pytest.raises(ValueError, match="invalid mesh coordinates"):
        binding.System(ndof, complex_values, [], np.ones(1, np.int32), nv, None)


def test_cuda_fem_accepts_no_mask_and_names_a_wrong_container():
    system = cuda_binding("_fem_cuda").System
    with pytest.raises(ValueError, match="invalid mesh coordinates"):
        system(1, False, [], None, 1, None)
    with pytest.raises(TypeError, match="a group must be a dict"):
        system(1, False, [[]], None, 0, None)


def test_cuda_hdiv_refuses_borrowed_foreign_tensors():
    """Guards: the evaluation groups keep pointers, so only NumPy owners are accepted."""
    material = cuda_binding("_hdiv_cuda")._ResidentBHMaterial
    tables = {"rule": np.ones((1, 4)).__dlpack__()}
    with pytest.raises(ValueError, match="contiguous array rule"):
        material.validate_flat_tables([tables], 1)
