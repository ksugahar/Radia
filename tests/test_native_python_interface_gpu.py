"""Guards: Python conversion and ownership at CUDA bindings."""
import sys

import numpy as np
import pytest

from tests.test_native_python_interface import readonly


def cuda_binding(name):
    from radia._gpu import gpu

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

@pytest.mark.skipif(sys.platform != "linux", reason="Linux-only PEEC module")
def test_cuda_hacapk_checks_geometry_before_device_use():
    resident = cuda_binding("_peec_hacapk_cuda").ResidentPEEC
    with pytest.raises(ValueError, match="three-dimensional center"):
        resident([0, 0, 0], [[1, 0, 0]], [1], [1], [1], [1], 8, 1e-6)


@pytest.mark.skipif(sys.platform != "linux", reason="Linux-only PEEC module")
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
    tables = {
        "rule": np.ones((1, 4)).__dlpack__(),
        "reference_shapes": np.ones(1),
        "vertices": np.ones(1),
        "element_class": np.zeros(1, np.int32),
        "element_dofs": np.zeros(1, np.int32),
        "element_points": np.zeros(1, np.int32),
    }
    with pytest.raises(ValueError, match="contiguous array rule"):
        material.validate_flat_tables([tables], 1)


@pytest.mark.parametrize("index", range(4))
@pytest.mark.parametrize("dtype", [np.float32, np.complex128])
def test_cuda_classic_field_rejects_array_conversion(index, dtype):
    classic = cuda_binding("_hdiv_cuda").classic_field
    # The repair table also ensures a pre-fix call stops before device work.
    arrays = [np.zeros((1, 96)), np.zeros((1, 23)), np.zeros(3), np.zeros((1, 3))]
    arrays[index] = arrays[index].astype(dtype)
    with pytest.raises(TypeError, match="incompatible"):
        classic(*arrays, 0)


def test_cuda_flat_charge_diagnostic_rejects_fractional_image_masks():
    diagnostic = cuda_binding("_hdiv_cuda")._diagnostic_flat_charge_entries
    rule = np.zeros((1, 4))
    with pytest.raises(ValueError, match="imageMasks"):
        diagnostic(
            np.zeros(12), np.zeros(9), np.zeros(1, np.int32),
            np.zeros(1, np.int32), np.zeros(3, np.int32),
            rule, rule, rule, rule, 1., np.zeros(1, np.uint64),
            np.zeros(1, np.uint64), "gpu", "affine-tet",
            image_masks=np.array([0.9]), image_signs=np.ones(1),
            image_rotations=np.ones(1, dtype=np.complex128),
        )
