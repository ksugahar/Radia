"""Guards: native object ownership and safe legacy integer registry access."""

import gc
import subprocess
import sys
import weakref
from concurrent.futures import ThreadPoolExecutor

import ngsolve as ng
import numpy as np
import pytest

import radia
from radia import _radia_pybind as native


def make_magnet():
    return radia.magnet_box([0, 0, 0], [0.1, 0.1, 0.1], [0, 0, 1e5])


def test_registry_recovers_without_reusing_live_keys():
    original = make_magnet()
    created = None
    try:
        point = [0.2, 0.1, 0.1]
        field = radia.Field(original, "b", point)
        native._test_recover_application()
        created = radia.FilamentCurrent([[0, 0, 0], [0, 0, 1]], 1.0)
        assert native._test_registry_key(created) > native._test_registry_key(original)
        np.testing.assert_array_equal(radia.Field(original, "b", point), field)
    finally:
        del created
        radia._test_delete_registry_object(original)


def test_container_contents_rejects_leaf_without_writing():
    script = '''
import radia
from radia import _radia_pybind as native
leaf = radia.magnet_box([0, 0, 0], [1, 1, 1], [0, 0, 1])
try:
    native._test_native_container_members(leaf)
except RuntimeError as exc:
    assert "Container" in str(exc), str(exc)
else:
    raise AssertionError("The native compound member query accepted a leaf")
empty = native._test_native_compound([])
assert native._test_native_container_members(empty) == []
group = native._test_native_compound([leaf])
assert native._test_native_container_members(group) == [native._test_registry_key(leaf)]
'''
    result = subprocess.run([sys.executable, "-c", script], capture_output=True, text=True, timeout=45)
    assert result.returncode == 0, (result.returncode, result.stdout, result.stderr)


def test_background_callback_releases_native_references():
    def callback(point):
        return (0, 0, 1e-3)

    before = sys.getrefcount(callback)
    ref = weakref.ref(callback)
    source = radia.BackgroundField(callback)
    copy = source.Copy()
    try:
        assert sys.getrefcount(callback) == before + 2
    finally:
        del copy, source
    assert sys.getrefcount(callback) == before
    del callback
    gc.collect()
    assert ref() is None


@pytest.mark.parametrize("construction", ["material", "copy", "filament", "racetrack", "solve"])
def test_hidden_owners_leave_no_registry_entries(construction):
    before = native._test_registry_size()
    keys = []
    try:
        if construction in {"material", "copy", "solve"}:
            magnet = make_magnet()
            keys.append(magnet)
        if construction == "material":
            material = radia.LinearMaterial(2.0)
            group = radia.Compound([magnet])
            keys.extend((material, group))
            group.mat = material
        elif construction == "copy":
            group = radia.Compound([magnet])
            duplicate = group.Copy()
            assert len(duplicate) == 1
            del duplicate, group
        elif construction == "filament":
            filament = radia.FilamentCurrent([[0, 0, 0], [0, 0, 1], [1, 0, 1]], 1.0)
            del filament
        elif construction == "racetrack":
            coil = radia.RacetrackCoil([0, 0, 0], [0.1, 0.2], [0.1, 0.2], 0.1, 4, "man", "x", 1e5)
            del coil
        elif construction == "solve":
            material = radia.LinearMaterial(1.1)
            keys.append(material)
            magnet.mat = material
            # The native route caches the interaction before it rejects
            # mesh-less soft iron. Check ownership on that rejected solve.
            with pytest.raises(RuntimeError, match="Mesh-less soft iron is not a supported solve path"):
                native.Solve(magnet, 1e-6, 200)
    finally:
        for key in reversed(keys):
            radia._test_delete_registry_object(key)
    gc.collect()
    assert native._test_registry_size() == before


def test_generated_contents_are_live_and_repeated_queries_reuse_keys():
    before = native._test_registry_size()
    filament = radia.FilamentCurrent([[0, 0, 0], [0, 0, 1], [1, 0, 1]], 1.0)
    members = []
    try:
        members = native._test_native_container_members(filament)
        assert len(members) == 2
        assert native._test_native_container_members(filament) == members
        for member in members:
            assert np.all(np.isfinite(radia.Field(member, "b", [0.1, 0.2, 0.3])))
    finally:
        for key in reversed(members):
            radia._test_delete_registry_object(key)
        del filament
    assert native._test_registry_size() == before


def test_taskmanager_coefficients_own_deleted_source():
    before = native._test_registry_size()
    key = make_magnet()
    mesh = ng.Mesh(ng.unit_cube.GenerateMesh(maxh=0.35))
    field = radia.FieldCoefficient(key, "b")
    kelvin = radia.KelvinRadiaFluxDensity(key, [3, 3, 3], 1.0)
    expected = ng.Integrate(field[2], mesh), ng.Integrate(kelvin[2], mesh)
    assert native._test_registry_read_excludes_writer(key)
    radia._test_delete_registry_object(key)
    gc.collect()

    def assemble():
        with ng.TaskManager():
            return ng.Integrate(field[2], mesh), ng.Integrate(kelvin[2], mesh)

    with ThreadPoolExecutor(max_workers=1) as executor:
        future = executor.submit(assemble)
        for _ in range(16):
            temporary = make_magnet()
            radia._test_delete_registry_object(temporary)
        actual = future.result(timeout=45)

    np.testing.assert_allclose(actual, expected, rtol=1e-13, atol=0.0)
    del field, kelvin
    gc.collect()
    assert native._test_registry_size() == before
