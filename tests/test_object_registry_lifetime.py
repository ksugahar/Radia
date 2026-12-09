"""Guards: native object ownership and safe legacy integer registry access."""

import gc
import math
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
    return radia.ObjRecMag([0, 0, 0], [0.1, 0.1, 0.1], [0, 0, 1e5])


def test_registry_recovers_without_reusing_live_keys():
    original = make_magnet()
    created = None
    try:
        point = [0.2, 0.1, 0.1]
        field = radia.Field(original, "b", point)
        native._test_recover_application()
        created = radia.ObjFlmCur([[0, 0, 0], [0, 0, 1]], 1.0)
        assert created > original, (created, original)
        np.testing.assert_array_equal(radia.Field(original, "b", point), field)
    finally:
        if created is not None:
            radia.UtiDel(created)
        radia.UtiDel(original)


def test_container_contents_rejects_leaf_without_writing():
    script = '''
import radia
leaf = radia.ObjRecMag([0, 0, 0], [1, 1, 1], [0, 0, 1])
try:
    radia.ObjCntStuf(leaf)
except RuntimeError as exc:
    assert "Container" in str(exc), str(exc)
else:
    raise AssertionError("ObjCntStuf accepted a leaf")
empty = radia.ObjCnt([])
assert radia.ObjCntStuf(empty) == []
group = radia.ObjCnt([leaf])
assert radia.ObjCntStuf(group) == [leaf]
'''
    result = subprocess.run([sys.executable, "-c", script], capture_output=True, text=True, timeout=45)
    assert result.returncode == 0, (result.returncode, result.stdout, result.stderr)


def test_background_callback_releases_native_references():
    def callback(point):
        return (0, 0, 1e-3)

    before = sys.getrefcount(callback)
    ref = weakref.ref(callback)
    source = radia.ObjBckg(callback)
    copy = radia.ObjDpl(source)
    try:
        assert sys.getrefcount(callback) == before + 2
    finally:
        radia.UtiDel(copy)
        radia.UtiDel(source)
    assert sys.getrefcount(callback) == before
    del callback
    gc.collect()
    assert ref() is None


@pytest.mark.parametrize("construction", ["material", "copy", "filament", "racetrack", "symmetry", "solve"])
def test_hidden_owners_leave_no_registry_entries(construction):
    before = native._test_registry_size()
    keys = []
    try:
        if construction in {"material", "copy", "solve"}:
            magnet = make_magnet()
            keys.append(magnet)
        if construction == "material":
            material = radia.MatLin(2.0)
            group = radia.ObjCnt([magnet])
            keys.extend((material, group))
            radia.MatApl(group, material)
        elif construction == "copy":
            group = radia.ObjCnt([magnet])
            keys.append(group)
            keys.append(radia.ObjDpl(group))
        elif construction == "filament":
            keys.append(radia.ObjFlmCur([[0, 0, 0], [0, 0, 1], [1, 0, 1]], 1.0))
        elif construction == "racetrack":
            keys.append(radia.ObjRaceTrk([0, 0, 0], [0.1, 0.2], [0.1, 0.2], 0.1, 4, "man", "x", 1e5))
        elif construction == "symmetry":
            profile = [[0.2, 0.0], [0.3, 0.0], [0.3, 0.1], [0.2, 0.1]]
            keys.append(radia.ObjArcPgnMag([0, 0], "z", profile, [0, math.pi / 4], 4,
                                         "nosym", [0, 0, 1e5]))
        elif construction == "solve":
            material = radia.MatLin(1.1)
            keys.append(material)
            radia.MatApl(magnet, material)
            # The native route caches the interaction before it rejects
            # mesh-less soft iron. Check ownership on that rejected solve.
            with pytest.raises(RuntimeError, match="Mesh-less soft iron is not a supported solve path"):
                native.Solve(magnet, 1e-6, 200)
    finally:
        for key in reversed(keys):
            radia.UtiDel(key)
    gc.collect()
    assert native._test_registry_size() == before


def test_generated_contents_are_live_and_repeated_queries_reuse_keys():
    before = native._test_registry_size()
    filament = radia.ObjFlmCur([[0, 0, 0], [0, 0, 1], [1, 0, 1]], 1.0)
    members = []
    try:
        members = radia.ObjCntStuf(filament)
        assert len(members) == 2
        assert radia.ObjCntStuf(filament) == members
        for member in members:
            assert np.all(np.isfinite(radia.Field(member, "b", [0.1, 0.2, 0.3])))
    finally:
        for key in reversed(members):
            radia.UtiDel(key)
        radia.UtiDel(filament)
    assert native._test_registry_size() == before


def test_taskmanager_coefficients_own_deleted_source():
    before = native._test_registry_size()
    key = make_magnet()
    mesh = ng.Mesh(ng.unit_cube.GenerateMesh(maxh=0.35))
    field = radia.FieldCoefficient(key, "b")
    kelvin = radia.KelvinRadiaFluxDensity(key, [3, 3, 3], 1.0)
    expected = ng.Integrate(field[2], mesh), ng.Integrate(kelvin[2], mesh)
    assert native._test_registry_read_excludes_writer(key)
    radia.UtiDel(key)
    gc.collect()

    def assemble():
        with ng.TaskManager():
            return ng.Integrate(field[2], mesh), ng.Integrate(kelvin[2], mesh)

    with ThreadPoolExecutor(max_workers=1) as executor:
        future = executor.submit(assemble)
        for _ in range(16):
            temporary = make_magnet()
            radia.UtiDel(temporary)
        actual = future.result(timeout=45)

    np.testing.assert_allclose(actual, expected, rtol=1e-13, atol=0.0)
    del field, kelvin
    gc.collect()
    assert native._test_registry_size() == before
