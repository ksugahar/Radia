"""Guards: classic polyhedron H/B at exterior points, including the far switch."""

import ctypes as ct
import json
import sys
from pathlib import Path

import numpy as np
import pytest

import radia
from radia import _radia_pybind


REFERENCE = json.loads(Path(__file__).with_name("classic_polyhedron_reference.json").read_text(encoding="utf-8"))
MAGNET = [200000, -400000, 850000]


def octahedron_fields(case, points):
    """Exercise the public C ABI for a polyhedron outside the Python constructors."""
    lib = ct.CDLL(_radia_pybind.__file__)
    integers, doubles = ct.POINTER(ct.c_int), ct.POINTER(ct.c_double)
    lib.RadObjPolyhdr.argtypes = [integers, doubles, ct.c_int, integers, integers, ct.c_int,
                                 doubles, doubles, doubles, doubles]
    lib.RadFld.argtypes = [doubles, integers, ct.c_int, ct.c_char_p, doubles, ct.c_int]
    lib.RadUtiDel.argtypes = [integers, ct.c_int]

    def doubles_array(values):
        return (ct.c_double*len(values))(*values)

    vertices = doubles_array(np.ravel(case["vertices"]))
    faces = case["faces"]
    flat = np.ravel(faces)+1
    indices = (ct.c_int*len(flat))(*flat)
    sizes = (ct.c_int*len(faces))(*(len(face) for face in faces))
    handle = ct.c_int()
    status = lib.RadObjPolyhdr(ct.byref(handle), vertices, len(case["vertices"]), indices,
                             sizes, len(faces), doubles_array(MAGNET), (ct.c_double*9)(),
                             (ct.c_double*3)(), (ct.c_double*9)())
    assert status <= 0 and handle.value > 0, status
    try:
        fields = []
        for key in (b"H", b"B"):
            coords = doubles_array(points.ravel())
            output = (ct.c_double*points.size)()
            count = ct.c_int()
            status = lib.RadFld(output, ct.byref(count), handle.value, key, coords, len(points))
            assert status <= 0 and count.value == points.size, (key, status, count.value)
            fields.append(np.array(output).reshape(points.shape))
        return fields
    finally:
        deleted = ct.c_int()
        lib.RadUtiDel(ct.byref(deleted), handle.value)


@pytest.mark.parametrize("kind", REFERENCE)
def test_classic_polyhedron_field(kind):
    """Assumes: the 40-digit surface integral regenerated in validation_test/field."""
    case = REFERENCE[kind]
    vertices = np.array(case["vertices"])
    points = np.array([row["point"] for row in case["rows"]])
    expected = np.array([row["field"] for row in case["rows"]])
    scale = np.array([row["scale"] for row in case["rows"]])
    radia.SetLengthRandomization(False)
    try:
        if kind == "Octahedron":
            if sys.platform != "win32":
                pytest.skip("The native polyhedron C ABI is exported by Windows wheels")
            actual, actual_b = octahedron_fields(case, points)
        elif kind == "PrismPair":
            prisms = ([0, 1, 2, 4, 5, 6], [0, 2, 3, 4, 6, 7])
            obj = radia.Compound([radia.Prism(vertices[i].tolist(), MAGNET) for i in prisms])
            box = radia.Hexahedron(vertices.tolist(), MAGNET)
        else:
            obj = getattr(radia, kind)(vertices.tolist(), MAGNET)

        if kind != "Octahedron":
            actual = radia.Field(obj, "H", points)
            actual_b = radia.Field(obj, "B", points)
        normalized_error = np.linalg.norm(actual-expected, axis=1)/scale
        assert np.all(normalized_error <= 1e-10), (kind, points, normalized_error)
        actual_b = actual_b/(4*np.pi*1e-7)
        normalized_error_b = np.linalg.norm(actual_b-expected, axis=1)/scale
        assert np.all(normalized_error_b <= 1e-10), (kind, points, normalized_error_b)
        if kind == "PrismPair":
            error = np.linalg.norm(actual-radia.Field(box, "H", points), axis=1)/scale
            assert np.all(error <= 1e-10), (points, error)
    finally:
        radia.SetLengthRandomization(True)
