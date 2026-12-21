import re
from pathlib import Path

import pytest

from radia_mcp.radia_ngsolve.knowledge.taskmanager import TASKMANAGER_COMMON_MISTAKES


@pytest.fixture
def cache_example():
    ngsolve = pytest.importorskip("ngsolve")
    ngsolve.SetNumThreads(1)
    code = next(
        block for block in re.findall(r"```python\n(.*?)```", TASKMANAGER_COMMON_MISTAKES, re.S)
        if "def load_mesh(" in block
    )
    namespace = {}
    exec(code.split("\nwith ngsolve.TaskManager():")[0], namespace)
    def load(vol, cache):
        with ngsolve.TaskManager():
            return namespace["load_mesh"](vol, cache)

    return load, namespace


def _write_mesh(vol, *, maxh=1, periodic=False):
    import ngsolve
    from netgen.occ import Box, OCCGeometry, X

    box = Box((0, 0, 0), (1, 1, 1))
    box.mat("bulk")
    box.faces.name = "outer"
    if periodic:
        box.faces.Min(X).Identify(box.faces.Max(X), "periodic")
    OCCGeometry(box).GenerateMesh(maxh=maxh).Save(str(vol))
    with ngsolve.TaskManager():
        mesh = ngsolve.Mesh(str(vol)).ngmesh
    if periodic:
        assert mesh.GetIdentifications()
    return mesh


def _mesh_data(mesh):
    return (
        [tuple(point.p) for point in mesh.Points()],
        [[(element.index, tuple(v.nr for v in element.vertices)) for element in elements]
         for elements in (mesh.Elements2D(), mesh.Elements3D())],
        [mesh.GetRegionNames(dim=dim) for dim in (2, 3)],
        mesh.GetIdentifications(),
    )


@pytest.mark.parametrize("periodic", [False, True])
def test_mesh_cache_preserves_mesh(cache_example, tmp_path, periodic):
    load, namespace = cache_example
    vol = tmp_path / "mesh.vol"
    cache = tmp_path / "cache"
    source = _write_mesh(vol, periodic=periodic)
    assert _mesh_data(load(vol, cache).ngmesh) == _mesh_data(source)
    assert len(list(cache.iterdir())) == 1
    from netgen.meshing import Mesh

    class UnexpectedDirectLoad:
        def __init__(self):
            pytest.fail("The example tried to load the source on a cache hit")

    namespace["NetgenMesh"] = UnexpectedDirectLoad
    try:
        assert _mesh_data(load(vol, cache).ngmesh) == _mesh_data(source)
    finally:
        namespace["NetgenMesh"] = Mesh


def test_changed_vol_gets_another_cache_file(cache_example, tmp_path):
    load, _ = cache_example
    vol = tmp_path / "mesh.vol"
    cache = tmp_path / "cache"
    _write_mesh(vol)
    load(vol, cache)
    original, = cache.iterdir()
    source = _write_mesh(vol, maxh=0.4)
    assert _mesh_data(load(vol, cache).ngmesh) == _mesh_data(source)
    assert original.is_file()
    assert len(list(cache.iterdir())) == 2


def test_cache_replace_permission_error_cleans_temporary_file(cache_example, tmp_path, monkeypatch):
    load, _ = cache_example
    vol = tmp_path / "mesh.vol"
    cache = tmp_path / "cache"
    source = _write_mesh(vol)

    def deny_replace(temporary, target):
        assert Path(temporary).parent == Path(target).parent == cache
        assert Path(temporary).is_file()
        raise PermissionError("cache target is open")

    monkeypatch.setattr("os.replace", deny_replace)
    assert _mesh_data(load(vol, cache).ngmesh) == _mesh_data(source)
    assert list(cache.iterdir()) == []
