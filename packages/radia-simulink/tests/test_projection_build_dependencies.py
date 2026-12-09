"""Projection headers/libs follow the selected interpreter, not system Netgen."""
from importlib import metadata
import importlib.util
from pathlib import Path
from types import SimpleNamespace
import pytest


def test_projection_dependency_selection_and_identity(tmp_path,monkeypatch):
    path=Path(__file__).resolve().parents[1]/'tools/build_projection_cuda.py'
    spec=importlib.util.spec_from_file_location('projection_build',path)
    module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)
    base=tmp_path/'python';net=tmp_path/'isolated/site-packages/netgen'
    for relative in ('include/Python.h','libs/python312.lib'):
        p=base/relative;p.parent.mkdir(parents=True,exist_ok=True);p.write_bytes(b'python')
    for relative in ('__init__.py','include/nginterface.h','lib/libngsolve.lib','lib/ngcore.lib','lib/nglib.lib'):
        p=net/relative;p.parent.mkdir(parents=True,exist_ok=True);p.write_bytes(b'isolated')
    monkeypatch.setattr(module.sys,'base_prefix',str(base))
    monkeypatch.setattr(module.importlib.util,'find_spec',lambda name:SimpleNamespace(origin=str(net/'__init__.py')))
    fork = {"netgen-mesher-radia": "6.2.2608.post2003", "ngsolve-radia": "6.2.2608.post2003"}

    def version(name):
        if name not in fork:
            raise metadata.PackageNotFoundError(name)
        return fork[name]

    monkeypatch.setattr(metadata, "version", version)
    prefix,selected,identity=module.projection_dependencies()
    assert prefix==base and selected==net
    assert identity['versions'] == fork
    assert str(net/'lib/libngsolve.lib') in identity['native_dependency_sha256']
    assert str(base/'include/Python.h') in identity['native_dependency_sha256']
    (net/'lib/libngsolve.lib').write_bytes(b'changed')
    assert module.projection_dependencies()[2]!=identity
    (net/'lib/nglib.lib').unlink()
    with pytest.raises(FileNotFoundError):module.projection_dependencies()

    fork["ngsolve"] = "6.2.2608"
    with pytest.raises(ImportError, match="requires its exact Netgen/NGSolve fork SDK"):
        module.projection_dependencies()
