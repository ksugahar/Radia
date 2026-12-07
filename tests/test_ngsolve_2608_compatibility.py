"""Fast ABI and functional contract for the pinned NGSolve/Netgen runtime."""

from __future__ import annotations

import ast
import importlib.metadata
import json
import os
import importlib.util
import sys
import tomllib
from pathlib import Path

import numpy as np
import pytest
from netgen.meshing import (
    EdgeDescriptor,
    Element1D,
    Element2D,
    FaceDescriptor,
    MeshPoint,
    Pnt,
)
from netgen.meshing import (
    Mesh as NetgenMesh,
)

ng = pytest.importorskip("ngsolve")
_mesh_helpers = pytest.importorskip("ngsolve.meshes")
MakeStructured2DMesh = _mesh_helpers.MakeStructured2DMesh
MakeStructured3DMesh = _mesh_helpers.MakeStructured3DMesh

from radia.mesh_curve import straight_curve_order

ROOT = Path(__file__).resolve().parents[1]
PINNED_VERSION = "6.2.2608"
FORK_LOCK = json.loads((ROOT / "tools" / "ci_fork_wheels.json").read_text(encoding="utf-8"))


def _dependencies(path: Path) -> set[str]:
    project = tomllib.loads(path.read_text(encoding="utf-8"))["project"]
    return set(project["dependencies"])


def test_ngsolve_netgen_runtime_matches_radia_exact_package_pins():
    from packaging.requirements import Requirement
    from radia._fe_sdk_identity import FLOW2_INTEL_VERSIONS, SERIES_VERSIONS, verify_fork_distributions

    names = {"ngsolve-radia", "netgen-mesher-radia"}
    pins = {req.name: str(req.specifier) for req in map(Requirement, _dependencies(ROOT / "pyproject.toml"))
            if req.name in names}
    installed = verify_fork_distributions()
    assert set(pins) == names
    if all(installed[name] == SERIES_VERSIONS[name] for name in names):
        assert ng.__version__.endswith("-g847d1dbf3")
        return
    if all(installed[name] == FLOW2_INTEL_VERSIONS[name] for name in names):
        assert ng.__version__.endswith("-gbb4606dff")
        return
    if installed["ngsolve-radia"].startswith("6.2.2608+radia."):
        assert ng.__version__.endswith("-g" + FORK_LOCK["sources"]["ngsolve"][:9])
        return
    for name in names:
        assert pins[name] == "==" + installed[name]
        assert installed[name] == FORK_LOCK["wheels"][name]["version"]
    assert ng.__version__.endswith("-g" + FORK_LOCK["sources"]["ngsolve"][:9])


@pytest.mark.parametrize(
    ("system", "machine", "netgen", "ngsolve", "upstream", "allowed"),
    [
        ("win32", "AMD64", "post2000", "post2000", None, True),
        ("win32", "AMD64", "post140.dev0", "post523.dev0", None, True),
        ("linux", "x86_64", "post140.dev0", "post523.dev0", None, True),
        ("linux", "x86_64", "post2000", "post523.dev0", None, False),
        ("linux", "x86_64", "post2000", "post2000", None, True),
        ("linux", "x86_64", "post2001", "post2001", None, True),
        ("linux", "x86_64", "post2000", "post2001", None, False),
        ("linux", "x86_64", "+radia.e7309812", "+radia.0e9c9710e.cpu", None, True),
        ("linux", "aarch64", "+radia.e7309812", "+radia.0e9c9710e.cuda", None, True),
        ("linux", "aarch64", "+radia.e7309812", "+radia.0e9c9710e.cpu", None, False),
        ("linux", "aarch64", "post2000", "post2000", None, True),
        ("linux", "aarch64", "post137", "post493", None, False),
        ("linux", "x86_64", "post2000", "+radia.0e9c9710e.cpu", None, False),
        ("win32", "AMD64", "+radia.e7309812", "+radia.0e9c9710e.cuda", None, False),
        ("win32", "AMD64", "post2000", "post2000", "6.2.2608", False),
    ],
)
def test_r18_distribution_guard_checks_platform_and_complete_pairs(
    monkeypatch, system, machine, netgen, ngsolve, upstream, allowed
):
    from radia import _fe_sdk_identity as identity

    def full_version(suffix):
        return "6.2.2608" + ("." if suffix.startswith("post") else "") + suffix

    installed = {
        "netgen-mesher-radia": full_version(netgen),
        "ngsolve-radia": full_version(ngsolve),
        "ngsolve": upstream,
    }
    monkeypatch.setattr(identity, "sys", type("Runtime", (), {"platform": system}))
    monkeypatch.setattr(identity.platform, "machine", lambda: machine)
    monkeypatch.setattr(identity, "installed_version", installed.get)
    if allowed:
        assert identity.verify_fork_distributions()["ngsolve-radia"] == installed["ngsolve-radia"]
    else:
        with pytest.raises(ImportError, match="Expected .*; found"):
            identity.verify_fork_distributions()


def test_radia_dependencies_match_ci_wheel_lock():
    from packaging.requirements import Requirement

    names = {"ngsolve-radia", "netgen-mesher-radia"}
    pins = {req.name: str(req.specifier)
            for req in map(Requirement, _dependencies(ROOT / "pyproject.toml"))
            if req.name in names}
    assert pins == {name: "==" + FORK_LOCK["wheels"][name]["version"] for name in names}


def test_self_hosted_ci_keeps_the_ngsolve_abi_in_a_run_local_environment():
    workflow = (ROOT / ".github" / "workflows" / "build-test.yml").read_text(
        encoding="utf-8"
    )
    assert "Create isolated NGSolve environment" in workflow
    assert "-m venv $venv" in workflow
    assert "--system-site-packages" not in workflow
    assert "RADIA_CI_VENV=" in workflow
    assert "NGSOLVE_DIR=" in workflow
    assert "Netgen_DIR=" in workflow
    assert "tools/verify_public_fe_sdk.py install" in workflow
    assert "tools/verify_public_fe_sdk.py verify" in workflow
    assert "Get-Command git -ErrorAction Stop" in workflow
    assert "RADIA_CI_GIT_DIR=$gitDir" in workflow
    assert '$env:PATH = "$env:RADIA_CI_GIT_DIR;$env:PATH"' in workflow
    assert "git is absent from pytest PATH" in workflow
    assert "git --version" in workflow
    assert "shutil.which('git')" in workflow
    assert "[Text.UTF8Encoding]::new($false)" in workflow


def test_build_scripts_resolve_netgen_from_the_active_python_environment():
    for relative in ("Build.ps1",):
        script = (ROOT / relative).read_text(encoding="utf-8")
        assert "Get-Command python -ErrorAction" in script, relative
        assert "import netgen" in script, relative
        assert "netgen.__file__" in script, relative
        assert "-DPython3_EXECUTABLE=" in script, relative
        assert "-Dpybind11_DIR=" in script, relative
        assert (
            "C:\\Program Files\\Python312\\Lib\\site-packages\\netgen"
            not in script
        ), relative

    # Every CMake configure carries the one shared binding to the active interpreter;
    # the Cubit plugin is configured by packages/radia-mcp/native/cubit_to_vol_export/build.py.
    build_script = (ROOT / "Build.ps1").read_text(encoding="utf-8")
    binding = next(line for line in build_script.splitlines() if line.startswith("$PythonCMakeArgs = "))
    assert '-DPython3_EXECUTABLE=`"$PythonExecutable`"' in binding, binding
    assert '-Dpybind11_DIR=`"$Pybind11CMakeDir`"' in binding, binding
    assert build_script.count("-DPython3_EXECUTABLE=") == 1, "Python binding must stay in $PythonCMakeArgs"
    configures = [chunk.split("\nif errorlevel", 1)[0] for chunk in build_script.split('"$CMAKE_EXE" ')[1:]
                  if not chunk.startswith("--build")]
    assert configures, "Build.ps1 has no CMake configure"
    missing = [chunk.splitlines()[0] for chunk in configures if "$PythonCMakeArgs" not in chunk]
    assert missing == [], missing

    cmake = (ROOT / "CMakeLists.txt").read_text(encoding="utf-8")
    assert "pybind11.get_cmake_dir()" in cmake
    assert "set(pybind11_DIR ${PYTHON_SITE_PACKAGES}" not in cmake
    # CPU execution is pybind11. Its NGSolve-bundled headers must precede
    # the system pybind11 headers. Start after the MATLAB SDK oracle branch,
    # which configures a different header path on the same target.
    cpu_link = "else()\n    target_link_libraries(_radia_pybind PRIVATE radia_core)\nendif()"
    assert cmake.count(cpu_link) == 1
    cpu_setup = cmake.split(cpu_link, 1)[1]
    marker = "target_include_directories(_radia_pybind BEFORE PRIVATE"
    assert cpu_setup.count(marker) == 1
    cpu_includes = cpu_setup.split(marker, 1)[1].split(")", 1)[0]
    assert cpu_includes.split() == [
        "${NGSOLVE_BUNDLED_INC}", "${NGSOLVE_COMPAT_INC}",
        "${Netgen_INCLUDE_DIRS}", "${NGSolve_INCLUDE_DIRS}",
    ]
    assert 'set(NGSOLVE_BUNDLED_INC "${_NETGEN_PKG_DIR}/include")' in cmake


# Deprecated in 2606 and removed from ngsolve.bem in 2607.
RETIRED_BEM_OPERATORS = frozenset(
    {
        "SingleLayerPotentialOperator",
        "DoubleLayerPotentialOperator",
        "HypersingularOperator",
        "HelmholtzSingleLayerPotentialOperator",
        "HelmholtzDoubleLayerPotentialOperator",
        "HelmholtzCombinedFieldOperator",
        "HelmholtzHypersingularOperator",
        "MaxwellSingleLayerPotentialOperator",
        "MaxwellSingleLayerPotentialOperatorCurl",
        "MaxwellDoubleLayerPotentialOperator",
    }
)


def test_production_bem_uses_current_variational_operator_api():
    offenders = []
    roots = (
        ROOT / "src" / "radia",
        ROOT / "packages" / "radia-mcp" / "src" / "radia_mcp",
    )
    for path in sorted(path for root in roots for path in root.rglob("*.py")):
        # A few generated MATLAB COM helper modules retain a UTF-8 BOM.
        # Python's file loader accepts it, so this source audit must too.
        tree = ast.parse(path.read_text(encoding="utf-8-sig"))
        for node in ast.walk(tree):
            if isinstance(node, ast.ImportFrom) and node.module == "ngsolve.bem":
                names = {alias.name for alias in node.names}
            elif isinstance(node, ast.Attribute):
                names = {node.attr}
            else:
                continue
            for name in sorted(names & RETIRED_BEM_OPERATORS):
                offenders.append(f"{path.relative_to(ROOT)}:{node.lineno}: {name}")
    assert not offenders, "\n".join(offenders)
    for relative in ("src/radia/ngsbem_eddy.py", "src/radia/ngsbem_peec.py"):
        assert "LaplaceSL" in (ROOT / relative).read_text(encoding="utf-8"), relative


@pytest.mark.parametrize(
    ("family", "mesh_kwargs", "expected_types"),
    [
        ("TET", {"hexes": False, "prism": False}, {"ET.TET"}),
        ("HEX", {"hexes": True, "prism": False}, {"ET.HEX"}),
        ("WEDGE", {"hexes": False, "prism": True}, {"ET.PRISM"}),
    ],
)
def test_supported_hdiv_order2_spaces_assemble_and_reproduce_constants(
    family, mesh_kwargs, expected_types
):
    mesh = MakeStructured3DMesh(nx=1, ny=1, nz=1, **mesh_kwargs)
    assert {str(element.type) for element in mesh.Elements(ng.VOL)} == expected_types

    with ng.TaskManager():
        space = ng.HDiv(mesh, order=2)
        trial, test = space.TnT()
        mass = ng.BilinearForm(ng.InnerProduct(trial, test) * ng.dx).Assemble()
        assert mass.mat.height == space.ndof > 0, family

        target = ng.CoefficientFunction((1.0, 2.0, 3.0))
        field = ng.GridFunction(space)
        field.Set(target)
        error2 = float(
            ng.Integrate(ng.InnerProduct(field - target, field - target), mesh)
        )
    assert np.isfinite(error2)
    assert error2 < 1e-24, (family, error2)


def test_upstream_hdiv_pyramid_passes_the_existing_functional_probe():
    module_path = ROOT / "tools" / "probe_hdiv_pyramid.py"
    spec = importlib.util.spec_from_file_location("probe_hdiv_pyramid", module_path)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)

    result = module.probe()
    assert result["ngsolve_version"] == ng.__version__
    assert result["detail"]["mesh_valid_h1"] is True
    assert result["verdict"] == "IMPLEMENTED", result
    assert result["detail"]["const_field_L2err"] < module.TOL_CONST_REPRO
    # This upstream check does not enable Radia pyramid charge-Gram support.


@pytest.mark.parametrize(
    ("family", "factory"),
    [
        ("QUAD", lambda: MakeStructured2DMesh(quads=True, nx=1, ny=1)),
        ("HEX", lambda: MakeStructured3DMesh(hexes=True, nx=1, ny=1, nz=1)),
        (
            "WEDGE",
            lambda: MakeStructured3DMesh(
                hexes=False, prism=True, nx=1, ny=1, nz=1
            ),
        ),
    ],
)
def test_programmatic_structured_meshes_are_curve_safe(family, factory):
    mesh = factory()
    straight_curve_order(mesh, 2)
    assert mesh.GetCurveOrder() == 2, family
    assert mesh.ngmesh.EdgeDescriptors(), family


def test_programmatic_2d_mesh_has_edge_descriptors_before_vol_save(tmp_path):
    mesh = NetgenMesh(dim=2)
    mesh.SetMaterial(1, "domain")
    mesh.Add(FaceDescriptor(surfnr=1, domin=0, bc=1))
    mesh.SetBCName(0, "outer")
    # SetBCName now creates the 2D edge descriptor; adding another duplicates it.
    assert len(mesh.EdgeDescriptors()) == 1
    assert mesh.EdgeDescriptors()[0].name == "outer"

    points = [
        mesh.Add(MeshPoint(Pnt(x, y, 0.0)))
        for x, y in ((0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0))
    ]
    mesh.Add(Element2D(1, points))
    for first, second in ((0, 1), (1, 2), (2, 3), (3, 0)):
        mesh.Add(Element1D([points[first], points[second]], index=1))

    path = tmp_path / "ngsolve_edge_descriptor.vol"
    mesh.Save(str(path))
    loaded = ng.Mesh(str(path))
    assert loaded.GetMaterials() == ("domain",)
    assert loaded.GetBoundaries() == ("outer",)
