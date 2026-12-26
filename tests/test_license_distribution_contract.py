"""License metadata and external-runtime distribution boundary, without native builds."""
from email.parser import Parser
from io import StringIO
from pathlib import Path
import tomllib

import pytest
from packaging.licenses import canonicalize_license_expression

ROOT = Path(__file__).resolve().parents[1]
PROJECTS = [ROOT, *sorted((ROOT / "packages").glob("*/pyproject.toml"))]


@pytest.mark.parametrize("project", PROJECTS, ids=lambda p: p.parent.name if p.is_file() else "radia")
def test_distribution_license_metadata(project, monkeypatch):
    # Use the backend's metadata writer and sdist license-file selector only;
    # running setup.py would require native solver/MATLAB release artifacts.
    from setuptools.dist import Distribution
    from setuptools.config.pyprojecttoml import apply_configuration
    from setuptools.command.egg_info import FileList, manifest_maker

    directory = project.parent if project.is_file() else project
    data = tomllib.loads((directory / "pyproject.toml").read_text(encoding="utf-8"))["project"]
    expression = data["license"]
    assert isinstance(expression, str)
    assert canonicalize_license_expression(expression) == expression
    assert "Apache-2.0" in expression and "LicenseRef-Radia" not in expression
    patterns = data["license-files"]
    assert {"LICENSE", "NOTICE", "THIRD_PARTY_NOTICES.md"} <= set(patterns)
    monkeypatch.chdir(directory)
    dist = Distribution({"name": data["name"], "version": data["version"]})
    apply_configuration(dist, directory / "pyproject.toml")
    expected = {str(p.relative_to(directory)).replace("\\", "/") for pattern in patterns for p in directory.glob(pattern) if p.is_file()}
    assert expected
    assert set(dist.metadata.license_files) == expected
    output = StringIO()
    dist.metadata.write_pkg_file(output)
    metadata = Parser().parsestr(output.getvalue())
    assert metadata["License-Expression"] == expression
    assert set(metadata.get_all("License-File")) == expected
    command = manifest_maker(dist)
    command.filelist = FileList()
    command.add_license_files()
    assert set(command.filelist.files) == expected


def test_hddm_wheel_requires_extension_stub_and_licenses():
    from tools.verify_cpu_wheel import verify_hddm_payload

    info = "radia-6.0.0.dist-info/"
    names = {info + "METADATA", info + "licenses/LICENSE-APACHE-2.0",
             info + "licenses/THIRD_PARTY_NOTICES.md",
             info + "licenses/src/cubit_to_netgen/LICENSE", "radia/hddm.pyi", "radia/hddm.pyd"}
    verify_hddm_payload(names, ".pyd")
    for member in names - {info + "METADATA"}:
        with pytest.raises(ValueError, match="Missing HDDM wheel content"):
            verify_hddm_payload(names - {member}, ".pyd")


def test_hddm_notice_covers_the_lgpl_sorting_code_of_metis():
    notice = (ROOT / "THIRD_PARTY_NOTICES.md").read_text(encoding="utf-8")
    for text in ("GKlib/gk_mksort.h", "Copyright (C) 1991, 1992, 1996, 1997, 1999 Free Software Foundation",
                 "LGPL-2.1-or-later", "src/cubit_to_netgen/LICENSE"):
        assert text in notice
    license_text = (ROOT / "src/cubit_to_netgen/LICENSE").read_text(encoding="utf-8")
    assert "GNU LESSER GENERAL PUBLIC LICENSE" in license_text
    assert "Version 2.1, February 1999" in license_text
    assert "END OF TERMS AND CONDITIONS" in license_text
    project = tomllib.loads((ROOT / "pyproject.toml").read_text(encoding="utf-8"))["project"]
    expression = project["license"].split(" AND ")
    assert {"LGPL-2.1-only", "LGPL-2.1-or-later"} <= set(expression), expression


def test_no_external_runtime_dlls_in_package_sources():
    roots = [ROOT / "src", ROOT / "packages"]
    forbidden = ("mkl", "libiomp", "libng", "ngsolve", "netgen", "cudart", "cublas", "cusparse", "cusolver", "cufft", "curand", "nvrtc", "nvjitlink", "cudnn", "nvcuda")
    bad = [p.relative_to(ROOT).as_posix() for root in roots for p in root.rglob("*")
           if p.is_file() and p.suffix.lower() == ".dll" and p.name.lower().startswith(forbidden)]
    assert not bad, bad
