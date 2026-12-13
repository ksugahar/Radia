"""Guards: the Cubit converter writes and protects versioned VOL provenance.

Assumes: Cubit and Netgen conversion are mocked.
"""

from hashlib import sha256
import importlib
import json
from math import cos, pi, sin
from pathlib import Path
from types import ModuleType, SimpleNamespace
import sys

import pytest


@pytest.fixture
def converter(monkeypatch):
    netgen = ModuleType("netgen")
    meshing = ModuleType("netgen.meshing")
    meshing.AttachCallbackGeometry = None
    meshing.SetCurveSegmentParameters = None
    netgen.meshing = meshing
    monkeypatch.setitem(sys.modules, "netgen", netgen)
    monkeypatch.setitem(sys.modules, "netgen.meshing", meshing)
    # The provenance contract is independent of the native Radia solver.
    package = ModuleType("_provenance_radia")
    package.__path__ = [str(Path(__file__).resolve().parents[1] / "src/radia")]
    monkeypatch.setitem(sys.modules, package.__name__, package)
    module = importlib.import_module(f"{package.__name__}.cubit_to_netgen")
    monkeypatch.setattr(module, "_converter_identity", lambda: {"version": "1.0", "git_sha": None})
    monkeypatch.setattr(module, "version", lambda name: "2.0")
    return module


@pytest.mark.parametrize(("order", "refit"), [(2, None), (3, False), (3, True)])
@pytest.mark.parametrize("journal_bytes", [
    pytest.param(b"reset\nmesh volume 1", id="ascii"),
    pytest.param(b"## Running 12/13/2026 05:26:35 \x8c\xdf\x8c\xe3\nreset", id="localized-header"),
])
def test_converter_writes_versioned_provenance(tmp_path, monkeypatch, converter, order, refit, journal_bytes):
    source = tmp_path / "source.cub5"
    source.write_bytes(b"synthetic model")
    out = tmp_path / "mesh.vol"
    opened = []
    monkeypatch.setattr(converter, "_current_cubit", lambda: SimpleNamespace(
        cmd=lambda command: opened.append(command) or True,
        get_cubfile_journal=lambda: journal_bytes.decode("utf-8", "surrogateescape").split("\n"),
        get_version=lambda: "2026.8",
    ))
    fake_mesh = SimpleNamespace(
        Save=lambda path: Path(path).write_bytes(b"mesh archive"),
        Curve=lambda degree: None,
        GeometricRefit=lambda: {"passes": 1},
    )

    def build(degree, *options, refit):
        report = converter._curve(fake_mesh, degree, lambda mesh, order: None, refit=refit)
        return fake_mesh, {
            "order": degree, "n_elements": 1, "n_points": 4,
            "boundaries": {"wall": 6.0}, "curving": {"refit": report},
        }

    monkeypatch.setattr(converter, "BuildWithMetadata", build)
    options = {} if refit is None else {"refit": refit}
    receipt = converter.Save(source, out, order=order, **options)
    assert receipt["curving"]["refit"] == ({"passes": 1} if refit else {})
    assert opened == [f'open "{source.as_posix()}"']
    assert json.loads((tmp_path / "mesh.vol.json").read_text(encoding="utf-8")) == receipt
    assert receipt["n_elements"] == 1 and receipt["boundaries"] == {"wall": 6.0}
    provenance = receipt["provenance"]
    assert provenance == {
        "schema": "radia.cubit-vol.v1",
        "cub5_sha256": sha256(b"synthetic model").hexdigest(),
        "journal_commands_sha256": sha256(journal_bytes).hexdigest(),
        "cubit_version": "2026.8",
        "platform": {"os": converter.platform.system(), "machine": converter.platform.machine()},
        "python_version": converter.platform.python_version(),
        "converter": {"version": "1.0", "git_sha": None},
        "fork": {"netgen-mesher-radia": "2.0", "ngsolve-radia": "2.0"},
        "options": {"order": order, "refit": bool(refit), "periodic": None,
                    "kelvin_translation": None, "kelvin_match": None},
        "vol_sha256": sha256(b"mesh archive").hexdigest(),
    }
    with pytest.raises(FileExistsError):
        converter.Save(source, out, order=order, **options)
    assert len(opened) == 1

@pytest.mark.parametrize("entry", ["Build", "BuildWithMetadata", "Save", "Curve"])
@pytest.mark.parametrize(("order", "options"), [(3, {}), (2, {"refit": True})])
def test_invalid_refit_choice_fails_before_cubit_access(converter, entry, order, options):
    args = {"Save": ("missing.cub5", "mesh.vol"), "Curve": (None,)}.get(entry, ())
    with pytest.raises(ValueError, match="refit"):
        getattr(converter, entry)(*args, order=order, **options)


def test_trimmed_sphere_uses_parameter_seam(converter, monkeypatch):
    """Guards: a spherical patch can wrap in longitude without being a closed face."""
    monkeypatch.setattr(converter, "_current_cubit", lambda: SimpleNamespace(
        is_periodic=lambda entity, ident: False,
    ))
    surface = SimpleNamespace(
        get_param_range_U=lambda: (0, pi / 2),
        get_param_range_V=lambda: (-pi, pi),
        position_from_u_v=lambda u, v: (cos(u) * cos(v), cos(u) * sin(v), sin(u)),
    )
    periods, _ = converter._measure_periods(10, surface)
    assert periods == (0, 2 * pi)
