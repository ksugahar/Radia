"""Panel contracts for explicit EM table inputs and its runtime identity."""

import hashlib
import json
from pathlib import Path
import re
import sys

import numpy as np
import pytest
from scipy.special import jv

import radia
from radia.panels import calc_em_table as panel


def _run_table(tmp_path, monkeypatch, *extra):
    output = tmp_path / "table.npz"
    monkeypatch.setattr(sys, "argv", [
        "calc_em_table.py", "--frequency", "10000", "--n-H", "2",
        "--em-table-output", str(output), *extra,
    ])
    panel.Main()
    with np.load(output) as table:
        return dict(table)


def test_cylinder_matches_bessel_solution_and_large_radius_planar_limit(tmp_path, monkeypatch):
    """Guards: the radial cell uses the specified physical radius."""
    options = ("--material", "copper", "--T-grid", "20", "30")
    radius = .001
    table = _run_table(tmp_path, monkeypatch, *options, "--cell-radius-m", str(radius))
    sigma = json.loads(table["meta"].item())["sigma_default"]
    k = np.sqrt(-2j * np.pi * 10000 * (4e-7 * np.pi) * sigma)
    expected = -k / sigma * jv(1, k * radius) / jv(0, k * radius)
    np.testing.assert_allclose(table["Zs_re"] + 1j * table["Zs_im"], expected, rtol=1e-12)
    planar = _run_table(tmp_path, monkeypatch, *options)
    large = _run_table(tmp_path, monkeypatch, *options, "--cell-radius-m", "100")
    for component in ("Zs_re", "Zs_im"):
        np.testing.assert_allclose(large[component], planar[component], rtol=1e-5)


def test_explicit_grid_file_preserves_breakpoints(tmp_path, monkeypatch):
    """Guards: nonuniform temperature breakpoints survive the stored table."""
    grid = [20., 26., 41.]
    temperature_file = tmp_path / "grid.json"
    temperature_file.write_text(json.dumps(grid), encoding="utf-8")
    result = _run_table(tmp_path, monkeypatch, "--material", "copper",
                        "--T-grid-file", str(temperature_file))
    np.testing.assert_equal(result["T_grid"], grid)


@pytest.mark.parametrize("suffix, content", [("csv", "20,1\n40,0\n"),
                                             ("json", "[[20, 1], [40, 0]]")])
def test_tabulated_factor_scales_magnetic_bh_and_rejects_extrapolation(
        tmp_path, monkeypatch, capsys, suffix, content):
    """Guards: both table input formats interpolate within their declared interval."""
    curve = tmp_path / f"f.{suffix}"
    curve.write_text(content, encoding="utf-8")
    options = ("--material", "steel", "--cell-radius-m", ".001", "--f-T-curve", str(curve))
    result = _run_table(tmp_path, monkeypatch, *options, "--T-grid", "20", "30", "40")
    assert json.loads(result["meta"].item())["f_T_grid"] == [1., .5, 0.]
    assert np.all(np.diff(result["Zs_im"], axis=1) < 0)
    with pytest.raises(SystemExit, match="1"):
        _run_table(tmp_path, monkeypatch, *options, "--T-grid", "19", "40")
    assert "outside --f-T-curve range" in capsys.readouterr().err


def test_reference_temperature_is_in_the_table_cli_help(monkeypatch, capsys):
    """Guards: measured B-H and the factor's normalization share a temperature."""
    monkeypatch.setattr(sys, "argv", ["calc_em_table.py", "--help"])
    with pytest.raises(SystemExit, match="0"):
        panel.Main()
    help_text = " ".join(capsys.readouterr().out.split())
    assert "Normalize f(T) to 1 at the B-H curve's measurement temperature." in help_text


def test_table_result_identifies_imported_radia(tmp_path, monkeypatch, capsys):
    """Guards: serialized results identify the runtime artifact, rather than version alone."""
    _run_table(tmp_path, monkeypatch, "--material", "copper", "--T-grid", "20", "30")
    result = json.loads(capsys.readouterr().out.splitlines()[-1])
    assert Path(result["radia_file"]) == Path(radia.__file__).resolve()
    assert "radia_source_sha" in result
    digest = result["radia_artifact_sha256"]
    assert re.fullmatch(r"[0-9a-f]{64}", digest)
    if result["radia_artifact_kind"] == "extension":
        with Path(radia._radia_pybind.__file__).open("rb") as stream:
            assert digest == hashlib.file_digest(stream, "sha256").hexdigest()
    else:
        assert result["radia_artifact_kind"] == "wheel"
