"""Behavioral contracts for the IH inductance and EM-table CLI panels."""

import hashlib
import json
from pathlib import Path
import re
import sys

import numpy as np
import pytest
from scipy.special import jv

import radia
from radia.panels import calc_em_table, calc_inductance


def test_help_renders_without_argparse_percent_interpolation_failure():
    help_text = calc_inductance.BuildArgumentParser().format_help()

    # argparse rewraps help at the terminal width, so the phrase may be
    # split after the space or after the hyphen.  Matching the literal
    # substring made this test depend on how many options precede it.
    assert re.search(r"\+25-30%\s+over-\s*estimate", help_text)
    assert "--wp-loop-dof" in help_text


def test_strong_esim_rejected_before_coil_solve(monkeypatch):
    args = calc_inductance.BuildArgumentParser().parse_args([
        '--coil-solver','peec','--frequency','1000','--sigma','5.8e7',
        '--coil-step','not-read.step','--vol','not-read.vol',
        '--coupling-mode','strong','--impedance-model','esim'])
    monkeypatch.setattr(calc_inductance, '_solve_coil_peec',
                        lambda *_: (_ for _ in ()).throw(AssertionError('coil accessed')))
    result = calc_inductance.RunInductance(args)
    assert result['status'] == 'error'
    assert 'Strong nonlinear ESIM requires --esim-per-panel' in result['error']


def test_sibc_esim_per_panel_rejected_before_coil_solve(monkeypatch):
    args = calc_inductance.BuildArgumentParser().parse_args([
        '--coil-solver','peec','--frequency','1000','--sigma','5.8e7',
        '--coil-step','not-read.step','--vol','not-read.vol',
        '--impedance-model','sibc','--esim-per-panel'])
    monkeypatch.setattr(calc_inductance, '_solve_coil_peec',
                        lambda *_: (_ for _ in ()).throw(AssertionError('coil accessed')))
    result = calc_inductance.RunInductance(args)
    assert result['status'] == 'error'
    assert '--esim-per-panel requires --impedance-model esim' in result['error']


@pytest.mark.parametrize('extra', [[], ['--esim-per-panel', '--h1-order', '2'],
                                  ['--esim-per-panel', '--coupling-mode', 'strong']])
def test_panel_acceleration_rejected_on_unsupported_path_before_coil(monkeypatch, extra):
    args = calc_inductance.BuildArgumentParser().parse_args([
        '--coil-solver', 'peec', '--frequency', '1000', '--sigma', '5.8e7',
        '--coil-step', 'not-read.step', '--vol', 'not-read.vol',
        '--impedance-model', 'esim', '--esim-panel-evaluator', 'table', *extra])
    monkeypatch.setattr(calc_inductance, '_solve_coil_peec',
                        lambda *_: (_ for _ in ()).throw(AssertionError('coil accessed')))
    result = calc_inductance.RunInductance(args)
    assert result['status'] == 'error'
    if not extra:
        expected = '--esim-panel-evaluator requires --esim-per-panel'
    elif '--coupling-mode' in extra:
        expected = 'Strong per-panel ESIM requires a B-H file'
    else:
        expected = 'requires P1 per-panel ESIM with a workpiece'
    assert expected in result['error']

@pytest.mark.parametrize(("solver", "input_flag", "entry"), [
    ("peec", "--coil-step", "_solve_coil_peec"),
    ("bem-a", "--coil-vol", "_solve_coil_bem_a"),
    ("fin-surface", "--coil-step", "_solve_coil_fin_surface"),
])
def test_prima_order_rejected_before_non_fin_volume_solve(monkeypatch, solver, input_flag, entry):
    """Guards: explicit PRIMA requests are rejected before an incompatible coil solve."""
    args = calc_inductance.BuildArgumentParser().parse_args([
        "--coil-solver", solver, "--frequency", "222000", input_flag, "not-read",
        "--fin-prima-order", "14",
    ])

    def unexpected_solve(*args, **kwargs):
        pytest.fail(f"{solver} solve started with a PRIMA request")

    monkeypatch.setattr(calc_inductance, entry, unexpected_solve)
    result = calc_inductance.RunInductance(args)
    assert result["status"] == "error"
    assert "--fin-prima-order requires --coil-solver fin-volume" in result["error"]


def test_reused_namespace_keeps_the_evaluator_unset(monkeypatch):
    """Guards: a valid uniform-ESIM call leaves the evaluator unset for a repeated call."""
    args = calc_inductance.BuildArgumentParser().parse_args([
        '--coil-solver', 'peec', '--frequency', '1000', '--sigma', '5.8e7',
        '--coil-step', 'not-read.step', '--vol', 'not-read.vol', '--impedance-model', 'esim'])

    class Reached(Exception):
        pass

    def sentinel(*_):
        raise Reached
    monkeypatch.setattr(calc_inductance, '_solve_coil_peec', sentinel)
    for _ in range(2):
        with pytest.raises(Reached):
            calc_inductance.RunInductance(args)
        assert args.esim_panel_evaluator is None


def test_gpu_backend_failure_does_not_invoke_cpu(monkeypatch):
    from types import SimpleNamespace
    from radia import backends

    args = calc_inductance.BuildArgumentParser().parse_args([
        "--backend", "gpu", "--coil-solver", "peec", "--frequency", "7000",
        "--coil-step", "not-read.step", "--vol", "not-read.vol",
    ])

    def fail_gpu(namespace, cli):
        assert namespace is args and cli is calc_inductance
        raise RuntimeError("GPU extension unavailable")

    def fail_cpu(*_):
        pytest.fail("GPU request invoked the CPU coil solve")

    monkeypatch.setattr(calc_inductance, "_solve_coil_peec", fail_cpu)
    monkeypatch.setattr(backends, "LoadGPUBackend",
                        lambda _: SimpleNamespace(_solve_weak_peec_gpu=fail_gpu))
    with pytest.raises(RuntimeError, match="GPU extension unavailable"):
        calc_inductance.RunInductance(args)


@pytest.mark.parametrize(("backend", "loop_backend", "message"), [
    ("cpu", "device-hacapk", "requires --backend gpu"),
    ("gpu", "dense", "requires device-hacapk loop work"),
    ("gpu", "fmm", "requires device-hacapk loop work"),
])
def test_rejects_incompatible_loop_work_operator_before_loading_geometry(
        backend, loop_backend, message):
    args = calc_inductance.BuildArgumentParser().parse_args([
        "--backend", backend, "--coil-solver", "peec", "--frequency", "7000", "--sigma", "5.8e7",
        "--coil-step", "not-read.step", "--vol", "not-read.vol",
        "--wp-loop-work-backend", loop_backend,
    ])
    from importlib import metadata, util
    import sys

    if backend == "gpu":
        if util.find_spec("radia._gpu") is None:
            with pytest.raises(RuntimeError, match="does not contain GPU parts"):
                calc_inductance.RunInductance(args)
            return
        if sys.platform == "win32":
            from radia._gpu._cuda_runtime import _pins

            try:
                for package in _pins():
                    metadata.distribution(package)
            except metadata.PackageNotFoundError:
                with pytest.raises(RuntimeError, match=r"radia\[gpu\]"):
                    calc_inductance.RunInductance(args)
                return
    with pytest.raises(ValueError, match=message):
        calc_inductance.RunInductance(args)


def test_peec_requires_explicit_acceptance_of_unconverged_result(monkeypatch, capsys):
    """Guards: exhausted proximity fails by default and reports the accepted residual."""
    from radia import coil_from_cad, peec_bundle

    paths = [[((0., y, 0.), (.1, y, 0.))] for y in (-.001, .001)]
    monkeypatch.setattr(coil_from_cad, "FilamentsFromSTEP", lambda *a, **kw: {
        "filament_paths": paths, "seg_of_filament": [[0], [1]], "solver": None,
        "cross_section_kind": "circle", "cross_section_radius_m": .002,
    })
    monkeypatch.setattr(peec_bundle, "BuildLoopBundleImpedance",
                        lambda *_: (np.eye(2) * .001, np.eye(2) * 1e-7))
    parser = calc_inductance.BuildArgumentParser()
    argv = ["--coil-solver", "peec", "--coil-step", "synthetic.step", "--coil-only", "--frequency", "100000",
            "--peec-n-peri", "2", "--peec-proximity-max-iter", "1",
            "--current", "2"]
    with pytest.raises(RuntimeError, match="did not converge after 1 iterations"):
        calc_inductance.RunInductance(parser.parse_args(argv))

    args = parser.parse_args([*argv, "--accept-unconverged-peec-proximity"])
    result = calc_inductance.RunInductance(args)
    assert "WARNING: PEEC proximity did not converge" in capsys.readouterr().err
    assert result["peec_proximity_converged"] is False
    assert result["peec_proximity_iterations"] == 1
    assert result["peec_proximity_final_residual"] >= args.peec_proximity_tol


def test_current_help_and_result_identify_zero_to_peak_amplitude():
    """Guards: the phasor input and result disclose the same current convention."""
    parser = calc_inductance.BuildArgumentParser()
    args = parser.parse_args(["--coil-solver", "peec", "--frequency", "10000", "--current", "12"])
    assert "0-peak amplitude [A]" in parser.format_help()
    result = calc_inductance._assemble_vacuum_output(args, {
        "L_coil": 1e-6, "R_coil": .3, "t_coil_topology_s": 0.,
        "t_coil_solve_s": 0., "n_filaments": 2,
    })
    assert result["current_0_peak_A"] == 12


def _run_table(tmp_path, monkeypatch, *extra):
    output = tmp_path / "table.npz"
    monkeypatch.setattr(sys, "argv", [
        "calc_em_table.py", "--frequency", "10000", "--n-H", "2",
        "--em-table-output", str(output), *extra,
    ])
    calc_em_table.Main()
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
        calc_em_table.Main()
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
