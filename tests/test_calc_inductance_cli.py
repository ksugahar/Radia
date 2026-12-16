"""Fast contracts for the canonical IH inductance command line."""

import re
import pytest

from radia.panels import calc_inductance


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
    import importlib.util

    missing = backend == "gpu" and importlib.util.find_spec("radia_gpu") is None
    with pytest.raises(RuntimeError if missing else ValueError,
                       match="radia-gpu is not installed" if missing else message):
        calc_inductance.RunInductance(args)


def test_peec_requires_explicit_acceptance_of_unconverged_result(monkeypatch, capsys):
    """Guards: exhausted proximity fails by default and reports the accepted residual."""
    import numpy as np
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
