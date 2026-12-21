"""Guards: ModelIR current phasor persistence and native solve rejection.
Assumes: OpenUSD is available for the record tests.
"""
import pytest

pytest.importorskip("pxr")

from radia_mcp.modelir import ModelIR, Source, Study
from radia_mcp.modelir.usd_io import read_model, write_model


def _model(kind="frequency", *, phase=None, amplitude=None, current=2, density=None):
    return ModelIR(
        "Coil",
        study=Study(kind=kind, frequency=50, phasor_amplitude=amplitude),
        sources=[Source("Coil", "coil", "air", current=current, j_density=density, phase_rad=phase)],
    )


@pytest.mark.parametrize("amplitude,phase", [("peak", 0.4), ("rms", -0.4), (None, None)])
def test_round_trip(tmp_path, amplitude, phase):
    model = _model(amplitude=amplitude, phase=phase, current=2 if amplitude else 0)
    path = tmp_path / "model.usda"
    write_model(path, model)
    assert read_model(path) == model
    assert ("phase_rad" in path.read_text(encoding="utf-8")) == (phase is not None)
    assert ("phasor_amplitude" in path.read_text(encoding="utf-8")) == (amplitude is not None)


@pytest.mark.parametrize("params,field", [
    ({"kind": "stationary", "phase": 0}, "phase_rad"),
    ({"kind": "stationary", "amplitude": "peak"}, "phasor_amplitude"),
    ({"amplitude": "other"}, "phasor_amplitude"),
    ({"amplitude": "peak", "phase": float("inf")}, "phase_rad"),
    ({"amplitude": "peak", "phase": float("nan")}, "phase_rad"),
    ({"amplitude": "peak", "phase": "0.4"}, "phase_rad"),
    ({}, "phasor_amplitude"),
    ({"current": 0, "density": [0, 0, 0]}, "phasor_amplitude"),
])
def test_write_rejects_invalid_phasors(tmp_path, params, field):
    path = tmp_path / "model.usda"
    with pytest.raises(ValueError, match=field):
        write_model(path, _model(**params))
    assert not path.exists()


def test_read_requires_amplitude_from_1_1(tmp_path):
    from pxr import Usd

    path = tmp_path / "model.usda"
    write_model(path, _model(amplitude="peak"))
    stage = Usd.Stage.Open(str(path))
    prim = stage.GetDefaultPrim()
    study = prim.GetAttribute("model:record:study")
    import json

    record = json.loads(study.Get())
    del record["phasor_amplitude"]
    study.Set(json.dumps(record))
    stage.GetRootLayer().Save()
    with pytest.raises(ValueError, match="phasor_amplitude"):
        read_model(path)
    prim.GetAttribute("model:irVersion").Set("1.0.0")
    stage.GetRootLayer().Save()
    model = read_model(path)
    assert model.study.phasor_amplitude is None
    assert model.sources[0].current == 2


def test_native_solve_rejects_nonzero_phase(tmp_path):
    from radia_mcp.modelir.solve import SolveModelIR

    path = tmp_path / "model.usda"
    write_model(path, _model(amplitude="peak", phase=0.4))
    with pytest.raises(ValueError, match="nonzero phase_rad"):
        SolveModelIR(path)
