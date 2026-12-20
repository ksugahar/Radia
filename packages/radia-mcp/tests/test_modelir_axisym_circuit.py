"""Guard the axisymmetric circuit handoff and v1 residual provenance."""

import pytest

from radia_mcp.modelir import AxisymmetricCircuitStudy, ModelIR


def test_axisymmetric_study_round_trip():
    pytest.importorskip("pxr")
    study = AxisymmetricCircuitStudy(
        domain={"element_family": "tri3", "dirichlet_boundaries": ["outer"]},
        materials={"air": {"conductivity_s_per_m": 0}},
        circuit={"operation": "harmonic", "frequency_hz": 50, "branch_current_a": [1]},
    )
    model = ModelIR("Meridional coil", axisymmetric_circuit=study)
    assert ModelIR.from_dict(model.to_dict()).axisymmetric_circuit == study


@pytest.mark.parametrize("operation", ["harmonic", "transient"])
def test_legacy_axisymmetric_circuit_handoff(operation, monkeypatch, tmp_path):
    pytest.importorskip("pxr")
    from radia_mcp.modelir import solve
    from radia_mcp.modelir.routes import axisym_eddy_circuit
    from radia_mcp.modelir.usd_io import read_model

    def modelir_entry(path):
        model = read_model(path)
        assert model.axisymmetric_circuit.circuit["operation"] == operation
        assert model.axisymmetric_circuit.domain["vol_text"] == "mesh"
        assert model.axisymmetric_circuit.materials == {"air": 1}
        return {"axisymmetric_circuit": {"status": "solved"}}

    monkeypatch.setenv("TMP", str(tmp_path))
    monkeypatch.setenv("TEMP", str(tmp_path))
    monkeypatch.setattr(solve, "SolveModelIR", modelir_entry)
    assert axisym_eddy_circuit.run_vol2d_request({
        "formulation": "axisymmetric_henrotte", "operation": operation,
        "vol_text": "mesh", "materials": {"air": 1},
    }) == {"status": "solved"}
