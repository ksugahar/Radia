"""ModelIR adapter for meridional Henrotte field and circuit studies."""

from collections.abc import Mapping
from pathlib import Path
from tempfile import TemporaryDirectory


def solve_axisym_eddy_circuit(study):
    import math

    from ngsolve import TaskManager, ngsglobals

    from ...radia_ngsolve.vol2d_dynamics import analyze_vol2d_dynamics
    from ..solve import RELATIVE_LIMIT, ModelIRNotConverged

    request = {
        **study.domain,
        **study.circuit,
        "formulation": "axisymmetric_henrotte",
        "materials": study.materials,
    }
    with TaskManager():
        report = analyze_vol2d_dynamics(request)
    result = report["result"]
    residual = result.get("true_relative_residual")
    if request["operation"] in {"harmonic", "transient"}:
        if residual is None or not math.isfinite(residual) or residual > RELATIVE_LIMIT:
            raise ModelIRNotConverged(f"Axisymmetric circuit residual gate failed: {residual}")
    return report, residual, ngsglobals.numthreads


def run_vol2d_request(request):
    """Keep the legacy worker result contract while routing axisymmetric cases."""
    if not isinstance(request, Mapping):
        raise ValueError("request must be an object")
    if request.get("formulation") != "axisymmetric_henrotte":
        from ...radia_ngsolve.vol2d_dynamics import analyze_vol2d_dynamics

        return analyze_vol2d_dynamics(request)

    from .. import AxisymmetricCircuitStudy, ModelIR
    from ..solve import SolveModelIR
    from ..usd_io import write_model

    circuit_keys = {
        "operation", "branches", "circuit", "frequency_hz", "branch_current_a",
        "time_s", "branch_current_history_a", "theta", "initial_state",
    }
    materials = request.get("materials")
    if not isinstance(materials, Mapping):
        raise ValueError("materials must be an object keyed by mesh material")
    study = AxisymmetricCircuitStudy(
        domain={key: value for key, value in request.items() if key not in circuit_keys | {"materials"}},
        materials=dict(materials),
        circuit={key: value for key, value in request.items() if key in circuit_keys},
    )
    with TemporaryDirectory(prefix="modelir-axisym-") as directory:
        path = Path(directory) / "case.usda"
        write_model(path, ModelIR(name="Axisymmetric circuit study", axisymmetric_circuit=study))
        return SolveModelIR(path)["axisymmetric_circuit"]
