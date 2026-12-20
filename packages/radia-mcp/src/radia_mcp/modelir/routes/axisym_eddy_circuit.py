"""ModelIR adapter for meridional Henrotte field and circuit studies."""

from collections.abc import Mapping
from pathlib import Path
from tempfile import TemporaryDirectory


def henrotte_space(mesh, **options):
    try:
        from radia.axifem import H1Henrotte
    except ImportError as exc:
        raise RuntimeError("Radia axifem extension is required") from exc
    return H1Henrotte(mesh, **options)


def henrotte_stiffness(permeability):
    try:
        from radia.axifem import AxiHenrotteStiffnessBFI
    except ImportError as exc:
        raise RuntimeError("Radia axifem extension is required") from exc
    return AxiHenrotteStiffnessBFI(permeability)


def henrotte_conductivity(conductivity):
    try:
        from radia.axifem import AxiHenrotteSigmaMassBFI
    except ImportError as exc:
        raise RuntimeError("Radia axifem extension is required") from exc
    return AxiHenrotteSigmaMassBFI(conductivity)


def _solve_linear_coupled(request):
    """Reuse the Henrotte operators and the existing field-circuit block solve."""
    import math

    import numpy as np

    from ...radia_ngsolve.circuit_system import analyze_circuit_field
    from ...radia_ngsolve.vol2d_dynamics import DYNAMIC_SCHEMA, assemble_vol2d_dynamics

    circuit = request.get("circuit")
    if not isinstance(circuit, Mapping) or circuit.get("operation") not in {"series", "parallel"}:
        raise ValueError("Coupled linear studies require a series or parallel circuit")
    if request["operation"] == "magnetostatic":
        frequency = 0.0
        if float(circuit.get("frequency_hz", 0)) != 0:
            raise ValueError("A magnetostatic circuit requires zero frequency")
    else:
        frequency = float(request["frequency_hz"])
        if not math.isfinite(frequency) or frequency <= 0:
            raise ValueError("A harmonic circuit requires positive finite frequency")
    operators = assemble_vol2d_dynamics(request)
    if any(material["kind"] != "linear"
           for material in operators["material_contract"]["materials"].values()):
        raise ValueError("Coupled circuit studies require linear materials")
    assembly = operators["assembly"]
    field = np.asarray(assembly["field_matrix"], dtype=complex)
    sign = -1 if circuit.get("phase_convention") == "exp(-jwt)" else 1
    field += (sign * 2j * math.pi * frequency) * np.asarray(operators["conductivity_mass_matrix"])
    solution = analyze_circuit_field({
        **circuit,
        "frequency_hz": frequency,
        "field_matrix": field.tolist(),
        "source_matrix": assembly["source_matrix"],
        "field_rhs": assembly["field_rhs"],
    })
    state = np.asarray([complex(*pair) for pair in solution["field_state"]])
    currents = np.asarray([complex(*pair) for pair in solution["branch_current_a"]])
    load = np.asarray(assembly["field_rhs"]) + np.asarray(assembly["source_matrix"]) @ currents
    residual = float(np.linalg.norm(field @ state - load) / max(np.linalg.norm(load), 1e-300))
    result = {
        **solution, "circuit_operation": solution["operation"],
        "operation": request["operation"], "true_relative_residual": residual,
        "operator_sha256": operators["operator_sha256"],
    }
    return {"schema": DYNAMIC_SCHEMA, "status": "solved", "operation": request["operation"], "result": result}


def solve_axisym_eddy_circuit(study, *, handles=None):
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
    operation = request.get("operation")
    with TaskManager():
        if operation == "magnetostatic" or (operation == "harmonic" and "circuit" in request):
            report = _solve_linear_coupled(request)
        elif operation == "transient" and "circuit" in request:
            raise ValueError("Transient branch feedback requires a coupled time-domain circuit solver")
        else:
            report = analyze_vol2d_dynamics(request)
    result = report["result"]
    residual = result.get("true_relative_residual")
    if request["operation"] in {"magnetostatic", "harmonic", "transient"}:
        if residual is None or not math.isfinite(residual) or residual > RELATIVE_LIMIT:
            raise ModelIRNotConverged(f"Axisymmetric circuit residual gate failed: {residual}")
    if handles is not None and operation in {"magnetostatic", "harmonic", "transient"}:
        _retain_axisymmetric_fields(request, result, handles)
    return report, residual, ngsglobals.numthreads


def _retain_axisymmetric_fields(request, result, handles):
    import numpy as np
    from ngsolve import CoefficientFunction, GridFunction, grad, x
    from ...radia_ngsolve.vol2d_dynamics import _open_space, _prepare_request

    operation = request["operation"]
    complex_space = operation == "harmonic"
    prepared, mesh_view, _ = _prepare_request(request)
    mesh, fes, _ = _open_space(prepared, mesh_view, complex_space=complex_space)
    free = np.flatnonzero(np.asarray(list(fes.FreeDofs())))
    if operation == "transient":
        state = np.asarray(result["field_state_history"][-1])
    else:
        state = np.asarray([complex(*value) for value in result["field_state"]])
        if not complex_space:
            state = state.real
    potential = GridFunction(fes)
    potential.vec.FV().NumPy()[free] = state
    field = CoefficientFunction((grad(potential)[0] + potential / x, -grad(potential)[1]))
    handles.update(mesh=mesh, vector_potential=potential, B=field)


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
