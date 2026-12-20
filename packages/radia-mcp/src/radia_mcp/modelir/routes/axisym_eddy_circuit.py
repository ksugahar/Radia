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


def _solve_voltage_transient(request):
    import numpy as np
    from scipy.linalg import lu_factor, lu_solve

    from ...radia_ngsolve.vol2d_dynamics import DYNAMIC_SCHEMA, assemble_vol2d_dynamics
    from ..solve import RELATIVE_LIMIT, ModelIRNotConverged

    circuit = request["circuit"]
    if not isinstance(circuit, Mapping) or circuit.get("operation") != "branch_voltage":
        raise ValueError("Transient circuits require the branch_voltage operation")
    if "branch_current_history_a" in request:
        raise ValueError("Specify branch voltage or branch current history, not both")
    initial_state = request.get("initial_state", "zero")
    if not isinstance(initial_state, str) or initial_state != "zero":
        raise ValueError("Voltage-driven transient circuits require a zero initial state")
    if float(request.get("theta", 1.0)) != 1.0:
        raise ValueError("Voltage-driven transient circuits require implicit Euler (theta=1)")
    times = np.asarray(request["time_s"], dtype=float)
    if times.ndim != 1 or len(times) < 2 or not np.isfinite(times).all():
        raise ValueError("Supply a finite, increasing time grid with at least two samples")
    steps = np.diff(times)
    dt = float(steps[0])
    if not np.isfinite(steps).all() or dt <= 0 or not np.allclose(steps, dt, rtol=1e-10, atol=0):
        raise ValueError("Voltage-driven implicit Euler requires uniform positive time steps")

    operators = assemble_vol2d_dynamics(request)
    if any(material["kind"] != "linear"
           for material in operators["material_contract"]["materials"].values()):
        raise ValueError("Voltage-driven transient circuits require linear materials")
    assembly = operators["assembly"]
    stiffness = np.asarray(assembly["field_matrix"], dtype=float)
    mass = np.asarray(operators["conductivity_mass_matrix"], dtype=float)
    sources = np.asarray(assembly["source_matrix"], dtype=float)
    field_rhs = np.asarray(assembly["field_rhs"], dtype=float)
    n_field, n_branch = sources.shape
    resistance = np.asarray(circuit["branch_resistance_ohm"], dtype=float)
    voltage = np.asarray(circuit["branch_voltage_history_v"], dtype=float)
    if (n_branch < 1 or resistance.shape != (n_branch,) or not np.isfinite(resistance).all()
            or np.any(resistance <= 0)):
        raise ValueError("Supply one positive finite resistance per branch")
    if voltage.shape != (len(times), n_branch) or not np.isfinite(voltage).all():
        raise ValueError("Supply one finite voltage per branch at every time sample")

    # K a + M da/dt - S i = f; S.T da/dt + R i = v.
    # Multiplying the branch rows by -dt balances units and gives a symmetric block.
    lhs = np.block([[stiffness + mass / dt, -sources],
                    [-sources.T, -dt * np.diag(resistance)]])
    factorization = lu_factor(lhs)
    state = np.zeros(n_field)
    states = [state.tolist()]
    currents = [np.zeros(n_branch).tolist()]
    fluxes = [(sources.T @ state).tolist()]
    residuals = []
    for step, drive in enumerate(voltage[1:], start=1):
        field_load = field_rhs + (mass @ state) / dt
        voltage_load = drive + (sources.T @ state) / dt
        rhs = np.concatenate((field_load, -dt * voltage_load))
        solution = lu_solve(factorization, rhs)
        errors = lhs @ solution - rhs
        tiny = np.finfo(float).tiny
        relative = max(
            np.linalg.norm(errors[:n_field]) / max(np.linalg.norm(field_load + sources @ solution[n_field:]), tiny),
            np.linalg.norm(errors[n_field:]) / max(dt * np.linalg.norm(voltage_load), tiny),
        )
        if not np.isfinite(relative) or relative > RELATIVE_LIMIT:
            raise ModelIRNotConverged(
                f"Voltage-driven transient step {step} relative residual {relative:.3e}"
            )
        state = solution[:n_field]
        states.append(state.tolist())
        currents.append(solution[n_field:].tolist())
        fluxes.append((sources.T @ state).tolist())
        residuals.append(float(relative))

    result = {
        "operation": "transient", "status": "solved", "method": "implicit_euler",
        "initial_state_policy": "zero", "time_s": times.tolist(),
        "branch_voltage_history_v": voltage.tolist(), "branch_current_history_a": currents,
        "field_state_history": states, "flux_linkage_history_wb_turn": fluxes,
        "step_true_relative_residual": residuals, "true_relative_residual": max(residuals),
        "operator_sha256": operators["operator_sha256"],
    }
    return {"schema": DYNAMIC_SCHEMA, "status": "solved", "operation": "transient", "result": result}


def _solve_prescribed_magnetostatic(request, handles):
    import math

    import ngsolve as ng
    from ...radia_ngsolve.solve import axi_vdof_magnet_bz_average, solve_axi_magnetostatic
    from ...radia_ngsolve.vol2d_dynamics import DYNAMIC_SCHEMA, _open_space, _prepare_request

    prepared, mesh_view, materials = _prepare_request(request)
    if any(record["kind"] != "linear" for record in materials["materials"].values()):
        raise ValueError("Prescribed magnetostatics requires linear material data")
    mesh, _, options = _open_space(prepared, mesh_view)
    labels = set(mesh.GetMaterials())
    currents = request.get("current_density_a_per_m2", {})
    magnets = request.get("permanent_magnets", {})
    if not isinstance(currents, Mapping) or not isinstance(magnets, Mapping):
        raise ValueError("Sources and magnets must be mappings keyed by mesh material")
    if (set(currents) | set(magnets)) - labels:
        raise ValueError("Prescribed source material is absent from the mesh")
    current_values = {name: float(value) for name, value in currents.items()}
    magnet_values = {
        name: (float(record["coercive_field_a_per_m"]), float(record["angle_from_radial_deg"]))
        for name, record in magnets.items()
    }
    if not all(map(math.isfinite, current_values.values())) or any(
        not math.isfinite(strength) or strength <= 0 or not math.isfinite(angle)
        for strength, angle in magnet_values.values()
    ):
        raise ValueError("Prescribed source values must be finite and magnet strength positive")

    permeability = mesh.MaterialCF(prepared["permeability_h_per_m"])
    diagnostics = {}
    potential = solve_axi_magnetostatic(
        mesh, 1 / permeability, mesh.MaterialCF(current_values, default=0),
        magnet_values, order=options["order"], dirichlet="|".join(prepared["dirichlet_boundaries"]),
        ring_currents=request.get("ring_currents"),
        point_potentials=request.get("point_potentials"),
        dof_constraints=request.get("dof_constraints"),
        diagnostics=diagnostics,
    )
    result = {
        "status": "solved", "operation": "magnetostatic",
        "true_relative_residual": diagnostics["relative_reduced_residual"],
        "field_state": potential.vec.FV().NumPy().tolist(),
        "constraint_diagnostics": diagnostics,
    }
    if options["order"] == 1 and magnet_values:
        result["mean_magnetization_direction_flux_density_t"] = axi_vdof_magnet_bz_average(
            mesh, 1 / permeability, magnet_values, potential,
        )
    if handles is not None:
        handles.update(mesh=mesh, vector_potential=potential)
        if options["order"] > 1:
            derivative = ng.grad(potential)
            handles["B"] = ng.CoefficientFunction((-derivative[1], derivative[0] + potential / ng.x))
    return {"schema": DYNAMIC_SCHEMA, "status": "solved", "operation": "magnetostatic", "result": result}


def _solve_driven_region(request, handles):
    import math

    import ngsolve as ng
    from ...radia_ngsolve.solve import solve_axi_eddy
    from ...radia_ngsolve.vol2d_dynamics import DYNAMIC_SCHEMA, _open_space, _prepare_request

    prepared, mesh_view, materials = _prepare_request(request)
    if any(item["kind"] != "linear" for item in materials["materials"].values()):
        raise ValueError("Driven-region harmonic studies require linear materials")
    mesh, _, options = _open_space(prepared, mesh_view)
    drive = request["driven_region_excitation"]
    region = drive["material"]
    if region not in mesh.GetMaterials():
        raise ValueError("Driven material is absent from the mesh")
    omega = math.tau * float(request["frequency_hz"])
    if not math.isfinite(omega) or omega <= 0:
        raise ValueError("Expected a positive finite harmonic frequency")
    current_drive = drive.get("total_current_a")
    potential_drive = drive.get("potential_v_per_radian")
    if (current_drive is None) == (potential_drive is None):
        raise ValueError("Specify exactly one driven-region current or potential")
    value = complex(*(current_drive if current_drive is not None else potential_drive))
    if not math.isfinite(abs(value)):
        raise ValueError("Phasor components must be finite")
    sigma = mesh.MaterialCF({
        name: material["conductivity_s_per_m"] for name, material in materials["materials"].items()
    })
    prescribed = request.get("current_density_a_per_m2", {})
    if not isinstance(prescribed, Mapping) or set(prescribed) - set(mesh.GetMaterials()):
        raise ValueError("Prescribed current must be keyed by named mesh materials")
    currents = {name: float(density) for name, density in prescribed.items()}
    if not all(map(math.isfinite, currents.values())):
        raise ValueError("Prescribed current density must be finite")
    jr = mesh.MaterialCF(currents, default=0) if currents else None
    diagnostics = {}
    solution = solve_axi_eddy(
        mesh, 1 / mesh.MaterialCF(prepared["permeability_h_per_m"]), sigma, omega,
        driven_region=region, total_current=value if current_drive is not None else None,
        applied_Vc=value if potential_drive is not None else None, Jr=jr,
        order=options["order"], dirichlet="|".join(prepared["dirichlet_boundaries"]),
        diagnostics=diagnostics,
    )
    potential = solution.components[0] if current_drive is not None else solution
    vc = complex(solution.vec.FV().NumPy()[-1]) if current_drive is not None else value
    current = ng.Integrate(sigma * (-1j * omega * potential + vc / ng.x), mesh,
                           definedon=mesh.Materials(region), order=2 * options["order"] + 4)
    if handles is not None:
        derivative = ng.grad(potential)
        handles.update(mesh=mesh, solution=solution, vector_potential=potential,
                       B=ng.CoefficientFunction((-derivative[1], derivative[0] + potential / ng.x)))
    result = {
        "status": "solved", "operation": "harmonic",
        "true_relative_residual": diagnostics["relative_residual"],
        "region_current_a": [current.real, current.imag],
        "region_potential_v_per_radian": [vc.real, vc.imag],
    }
    return {"schema": DYNAMIC_SCHEMA, "status": "solved", "operation": "harmonic", "result": result}


def _solve_applied_potential(request, handles):
    import math

    import ngsolve as ng
    import numpy as np
    from scipy.sparse import csr_matrix
    from scipy.sparse.linalg import spsolve

    from ...radia_ngsolve.vol2d_dynamics import DYNAMIC_SCHEMA, _constitutive_cf, _open_space, _prepare_request
    from ..solve import RELATIVE_LIMIT, ModelIRNotConverged

    prepared, mesh_view, materials = _prepare_request(request)
    nonlinear = any(item["kind"] == "nonlinear_bh" for item in materials["materials"].values())
    mesh, fes, options = _open_space(prepared, mesh_view)
    complex_fes = henrotte_space(
        mesh, order=options["order"], curvedquad=options["curvedquad"],
        dirichlet="|".join(prepared["dirichlet_boundaries"]), complex=True,
    )
    omega = math.tau * float(request["frequency_hz"])
    profile = request["applied_vector_potential_wb_per_m"]
    slope = complex(*profile["radial_gradient_t"])
    if not math.isfinite(omega) or omega <= 0 or not math.isfinite(abs(slope)):
        raise ValueError("Use a positive finite frequency and a finite radial-gradient phasor")
    sigma = mesh.MaterialCF({
        name: material["conductivity_s_per_m"] for name, material in materials["materials"].items()
    })
    permeability = mesh.MaterialCF(prepared["permeability_h_per_m"])

    def matrix(integrator):
        form = ng.BilinearForm(fes, symmetric=True)
        form += integrator
        form.Assemble()
        rows, columns, entries = form.mat.COO()
        full = csr_matrix((entries, (rows, columns)), shape=(fes.ndof, fes.ndof))
        return (full + full.T) * 0.5

    stiffness = matrix(henrotte_stiffness(permeability))
    mass = matrix(henrotte_conductivity(sigma))
    external = ng.GridFunction(complex_fes)
    external.Set(slope * ng.x)
    imposed = external.vec.FV().NumPy()
    free = np.flatnonzero(np.asarray(list(fes.FreeDofs())))
    rhs = (-1j * omega * (mass @ imposed))[free]
    rhs_scale = max(np.linalg.norm(rhs), np.finfo(float).tiny)
    reaction, total = ng.GridFunction(complex_fes), ng.GridFunction(complex_fes)
    state = reaction.vec.FV().NumPy()

    def system(stiffness_matrix):
        return (stiffness_matrix + 1j * omega * mass)[free][:, free].tocsc()

    operator = system(stiffness)
    state[free] = spsolve(operator, rhs)
    total.vec.data = external.vec + reaction.vec
    iterations = 1
    if nonlinear:
        for iterations in range(1, 101):
            coefficient = _constitutive_cf(
                mesh, total, materials, prepared["formulation"], phasor_peak=True, phasor_scale=1.0,
            )
            operator = system(matrix(henrotte_stiffness(coefficient)))
            relative = np.linalg.norm(operator @ state[free] - rhs) / rhs_scale
            if np.isfinite(relative) and relative <= RELATIVE_LIMIT:
                break
            state[free] = 0.5 * (state[free] + spsolve(operator, rhs))
            total.vec.data = external.vec + reaction.vec
        else:
            raise ModelIRNotConverged("Applied-potential B-H iteration did not converge")
    residual = float(np.linalg.norm(operator @ state[free] - rhs) / rhs_scale)
    total_state = total.vec.FV().NumPy()
    loss = 0.5 * omega**2 * float(np.vdot(total_state, mass @ total_state).real)
    if handles is not None:
        derivative = ng.grad(total)
        handles.update(mesh=complex_fes.mesh, vector_potential=total, reaction_potential=reaction,
                       B=ng.CoefficientFunction((-derivative[1], derivative[0] + total / ng.x)))
    result = {
        "status": "solved", "operation": "harmonic", "true_relative_residual": residual,
        "eddy_loss_w": loss, "iterations": iterations, "field_state": [[z.real, z.imag] for z in total_state],
    }
    return {"schema": DYNAMIC_SCHEMA, "status": "solved", "operation": "harmonic", "result": result}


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
        if operation == "magnetostatic" and "circuit" not in request:
            report = _solve_prescribed_magnetostatic(request, handles)
        elif operation == "harmonic" and "applied_vector_potential_wb_per_m" in request:
            if "circuit" in request or "driven_region_excitation" in request:
                raise ValueError("Select a single harmonic drive")
            report = _solve_applied_potential(request, handles)
        elif operation == "harmonic" and "driven_region_excitation" in request:
            if "circuit" in request:
                raise ValueError("Select either a driven region or a circuit")
            report = _solve_driven_region(request, handles)
        elif operation == "magnetostatic" or (operation == "harmonic" and "circuit" in request):
            report = _solve_linear_coupled(request)
        elif operation == "transient" and "circuit" in request:
            report = _solve_voltage_transient(request)
        else:
            try:
                report = analyze_vol2d_dynamics(request)
            except ValueError as error:
                if "iteration did not converge" in str(error):
                    raise ModelIRNotConverged(str(error)) from error
                raise
    result = report["result"]
    residual = result.get("true_relative_residual")
    if request["operation"] in {"magnetostatic", "nonlinear_static", "harmonic", "transient"}:
        if residual is None or not math.isfinite(residual) or residual > RELATIVE_LIMIT:
            raise ModelIRNotConverged(f"Axisymmetric circuit residual gate failed: {residual}")
    if handles is not None and not handles and operation in {"magnetostatic", "nonlinear_static", "harmonic", "transient"}:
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
    elif operation == "nonlinear_static":
        state = np.asarray(result["field_state"])
    else:
        state = np.asarray([complex(*value) for value in result["field_state"]])
        if not complex_space:
            state = state.real
    potential = GridFunction(fes)
    potential.vec.FV().NumPy()[free] = state
    field = CoefficientFunction((-grad(potential)[1], grad(potential)[0] + potential / x))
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
