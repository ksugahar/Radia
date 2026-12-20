"""Linear planar moving-conductor solve on a pitch-matched mesh."""

import math

import numpy as np


def solve_periodic_motor(model, directory):
    import ngsolve as ng
    from radia.periodic_step_reuse import PeriodicStepReuseSolver
    from scipy.sparse import csr_matrix
    from scipy.spatial import cKDTree

    from ..solve import ModelIRNotConverged

    case = model.geometry["periodic_motor"]
    dt = float(case["time_step_s"])
    frequency = float(case["frequency_hz"])
    pitch = float(case["step_angle_rad"])
    steps = case["steps"]
    if (not all(map(math.isfinite, (dt, frequency, pitch))) or dt <= 0
            or frequency <= 0 or type(steps) is not int or steps < 1):
        raise ValueError("Expected positive time step, frequency and step count, and finite angle")

    mesh = ng.Mesh(str(directory / model.geometry["mesh"]))
    if mesh.dim != 2 or model.mesh.element_order != 1:
        raise ValueError("Pitch matching requires a planar first-order mesh")
    fes = ng.H1(mesh, order=1, dirichlet=case["outer_boundary"])
    free = np.flatnonzero(np.asarray(list(fes.FreeDofs())))
    if not len(free) or len(free) == fes.ndof:
        raise ValueError("Expected both interior and constrained boundary degrees of freedom")

    material_names = set(mesh.GetMaterials())
    materials = {item.domain: item for item in model.materials}
    conductivity = case["conductivity_s_per_m"]
    windings = case["machine_winding"]
    if set(materials) != material_names or (set(conductivity) | set(windings)) - material_names:
        raise ValueError("Motor material and winding labels must match the mesh")
    if any(not math.isfinite(value) or value < 0 for value in conductivity.values()):
        raise ValueError("Motor conductivity must be finite and nonnegative")
    mu0 = 4e-7 * math.pi
    if any(not math.isfinite(item.mu_r) or item.mu_r <= 0 for item in materials.values()):
        raise ValueError("Motor permeability must be finite and positive")
    reluctivity = mesh.MaterialCF({name: 1 / (mu0 * item.mu_r) for name, item in materials.items()})
    sigma = mesh.MaterialCF(conductivity, default=0)

    # The previous potential follows the rotor. Store its old position at each
    # current vertex. Matching all free vertices also verifies the mesh pitch.
    coordinates = np.empty((fes.ndof, 2))
    for vertex in mesh.vertices:
        dof, = fes.GetDofNrs(vertex)
        coordinates[dof] = tuple(vertex.point)
    cosine, sine = math.cos(pitch), math.sin(pitch)
    old_positions = coordinates[free] @ np.array([[cosine, -sine], [sine, cosine]])
    distance, permutation = cKDTree(coordinates[free]).query(old_positions)
    diameter = np.linalg.norm(np.ptp(coordinates, axis=0))
    if np.max(distance) > 1e-9 * diameter or len(np.unique(permutation)) != len(free):
        raise ValueError("The rotation step does not match a unique mesh pitch")

    def restricted(matrix):
        rows, columns, values = matrix.COO()
        full = csr_matrix((values, (rows, columns)), shape=(fes.ndof, fes.ndof))
        return full[free][:, free]

    u, v = fes.TnT()
    stiffness = ng.BilinearForm(fes)
    stiffness += reluctivity * ng.InnerProduct(ng.grad(u), ng.grad(v)) * ng.dx
    mass = ng.BilinearForm(fes)
    mass += sigma * u * v * ng.dx

    def winding_load(component):
        amplitudes = {
            name: record["current_density_a_per_m2"] * component(record["phase_rad"])
            for name, record in windings.items()
        }
        load = ng.LinearForm(fes)
        load += mesh.MaterialCF(amplitudes, default=0) * v * ng.dx
        load.Assemble()
        return load.vec.FV().NumPy()[free]

    potential, previous = ng.GridFunction(fes), ng.GridFunction(fes)
    zero = np.zeros(len(free))
    state = zero
    residual = 0.0
    trace = []
    with ng.TaskManager():
        stiffness.Assemble()
        mass.Assemble()
        cos_load, sin_load = winding_load(math.cos), winding_load(math.sin)
        stepper = PeriodicStepReuseSolver(
            restricted(stiffness.mat), restricted(mass.mat), dt, permutation,
            method="sparsecholesky",
        )
        for step in range(1, steps + 1):
            time = step * dt
            phase = 2 * math.pi * frequency * time
            rhs = math.cos(phase) * cos_load - math.sin(phase) * sin_load
            previous.vec.FV().NumPy()[free] = state[permutation]
            try:
                state = stepper.Step(rhs, state)
            except RuntimeError as error:
                raise ModelIRNotConverged(str(error)) from error
            potential.vec.FV().NumPy()[free] = state
            residual = max(residual, stepper.last_relative_residual)
            current = -sigma * (potential - previous) / dt
            angular_derivative = -ng.y * ng.grad(potential)[0] + ng.x * ng.grad(potential)[1]
            torque = ng.Integrate(current * angular_derivative, mesh)
            trace.append({"time_s": time, "torque_nm_per_m": torque})
    return {"trace": trace, "setup_count": stepper.setup_count}, residual, ng.ngsglobals.numthreads
