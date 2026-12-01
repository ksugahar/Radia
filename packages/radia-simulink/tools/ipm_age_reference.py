"""CPU reference for the public concentric-ring IPM AGE benchmark."""
import argparse
import hashlib
import json
import time
from pathlib import Path

import h5py
import ngsolve as ng
import numpy as np
from netgen.geom2d import SplineGeometry
from radia.motor_rom import (
    AnglePeriodicMotorROM, MotorPortContract, MotorROMInput, PeriodicAngleTable,
)
from radia_mcp.radia_ngsolve.airgap_machine import (
    airgap_coupling, airgap_factorize, airgap_solve, airgap_torque,
)

SCHEMA = "radia.motor.angle_periodic.v1"
PHASE = np.arange(3) * (2 * np.pi / 3)
DEPTH = 0.05
INERTIA = 2e-5
FRICTION = 1e-5
RESISTANCE = 0.2
LEAKAGE = 1e-4
TURNS = 30
J_PER_AMP = 6e5  # 10 A reproduces the benchmark current sheet.
PERIOD = 2 * np.pi


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def mesh():
    geometry = SplineGeometry()
    for radius, left, right, label, maxh in (
        (22, 1, 0, "outer", 2), (12.5, 5, 1, "wind_outer", 0.4),
        (11.5, 0, 5, "stator_ring", 0.12), (11, 3, 0, "rotor_ring", 0.12),
        (8, 2, 3, "mag_inner", 0.5), (3, 0, 2, "rotor_inner", 0.6),
    ):
        geometry.AddCircle((0, 0), radius * 1e-3, leftdomain=left,
                           rightdomain=right, bc=label, maxh=maxh * 1e-3)
    for domain, label in ((1, "stator"), (2, "rotoriron"), (3, "magnet"), (5, "winding")):
        geometry.SetMaterial(domain, label)
    return ng.Mesh(geometry.GenerateMesh(maxh=1e-3))


def generate(mesh_path):
    domain = mesh()
    domain.ngmesh.Save(str(mesh_path))
    space = ng.H1(domain, order=3, dirichlet="outer|rotor_inner", complex=True)
    u, v = space.TnT()
    nu = domain.MaterialCF({"stator": 1 / 5e4, "rotoriron": 1 / 5e4,
                            "magnet": 1 / 1.05}, default=1)
    matrix = ng.BilinearForm(space)
    matrix += nu * ng.grad(u) * ng.grad(v) * ng.dx
    theta = ng.atan2(ng.y, ng.x)
    magnet = domain.MaterialCF({"magnet": 1}, default=0)
    winding = domain.MaterialCF({"winding": 1}, default=0)
    phase_density = [J_PER_AMP * winding * ng.cos(theta - float(p)) for p in PHASE]
    angles = np.linspace(0, PERIOD, 13, endpoint=False)
    axis = [-10., 0., 10.]  # Exercise both directions up to the benchmark excitation per axis.
    dq = np.array([(d, q) for d in axis for q in axis if d*d + q*q <= 100])
    flux = np.empty((len(angles), len(dq), 3))
    torque = np.empty(flux.shape[:2])
    mu0 = 4e-7 * np.pi

    def flux_linkage(g):
        return np.array([DEPTH * ng.Integrate(g * j, domain).real for j in phase_density])

    def solve(source):
        rhs = ng.LinearForm(space)
        rhs += source * ng.dx
        rhs.Assemble()
        return airgap_solve(factor, space, source_lf=rhs)

    with ng.TaskManager():
        matrix.Assemble()
        coupling = airgap_coupling(space, 0.011, 0.0115, "rotor_ring", "stator_ring", [1, 3, 5])
        factor = airgap_factorize(matrix.mat, coupling, space.FreeDofs())
        inductance = np.column_stack([flux_linkage(solve(mu0 * j * v)) for j in phase_density])
        # Nonzero end-winding leakage is a declared fixture input, like resistance.
        inductance = (inductance + inductance.T) / 2 + LEAKAGE * np.eye(3)
        for k, angle in enumerate(angles):
            angle = float(angle)
            basis_d = np.cos(angle - PHASE)
            basis_q = -np.sin(angle - PHASE)
            sign = ng.IfPos(ng.cos(theta - angle), 1, -1)
            pm = magnet * (1.2 / 1.05) * sign * (
                ng.cos(theta) * ng.grad(v)[1] - ng.sin(theta) * ng.grad(v)[0])
            for j, (i_d, i_q) in enumerate(dq):
                currents = i_d * basis_d + i_q * basis_q
                excitation = sum(float(i) * sheet for i, sheet in zip(currents, phase_density))
                field = solve(pm + mu0 * excitation * v)
                flux[k, j] = flux_linkage(field) + LEAKAGE * currents
                torque[k, j] = airgap_torque(coupling, field, axial_length=DEPTH).real
    return angles, dq, flux, torque, inductance


def export(path, inputs, data):
    angles, dq, flux, torque, inductance = data
    with h5py.File(path, "x") as file:
        file.attrs.update(schema=SCHEMA, period_rad=PERIOD, index_base=0,
                          content="loaded_plant", phase_names="a,b,c", poles=2, park_offset_rad=0.,
                          current_radius_A=10., turns=TURNS, resistance_ohm=RESISTANCE,
                          inertia_kg_m2=INERTIA, friction_Nm_s=FRICTION,
                          end_winding_leakage_H=LEAKAGE, **inputs)
        for name, values, unit, axes in (
            ("angle", angles, "rad", "angle"),
            ("current_dq", dq, "A", "sample,dq"),
            ("flux", flux, "Wb", "angle,sample,abc"),
            ("torque", torque, "N*m", "angle,sample"),
            ("inductance", inductance, "H", "abc,abc"),
            ("resistance", RESISTANCE * np.eye(3), "ohm", "abc,abc"),
            ("pm_flux", flux[:, np.all(dq == 0, axis=1).argmax()], "Wb", "angle,abc"),
        ):
            file.create_dataset(name, data=np.asarray(values, dtype="<f8")).attrs.update(
                unit=unit, axes=axes)
        cogging = file.create_group("cogging")
        cogging.attrs.update(current_A=0., period_rad=PERIOD)
        zero_torque = torque[:, np.all(dq == 0, axis=1).argmax()]
        cogging.create_dataset("angle", data=np.r_[angles, PERIOD]).attrs["unit"] = "rad"
        cogging.create_dataset("torque", data=np.r_[zero_torque, zero_torque[0]]).attrs["unit"] = "N*m"


def replay(path):
    with h5py.File(path, "r") as file:
        if file.attrs["schema"] != SCHEMA:
            raise ValueError("Unexpected motor ROM schema")
        angles = file["angle"][:]
        flux = file["pm_flux"][:]
        inductance = file["inductance"][:]
        resistance = file["resistance"][:]
        dq = file["current_dq"][:]
        torque = file["torque"][:]
        fom_flux = file["flux"][:]
        inertia = file.attrs["inertia_kg_m2"]
        friction = file.attrs["friction_Nm_s"]
    table = PeriodicAngleTable
    model = AnglePeriodicMotorROM(
        MotorPortContract(("a", "b", "c")),
        table(angles, np.broadcast_to(inductance, (len(angles), 3, 3))),
        table(angles, np.broadcast_to(resistance, (len(angles), 3, 3))),
        table(angles, flux), inertia_kg_m2=inertia, viscous_friction_Nm_s=friction,
    )
    prescribed = []
    predicted_flux = []
    for angle in angles:
        basis = np.stack((np.cos(angle - PHASE), -np.sin(angle - PHASE)))
        currents = dq @ basis
        predicted_flux.append(currents @ model.inductance(angle).T + model.pm_flux(angle))
        prescribed.append([model.torque_components(angle, row)["total"] for row in currents])
    # Cascaded proportional speed and current loops; saturation keeps requests in the fixture range.
    dt = 1e-5
    state = model.initial_state()
    imposed = []
    angle = speed = 0.
    for k in range(400):
        current = -2. * np.sin(angle - PHASE)
        motor_torque = model.torque_components(angle, current)["total"]
        speed += dt * (motor_torque - friction * speed) / inertia
        angle += dt * speed
        imposed.append([k * dt + dt, angle, speed, *current, motor_torque])
    voltage_replay = []
    voltage_state = model.initial_state()
    for k in range(400):
        voltage = -0.1 * np.sin(voltage_state.rotor_angle_rad - PHASE)
        voltage_state, outputs = model.step(voltage_state, MotorROMInput(voltage), dt)
        voltage_replay.append([k * dt + dt, voltage_state.rotor_angle_rad,
                               voltage_state.rotor_speed_rad_s,
                               *voltage_state.generalized_currents_A, outputs.electromagnetic_torque_Nm])
    closed = []
    for k in range(400):
        basis_q = -np.sin(state.rotor_angle_rad - PHASE)
        current_ref = np.clip(0.25 * (10. - state.rotor_speed_rad_s), -4., 4.) * basis_q
        voltage = resistance @ current_ref + 0.4 * (current_ref - state.generalized_currents_A)
        state, outputs = model.step(state, MotorROMInput(voltage), dt)
        closed.append([k * dt + dt, state.rotor_angle_rad, state.rotor_speed_rad_s,
                       *state.generalized_currents_A, outputs.electromagnetic_torque_Nm])
    return dict(prescribed_current_torque_Nm=prescribed,
                max_torque_error_Nm=float(np.max(np.abs(np.asarray(prescribed) - torque))),
                max_flux_error_Wb=float(np.max(np.abs(np.asarray(predicted_flux) - fom_flux))),
                prescribed_current_replay=imposed, voltage_replay=voltage_replay,
                closed_loop=closed, sample_time_s=dt, speed_reference_rad_s=10.)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path, help="Public AGE IPM benchmark source")
    parser.add_argument("wheel", type=Path, help="Verified Radia CPU oracle wheel")
    parser.add_argument("output", type=Path, help="Empty job output directory")
    args = parser.parse_args()
    from importlib.metadata import version
    if version("radia") != "5.5.0":
        raise ValueError("Expected Radia 5.5.0")
    args.output.mkdir()
    ng.SetNumThreads(1)
    vol = args.output / "ipm-age.vol"
    rom = args.output / "motor.h5"
    started = time.perf_counter()
    data = generate(vol)
    generated = time.perf_counter()
    provenance = dict(source_sha256=digest(args.source), mesh_sha256=digest(vol),
                      wheel_sha256=digest(args.wheel), radia_version=version("radia"))
    export(rom, provenance, data)
    result = replay(rom)
    result.update(provenance, rom_sha256=digest(rom), threads=1,
                  fom_seconds=generated-started, total_seconds=time.perf_counter()-started)
    (args.output / "result.json").write_text(json.dumps(result, allow_nan=False), encoding="utf-8")


if __name__ == "__main__":
    main()
