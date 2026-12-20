"""TEAM Problem 30a three-phase induction motor, Table I at 200 rad/s.

https://www.compumag.org/jsite/images/stories/TEAM/problem30a.pdf
"""

import json
import math
from pathlib import Path

from netgen.meshing import Element1D, Element2D, Mesh as NetgenMesh, MeshPoint, Pnt
import numpy as np

from radia_mcp.modelir import Material, Mesh, ModelIR
from radia_mcp.modelir.solve import SolveModelIR
from radia_mcp.modelir.usd_io import write_model


def validate(directory, refinement=1):
    directory.mkdir(parents=True, exist_ok=True)
    n_angles = 96 * refinement
    pitch = math.tau / n_angles
    angles = -math.pi / 8 + pitch * np.arange(n_angles)
    radii = []
    regions = []
    inner = 0.0
    for outer, count, region in [
        (0.02, 5, "steel"), (0.03, 6, "aluminum"), (0.032, 2, "air"),
        (0.052, 6, "winding"), (0.057, 3, "yoke"),
        (0.08, 4, "air"), (0.16, 4, "air"), (0.32, 3, "air"),
    ]:
        radii.extend(np.linspace(inner, outer, count * refinement + 1)[1:])
        regions.extend([region] * (count * refinement))
        inner = outer

    mesh = NetgenMesh(dim=2)
    names = ["steel", "aluminum", "air", "yoke", *(f"phase{i}" for i in range(6))]
    domains = {name: mesh.AddRegion(name, dim=2) for name in names}
    boundary = mesh.AddRegion("outer", dim=1)
    center = mesh.Add(MeshPoint(Pnt(0, 0, 0)))
    rings = [
        [mesh.Add(MeshPoint(Pnt(radius * math.cos(angle), radius * math.sin(angle), 0)))
         for angle in angles]
        for radius in radii
    ]
    for layer, (ring, region) in enumerate(zip(rings, regions, strict=True)):
        for index, angle in enumerate(angles):
            following = (index + 1) % n_angles
            name = region
            if region == "winding":
                mid = angle + pitch / 2
                sector = round(mid / (math.pi / 3))
                name = (f"phase{sector % 6}"
                        if abs(mid - sector * math.pi / 3) < math.pi / 8 else "air")
            domain = domains[name]
            if layer == 0:
                mesh.Add(Element2D(domain, [center, ring[index], ring[following]]))
            else:
                previous = rings[layer - 1]
                mesh.Add(Element2D(domain, [previous[index], ring[index], ring[following]]))
                mesh.Add(Element2D(domain, [previous[index], ring[following], previous[following]]))
            if layer == len(rings) - 1:
                mesh.Add(Element1D([ring[index], ring[following]], index=boundary))
    mesh.Save(str(directory / "team30a.vol"))

    speed, frequency = 200, 60
    dt = pitch / speed
    # TEAM 30a states the RMS current density. Use the peak in the transient.
    # https://github.com/Wells-Group/TEAM30/blob/main/generate_team30_meshes.py
    settings = {
        "time_step_s": dt,
        "step_angle_rad": pitch,
        "frequency_hz": frequency,
        "steps": math.ceil(8 / (frequency * dt)),
        "outer_boundary": "outer",
        "conductivity_s_per_m": {"steel": 1.6e6, "aluminum": 3.72e7},
        "machine_winding": {
            f"phase{i}": {"current_density_a_per_m2": 3.1e6 * math.sqrt(2), "phase_rad": -i * math.pi / 3}
            for i in range(6)
        },
    }
    model = ModelIR(
        "TEAM 30a, 200 rad/s",
        geometry={"mesh": "team30a.vol", "periodic_motor": settings},
        materials=[Material(name, name, mu_r=30 if name in {"steel", "yoke"} else 1)
                   for name in names],
        mesh=Mesh(element_order=1),
    )
    layer = directory / "team30a.usda"
    write_model(layer, model)
    result = SolveModelIR(layer, directory / "team30a-result.json")
    trace = result["periodic_motor"]["trace"]
    times = [row["time_s"] for row in trace]
    torque = [row["torque_nm_per_m"] for row in trace]
    end = times[-1]
    sample = np.linspace(end - 1 / frequency, end, 256, endpoint=False)
    average = float(np.mean(np.interp(sample, times, torque)))
    reference = 6.505013
    print(json.dumps({
        "angular_cells": n_angles, "torque_nm_per_m": average,
        "reference_torque_nm_per_m": reference,
        "relative_error": abs(average - reference) / reference,
        "true_relative_residual": result["provenance"]["true_relative_residual"],
    }))


if __name__ == "__main__":
    import sys

    validate(Path(sys.argv[1]), int(sys.argv[2]) if len(sys.argv) > 2 else 1)
