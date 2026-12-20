"""Two-cell lattice topology design and independent body-fitted verification."""

from pathlib import Path

from netgen.csg import CSGeometry, OrthoBrick, Pnt
import numpy as np

from radia_mcp.modelir import ModelIR
from radia_mcp.modelir.solve import SolveModelIR
from radia_mcp.modelir.usd_io import write_model


def validate(directory):
    directory.mkdir(parents=True, exist_ok=True)
    h = np.linspace(0, 12000, 61)
    table = np.column_stack((h, (4e-7 * np.pi) * (h + 1.5e6 * np.tanh(h / 2500))))
    path = directory / "design.usda"
    write_model(path, ModelIR("Two-cell lattice", geometry={"lattice_topology": {
        "operation": "design",
        "design_domain": {
            "occupancy": [[[1]], [[1]]], "origin_m": [0, 0, 0], "pitch_m": 0.5,
            "target_cells": 1, "bh_table": table.tolist(), "byte_limit": 1 << 28,
        },
        "objective": {
            "probes_m": [[1.4, 0.4, 0.7], [0.3, 0.6, 1.3]],
            "applied_field_a_m": [0, 0, 2500], "target_induced_field_t": [[0, 0, 0], [0, 0, 0]],
        },
    }}))
    design = SolveModelIR(path)["lattice_topology"]["result"]
    history = design["history"]
    assert [row["cells"] for row in history] == [2, 1]
    assert history[1]["squared_probe_misfit_t2"] < history[0]["squared_probe_misfit_t2"]
    print("Objective:", history)

    x = int(np.argwhere(design["occupancy"])[0, 0]) * 0.5
    geometry = CSGeometry()
    geometry.Add(OrthoBrick(Pnt(x, 0, 0), Pnt(x + 0.5, 0.5, 0.5)).mat("iron").bc("skin"))
    geometry.GenerateMesh(maxh=0.4).Save(str(directory / "body.vol"))
    path = directory / "verify.usda"
    write_model(path, ModelIR("Body-fitted lattice", geometry={
        "mesh": "body.vol", "lattice_topology": {
            "operation": "verify", "design": design, "shape_sha256": design["shape_sha256"],
            "label_contract": {"schema": "radia.vol-label-contract.v1",
                               "required": {"materials": ["iron"], "boundaries": ["skin"]}},
        },
    }))
    result = SolveModelIR(path)["lattice_topology"]["result"]
    np.testing.assert_allclose(
        result["induced_vector_difference_t"],
        np.linalg.norm(np.asarray(result["body_fitted_induced_t"]) - design["induced_field_t"], axis=1),
    )
    assert result["shape_sha256"] == design["shape_sha256"]
    print("Body-fitted probe differences:", result["induced_vector_difference_t"])


if __name__ == "__main__":
    import sys

    validate(Path(sys.argv[1]))
