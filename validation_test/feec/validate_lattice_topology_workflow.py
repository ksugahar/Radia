"""Informational lattice-to-body-fitted field comparison under mesh refinement."""
import argparse
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import ngsolve as ng
import numpy as np
from netgen.csg import CSGeometry, OrthoBrick, Pnt

import radia.vim


def CompareLatticeAndBodyFitted():
    """Compare the same exterior probes with two independent tetrahedral meshes."""
    h = np.linspace(0, 12000, 61)
    table = np.column_stack((h, (4e-7 * np.pi) * (h + 1.5e6 * np.tanh(h / 2500))))
    probes = [(1.5, 0.25, 0.25), (0.3, 1.2, 0.3), (0.2, 0.2, 1.4)]
    with TemporaryDirectory() as scratch, ng.TaskManager():
        design = radia.vim.OptimizeLatticeShape(
            np.ones((2, 1, 1), dtype=int), Origin=(0, 0, 0), Pitch=0.5, TargetCells=1,
            Probes=probes, AppliedField=(0, 0, 2500), BHTable=table,
            TargetInducedField=np.zeros_like(probes), Backend="cpu", ByteLimit=1 << 28,
        )
        origin = np.argwhere(design["occupancy"])[0] * design["pitch_m"]
        geometry = CSGeometry()
        geometry.Add(OrthoBrick(Pnt(*origin), Pnt(*(origin + design["pitch_m"]))).mat("iron").bc("skin"))
        comparisons = []
        for maxh in (0.4, 0.25):
            path = Path(scratch) / f"body-{maxh}.vol"
            mesh = geometry.GenerateMesh(maxh=maxh)
            mesh.Save(str(path))
            case = radia.vim.VerifyLatticeShape(
                design, path, ShapeSHA256=design["shape_sha256"],
                LabelContract={"schema": "radia.vol-label-contract.v1",
                               "required": {"materials": ["iron"], "boundaries": ["skin"]}},
            )
            comparisons.append(dict(case, maxh_m=maxh))
    return {"design": design, "comparisons": comparisons}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    ng.SetNumThreads(2)
    args.output.write_text(json.dumps(CompareLatticeAndBodyFitted(), indent=2, allow_nan=False) + "\n",
                           encoding="utf-8", newline="\n")
