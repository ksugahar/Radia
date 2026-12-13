"""Guards: production lattice shape handoff, checked ACA route and vector comparison."""
import ngsolve as ng
import numpy as np
import pytest
from netgen.csg import CSGeometry, OrthoBrick, Pnt

import radia.vim


def test_lattice_shape_checked_body(tmp_path):
    h = np.linspace(0, 12000, 61)
    table = np.column_stack((h, (4e-7 * np.pi) * (h + 1.5e6 * np.tanh(h / 2500))))
    points = [(1.4, 0.4, 0.7), (0.3, 0.6, 1.3)]
    with ng.TaskManager():
        design = radia.vim.OptimizeLatticeShape(
            [[[1]], [[1]]], Origin=(0, 0, 0), Pitch=0.5, TargetCells=1,
            Probes=points, AppliedField=(0, 0, 2500), BHTable=table,
            TargetInducedField=np.zeros((2, 3)), Backend="cpu", ByteLimit=1 << 28,
        )
        assert [row["cells"] for row in design["history"]] == [2, 1], design["history"]
        x = int(np.argwhere(design["occupancy"])[0, 0]) * 0.5
        geometry = CSGeometry()
        geometry.Add(OrthoBrick(Pnt(x, 0, 0), Pnt(x + 0.5, 0.5, 0.5)).mat("iron").bc("skin"))
        mesh_path = tmp_path / "body.vol"
        geometry.GenerateMesh(maxh=0.4).Save(str(mesh_path))
        contract = {"schema": "radia.vol-label-contract.v1",
                    "required": {"materials": ["iron"], "boundaries": ["skin"]}}
        with pytest.raises(ValueError, match="provenance"):
            radia.vim.VerifyLatticeShape(design, mesh_path, LabelContract=contract, ShapeSHA256="invalid")
        with pytest.raises(ValueError, match="check-vol"):
            radia.vim.VerifyLatticeShape(
                design, mesh_path, LabelContract=dict(contract, required={"materials": ["wrong"]}),
                ShapeSHA256=design["shape_sha256"],
            )
        result = radia.vim.VerifyLatticeShape(
            design, mesh_path, LabelContract=contract, ShapeSHA256=design["shape_sha256"],
        )
    induced = np.asarray(result["body_fitted_induced_t"])
    assert np.isfinite(induced).all() and np.linalg.norm(induced) > 0, induced
    expected = np.linalg.norm(induced - np.asarray(design["induced_field_t"]), axis=1)
    assert np.all(expected > 0), expected
    np.testing.assert_array_equal(result["induced_vector_difference_t"], expected)
