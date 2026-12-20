"""Guards: Cartesian HEX admission and the exterior charge-face contract."""

from itertools import product

import numpy as np
import pytest

from radia.vim._lattice_geometry import ClassifyLatticeGeometry


def _fixture(anchors):
    reference = np.array(list(product((0.0, 0.5, 1.0), repeat=3)))[:, ::-1]
    cells = np.array([reference + anchor for anchor in anchors])
    faces = []
    for anchor in anchors:
        for axis in range(3):
            for side in (0, 1):
                neighbor = list(anchor)
                neighbor[axis] += 2 * side - 1
                if tuple(neighbor) not in anchors:
                    faces.append(reference[reference[:, axis] == side] + anchor)
    return cells, np.array(faces)


def test_lattice_geometry_admits_translated_sparse_rectangle():
    cells, faces = _fixture({(0, 0, 0), (1, 0, 0), (1, 1, 0)})
    shift = np.array([17, -23, 4])
    geometry = ClassifyLatticeGeometry(
        0.25 * cells + shift, 0.25 * faces + shift, order=1, curved=False
    )
    assert geometry.pitch == 0.25
    assert geometry.shape == (2, 2, 1)
    assert len(geometry.faces) == 14


@pytest.mark.parametrize("defect", ["curved", "warped", "rotated", "duplicate", "mask"])
def test_lattice_geometry_rejects_ineligible_input(defect):
    cells, faces = _fixture({(0, 0, 0), (1, 0, 0)})
    if defect == "warped":
        cells[0, 13, 0] += 0.01
    elif defect == "rotated":
        cells[..., 0] += 0.5 * cells[..., 1]
    elif defect == "duplicate":
        cells[1] = cells[0]
    elif defect == "mask":
        faces = faces[:-1]
    with pytest.raises(ValueError, match="Lattice"):
        ClassifyLatticeGeometry(cells, faces, order=1, curved=defect == "curved")



def test_lattice_fixed_box_reuses_kernel_for_removed_cell(monkeypatch):
    """Guards: repeated active patterns share the same FFT kernel and match a fresh build."""
    import ngsolve as ng

    from radia.vim import _lattice
    from radia.vim.lattice_topology import _LatticeTopologyProblem

    binding = _lattice._vim._rp
    original = binding._LatticeChargeGram
    builds = []

    def build(*args):
        kernel = original(*args)
        builds.append(kernel)
        return kernel

    monkeypatch.setattr(binding, "_LatticeChargeGram", build)
    initial = np.ones((2, 2, 2), dtype=bool)
    second = initial.copy()
    second[1, 0, 0] = False
    probes = np.array([[1.4, 0.4, 0.7]])
    applied = np.linspace(0.0, 1e5, 12)
    table = np.column_stack((applied, 4e-7 * np.pi * 10.0 * applied))
    args = (initial, np.zeros(3), 0.5, probes, (0, 0, 2500), table, 1 << 28)

    with ng.TaskManager():
        reused = _LatticeTopologyProblem(*args)
        vector = np.random.default_rng(0).standard_normal(reused.space.ndof)
        reused.gram.apply_configured_demag(vector, True)
        inactive = reused.cell_dofs[~second.flat[reused.cells]].ravel()
        reused.gram.set_configured_constraints(inactive)
        changed = reused.gram.apply_configured_demag(vector, True)
        assert len(builds) == 1

        fresh = _LatticeTopologyProblem(*args)
        fresh.gram.set_configured_constraints(inactive)
        expected = fresh.gram.apply_configured_demag(vector, True)
        assert len(builds) == 2
        target = np.zeros_like(probes)
        linear = reused.evaluate(second, target)
        assert reused.timings["affine_material"]
        fresh.affine_reluctivity = None
        nonlinear = fresh.evaluate(second, target)
    np.testing.assert_allclose(linear[0], nonlinear[0], rtol=1e-8, atol=1e-14)
    np.testing.assert_allclose(linear[1], nonlinear[1], rtol=1e-7, atol=1e-18)
    assert np.linalg.norm(changed - expected) <= 1e-12 * np.linalg.norm(expected)
    np.testing.assert_array_equal(changed[inactive], 0.0)

def test_lattice_shape_checked_body(tmp_path):
    import ngsolve as ng
    from netgen.csg import CSGeometry, OrthoBrick, Pnt
    from radia.vim import OptimizeLatticeShape, VerifyLatticeShape

    h = np.linspace(0, 12000, 61)
    table = np.column_stack((h, (4e-7 * np.pi) * (h + 1.5e6 * np.tanh(h / 2500))))
    points = [(1.4, 0.4, 0.7), (0.3, 0.6, 1.3)]
    with ng.TaskManager():
        design = OptimizeLatticeShape(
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
            VerifyLatticeShape(design, mesh_path, LabelContract=contract, ShapeSHA256="invalid")
        with pytest.raises(ValueError, match="check-vol"):
            VerifyLatticeShape(
                design, mesh_path, LabelContract=dict(contract, required={"materials": ["wrong"]}),
                ShapeSHA256=design["shape_sha256"],
            )
        result = VerifyLatticeShape(
            design, mesh_path, LabelContract=contract, ShapeSHA256=design["shape_sha256"],
        )
    induced = np.asarray(result["body_fitted_induced_t"])
    assert np.isfinite(induced).all() and np.linalg.norm(induced) > 0, induced
    expected = np.linalg.norm(induced - np.asarray(design["induced_field_t"]), axis=1)
    assert np.all(expected > 0), expected
    np.testing.assert_array_equal(result["induced_vector_difference_t"], expected)
