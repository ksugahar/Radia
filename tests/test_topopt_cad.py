"""radia.topopt_cad: the design-side half of the shape-regeneration bridge.

Pure-Python contracts (no Cubit): nodal averaging identities, the Exodus
level-set writer round-trip, and the grid iso-surface route on a known
body.  Meshing the resulting STL or volume fractions with Cubit is
outside this module.
"""
import numpy as np
import pytest

ng = pytest.importorskip("ngsolve")

from netgen.occ import OCCGeometry, Pnt, Sphere
from ngsolve import Integrate, Mesh, TaskManager

from radia.topopt_cad import (
    ExactSurfaceStereolithographyFromMesh,
    IsosurfaceStereolithographyFromGrid,
    NodalFromElementDensity,
    RelabelStraightMesh,
    RescaleNetgenVolumeMeshPoints,
    WriteLevelsetExodus,
    WriteVolumeFractionExodus,
)


@pytest.fixture(scope="module")
def ball():
    with TaskManager():
        return Mesh(OCCGeometry(Sphere(Pnt(0, 0, 0), 1.0))
                    .GenerateMesh(maxh=0.35))


def test_nodal_average_is_exact_for_constant_density(ball):
    nodal = NodalFromElementDensity(ball, np.full(ball.ne, 0.37))
    assert nodal.shape == (ball.nv,)
    np.testing.assert_allclose(nodal, 0.37, rtol=0, atol=1e-14)


def test_nodal_average_is_a_convex_combination(ball):
    rng = np.random.default_rng(7)
    rho = rng.uniform(0.0, 1.0, ball.ne)
    nodal = NodalFromElementDensity(ball, rho)
    assert nodal.min() >= rho.min() - 1e-14
    assert nodal.max() <= rho.max() + 1e-14


def test_nodal_average_rejects_bad_input(ball):
    with pytest.raises(ValueError, match="entries"):
        NodalFromElementDensity(ball, np.ones(3))
    bad = np.ones(ball.ne)
    bad[0] = np.nan
    with pytest.raises(ValueError, match="non-finite"):
        NodalFromElementDensity(ball, bad)


def test_exact_deformed_hex_surface_and_anisotropic_sculpt_scaling(tmp_path):
    pytest.importorskip("trimesh")
    from ngsolve.meshes import MakeStructured3DMesh

    mesh = MakeStructured3DMesh(hexes=True, nx=2, ny=3, nz=2)
    fes = ng.VectorH1(mesh, order=1)
    deformation = ng.GridFunction(fes)
    deformation.Set(ng.CF((0.0, 0.1 * ng.y, 0.0)))
    report = ExactSurfaceStereolithographyFromMesh(
        mesh, tmp_path / "deformed_scaled.stl", deformation=deformation,
        coordinate_scale=(1.0, 0.2, 1.0))
    assert report["watertight"] and report["winding_consistent"]
    assert report["n_boundary_faces"] == 32
    assert report["physical_volume"] == pytest.approx(1.1, rel=2e-7)
    assert report["scaled_volume"] == pytest.approx(0.22, rel=2e-7)


def test_relabel_and_rescale_sculpt_vol_roundtrip(tmp_path):
    from ngsolve.meshes import MakeStructured3DMesh

    mesh = MakeStructured3DMesh(hexes=True, nx=2, ny=2, nz=2)

    def classify(center, normal):
        if center[2] < 1.0e-12:
            return "sym_z"
        if center[2] > 1.0 - 1.0e-12:
            return "edge"
        return "fixed"

    labeled = RelabelStraightMesh(mesh, classify, material_name="iron")
    assert set(labeled.GetMaterials()) == {"iron"}
    assert set(labeled.GetBoundaries()) == {"edge", "fixed", "sym_z"}
    source = tmp_path / "labeled.vol"
    scaled = tmp_path / "physical.vol"
    labeled.ngmesh.Save(str(source))
    report = RescaleNetgenVolumeMeshPoints(source, scaled, (1.0, 2.0, 1.0))
    restored = ng.Mesh(str(scaled))
    assert report["point_count"] == labeled.nv
    assert set(restored.GetBoundaries()) == {"edge", "fixed", "sym_z"}
    assert float(Integrate(1.0, restored)) == pytest.approx(2.0, rel=2e-12)


def test_levelset_exodus_roundtrip(ball, tmp_path):
    pytest.importorskip("netCDF4")
    from netCDF4 import Dataset

    nodal = NodalFromElementDensity(ball, np.full(ball.ne, 0.8))
    out = tmp_path / "nested" / "lsd.exo"
    info = WriteLevelsetExodus(ball, nodal, out, level=0.5)
    assert info["n_tets"] == ball.ne and info["n_nodes"] == ball.nv

    ds = Dataset(str(out), "r")
    try:
        conn = np.asarray(ds.variables["connect1"][:])
        assert conn.shape == (ball.ne, 4)
        assert conn.min() >= 1 and conn.max() <= ball.nv
        raw = ds.variables["name_nod_var"][0, :]
        if hasattr(raw, "filled"):
            raw = raw.filled(b"\x00")
        name = np.asarray(raw).tobytes().replace(b"\x00", b"").decode().strip()
        assert name == "LSD"
        vals = np.asarray(ds.variables["vals_nod_var1"][0, :])
        # level shift: stored field = nodal - level
        np.testing.assert_allclose(vals, 0.8 - 0.5, atol=1e-14)
        # coordinates must be the mesh vertices, same order
        x = np.asarray(ds.variables["coordx"][:])
        assert x.shape == (ball.nv,)
    finally:
        ds.close()


def test_levelset_exodus_rejects_nonfinite_and_invalid_name(ball, tmp_path):
    nodal = np.ones(ball.nv)
    bad = nodal.copy()
    bad[0] = np.nan
    with pytest.raises(ValueError, match="non-finite"):
        WriteLevelsetExodus(ball, bad, tmp_path / "bad.exo")
    with pytest.raises(ValueError, match="level"):
        WriteLevelsetExodus(
            ball, nodal, tmp_path / "bad.exo", level=float("inf"))
    with pytest.raises(ValueError, match="varname"):
        WriteLevelsetExodus(ball, nodal, tmp_path / "bad.exo",
                              varname="x" * 33)


@pytest.mark.parametrize("smooth_iterations", [0, 2, 3, 4])
def test_grid_iso_stl_recovers_a_known_sphere(tmp_path, monkeypatch,
                                             smooth_iterations):
    pytest.importorskip("skimage")
    trimesh = pytest.importorskip("trimesh")
    pytest.importorskip("scipy")
    original_filter = trimesh.smoothing.filter_taubin
    observed = []

    def check_filter(surface, **kwargs):
        # Independent alternating Laplacian updates: dilation subtracts a
        # POSITIVE coefficient. Do not copy the production keyword into this
        # oracle; doing so would reproduce the historical double-shrink bug.
        laplacian = trimesh.smoothing.laplacian_calculation(surface)
        expected = np.array(surface.vertices, copy=True)
        for step in range(smooth_iterations):
            delta = laplacian.dot(expected) - expected
            expected += (0.5 if step % 2 == 0 else -0.53) * delta
        before = surface.volume
        contracting = surface.copy()
        original_filter(contracting, lamb=0.5, nu=-0.53,
                        iterations=smooth_iterations)
        result = original_filter(surface, **kwargs)
        assert np.isfinite(surface.vertices).all()
        np.testing.assert_allclose(surface.vertices, expected, rtol=1e-12,
                                   atol=1e-12)
        assert surface.is_watertight
        assert surface.volume > 0
        assert abs(surface.volume - before) < abs(contracting.volume - before)
        observed.append((surface.volume - before) / before)
        return result

    monkeypatch.setattr(trimesh.smoothing, "filter_taubin", check_filter)
    # The coarse module fixture cannot represent an r=0.6 body in its nodal
    # field.  A finer mesh is required; this is a property of P0->P1
    # averaging, not a bug.
    import ngsolve as ngs
    with TaskManager():
        fine = Mesh(OCCGeometry(Sphere(Pnt(0, 0, 0), 1.0))
                    .GenerateMesh(maxh=0.15))
    vols = np.asarray(Integrate(ngs.CoefficientFunction(1.0), fine, ngs.VOL,
                                element_wise=True), float)
    cx = np.asarray(Integrate(ngs.x, fine, ngs.VOL, element_wise=True),
                    float) / vols
    cy = np.asarray(Integrate(ngs.y, fine, ngs.VOL, element_wise=True),
                    float) / vols
    cz = np.asarray(Integrate(ngs.z, fine, ngs.VOL, element_wise=True),
                    float) / vols
    r = np.sqrt(cx ** 2 + cy ** 2 + cz ** 2)
    rho = (r <= 0.6).astype(float)
    nodal = NodalFromElementDensity(fine, rho)

    out = tmp_path / "sphere.stl"
    info = IsosurfaceStereolithographyFromGrid(fine, nodal, out, level=0.5, resolution=64,
                             smooth_iterations=smooth_iterations)
    assert info["watertight"] is True
    assert len(observed) == bool(smooth_iterations)
    assert info["smoothing_volume_drift"] == pytest.approx(
        observed[0] if observed else 0.0, abs=1e-12)
    v_exact = 4.0 / 3.0 * np.pi * 0.6 ** 3
    # Allow the expected one-layer inward bias of averaging a P0 step to P1.
    assert abs(info["volume"] - v_exact) / v_exact < 0.25, info["volume"]


def test_grid_iso_stl_rejects_flat_field(ball, tmp_path):
    pytest.importorskip("skimage")
    pytest.importorskip("trimesh")
    pytest.importorskip("scipy")
    nodal = NodalFromElementDensity(ball, np.full(ball.ne, 0.9))
    # everything iron at level 0.99 -> nothing to extract must RAISE,
    # not return an empty surface... level above the range:
    with pytest.raises(ValueError, match="outside the sampled"):
        IsosurfaceStereolithographyFromGrid(ball, nodal, tmp_path / "x.stl", level=0.99)


def test_smoothing_iteration_cap(ball, tmp_path):
    pytest.importorskip("skimage")
    pytest.importorskip("trimesh")
    pytest.importorskip("scipy")
    nodal = NodalFromElementDensity(ball, np.ones(ball.ne))
    with pytest.raises(ValueError, match="smooth_iterations"):
        IsosurfaceStereolithographyFromGrid(ball, nodal, tmp_path / "x.stl",
                          smooth_iterations=10)


@pytest.mark.parametrize(
    ("kwargs", "message"),
    [
        ({"resolution": 15}, "resolution"),
        ({"resolution": 129}, "resolution"),
        ({"resolution": 64.0}, "integer"),
        ({"cutoff_factor": 0.0}, "cutoff_factor"),
        ({"level": float("nan")}, "level"),
        ({"target_faces": 50}, "target_faces"),
    ],
)
def test_grid_iso_stl_rejects_unsafe_arguments(ball, tmp_path, kwargs,
                                                message):
    nodal = np.ones(ball.nv)
    with pytest.raises(ValueError, match=message):
        IsosurfaceStereolithographyFromGrid(ball, nodal, tmp_path / "x.stl", **kwargs)


def test_grid_iso_stl_rejects_nonfinite_nodal_field(ball, tmp_path):
    nodal = np.ones(ball.nv)
    nodal[0] = np.nan
    with pytest.raises(ValueError, match="non-finite"):
        IsosurfaceStereolithographyFromGrid(ball, nodal, tmp_path / "x.stl")


def test_vfrac_exodus_contract_and_sphere_volume(tmp_path):
    pytest.importorskip("netCDF4")
    pytest.importorskip("scipy")
    from netCDF4 import Dataset, chartostring
    import ngsolve as ngs

    # Same body definition as test_grid_iso_stl_recovers_a_known_sphere:
    # the coarse module fixture cannot represent an r=0.6 body in its
    # nodal field (mostly surface vertices), so use the finer mesh --
    # the two regeneration routes then share one A/B-comparable body.
    with TaskManager():
        fine = Mesh(OCCGeometry(Sphere(Pnt(0, 0, 0), 1.0))
                    .GenerateMesh(maxh=0.15))
    vols = np.asarray(Integrate(ngs.CoefficientFunction(1.0), fine, ngs.VOL,
                                element_wise=True), float)
    cx = np.asarray(Integrate(ngs.x, fine, ngs.VOL, element_wise=True),
                    float) / vols
    cy = np.asarray(Integrate(ngs.y, fine, ngs.VOL, element_wise=True),
                    float) / vols
    cz = np.asarray(Integrate(ngs.z, fine, ngs.VOL, element_wise=True),
                    float) / vols
    rho = (np.sqrt(cx ** 2 + cy ** 2 + cz ** 2) <= 0.6).astype(float)
    nodal = NodalFromElementDensity(fine, rho)

    info = WriteVolumeFractionExodus(fine, nodal, tmp_path / "vf", level=0.5,
                              cells=32, supersample=3)
    out = tmp_path / "vf.e.1.0"
    assert info["path"] == str(out) and out.is_file()
    v_exact = 4.0 / 3.0 * np.pi * 0.6 ** 3
    # One-layer inward bias of averaging the P0 step to P1, same band as
    # the STL sibling: the two routes regenerate the SAME blurred body.
    assert abs(info["v_vfrac"] / v_exact - 1.0) < 0.25

    ds = Dataset(str(out))
    try:
        names = [str(s).strip() for s in
                 chartostring(ds.variables["name_elem_var"][:])]
        assert names == ["VOID", "MAT_1"]
        void = np.asarray(ds.variables["vals_elem_var1eb1"][0])
        mat = np.asarray(ds.variables["vals_elem_var2eb1"][0])
        np.testing.assert_allclose(void + mat, 1.0, rtol=0, atol=1e-15)
        assert mat.min() >= 0.0 and mat.max() <= 1.0
        gnames = [str(s).strip() for s in
                  chartostring(ds.variables["name_glo_var"][:])]
        gvals = dict(zip(gnames, np.asarray(ds.variables["vals_glo_var"][0])))
        nx, ny, nz = (int(gvals["gxint"]), int(gvals["gyint"]),
                      int(gvals["gzint"]))
        assert [nx, ny, nz] == info["nel"]
        h = [(gvals["xmax"] - gvals["xmin"]) / nx,
             (gvals["ymax"] - gvals["ymin"]) / ny,
             (gvals["zmax"] - gvals["zmin"]) / nz]
        # cubic cells and the file-recomputed integral matches the report
        np.testing.assert_allclose(h, info["cell_size"], rtol=1e-12)
        np.testing.assert_allclose(mat.sum() * np.prod(h), info["v_vfrac"],
                                   rtol=1e-12)
    finally:
        ds.close()


def test_vfrac_exodus_rejects_bad_input(ball, tmp_path):
    pytest.importorskip("netCDF4")
    pytest.importorskip("scipy")
    with pytest.raises(ValueError, match="entries"):
        WriteVolumeFractionExodus(ball, np.ones(3), tmp_path / "bad")
    with pytest.raises(ValueError, match="zero volume"):
        WriteVolumeFractionExodus(ball, np.zeros(ball.nv), tmp_path / "empty",
                           level=0.5)


def _two_material_ball_fields(mesh):
    """core r<=0.3 / shell 0.3<r<=0.6 as two P1 nodal fields."""
    import ngsolve as ngs
    vols = np.asarray(Integrate(ngs.CoefficientFunction(1.0), mesh, ngs.VOL,
                                element_wise=True), float)
    cx = np.asarray(Integrate(ngs.x, mesh, ngs.VOL, element_wise=True),
                    float) / vols
    cy = np.asarray(Integrate(ngs.y, mesh, ngs.VOL, element_wise=True),
                    float) / vols
    cz = np.asarray(Integrate(ngs.z, mesh, ngs.VOL, element_wise=True),
                    float) / vols
    r = np.sqrt(cx ** 2 + cy ** 2 + cz ** 2)
    return (NodalFromElementDensity(mesh, (r <= 0.30).astype(float)),
            NodalFromElementDensity(mesh,
                                       ((r > 0.30) & (r <= 0.60)).astype(float)))


@pytest.fixture(scope="module")
def fine_ball():
    with TaskManager():
        return Mesh(OCCGeometry(Sphere(Pnt(0, 0, 0), 1.0))
                    .GenerateMesh(maxh=0.15))


def test_vfrac_exodus_multi_material_partition(fine_ball, tmp_path):
    pytest.importorskip("netCDF4")
    pytest.importorskip("scipy")
    from netCDF4 import Dataset, chartostring

    core, shell = _two_material_ball_fields(fine_ball)
    info = WriteVolumeFractionExodus(fine_ball, {"core": core, "shell": shell},
                              tmp_path / "two", level=0.5, cells=24,
                              supersample=3)
    rows = info["materials"]
    assert [row["name"] for row in rows] == ["core", "shell"]
    assert [row["id"] for row in rows] == [1, 2]
    # the partition is exhaustive: material integrals sum to the total
    np.testing.assert_allclose(sum(row["v_vfrac"] for row in rows),
                               info["v_vfrac"], rtol=1e-12)
    # same one-layer P0->P1 bias band as the single-material sibling
    v_core = 4.0 / 3.0 * np.pi * 0.30 ** 3
    v_shell = 4.0 / 3.0 * np.pi * (0.60 ** 3 - 0.30 ** 3)
    assert abs(rows[0]["v_vfrac"] / v_core - 1.0) < 0.35
    assert abs(rows[1]["v_vfrac"] / v_shell - 1.0) < 0.25

    ds = Dataset(str(tmp_path / "two.e.1.0"))
    try:
        names = [str(s).strip() for s in
                 chartostring(ds.variables["name_elem_var"][:])]
        assert names == ["VOID", "MAT_1", "MAT_2"]
        gnames = [str(s).strip() for s in
                  chartostring(ds.variables["name_glo_var"][:])]
        assert gnames[-3:] == ["num_mats", "mat[00]", "mat[01]"]
        gvals = dict(zip(gnames, np.asarray(ds.variables["vals_glo_var"][0])))
        assert gvals["num_mats"] == 2
        void = np.asarray(ds.variables["vals_elem_var1eb1"][0])
        m1 = np.asarray(ds.variables["vals_elem_var2eb1"][0])
        m2 = np.asarray(ds.variables["vals_elem_var3eb1"][0])
        # a PARTITION: no cell is over-filled and void takes the rest
        np.testing.assert_allclose(void + m1 + m2, 1.0, rtol=0, atol=1e-15)
        assert m1.min() >= 0.0 and m2.min() >= 0.0
        assert (m1 * m2 > 0).any(), "no cell straddles the interface"
        # the NetCDF global attributes are required by psculpt (absent ->
        # integer divide-by-zero crash, measured 2026-08-10)
        assert ds.getncattr("floating_point_word_size") == 8
        assert "api_version" in ds.ncattrs()
    finally:
        ds.close()


def test_vfrac_exodus_multi_material_rejects_bad_requests(fine_ball, tmp_path):
    pytest.importorskip("netCDF4")
    pytest.importorskip("scipy")
    core, shell = _two_material_ball_fields(fine_ball)
    with pytest.raises(ValueError, match="duplicate material names"):
        WriteVolumeFractionExodus(fine_ball, [("core", core), ("core", shell)],
                           tmp_path / "dup")
    with pytest.raises(ValueError, match="1..32 characters"):
        WriteVolumeFractionExodus(fine_ball, {"x" * 33: core}, tmp_path / "long")
    # a material that loses every sub-sample to the partition would create
    # an empty Sculpt block -- fail loudly instead
    with pytest.raises(ValueError, match="own no sub-sample"):
        WriteVolumeFractionExodus(fine_ball,
                           {"core": core, "ghost": np.zeros(fine_ball.nv)},
                           tmp_path / "ghost", cells=24, supersample=2)


def test_vfrac_single_material_name_reaches_the_report(fine_ball, tmp_path):
    pytest.importorskip("netCDF4")
    pytest.importorskip("scipy")
    core, _ = _two_material_ball_fields(fine_ball)
    info = WriteVolumeFractionExodus(fine_ball, core, tmp_path / "one",
                              cells=20, supersample=2, material_name="yoke")
    assert [row["name"] for row in info["materials"]] == ["yoke"]
    np.testing.assert_allclose(info["materials"][0]["v_vfrac"],
                               info["v_vfrac"], rtol=1e-12)
