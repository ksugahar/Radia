"""Surface-flux source loads for mixed total/reduced Omega.

For a divergence-free coil field ``int_Omega H_s . grad(v) dx`` equals
``oint (H_s . n_out) v ds``.  These tests pin the boundary orientation the
surface form relies on, check that the two discrete loads and the resulting
fields agree for a non-polynomial divergence-free source, and check that the
surface form refuses the cases it cannot represent (a linked source, a
permeability that is not the declared constant, a missing gate).
"""
from __future__ import annotations

import numpy as np
import pytest

ng = pytest.importorskip("ngsolve")

# The curl part of the manufactured source has total polynomial degree 11.
# The P1 default quadrature does not integrate it exactly: on the 2607 mesh
# it leaves a 1e-6 volume/surface discrepancy. Resolve source quadrature when
# checking the divergence identity, independently of the FE solution order.
SOURCE_BONUS_INTORDER = 8


def _mesh(maxh, *, point_gauge=False):
    from netgen.occ import Box, Glue, OCCGeometry, Pnt, X

    reduced = Box(Pnt(-1, -1, -1), Pnt(0, 1, 1))
    reduced.mat("reduced")
    reduced.faces.name = "reduced_outer"
    reduced.faces.Max(X).name = "source_total_interface"
    total = Box(Pnt(0, -1, -1), Pnt(1, 1, 1))
    total.mat("total")
    total.faces.name = "total_outer"
    total.faces.Min(X).name = "source_total_interface"
    mesh = ng.Mesh(OCCGeometry(Glue([reduced, total])).GenerateMesh(maxh=maxh))
    if point_gauge:
        from netgen.meshing import Element0D, PointId
        vertex = next(v for v in mesh.vertices if tuple(v.point) == (1, -1, -1))
        index = len(mesh.GetBBBoundaries()) + 1
        mesh.ngmesh.Add(Element0D(PointId(vertex.nr + 1), index=index))
        mesh.ngmesh.SetCD3Name(index, "GND")
        mesh = ng.Mesh(mesh.ngmesh)
    return mesh


def _divergence_free_source():
    # A gradient of the exterior point-charge potential (curl- and div-free
    # in the box) plus curl((0, 0, f)), which is div-free everywhere and has
    # current only in the reduced half x < 0, as a coil does (C1 at x = 0).
    r_x = ng.x - 2.5
    r2 = r_x * r_x + ng.y * ng.y + ng.z * ng.z
    gradient = ng.CF((r_x / r2**1.5, ng.y / r2**1.5, ng.z / r2**1.5))
    a = ng.IfPos(-ng.x, ng.x**2 * (ng.x + 1.0)**2, 0.0)
    b = (1.0 - ng.y**2)**2
    c = (1.0 - ng.z**2)**2
    da_dx = ng.IfPos(-ng.x, 2.0 * ng.x * (ng.x + 1.0) * (2.0 * ng.x + 1.0), 0.0)
    db_dy = -4.0 * ng.y * (1.0 - ng.y**2)
    return gradient + ng.CF((a * db_dy * c, -da_dx * b * c, 0.0))


def test_mixed_point_gauge_does_not_absorb_source_flux():
    from netgen.meshing import Element0D, PointId
    from radia.kelvin_solver import (
        ProjectSourceTotalHodge, SolveMagnetostaticMixedTotalReducedOmegaKelvin)
    mesh = _mesh(0.7)
    # The finite mixed route puts its point gauge in the total-potential space.
    candidates = [v.nr for v in mesh.vertices if v.point[0] > 0.99]
    first = len(mesh.GetBBBoundaries()) + 1
    for index, vertex in enumerate((min(candidates), max(candidates)), first):
        mesh.ngmesh.Add(Element0D(PointId(vertex+1), index=index))
        mesh.ngmesh.SetCD3Name(index, f'gauge_{index}')
    mesh = ng.Mesh(mesh.ngmesh)
    source = ng.CF((ng.exp(.5*ng.x)*ng.cos(.5*ng.y),
                    -ng.exp(.5*ng.x)*ng.sin(.5*ng.y), 0.0))
    with ng.TaskManager():
        hodge = ProjectSourceTotalHodge(
            mesh, source, ('total',), order=2, bonus_intorder=0,
            source_load='surface_flux', tangential_tolerance=.2)
        results = [SolveMagnetostaticMixedTotalReducedOmegaKelvin(
            mesh, source, hodge['potential'], 1., (3., 0., 0.),
            mu_r_by_material={'reduced': 1., 'total': 50.},
            reduced_materials=('reduced',), total_materials=('total',),
            interface_boundary='source_total_interface', order=2, bonus_intorder=0,
            dirichlet_bbbnd=f'gauge_{index}', return_system=True,
            total_source_materials=('total',), total_source_h=source,
            total_source_potential=hodge['potential'],
            reduced_source_load='surface_flux', total_source_load='surface_flux')
            for index in (first, first+1)]
        for result in results:
            assert result['linear_residual']['all_dofs']['relative'] < 1e-8
        delta = results[0]['B_cf']-results[1]['B_cf']
        error = ng.Integrate(ng.InnerProduct(delta, delta), mesh)
        norm = ng.Integrate(ng.InnerProduct(results[0]['B_cf'], results[0]['B_cf']), mesh)
        assert np.sqrt(error/norm) < 1e-10


def test_boundary_normal_points_from_domin_to_domout():
    from radia.kelvin_solver import MaterialSetBoundarySigns

    mesh = _mesh(0.5)
    position = ng.CF((ng.x, ng.y, ng.z))
    for material, volume in (("reduced", 4.0), ("total", 4.0)):
        signs = MaterialSetBoundarySigns(mesh, (material,))
        flux = ng.Integrate(
            mesh.BoundaryCF(signs, default=0.0) * ng.InnerProduct(position, ng.specialcf.normal(3))
            * ng.ds(definedon=mesh.Boundaries("|".join(signs))), mesh)
        assert flux / 3.0 == pytest.approx(volume, rel=1e-12)
    assert MaterialSetBoundarySigns(mesh, ("reduced",))["source_total_interface"] == 1.0
    assert MaterialSetBoundarySigns(mesh, ("total",))["source_total_interface"] == -1.0


def test_shared_label_cannot_carry_one_orientation():
    from radia.kelvin_solver import MaterialSetBoundarySigns
    from netgen.occ import Box, Glue, OCCGeometry, Pnt

    left = Box(Pnt(-1, -1, -1), Pnt(0, 1, 1)); left.mat("a"); left.faces.name = "outer"
    right = Box(Pnt(0, -1, -1), Pnt(1, 1, 1)); right.mat("b"); right.faces.name = "outer"
    mesh = ng.Mesh(OCCGeometry(Glue([left, right])).GenerateMesh(maxh=0.7))
    with pytest.raises(ValueError, match="exclusive labels|both orientations"):
        MaterialSetBoundarySigns(mesh, ("a",))


@pytest.mark.parametrize("order", [1, 2])
def test_surface_flux_load_matches_the_volume_load(order):
    from radia.kelvin_solver import (
        ProjectSourceTotalHodge, SolveMagnetostaticMixedTotalReducedOmegaKelvin)

    mesh = _mesh(0.4, point_gauge=True)
    source = _divergence_free_source()
    common = dict(mu_r_by_material={"reduced": 1.0, "total": 50.0},
                  reduced_materials=("reduced",), total_materials=("total",),
                  interface_boundary="source_total_interface", order=order,
                  bonus_intorder=SOURCE_BONUS_INTORDER,
                  dirichlet_bbbnd="GND", return_system=True,
                  total_source_materials=("total",))
    with ng.TaskManager():
        volume_hodge = ProjectSourceTotalHodge(
            mesh, source, ("total",), order=order, bonus_intorder=SOURCE_BONUS_INTORDER)
        surface_hodge = ProjectSourceTotalHodge(
            mesh, source, ("total",), order=order, source_load="surface_flux",
            tangential_tolerance=0.2, bonus_intorder=SOURCE_BONUS_INTORDER)
        volume = SolveMagnetostaticMixedTotalReducedOmegaKelvin(
            mesh, source, volume_hodge["potential"], 1.0, (3.0, 0.0, 0.0),
            total_source_h=volume_hodge["harmonic_field"], **common)
        surface = SolveMagnetostaticMixedTotalReducedOmegaKelvin(
            mesh, source, surface_hodge["potential"], 1.0, (3.0, 0.0, 0.0),
            total_source_h=source, total_source_potential=surface_hodge["potential"],
            reduced_source_load="surface_flux", total_source_load="surface_flux", **common)

    gradient_difference = ng.sqrt(ng.Integrate(
        ng.InnerProduct(ng.grad(volume_hodge["potential"]) - ng.grad(surface_hodge["potential"]),
                        ng.grad(volume_hodge["potential"]) - ng.grad(surface_hodge["potential"]))
        * ng.dx(definedon=mesh.Materials("total")), mesh))
    gradient_norm = ng.sqrt(ng.Integrate(
        ng.InnerProduct(ng.grad(volume_hodge["potential"]), ng.grad(volume_hodge["potential"]))
        * ng.dx(definedon=mesh.Materials("total")), mesh))
    assert gradient_difference / gradient_norm < 1e-7
    assert surface_hodge["relative_harmonic_norm"] is None
    assert 0.0 <= surface_hodge["relative_tangential_residual"] < 0.2

    # The test mesh has no point gauge, so compare the reduced-block load and
    # physical fields rather than whole vectors that carry additive constants.
    n_reduced = volume["fes_reduced"].ndof
    loads = [result["system"]["linear_form"].vec.FV().NumPy()[:n_reduced]
             for result in (volume, surface)]
    assert np.linalg.norm(loads[1] - loads[0]) / np.linalg.norm(loads[0]) < 1e-6
    balance = surface["source_loads"]["surface_flux_balance"]
    assert set(balance) == {"reduced", "total:total"}
    assert all(item["relative_flux_imbalance"] < 1e-6 for item in balance.values())
    for point in ((-0.5, 0.15, -0.1), (-0.15, -0.2, 0.25), (0.5, 0.1, 0.2), (0.2, -0.3, -0.1)):
        expected = np.asarray(volume["H_cf"](mesh(*point)))
        actual = np.asarray(surface["H_cf"](mesh(*point)))
        assert np.linalg.norm(actual - expected) <= 1e-7 * max(np.linalg.norm(expected), 1.0)


@pytest.mark.parametrize("order", [1, 2])
@pytest.mark.parametrize("on_boundary", [False, True])
def test_nodal_interpolant_reproduces_its_polynomial_space(order, on_boundary):
    from radia.kelvin_solver import InterpolateSourceField

    mesh = _mesh(0.5)  # straight-sided, so physical polynomials are in the space
    region = (mesh.Boundaries("source_total_interface|total_outer") if on_boundary
              else mesh.Materials("total"))
    polynomial = (ng.CF((1 + ng.x + 2 * ng.y - ng.z, 3 * ng.x - ng.y, ng.z - 0.5))
                  if order == 1 else
                  ng.CF((ng.x * ng.x - ng.y * ng.z, ng.x * ng.y + ng.z, 1 - ng.z * ng.z)))
    result = InterpolateSourceField(mesh, polynomial, region, order=order)
    measure = (ng.ds(definedon=region) if on_boundary else ng.dx(definedon=region))
    difference = result["field"] - polynomial
    error = ng.Integrate(ng.InnerProduct(difference, difference) * measure, mesh)
    norm = ng.Integrate(ng.InnerProduct(polynomial, polynomial) * measure, mesh)
    assert (error / norm) ** 0.5 < 1e-12
    vertices = {v.nr for element in mesh.Elements(ng.BND if on_boundary else ng.VOL)
                if (element.mat in ("source_total_interface", "total_outer")
                    if on_boundary else element.mat == "total")
                for v in element.vertices}
    assert result["nodes"] >= len(vertices)
    if order == 1:
        assert result["nodes"] == len(vertices)


@pytest.fixture(scope="module")
def nonlinear_case():
    import math
    from netgen.meshing import Element0D
    from radia.kelvin_solver import ProjectSourceInterfacePotential

    mesh = _mesh(0.5)
    material = mesh.GetMaterials().index("total") + 1
    vertex = next(v for e in mesh.ngmesh.Elements3D() if e.index == material
                  for v in e.vertices if mesh.ngmesh.Points()[v].p[0] > 0.)
    gauge = len(mesh.GetBBBoundaries()) + 1
    mesh.ngmesh.Add(Element0D(vertex, index=gauge))
    mesh.ngmesh.SetCD3Name(gauge, "GND")
    mesh = ng.Mesh(mesh.ngmesh)
    source = _divergence_free_source()
    mu0 = 4.0e-7 * math.pi
    # Saturating, so the constitutive update is genuinely nonlinear here.
    table = ((0.0, 0.0), (0.5, 0.5 * mu0 * 2000.0), (2.0, 1.4e-3), (8.0, 2.0e-3), (40.0, 2.4e-3))
    with ng.TaskManager():
        potential = ProjectSourceInterfacePotential(
            mesh, source, "source_total_interface", order=2, relative_tolerance=0.05)["potential"]
    return mesh, source, potential, table


_LANES = {
    "newton_p1": dict(order=1),
    "newton_p2": dict(order=2),
}


def _nonlinear_solve(case, lane, load):
    from radia.mixed_omega_newton import SolveMagnetostaticMixedTotalReducedOmegaNewtonKelvin

    mesh, source, potential, table = case
    common = dict(bh_table=table, nonlinear_materials=("total",), reduced_materials=("reduced",),
                  total_materials=("total",), interface_boundary="source_total_interface",
                  dirichlet_bbbnd="GND", kelvin_mats=(), reduced_source_load=load,
                  bonus_intorder=SOURCE_BONUS_INTORDER)
    with ng.TaskManager():
        return SolveMagnetostaticMixedTotalReducedOmegaNewtonKelvin(
            mesh, source, potential, 1.0, (3.0, 0.0, 0.0), tolerance=1e-8,
            residual_tolerance=1e-10, **_LANES[lane], **common)


@pytest.mark.parametrize("lane", sorted(_LANES))
def test_nonlinear_reduced_surface_flux_matches_the_volume_load(nonlinear_case, lane):
    """Air keeps mu0 under a B(H) iron, so the reduced surface identity holds."""
    mesh = nonlinear_case[0]
    volume = _nonlinear_solve(nonlinear_case, lane, "volume")
    surface = _nonlinear_solve(nonlinear_case, lane, "surface_flux")
    assert volume["nonlinear_stats"]["converged"] and surface["nonlinear_stats"]["converged"]
    points = ((-0.5, 0.15, -0.1), (-0.15, -0.2, 0.25), (-0.8, 0.5, 0.5),
              (0.5, 0.1, 0.2), (0.2, -0.3, -0.1), (0.05, 0.0, 0.0))
    expected = np.asarray([volume["B_cf"](mesh(*point)) for point in points])
    actual = np.asarray([surface["B_cf"](mesh(*point)) for point in points])
    # Relative to the field scale: the iron points see a field far below the air's.
    scale = np.linalg.norm(expected, axis=1).max()
    assert np.linalg.norm(actual - expected, axis=1).max() <= 1e-6 * scale


@pytest.mark.parametrize("case, expected", [
    ("bh_gate_passes", ["surface_flux"]),
    ("bh_gate_fails", ["surface_flux", "volume"]),
    ("linear", ["surface_flux"]),
    ("linear_gate_fails", ["surface_flux", "volume"]),
])
def test_auto_source_load_prefers_the_gated_surface_route(monkeypatch, case, expected):
    """Default loads under total_hodge: gated surface flux, volume only after a failed gate."""
    import warnings

    import radia.kelvin_solver as kelvin
    from radia.static_electromagnet import (
        StaticElectromagnetMixedDomain, SolveStaticElectromagnetMixedTotalReducedOmega)

    calls = []

    class Stop(Exception):
        pass

    def hodge(mesh, H_s, materials, *, source_load, tangential_tolerance, **kwargs):
        calls.append(source_load)
        if case.endswith("gate_fails") and source_load == "surface_flux":
            raise kelvin.SurfaceFluxGateFailed(0.2, tangential_tolerance)
        assert (tangential_tolerance is not None) == (source_load == "surface_flux")
        return {"potential": 0.0, "harmonic_field": None, "relative_harmonic_norm": None,
                "bonus_intorder": 4}

    def stop(*args, **kwargs):
        raise Stop

    monkeypatch.setattr(kelvin, "ProjectSourceTotalHodge", hodge)
    monkeypatch.setattr(kelvin, "ProjectSourceInterfacePotential", stop)
    monkeypatch.setattr(StaticElectromagnetMixedDomain, "_validate_mesh_labels",
                        lambda self, *args: None)
    domain = StaticElectromagnetMixedDomain(
        reduced_materials=("air",), total_materials=("iron", "kelvin"), nonlinear_materials=("iron",))
    material = ({"linear_mu_r_by_material": {"iron": 100.0}} if case.startswith("linear")
                else {"bh_table": [[0.0, 0.0], [1.0, 1.0]]})
    with warnings.catch_warnings(record=True) as caught, pytest.raises(Stop):
        warnings.simplefilter("always")
        SolveStaticElectromagnetMixedTotalReducedOmega(
            _mesh(0.6), ng.CF((0.0, 0.0, 1.0)), domain, 1.0, (0.0, 0.0, 0.0), order=1,
            source_potential_contract="total_hodge", source_trace_tolerance=0.05, **material)
    assert calls == expected
    # The fallback is never silent: it warns with the measured gate.
    fallback = [w for w in caught if "selected 'volume'" in str(w.message)]
    if case.endswith("gate_fails"):
        assert len(fallback) == 1 and issubclass(fallback[0].category, RuntimeWarning)
        assert "2.000e-01 exceeds 5.000e-02" in str(fallback[0].message)
    else:
        assert fallback == []


@pytest.mark.parametrize("linear", [True, False])
@pytest.mark.parametrize("load, remainder", [("auto", "dropped"), ("volume_diagnostic", "volume")])
def test_total_potential_iron_carries_no_coil_field(monkeypatch, linear, load, remainder):
    """The surface route solves H = -grad(phi) in the iron: no H_s term reaches the solver."""
    import radia.kelvin_solver as kelvin
    import radia.mixed_omega_newton as newton
    from radia.static_electromagnet import (
        StaticElectromagnetMixedDomain, SolveStaticElectromagnetMixedTotalReducedOmega)

    received = {}

    def solve(*args, **kwargs):
        received.update(kwargs)
        return {}

    monkeypatch.setattr(kelvin, "ProjectSourceTotalHodge", lambda *args, **kwargs: {
        "potential": 0.0, "harmonic_field": "H_s remainder", "relative_harmonic_norm": None,
        "bonus_intorder": 4})
    monkeypatch.setattr(kelvin, "SolveMagnetostaticMixedTotalReducedOmegaKelvin", solve)
    monkeypatch.setattr(newton, "SolveMagnetostaticMixedTotalReducedOmegaNewtonKelvin", solve)
    monkeypatch.setattr(StaticElectromagnetMixedDomain, "_validate_mesh_labels",
                        lambda self, *args: None)
    domain = StaticElectromagnetMixedDomain(
        reduced_materials=("air",), total_materials=("iron", "kelvin"),
        nonlinear_materials=() if linear else ("iron",))
    material = ({"linear_mu_r_by_material": {"iron": 100.0}} if linear
                else {"bh_table": [[0.0, 0.0], [1.0, 1.0]]})
    result = SolveStaticElectromagnetMixedTotalReducedOmega(
        _mesh(0.6), ng.CF((0.0, 0.0, 1.0)), domain, 1.0, (0.0, 0.0, 0.0), order=1,
        source_potential_contract="total_hodge", source_trace_tolerance=0.05,
        kelvin_source_h=ng.CF((0.0, 0.0, 0.0)), total_source_load=load, **material)
    dropped = remainder == "dropped"
    assert received["total_source_h"] == (None if dropped else "H_s remainder")
    assert received["total_source_materials"] == (() if dropped else ("iron",))
    assert received.get("total_source_load", "volume") == "volume"
    assert received["linear_solver"] == "cg"
    trace = result["static_electromagnet_contract"]["source_trace"]
    assert trace["iron_harmonic_remainder"] == remainder
    assert trace["source_projection_materials"] == ["iron"]


@pytest.mark.parametrize("linear", [True, False])
@pytest.mark.parametrize("load, tolerance, links, message", [
    ("auto", None, False, "requires source_trace_tolerance"),
    ("surface_flux", None, False, "requires source_trace_tolerance"),
    ("volume", None, False, "requires source_trace_tolerance"),
    ("volume", 0.05, False, "'volume' is refused"),
    ("volume", 0.05, True, None),
    ("volume_diagnostic", None, False, None),
])
def test_volume_load_in_iron_needs_a_linking_source_or_the_diagnostic_name(
        monkeypatch, linear, load, tolerance, links, message):
    """No silent or copied "volume": it hid 10-18 % iron errors behind an exact gap field."""
    import radia.kelvin_solver as kelvin
    from radia.static_electromagnet import (
        StaticElectromagnetMixedDomain, SolveStaticElectromagnetMixedTotalReducedOmega)

    calls = []

    class Stop(Exception):
        pass

    def hodge(*args, source_load, tangential_tolerance, **kwargs):
        calls.append(source_load)
        if links and source_load == "surface_flux":
            raise kelvin.SurfaceFluxGateFailed(0.2, tangential_tolerance)
        return {"potential": 0.0, "harmonic_field": None, "relative_harmonic_norm": None,
                "bonus_intorder": 4}

    def stop(*args, **kwargs):
        raise Stop

    monkeypatch.setattr(kelvin, "ProjectSourceTotalHodge", hodge)
    monkeypatch.setattr(kelvin, "ProjectSourceInterfacePotential", stop)
    monkeypatch.setattr(StaticElectromagnetMixedDomain, "_validate_mesh_labels",
                        lambda self, *args: None)
    domain = StaticElectromagnetMixedDomain(
        reduced_materials=("air",), total_materials=("iron", "kelvin"), nonlinear_materials=("iron",))
    material = ({"linear_mu_r_by_material": {"iron": 100.0}} if linear
                else {"bh_table": [[0.0, 0.0], [1.0, 1.0]]})
    with pytest.raises(ValueError if message else Stop, match=message):
        SolveStaticElectromagnetMixedTotalReducedOmega(
            _mesh(0.6), ng.CF((0.0, 0.0, 1.0)), domain, 1.0, (0.0, 0.0, 0.0), order=1,
            source_potential_contract="total_hodge", source_trace_tolerance=tolerance,
            total_source_load=load, **material)
    if message is None:
        assert calls[-1] == "volume"


@pytest.mark.parametrize("explicit, error", [
    ("surface_flux", "gate"),       # an explicit request never falls back
    ("auto", "other_runtime"),      # only the typed gate failure selects the volume load
])
def test_source_load_fallback_is_limited_to_the_auto_gate(monkeypatch, explicit, error):
    import radia.kelvin_solver as kelvin
    from radia.static_electromagnet import (
        StaticElectromagnetMixedDomain, SolveStaticElectromagnetMixedTotalReducedOmega)

    calls = []

    def hodge(mesh, H_s, materials, *, source_load, tangential_tolerance, **kwargs):
        calls.append(source_load)
        if error == "gate":
            raise kelvin.SurfaceFluxGateFailed(0.2, tangential_tolerance)
        raise RuntimeError("surface_flux Hodge projection: boundary tangential residual 0.2")

    monkeypatch.setattr(kelvin, "ProjectSourceTotalHodge", hodge)
    monkeypatch.setattr(StaticElectromagnetMixedDomain, "_validate_mesh_labels",
                        lambda self, *args: None)
    domain = StaticElectromagnetMixedDomain(
        reduced_materials=("air",), total_materials=("iron", "kelvin"), nonlinear_materials=("iron",))
    expected = kelvin.SurfaceFluxGateFailed if error == "gate" else RuntimeError
    with pytest.raises(expected):
        SolveStaticElectromagnetMixedTotalReducedOmega(
            _mesh(0.6), ng.CF((0.0, 0.0, 1.0)), domain, 1.0, (0.0, 0.0, 0.0), order=1,
            source_potential_contract="total_hodge", source_trace_tolerance=0.05,
            total_source_load=explicit, bh_table=[[0.0, 0.0], [1.0, 1.0]])
    assert calls == ["surface_flux"]


@pytest.mark.parametrize("order", [1, 2])
def test_amg_cg_reproduces_the_direct_total_potential_solution(order):
    from radia.kelvin_solver import (
        ProjectSourceTotalHodge, SolveMagnetostaticMixedTotalReducedOmegaKelvin)

    mesh = _mesh(0.4, point_gauge=True)
    source = _divergence_free_source()
    fields = {}
    with ng.TaskManager():
        for solver in ("direct", "cg"):
            hodge = ProjectSourceTotalHodge(
                mesh, source, ("total",), order=order, source_load="surface_flux",
                tangential_tolerance=0.2, bonus_intorder=SOURCE_BONUS_INTORDER,
                linear_solver=solver)
            result = SolveMagnetostaticMixedTotalReducedOmegaKelvin(
                mesh, source, hodge["potential"], 1.0, (3.0, 0.0, 0.0),
                mu_r_by_material={"reduced": 1.0, "total": 1.0e4},
                reduced_materials=("reduced",), total_materials=("total",),
                interface_boundary="source_total_interface", order=order,
                bonus_intorder=SOURCE_BONUS_INTORDER, dirichlet_bbbnd="GND",
                linear_solver=solver)
            assert result["linear_solver"] == hodge["linear_solver"] == solver
            for record in (result, hodge):
                assert (record["linear_iterations"] is None) == (solver == "direct")
            fields[solver] = result["B_cf"]
        difference = fields["cg"] - fields["direct"]
        for material in ("reduced", "total"):
            error, norm = (ng.Integrate(ng.InnerProduct(b, b), mesh,
                                        definedon=mesh.Materials(material))
                           for b in (difference, fields["direct"]))
            assert (error / norm) ** 0.5 < 1e-7
    with pytest.raises(ValueError, match="linear_solver"):
        ProjectSourceTotalHodge(mesh, source, ("total",), linear_solver="amg")


def test_surface_flux_hodge_refuses_a_linked_source():
    from netgen.occ import Box, OCCGeometry, Pnt
    from radia.kelvin_solver import ProjectSourceTotalHodge

    # One ring-shaped iron body around the x axis, linked by the line current.
    ring = Box(Pnt(-0.5, -1.0, -1.0), Pnt(0.5, 1.0, 1.0)) - Box(
        Pnt(-0.6, -0.4, -0.4), Pnt(0.6, 0.4, 0.4))
    ring.mat("total")
    ring.faces.name = "ring"
    mesh = ng.Mesh(OCCGeometry(ring).GenerateMesh(maxh=0.35))
    radius2 = ng.y * ng.y + ng.z * ng.z
    linked = ng.CF((0.0, -ng.z / radius2, ng.y / radius2))
    with ng.TaskManager():
        with pytest.raises(RuntimeError, match="tangential residual"):
            ProjectSourceTotalHodge(mesh, linked, ("total",), order=2,
                                       source_load="surface_flux", tangential_tolerance=0.05)


def test_surface_flux_needs_its_gate_and_its_permeability():
    from radia.kelvin_solver import (
        MU_0, ProjectSourceTotalHodge, SolveMagnetostaticMixedTotalReducedOmegaKelvin)

    mesh = _mesh(0.6, point_gauge=True)
    source = _divergence_free_source()
    with pytest.raises(ValueError, match="tangential_tolerance"):
        ProjectSourceTotalHodge(mesh, source, ("total",), source_load="surface_flux")
    with pytest.raises(ValueError, match="source_load"):
        ProjectSourceTotalHodge(mesh, source, ("total",), source_load="nodal")
    common = dict(reduced_materials=("reduced",), total_materials=("total",),
                  interface_boundary="source_total_interface", order=1, dirichlet_bbbnd="GND")
    with ng.TaskManager(), pytest.raises(ValueError, match="assembled permeability"):
        SolveMagnetostaticMixedTotalReducedOmegaKelvin(
            mesh, source, 0.0, 1.0, (3.0, 0.0, 0.0),
            mu_cf=ng.CF(5.0 * MU_0), mu_r_by_material={"reduced": 1.0, "total": 5.0},
            reduced_source_load="surface_flux", **common)
    with pytest.raises(ValueError, match="total_source_potential"):
        SolveMagnetostaticMixedTotalReducedOmegaKelvin(
            mesh, source, 0.0, 1.0, (3.0, 0.0, 0.0), mu_r_by_material={"total": 5.0},
            total_source_load="surface_flux", **common)
