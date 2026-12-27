import warnings

import numpy as np
import pytest

import ngsolve as ng
from radia.meshed_current import SolveClosedCoilCurrent


@pytest.fixture(scope="module")
def ring():
    from netgen.occ import Box, Pnt, Glue, OCCGeometry
    parts = [Box(Pnt(1,-1,0),Pnt(2,1,1)), Box(Pnt(-2,-1,0),Pnt(-1,1,1)),
             Box(Pnt(-2,1,0),Pnt(2,2,1)), Box(Pnt(-2,-2,0),Pnt(2,-1,1))]
    for i, part in enumerate(parts):
        part.mat("drive" if i == 0 else "return")
    return ng.Mesh(OCCGeometry(Glue(parts)).GenerateMesh(maxh=.7))


def solve(mesh, current):
    drive = mesh.MaterialCF({"drive":ng.CF((0,1,0))}, default=ng.CF((0,0,0)))
    with ng.TaskManager():
        return SolveClosedCoilCurrent(mesh, drive, current_A=current,
                    drive_length_m=2, materials=("drive","return"), inverse="sparsecholesky")


def test_current_conservation_sign_and_zero(ring):
    positive, negative, zero = (solve(ring,i) for i in (2,-2,0))
    assert positive['stats']['relative_divergence'] < 1e-10
    assert positive['stats']['linear_relative_residual'] < 1e-10
    assert positive['stats']['section_current_A'] == pytest.approx(2,abs=1e-12)
    np.testing.assert_allclose(negative['current'].vec.FV().NumPy(),
                              -positive['current'].vec.FV().NumPy(),atol=1e-12)
    np.testing.assert_array_equal(zero['current'].vec.FV().NumPy(),0)


def test_rt0_schur_preserves_original_saddle_solution(ring, monkeypatch):
    from scipy.sparse import coo_matrix, diags
    from scipy.linalg import solve as dense_solve
    import radia.meshed_current as module

    actual = module._solve_rt0_saddle

    def checked(matrix, rhs, free, velocity_dofs):
        from radia.ngsolve_sparse import RealSparseMatrixType
        rows, cols, values = matrix.COO()
        full = coo_matrix((np.asarray(values), (rows, cols)),
                          shape=(matrix.height, matrix.width)).tocsr()
        if isinstance(matrix, RealSparseMatrixType(symmetric=True)):
            full = full + full.T - diags(full.diagonal())
        active = np.flatnonzero(np.array(list(free), dtype=bool))
        reference = dense_solve(full[active][:, active].toarray(),
                                rhs.FV().NumPy()[active])
        result, residual, iterations = actual(matrix, rhs, free, velocity_dofs)
        np.testing.assert_allclose(result.FV().NumPy()[active], reference,
                                   rtol=1e-10, atol=1e-11)
        return result, residual, iterations

    monkeypatch.setattr(module, "_solve_rt0_saddle", checked)
    result = solve(ring, 2)
    assert result['stats']['linear_solver'] == 'pressure_schur_cg'
    assert result['stats']['inverse'] == 'sparsecholesky'


def test_gradient_drive_has_no_closed_current(ring):
    with ng.TaskManager(), pytest.raises(ValueError,match="closed current path"):
        SolveClosedCoilCurrent(ring, ng.CF((1,0,0)), current_A=1,
                                 drive_length_m=1, materials=("drive","return"))


@pytest.mark.parametrize('current,length', [(float('nan'),1),(1,0),(1,float('inf'))])
def test_invalid_normalization(ring,current,length):
    with pytest.raises(ValueError,match="finite"):
        SolveClosedCoilCurrent(ring,ng.CF((0,1,0)),current_A=current,
                                 drive_length_m=length,materials=("drive","return"))


def test_disconnected_coils_require_separate_normalization():
    from netgen.occ import Box, Pnt, Glue, OCCGeometry
    first=Box(Pnt(0,0,0),Pnt(1,1,1))
    second=Box(Pnt(2,0,0),Pnt(3,1,1))
    first.mat('coil'); second.mat('coil')
    mesh=ng.Mesh(OCCGeometry(Glue([first,second])).GenerateMesh(maxh=1))
    with pytest.raises(ValueError,match='face-connected'):
        SolveClosedCoilCurrent(mesh,ng.CF((0,1,0)),current_A=1,drive_length_m=1)


# --- A-phi (scalar potential with one thick cut) --------------------------------

from radia.meshed_current import SolveClosedCoilCurrentPhi  # noqa: E402


def ring_mesh(maxh):
    from netgen.occ import Box, Pnt, Glue, OCCGeometry
    parts = [Box(Pnt(1,-1,0),Pnt(2,1,1)), Box(Pnt(-2,-1,0),Pnt(-1,1,1)),
             Box(Pnt(-2,1,0),Pnt(2,2,1)), Box(Pnt(-2,-2,0),Pnt(2,-1,1))]
    for i, part in enumerate(parts):
        part.mat("drive" if i == 0 else "return")
    return ng.Mesh(OCCGeometry(Glue(parts)).GenerateMesh(maxh=maxh))


def solve_phi(mesh, current, radius=1.0, origin=(1.5, 0.0, 0.5)):
    with ng.TaskManager():
        return SolveClosedCoilCurrentPhi(
            mesh, current_A=current, cut_origin=origin, cut_normal=(0, 1, 0),
            cut_radius_m=radius, inverse="cg_amg", materials=("drive", "return"))


def test_phi_current_sign_value_and_weak_divergence(ring):
    positive, negative, zero = (solve_phi(ring, i) for i in (2, -2, 0))
    stats = positive["stats"]
    assert stats["relative_weak_divergence"] < 1e-10
    assert stats["cut_face_flux_A"] == pytest.approx(2, rel=0.05)
    drive = ring.MaterialCF({"drive": ng.CF((0, 1, 0))}, default=ng.CF((0, 0, 0)))
    section = ng.Integrate(ng.InnerProduct(positive["current"], drive), ring,
                           definedon=ring.Materials("drive")) / 2
    assert section == pytest.approx(2, rel=0.05)
    for p, n in zip(positive["components"], negative["components"]):
        np.testing.assert_allclose(n.vec.FV().NumPy(), -p.vec.FV().NumPy(), atol=1e-12)
    for z in zero["components"]:
        np.testing.assert_array_equal(z.vec.FV().NumPy(), 0)


def test_phi_current_is_orthogonal_to_all_mesh_gradients(ring):
    current = solve_phi(ring, 2)["current"]
    space = ng.H1(ring, order=1)
    w = space.TestFunction()
    region = ring.Materials("drive|return")
    load = ng.LinearForm(space)
    load += ng.InnerProduct(current, ng.grad(w)) * ng.dx(definedon=region)
    basis = ng.GridFunction(space)
    integrand = ng.Norm(current) * ng.Norm(ng.grad(basis))
    scales = np.empty(space.ndof)
    with ng.TaskManager():
        load.Assemble()
        # The gradient norm is nonlinear in a test proxy. Evaluate it on
        # each unit basis function before integrating the positive scale.
        basis.vec[:] = 0.0
        for i in range(space.ndof):
            basis.vec[i] = 1.0
            scales[i] = ng.Integrate(integrand, ring, definedon=region)
            basis.vec[i] = 0.0
    scale = np.linalg.norm(scales)
    assert np.isfinite(scale) and scale > 0.0
    assert np.linalg.norm(load.vec.FV().NumPy()) < 1e-11 * scale


def test_phi_and_mixed_currents_converge_to_one_distribution():
    differences = []
    for maxh in (.7, .35):
        mesh = ring_mesh(maxh)
        drive = mesh.MaterialCF({"drive": ng.CF((0, 1, 0))}, default=ng.CF((0, 0, 0)))
        with ng.TaskManager():
            mixed = SolveClosedCoilCurrent(mesh, drive, current_A=2, drive_length_m=2,
                                              materials=("drive", "return"))["current"]
        primal = solve_phi(mesh, 2)["current"]
        region = mesh.Materials("drive|return")
        delta = ng.Integrate(ng.InnerProduct(primal - mixed, primal - mixed), mesh, definedon=region)
        norm = ng.Integrate(ng.InnerProduct(mixed, mixed), mesh, definedon=region)
        differences.append(float(np.sqrt(delta / norm)))
    assert differences[1] < differences[0] < 0.5


def test_phi_cg_amg_matches_the_direct_solve(ring):
    kwargs = dict(current_A=2.0, cut_origin=(1.5, 0.0, 0.5), cut_normal=(0, 1, 0),
                  cut_radius_m=1.0, materials=("drive", "return"))
    with ng.TaskManager():
        default = SolveClosedCoilCurrentPhi(ring, inverse="cg_amg", **kwargs)
        direct = SolveClosedCoilCurrentPhi(ring, inverse="sparsecholesky", **kwargs)
    assert default["stats"]["inverse"] == "cg_amg"
    for a, b in zip(default["components"], direct["components"]):
        np.testing.assert_allclose(a.vec.FV().NumPy(), b.vec.FV().NumPy(), rtol=0,
                                   atol=1e-9 * np.max(np.abs(b.vec.FV().NumPy())))
    # phi is built on first access and is the same potential (one gauged vertex).
    assert "phi" not in default
    phi_default, phi_direct = default["phi"].vec.FV().NumPy(), direct["phi"].vec.FV().NumPy()
    np.testing.assert_allclose(phi_default, phi_direct, rtol=0, atol=1e-9 * np.max(np.abs(phi_direct)))
    assert default["phi"] is default["phi"]


def test_phi_cut_must_cross_and_span_the_conductor(ring):
    # A radius smaller than the unit section's half diagonal cuts only part of it.
    with pytest.raises(ValueError, match="does not span"):
        solve_phi(ring_mesh(.25), 1, radius=0.3)
    with pytest.raises(ValueError, match="does not cross"):
        solve_phi(ring, 1, origin=(1.5, 0.0, 5.0), radius=0.5)
    with pytest.raises(ValueError, match="positive cut radius"):
        solve_phi(ring, 1, radius=0.0)


def round_coil(maxh=.5, quarter=False, order=1):
    from netgen.occ import Box, Cylinder, OCCGeometry, Pnt, Z
    coil = Cylinder(Pnt(0,0,0), Z, r=2, h=1) - Cylinder(Pnt(0,0,0), Z, r=1, h=1)
    if quarter:
        coil = coil*Box(Pnt(0,0,-1), Pnt(3,3,2))
        for face in coil.faces:
            face.name = "cut" if min(abs(face.center.x), abs(face.center.y)) < 1e-9 else "wall"
    coil.mat("coil")
    mesh = ng.Mesh(OCCGeometry(coil).GenerateMesh(maxh=maxh))
    if order > 1:
        mesh.Curve(order)
    return mesh


def prism_coil():
    """Ring of prisms with uneven angles, so a circular current leaves its flat walls."""
    from netgen.meshing import Element3D, Mesh, MeshPoint, Pnt
    angles = 2*np.pi*np.cumsum([0, .1, .16, .09, .14, .11, .17, .13])
    native = Mesh(dim=3)
    native.SetMaterial(1, "coil")
    point = [[[native.Add(MeshPoint(Pnt(r*np.cos(a), r*np.sin(a), z))) for z in (0, .5, 1)]
              for a in angles] for r in (1, 1.5, 2)]
    for i in range(2):
        for j in range(len(angles)):
            k = (j + 1) % len(angles)
            for z in range(2):
                for tri in (((i,j),(i+1,j),(i+1,k)), ((i,j),(i+1,k),(i,k))):
                    native.Add(Element3D(1, [point[a][b][z + up] for up in (0, 1) for a, b in tri]))
    return ng.Mesh(native)


def circular():
    radius = ng.sqrt(ng.x**2 + ng.y**2)
    return ng.CF((-ng.y, ng.x, 0))/radius, 1/(2*np.pi*radius)


def divergence_share(space, rhs):
    """Signed edge sums at the free vertices against the sums of magnitudes."""
    mesh, free = space.mesh, space.FreeDofs()
    total, size = np.zeros(mesh.nv, dtype=complex), np.zeros(mesh.nv)
    skip = np.zeros(mesh.nv, dtype=bool)
    for edge in mesh.edges:
        dof = space.GetDofNrs(edge)[0]
        a, b = sorted(v.nr for v in edge.vertices)
        if not free[dof]:
            skip[[a, b]] = True
        total[a] -= rhs.vec[dof]
        total[b] += rhs.vec[dof]
        size[[a, b]] += abs(rhs.vec[dof])
    use = ~skip & (size > 0)
    return float(np.max(np.abs(total[use])/size[use]))


@pytest.mark.parametrize("shape, order", [("tet", 0), ("curved", 2), ("prism", 0), ("prism", 1)])
def test_corrected_coil_current_is_consistent_and_keeps_the_ampere_turns(shape, order):
    from radia.meshed_current import CorrectCoilCurrent
    mesh = prism_coil() if shape == "prism" else round_coil(order=3 if shape == "curved" else 1)
    space = ng.HCurl(mesh, order=order, type1=True, complex=True, gradientdomains=[0])
    along, turns = circular()
    current = (3 + 4j)*along
    with ng.TaskManager():
        plain = ng.LinearForm(space)
        plain += current*space.TestFunction()*ng.dx
        plain.Assemble()
        result = CorrectCoilCurrent(space, current)
        before, after = divergence_share(space, plain), divergence_share(space, result["rhs"])
        given = ng.Integrate(current*along*turns, mesh, order=8)
        kept = ng.Integrate(result["current"]*along*turns, mesh, order=8)
    stats = result["stats"]
    print(shape, order, "divergence", before, after, "expected <=1e-12; ampere turns", given, kept, stats)
    assert after <= 1e-12 and before >= 100*after, (before, after)
    assert abs(kept - given) <= .02*abs(given), (kept, given)
    assert 0 < stats["removed_part"] <= .1
    assert stats["coil_pieces"] == 1 and stats["through_boundaries"] == []


def test_current_passes_a_coil_cut_only_where_a_is_constrained():
    from radia.meshed_current import CorrectCoilCurrent
    mesh = round_coil(.4, quarter=True)
    along, turns = circular()
    # Without air the two cuts are not joined, and the function says so.
    with ng.TaskManager(), pytest.warns(UserWarning, match="net current"):
        result = CorrectCoilCurrent(ng.HCurl(mesh, order=0, dirichlet="cut"), along)
        given = ng.Integrate(along*along*turns, mesh, order=8)
        kept = ng.Integrate(result["current"]*along*turns, mesh, order=8)
        print("ampere turns", given, kept, "expected relative <=0.01", result["stats"])
        assert abs(kept/given - 1) <= .01
        assert result["stats"]["through_boundaries"] == ["cut"]
        # Without the condition the cut acts as a wall and almost no current is left.
        with pytest.raises(ValueError, match="would remove 0.9"):
            CorrectCoilCurrent(ng.HCurl(mesh, order=0), along)


def test_correction_refuses_currents_it_would_change(ring):
    from radia.meshed_current import CorrectCoilCurrent
    space = ng.HCurl(ring, order=0)
    circular_current = ng.CF((-ng.y, ng.x, 0))/ng.sqrt(ng.x**2 + ng.y**2)
    names = ("drive", "return")
    with ng.TaskManager():
        with pytest.raises(ValueError, match="would remove"):
            CorrectCoilCurrent(space, ng.CF((0, 1, 0)), materials=names)   # no closed path
        with pytest.raises(ValueError, match="would remove"):
            CorrectCoilCurrent(space, circular_current, materials=names, max_change=1e-3)
        with pytest.raises(ValueError, match="carries no current"):
            CorrectCoilCurrent(space, ng.CF((0, 0, 0)), materials=names)
        with pytest.raises(ValueError, match="labels are missing"):
            CorrectCoilCurrent(space, circular_current)
        with pytest.raises(ValueError, match="complex space"):
            CorrectCoilCurrent(space, 1j*circular_current, materials=names)


def test_correction_covers_the_gradients_of_a_high_order_space():
    from netgen.csg import unit_cube
    from radia.meshed_current import CorrectCoilCurrent
    mesh = ng.Mesh(unit_cube.GenerateMesh(maxh=.6))
    mesh.ngmesh.SetMaterial(1, "coil")
    space = ng.HCurl(mesh, order=2)
    swirl = ng.CF((ng.y**2 - ng.y, ng.x*ng.z, 0))
    potential = ng.GridFunction(ng.H1(mesh, order=3))
    potential.Set(ng.x**2*ng.y + ng.x*ng.y*ng.z)
    gradient = ng.GridFunction(space)
    gradient.Set(ng.grad(potential))
    with ng.TaskManager():
        rhs = CorrectCoilCurrent(space, swirl, max_change=.99)["rhs"]
        plain = ng.LinearForm(space)
        plain += swirl*space.TestFunction()*ng.dx
        plain.Assemble()
        work, before = (abs(ng.InnerProduct(load.vec, gradient.vec)) for load in (rhs, plain))
        print("work on a gradient", before, work, "expected <=1e-12")
        assert before > 1e-3 and work <= 1e-12
        # Exactly the gradient of a quadratic function: nothing may be left of it.
        with pytest.raises(ValueError, match="would remove 1 "):
            CorrectCoilCurrent(space, ng.CF((ng.y, ng.x, 0)))


def test_coil_outside_the_space_is_refused():
    from netgen.occ import Box, Glue, OCCGeometry, Pnt
    from radia.meshed_current import CorrectCoilCurrent
    coil, steel = Box(Pnt(0,0,0), Pnt(1,1,1)), Box(Pnt(0,1,0), Pnt(1,2,1))
    coil.mat("coil")
    steel.mat("steel")
    mesh = ng.Mesh(OCCGeometry(Glue([coil, steel])).GenerateMesh(maxh=1))
    space = ng.HCurl(mesh, order=0, definedon=mesh.Materials("steel"))
    for each in (space, ng.Compress(space)):
        with pytest.raises(ValueError, match="not defined on the coil"):
            CorrectCoilCurrent(each, ng.CF((1, 0, 0)))
    walled = ng.HCurl(mesh, order=0, dirichlet=".*")
    only_constrained = ng.Compress(walled, active_dofs=~walled.FreeDofs())
    with pytest.raises(ValueError, match="no free unknown in a coil"):
        CorrectCoilCurrent(only_constrained, ng.CF((1, 0, 0)))


def test_pieces_that_share_only_an_edge_are_judged_separately():
    from netgen.occ import Box, Glue, OCCGeometry, Pnt
    from radia.meshed_current import CorrectCoilCurrent
    first, second = Box(Pnt(0,0,0), Pnt(1,1,1)), Box(Pnt(1,1,0), Pnt(2,2,1))
    for part in (first, second):
        part.mat("coil")
        for face in part.faces:
            face.name = "ends" if abs(face.center.z - .5) > .4 else "wall"
    mesh = ng.Mesh(OCCGeometry(Glue([first, second])).GenerateMesh(maxh=.6))
    space = ng.HCurl(mesh, order=0, dirichlet="ends")
    along = ng.CF((0, 0, 1))
    with pytest.warns(UserWarning, match="net current of 2 A"):
        assert CorrectCoilCurrent(space, along)["stats"]["coil_pieces"] == 2
    with pytest.raises(ValueError, match="centred near .1[.]5, 1[.]"):
        CorrectCoilCurrent(space, ng.IfPos(ng.x + ng.y - 2, 1e-3*ng.CF((1, 0, 0)), along))


def test_separate_coils_and_a_coil_inside_a_coarser_region():
    from netgen.occ import Box, Glue, OCCGeometry, Pnt
    from radia.meshed_current import CorrectCoilCurrent
    boxes = [Box(Pnt(-2.2,-2.2,3*k), Pnt(2.2,2.2,3*k+1)) for k in range(2)]
    for box in boxes:
        box.mat("around")
    mesh = ng.Mesh(OCCGeometry(Glue(boxes)).GenerateMesh(maxh=.5))
    along, _ = circular()
    radius = ng.sqrt(ng.x**2 + ng.y**2)
    current = along*ng.IfPos(radius - 1, 1, 0)*ng.IfPos(2 - radius, 1, 0)
    space = ng.HCurl(mesh, order=0)
    with ng.TaskManager():
        with pytest.warns(UserWarning, match="inside elements"):
            result = CorrectCoilCurrent(space, current, materials="around", max_change=.3)
        filled = CorrectCoilCurrent(space, along, materials="around", max_change=.9)
    share = divergence_share(space, result["rhs"])
    print("divergence", share, "expected <=1e-12", result["stats"])
    assert share <= 1e-12
    assert result["stats"]["coil_pieces"] == 2
    assert result["stats"]["coil_elements"] < mesh.ne
    # A weak coil without a closed path must not hide behind a strong correct one.
    weak = ng.IfPos(ng.z - 2, 1e-3*ng.CF((1, 0, 0)), current)
    with ng.TaskManager(), pytest.raises(ValueError, match="would remove 1 .*centred near .*3.5"):
        CorrectCoilCurrent(space, weak, materials="around", max_change=.3)
    # Each separate coil needs its own fixed vertex.
    assert filled["stats"]["coil_elements"] == mesh.ne
    assert filled["stats"]["potential_unknowns"] == mesh.nv - 2


def test_returned_current_equals_the_load_and_is_zero_outside_the_coil():
    from netgen.occ import Box, Cylinder, Glue, OCCGeometry, Pnt, Z
    from radia.meshed_current import CorrectCoilCurrent
    coil = Cylinder(Pnt(0,0,0), Z, r=2, h=1) - Cylinder(Pnt(0,0,0), Z, r=1, h=1)
    air = Box(Pnt(-3,-3,0), Pnt(3,3,1)) - coil
    coil.mat("coil")
    air.mat("air")
    mesh = ng.Mesh(OCCGeometry(Glue([coil, air])).GenerateMesh(maxh=.7))
    along, _ = circular()
    with ng.TaskManager():
        result = CorrectCoilCurrent(ng.HCurl(mesh, order=0), along)
        outside = ng.Integrate(ng.Norm(result["current"]), mesh, definedon=mesh.Materials("air"))
        volume = ng.Integrate(result["current"]*along, mesh, order=8)
        coil_only = ng.Integrate(result["current"]*along, mesh, definedon=mesh.Materials("coil"), order=8)
    print("outside", outside, "expected 0;", volume, coil_only)
    assert outside == 0
    assert volume == pytest.approx(coil_only, rel=1e-13) and volume > 1


def test_current_without_a_return_path_gives_a_warning():
    from netgen.occ import Box, Glue, OCCGeometry, Pnt
    from radia.meshed_current import CorrectCoilCurrent
    bar = Box(Pnt(-.5,-.5,0), Pnt(.5,.5,1))
    air = Box(Pnt(-2,-2,0), Pnt(2,2,1)) - bar
    for part, name in ((bar, "coil"), (air, "air")):
        part.mat(name)
        for face in part.faces:
            face.name = "ends" if abs(face.center.z - .5) > .4 else "outer"
    mesh = ng.Mesh(OCCGeometry(Glue([bar, air])).GenerateMesh(maxh=.8))
    current = ng.CF((0, 0, 3 - 4j))
    space = ng.HCurl(mesh, order=0, complex=True, dirichlet="ends")
    with pytest.warns(UserWarning, match="net current of 5 A"):
        stats = CorrectCoilCurrent(space, current)["stats"]
    assert stats["net_boundary_currents"] == pytest.approx([5, 5], rel=1e-10)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        closed = ng.HCurl(mesh, order=0, complex=True, dirichlet="ends|outer")
        net = CorrectCoilCurrent(closed, current)["stats"]["net_boundary_currents"]
    print("net current with a joined boundary", net, "expected <=1e-10")
    assert len(net) == 1 and net[0] <= 1e-10


def test_unresolved_current_and_locally_raised_order_are_refused():
    from ngsolve.meshes import MakeStructured3DMesh
    from radia.meshed_current import CorrectCoilCurrent
    mesh = MakeStructured3DMesh(hexes=False, nx=2)
    layer = ng.CF((0, 0, 1))*(1 + 30*ng.IfPos(.02 - ng.x, 1, 0))
    space = ng.HCurl(mesh, order=0, dirichlet="bottom|top|left|right|front|back")
    with pytest.raises(ValueError, match="do not resolve the coil"):
        CorrectCoilCurrent(space, layer, materials="default")
    # Layers narrower than an element: each one is refused or its current is right.
    mesh = MakeStructured3DMesh(hexes=False, nx=4)
    space = ng.HCurl(mesh, order=0, dirichlet="bottom|top|left|right|front|back")
    rule = {ng.ET.TET: ng.IntegrationRule(ng.ET.TET, 4)}
    refused, errors, silent = 0, [], []
    for width in (.03, .06, .09, .25):
        for start in (.02, .13, .27, .38, .5, .61):
            inside = ng.IfPos(ng.x - start, 1, 0)*ng.IfPos(start + width - ng.x, 1, 0)
            try:
                with warnings.catch_warnings(record=True) as given:
                    warnings.simplefilter("always")
                    CorrectCoilCurrent(space, ng.CF((0, 0, 1))*inside, materials="default")
                errors.append(abs(ng.Integrate(inside*ng.dx(intrules=rule), mesh)/width - 1))
                if not any("inside elements" in str(w.message) for w in given):
                    silent.append(errors[-1])
            except ValueError as error:
                assert "resolve the coil" in str(error) or "carries no current" in str(error), error
                refused += 1
    print("refused", refused, "current errors of the accepted layers", errors, "expected <=0.1")
    assert refused and errors and max(errors) <= .1
    assert not silent or max(silent) <= 1e-3
    for order in (0, 1):
        for node in (ng.CELL, ng.EDGE):
            raised = ng.HCurl(mesh, order=order)
            raised.SetOrder(ng.NodeId(node, 0), 3)
            raised.UpdateDofTables()
            with pytest.raises(ValueError, match="locally raised order"):
                CorrectCoilCurrent(raised, ng.CF((0, 0, 1)), materials="default")


def three_parts(names, hexes=False):
    from ngsolve.meshes import MakeStructured3DMesh
    mesh = MakeStructured3DMesh(hexes=hexes, nx=6)
    native = mesh.ngmesh
    for k, name in enumerate(dict.fromkeys(names), 1):
        native.SetMaterial(k, name)
    index = {name: k for k, name in enumerate(dict.fromkeys(names), 1)}
    for element in native.Elements3D():
        x = np.mean([native[v].p[0] for v in element.vertices])
        element.index = index[names[int(3*x)]]
    native.Update()
    return ng.Mesh(native)


@pytest.mark.parametrize("names", [("a", "b", "a"), ("a", "b", "c")])
def test_windings_joined_only_through_another_material_are_judged_separately(names):
    from radia.meshed_current import CorrectCoilCurrent
    mesh = three_parts(names)
    current = ng.IfPos(ng.x - 2/3, ng.CF((0, 1e-3, 0)), ng.CF((0, 0, 1)))
    space = ng.HCurl(mesh, order=0, dirichlet="bottom|top|front|back")
    with pytest.raises(ValueError, match="centred near .0[.]8"):
        CorrectCoilCurrent(space, current, materials=set(names))
    assert CorrectCoilCurrent(space, ng.CF((0, 0, 1)), materials=set(names))["stats"]["coil_pieces"] == 3


def test_current_undefined_outside_the_coil_is_returned_as_zero():
    from radia.meshed_current import CorrectCoilCurrent
    mesh = three_parts(("a", "b", "c"))
    space = ng.HCurl(mesh, order=0, complex=True, dirichlet="bottom|top|left|right|front|back")
    for unit in (1, 1j):
        current = unit*ng.CF((0, 0, 1))*ng.IfPos(ng.x - 1/3, float("nan"), 1)
        assert np.isnan(current(mesh(.9, .5, .5))[2])
        result = CorrectCoilCurrent(space, current, materials="a")
        values = [result["current"](mesh(x, .5, .5))[2] for x in (.1, .5, .9)]
        print(values, "expected", [unit, 0, 0])
        assert values == pytest.approx([unit, 0, 0], abs=1e-12)
        total = ng.Integrate(result["current"][2], mesh)
        assert total == pytest.approx(unit/3, rel=1e-12)


def test_winding_seen_only_by_the_finer_rule_is_refused():
    from ngsolve.meshes import MakeStructured3DMesh
    from radia.meshed_current import CorrectCoilCurrent
    mesh = MakeStructured3DMesh(hexes=True, nx=3)
    space = ng.HCurl(mesh, order=0, dirichlet="bottom|top|left|right|front|back")
    thin = ng.CF((0, 0, 1))*(.01*ng.IfPos(.01 - ng.x, 1, 0) + ng.IfPos(ng.x - 2/3, 1, 0))
    with pytest.raises(ValueError, match="lies between them"):
        CorrectCoilCurrent(space, thin, materials="default")


def test_touching_windings_of_different_material_are_judged_separately():
    from netgen.occ import Box, Glue, OCCGeometry, Pnt
    from radia.meshed_current import CorrectCoilCurrent
    parts = [Box(Pnt(k,0,0), Pnt(k+1,1,1)) for k in range(2)]
    for part, name in zip(parts, ("first", "second")):
        part.mat(name)
        for face in part.faces:
            face.name = "ends" if abs(face.center.z - .5) > .4 else "wall"
    mesh = ng.Mesh(OCCGeometry(Glue(parts)).GenerateMesh(maxh=.4))
    current = ng.IfPos(ng.x - 1, 1e-3*ng.CF((0, 1, 0)), ng.CF((0, 0, 1)))
    with pytest.raises(ValueError, match="centred near .1[.]"):
        CorrectCoilCurrent(ng.HCurl(mesh, order=0, dirichlet="ends"), current, materials=("first", "second"))
