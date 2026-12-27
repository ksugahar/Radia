"""Bridge: dispatch ``radia.Solve`` with ``demag_backend='hdiv'`` to the FEEC HDiv-VIM.

``radia.Solve`` operates on a Radia CONTAINER of polyhedra; the HDiv-VIM
(:func:`radia.Solve`) operates on an NGSolve MESH.  A soft-iron
container's ``mu_r`` (stored on each element) and its source NGSolve mesh are NOT
recoverable from a Radia container handle (Radia exposes no per-element vertex /
material getter), so this bridge keeps a registry populated at build time by
:func:`radia.SoftIron`:

    {iron_container -> dict(mesh, mu_r, bh_table, handles, solution)}

``radia.Solve(cont, demag_backend='hdiv')`` then looks up every registered iron in
``cont``, builds the applied field ``H_ext`` from the remaining source members
(``radia.FieldCoefficient(.., 'h')``), and runs ``radia.Solve`` for one body or
``radia.vim.SolveCoupled`` for several.  It writes each element magnetization
back through the element's magnetization property and registers the persistent
BDM evaluators used by ``radia.Field``.

Element types: HDiv-VIM is BDM1/BDM2 on a pure-TET, pure-HEX, or pure-WEDGE mesh, and is
radia's soft-iron demag route.  radia.Solve's 'auto' split
(:func:`is_hdiv_eligible`) dispatches a mesh-backed TET / HEX / WEDGE iron to the HDiv-VIM
(:func:`radia.Solve`, order=1 or 2), INCLUDING IMA image symmetry (the tet QuadDotRefl + the hex/wedge
reflected-block QuadBlockHex/Wedge(mask)).  On a genuinely reflection-matched full/reduced mesh, the
material solve and reconstructed field obey the roundoff contract; ordinary non-matching mesh comparisons
also contain discretization error.  A MIXED / pyramid mesh-backed iron is not yet HDiv-covered and fails loud
instead of falling back.  The per-element write-back container is Tetrahedron / Hexahedron / Prism,
so each writes back through the same magnetization property. With ``image=``,
the persistent field evaluator reflects the solution of the reduced mesh.
"""

import numpy as np

import radia
from radia import _object_state

_DEMAG_REGISTRY = _object_state.ObjectMap()
_FIELD_PLANS = _object_state.ObjectMap()   # container -> [structure revision, irons, native parts, grouped native parts]
_MU0 = 4.0e-7 * np.pi
_UNMOVED = 1e-12                     # rounding allowance for operations that cancel, relative to the size


def clear_registry():
    """Drop all mesh<->container associations (call when Radia handles are invalidated)."""
    _DEMAG_REGISTRY.clear()
    _FIELD_PLANS.clear()
    _object_state.structure_changed()


def _mesh_element_vertices(mesh, material_filter=None):
    """Return volume-element vertices in the same order as Compound.FromMesh."""
    from ngsolve import VOL

    if material_filter is None:
        allowed = None
    elif isinstance(material_filter, str):
        allowed = {material_filter}
    elif isinstance(material_filter, (list, tuple, set)):
        allowed = set(material_filter)
    else:
        raise ValueError(
            f"material_filter must be str, list, or None, got {type(material_filter)}"
        )

    vertices = []
    for el in mesh.Elements(VOL):
        if allowed is not None and el.mat not in allowed:
            continue
        vertices.append([
            [float(c) for c in mesh.vertices[v.nr].point]
            for v in el.vertices
        ])
    return vertices


def _members(container):
    if isinstance(container, radia.Compound):
        return container.members
    return ()


def _is_registered(owner):
    return isinstance(owner, radia.Object) and owner in _DEMAG_REGISTRY


def register_copy(source, duplicate):
    """Register the copy of a soft iron as a body of its own, not yet solved."""
    registration = _DEMAG_REGISTRY.get(source)
    if registration is None:
        return
    state = "" if registration["solution"] is None and not registration["state"] else (
        "is a copy, and a copy is not solved. Call Solve on it")
    handles = duplicate.members
    _DEMAG_REGISTRY[duplicate] = dict(
        registration, handles=handles, elements={id(handle): handle for handle in handles},
        solution=None, state=state, checked_members=None, checked_material=None, checked_magnetization=None)
    _object_state.structure_changed()


def _check_geometry(iron, parents):
    """Raise unless the iron is where its mesh is, with the material it was built with."""
    registration = _DEMAG_REGISTRY[iron]
    handles = registration["handles"]
    if registration["checked_members"] != _object_state.structure_revision:
        if len(iron.members) != len(handles):
            raise ValueError("The soft iron gained members after SoftIron read its mesh. "
                             "Put other objects in a Compound beside it")
        registration["checked_members"] = _object_state.structure_revision
    owners = {id(owner): owner for owner in (iron, *parents)}
    moved = _object_state.transformed(owners) + _object_state.transformed(registration["elements"])
    if moved:
        corners = registration["corners"]
        size = float(np.linalg.norm(corners[-1] - corners[0]))
        displacement = sum(_object_state.displacement(owner, corners) for owner in moved)
        if not displacement <= _UNMOVED * size:   # also true for a displacement that is not finite
            raise ValueError(
                "The soft iron, or a Compound holding it, was moved after SoftIron read its mesh. "
                "The solution belongs to the mesh position: build SoftIron from a mesh at the new "
                "position and solve it")
    if registration["checked_material"] != _object_state.values_revision:
        material = registration["material"]
        if any(element.mat != material for element in handles):
            raise ValueError("The material of the soft iron was changed after SoftIron was built. "
                             "Build SoftIron with the new material and solve it")
        registration["checked_material"] = _object_state.values_revision


def _solution(iron, parents):
    """Return the current solution of a registered iron, or None when it was never solved."""
    registration = _DEMAG_REGISTRY[iron]
    if registration["state"]:
        raise ValueError("The soft iron " + registration["state"])
    if registration["solution"] is None:
        return None
    _check_geometry(iron, parents)
    if registration["checked_magnetization"] != _object_state.values_revision:
        solved = registration["magnetization"]
        change = np.max(np.abs(np.array(iron.magnetization, float) - solved))
        if not change <= _UNMOVED * np.max(np.abs(solved)):   # also true for a value that is not finite
            raise ValueError("The magnetization of the soft iron was changed after Solve. Solve it again")
        registration["checked_magnetization"] = _object_state.values_revision
    return registration["solution"]


def _parts(top):
    """Split an object into registered irons, each with its enclosing Compounds, and the other parts."""
    if _is_registered(top):
        return [(top, ())], []
    if not _DEMAG_REGISTRY or not isinstance(top, radia.Compound):
        return [], []
    plan = _FIELD_PLANS.get(top)
    if plan is None or plan[0] != _object_state.structure_revision:
        irons, others = [], []

        def walk(owner, parents):
            found = False
            rest = []
            for member in _members(owner):
                if _is_registered(member):
                    irons.append((member, parents))
                    found = True
                elif walk(member, (*parents, member)):
                    found = True
                else:
                    rest.append(member)
            if found:
                others.extend(rest)
            return found
        # The plan must not keep its own key alive, so the top object is added again on return.
        walk(top, ())
        plan = [_object_state.structure_revision, irons, others, None]
        _FIELD_PLANS[top] = plan
    return [(iron, (top, *parents)) for iron, parents in plan[1]], plan[2]


def solved_parts(top):
    """Return the solutions and the native remainder of an object that holds solved soft iron.

    Each part counts as often as the native field counts it: a Compound holds an object once, and the
    same object in two nested Compounds adds twice. Returns None when the object holds no solved iron.
    Raises when a solved iron was moved, copied or changed since its solve.
    """
    irons, others = _parts(top)
    solutions = []
    native = list(others)
    for iron, parents in irons:
        solution = _solution(iron, parents)
        if solution is None:
            native.append(iron)
        else:
            solutions.append(solution)
    if not solutions:
        return None
    plan = _FIELD_PLANS.get(top)
    if plan is None or len(native) != len(others):
        return solutions, _grouped(native)
    if plan[3] is None:
        plan[3] = _grouped(native)
    return solutions, plan[3]


def _grouped(parts):
    """Collect parts in as few Compounds as keep every repeated part."""
    groups = []
    for part in parts:
        for group in groups:
            if part not in group:
                group.append(part)
                break
        else:
            groups.append([part])
    return [group[0] if len(group) == 1 else radia.Compound(group) for group in groups]


def reject_solved_iron(top, operation):
    """Raise when an operation without an HDiv route receives solved soft iron."""
    if isinstance(top, radia.SoftIron):
        solved = top.result is not None
    elif isinstance(top, dict):
        solved = ("hdiv_body_count" in top or "_m_coefficients" in top
                  or ("body" in top and "m" in top))
    else:
        solved = isinstance(top, radia.Object) and solved_parts(top) is not None
    if solved:
        raise NotImplementedError(
            f"radia.{operation} has no route for solved soft iron. Evaluate radia.Field at the required "
            "points, or build radia.FieldCoefficient(obj, 'h') for an NGSolve mesh")


def evaluate_field(parts, field_type, points, native_field):
    """Sum H, B or M of solved irons and native parts at points in metres."""
    from ._field_batch import field_from_solution, magnetization_from_solution

    solutions, native = parts
    selector = str(field_type).lower()
    kind = selector[:1]
    if kind not in ("h", "b", "m") or selector[1:] not in ("", "x", "y", "z"):
        raise NotImplementedError(
            "radia.Field on solved soft iron supports B, H, M and their Cartesian components, "
            f"not {field_type!r}")
    coordinates = np.asarray(points, dtype=float)
    if coordinates.ndim not in (1, 2) or coordinates.shape[-1] != 3:
        raise ValueError(f"points must have shape (3,) or (N, 3), not {coordinates.shape}")
    single = coordinates.ndim == 1
    coordinates = coordinates.reshape(-1, 3)
    total = 0.0
    if kind != "m":
        for solution in solutions:
            total = total + field_from_solution(solution, coordinates)
    if kind != "h":
        magnetization = 0.0
        for solution in solutions:
            magnetization = magnetization + magnetization_from_solution(solution, coordinates)
        total = _MU0 * (total + magnetization) if kind == "b" else magnetization
    for part in native:
        total = total + np.asarray(native_field(part, kind, coordinates), float).reshape(-1, 3)
    if len(selector) == 2:
        total = total[:, "xyz".index(selector[1])]
    if single:
        return float(total[0]) if total.ndim == 1 else total[0]
    return total


def field_coefficient(parts, field_type, native_coefficient, *args, units="m", **kwargs):
    """Sum the H coefficients of solved irons and native parts."""
    from ._field_batch import field_coefficient_from_solution

    selector = str(field_type).lower()
    if selector not in ("h", "hx", "hy", "hz"):
        raise NotImplementedError(
            f"radia.FieldCoefficient on solved soft iron supports H and its components, not {field_type!r}")
    if units != "m":
        raise NotImplementedError("radia.FieldCoefficient on solved soft iron takes coordinates in metres")
    solutions, native = parts
    if native and kwargs.get("reflection_normal") is not None:
        raise NotImplementedError(
            "reflection_normal reflects the field of the iron alone. Build the coefficient of the iron "
            "and of the other sources separately")
    terms = [field_coefficient_from_solution(solution, *args, **kwargs) for solution in solutions]
    terms.extend(native_coefficient(part, "h") for part in native)
    total = terms[0]
    for term in terms[1:]:
        total = total + term
    return total if selector == "h" else total["xyz".index(selector[1])]


def soft_iron_from_mesh(mesh, mu_r=None, bh_table=None, material_filter=None, verbose=False,
                        order=1):
    """Build a soft-iron Radia container from an NGSolve ``mesh`` AND register it so
    ``radia.Solve`` can dispatch the FEEC HDiv-VIM backend.

    The returned container is registered for the FEEC HDiv-VIM backend.  Exactly one of ``mu_r`` (linear) or
    ``bh_table`` (nonlinear ``[[H,B],...]``) must be given.

    TET, HEX, and WEDGE meshes all build a container.  The 'auto' backend routes pure
    TET / HEX / WEDGE meshes to HDiv-VIM (order=1 or 2); mixed / pyramid meshes fail loud until
    HDiv coverage is added.  The per-element Tetrahedron / Hexahedron / Prism
    stores the written-back magnetization on the owning elements.
    """
    if (mu_r is None) == (bh_table is None):
        raise ValueError("radia.SoftIron: give exactly one of mu_r (linear) or bh_table (nonlinear)")
    vertices = _mesh_element_vertices(mesh, material_filter=material_filter)
    # radia.Solve dispatches radia.Solve on the whole registered mesh, so a filter
    # that drops elements could never be solved (and would fail only at
    # radia.Solve with an element-count mismatch).  Reject it here.
    if material_filter is not None and len(vertices) != int(mesh.ne):
        raise NotImplementedError(
            "radia.SoftIron: material_filter selected %d of %d volume elements; the HDiv "
            "solve uses the whole mesh, so give the iron region its own mesh"
            % (len(vertices), int(mesh.ne)))
    order = int(order)
    from ._capabilities import validate_hdiv_configuration
    validate_hdiv_configuration(
        mesh.dim, {len(element) for element in vertices}, order, mesh.GetCurveOrder())
    cont = radia.Compound.FromMesh(mesh, material_filter=material_filter)
    handles = cont.members
    if len(vertices) != len(handles):
        raise RuntimeError(
            f"radia.SoftIron: mesh import produced {len(handles)} Radia handles but "
            f"{len(vertices)} element vertex records; material_filter/order drift?"
        )
    # Carry the material on each element used for magnetization write-back.
    mat = radia.LinearMaterial(float(mu_r)) if mu_r is not None else radia.NonlinearMaterial(table=bh_table)
    for element in handles:
        element.mat = mat
    points = np.concatenate([np.asarray(element) for element in vertices])
    low, high = points.min(axis=0), points.max(axis=0)
    corners = np.array([[x, y, z] for x in (low[0], high[0]) for y in (low[1], high[1])
                        for z in (low[2], high[2])])
    _DEMAG_REGISTRY[cont] = dict(
        mesh=mesh, mu_r=mu_r, bh_table=bh_table, order=order, handles=cont.members, corners=corners,
        material=mat, solution=None, state="", magnetization=None,
        elements={id(handle): handle for handle in handles},
        checked_members=None, checked_material=None, checked_magnetization=None)
    _object_state.structure_changed()
    return cont


def soft_iron_from_vol(vol_path, mu_r=None, bh_table=None, material_filter=None, verbose=False,
                       order=1):
    """Build a soft-iron Radia container from a netgen ``.vol`` FILE -- the canonical, correctly
    oriented geometry interchange for the HDiv-VIM demag backend.

    ``.vol`` is the SOLE Cubit<->NGSolve mesh interchange (Cubit ``export vol`` / Netgen / OCC
    ``ngmesh.Save``).  Loading via NGSolve lets netgen own the mesh topology + face orientation,
    which avoids the hand-built-mesh pitfalls (e.g. inconsistent boundary-face winding that silently
    breaks the HDiv surface charge).  Pure TET / HEX / WEDGE irons solve on the registered mesh by
    default (FEEC HDiv-VIM, order=1 or 2); mixed / pyramid mesh-backed irons fail loud until HDiv coverage
    is added.  Exactly one of ``mu_r`` (linear) or ``bh_table`` (nonlinear ``[[H,B],...]``) must be given.
    (Caller opens ``with ng.TaskManager():``.)
    """
    from radia.mesh_curve import LoadNetgenVolumeMesh
    mesh = LoadNetgenVolumeMesh(vol_path)
    return soft_iron_from_mesh(mesh, mu_r=mu_r, bh_table=bh_table,
                               material_filter=material_filter, verbose=verbose, order=order)


def is_registered(top):
    """True when the object is, or holds at any depth, a soft iron built by ``radia.SoftIron``."""
    return bool(_parts(top)[0])


def is_hdiv_eligible(top):
    """True if every registered soft-iron mesh is pure TET, HEX, or WEDGE.

    These meshes solve through HDiv-VIM. Mixed and pyramid meshes are not covered.
    """
    import ngsolve as ng
    irons = _parts(top)[0]
    return bool(irons) and all(
        {len(el.vertices) for el in _DEMAG_REGISTRY[iron]["mesh"].Elements(ng.VOL)}
        in ({4}, {8}, {6})
        for iron, _ in irons)


def registered_iron_count(top):
    """Number of HDiv-registered soft-iron bodies inside ``top``."""
    return len(_parts(top)[0])


def _find_registered_irons(top):
    """Return (iron handles, source handles) for a top-level solve object."""
    if _is_registered(top):
        return [top], []
    members = _members(top)
    irons = [member for member in members if _is_registered(member)]
    if len(irons) != len(_parts(top)[0]):
        raise ValueError(
            "radia.Solve received soft iron inside a nested Compound. Pass every iron as a direct member "
            "of the Compound to solve, so that the irons are coupled")
    if irons:
        iron_set = set(irons)
        return irons, [member for member in members if member not in iron_set]
    else:
        raise NotImplementedError(
            "demag_backend='hdiv': radia.Solve received no HDiv-registered soft-iron body.  Build the "
            "iron via radia.SoftIron(mesh, mu_r=/bh_table=) so radia.Solve can dispatch "
            "the FEEC HDiv-VIM, or call radia.Solve(mesh, ...) directly.")


def dispatch(top, *solve_args, **solve_kwargs):
    """Solve registered HDiv iron bodies and write their magnetization back.

    One body returns ``radia.Solve``'s result; several return
    ``vim.SolveCoupled``'s result.  The legacy ``solve_args`` (prec, maxiter,
    method) are not used by the HDiv path.
    """
    import ngsolve
    from . import CoupledBody, SolveCoupled

    # IMA mirror symmetry is wired for flat/Curve(2) pure-TET / pure-HEX / pure-WEDGE paths (tet
    # QuadDotRefl + hex/wedge reflected-block).  Parse the image argument (kwarg or legacy 4th positional)
    # and pass it to Solve, which folds the mirror charges (or fails loud for the still-unwired
    # curved / mixed / pyramid cases).
    image = solve_kwargs.pop("image", None)
    applied_field = solve_kwargs.pop("H_external", None)
    if image is None and len(solve_args) >= 4 and solve_args[3]:
        image = solve_args[3]
    if solve_kwargs:
        raise TypeError(f"unsupported radia.Solve keyword(s) for HDiv-VIM dispatch: {sorted(solve_kwargs)}")

    irons, sources = _find_registered_irons(top)
    registrations = [_DEMAG_REGISTRY[iron] for iron in irons]
    for iron in irons:
        _check_geometry(iron, () if iron is top else (top,))
    for reg in registrations:
        if reg["solution"] is not None or reg["state"]:
            reg["state"] = "has no current solution, because its last Solve did not finish. Solve it again"
        reg["solution"] = None

    # applied field H_ext = the source members' H field (coils / BackgroundField), as an NGSolve CF
    if sources:
        H_ext = radia.FieldCoefficient(radia.Compound(sources), 'h')
    else:
        H_ext = ngsolve.CoefficientFunction((0.0, 0.0, 0.0))
    if applied_field is not None:
        if not isinstance(applied_field, ngsolve.CoefficientFunction):
            applied_field = ngsolve.CoefficientFunction(tuple(applied_field))
        if applied_field.dim != 3:
            raise ValueError("A 3D SoftIron applied field requires three components")
        H_ext = H_ext + applied_field

    if len(irons) == 1:
        reg = registrations[0]
        result = radia.Solve(
            reg["mesh"], mu_r=reg["mu_r"], H_ext=H_ext,
            bh_table=reg["bh_table"], image=image, order=reg["order"])
        body_results = [result]
        returned = result
    else:
        solve_options = {} if image is None else {"image": image}
        body_specs = [
            CoupledBody(
                reg["mesh"], "iron-%s" % iron,
                mu_r=reg["mu_r"], bh_table=reg["bh_table"],
                order=reg["order"], solve_options=solve_options)
            for iron, reg in zip(irons, registrations)
        ]
        returned = SolveCoupled(body_specs, H_ext=H_ext)
        body_results = list(returned["bodies"])

    for iron, reg, result in zip(irons, registrations, body_results):
        M = result["M"]
        handles = reg["handles"]
        if len(handles) != len(M):
            raise RuntimeError(
                f"demag_backend='hdiv': element/M count mismatch ({len(handles)} Radia handles vs "
                f"{len(M)} HDiv elements) -- mesh and registered handles are out of sync.")
        for handle, magnetization in zip(handles, M):
            handle.magnetization = magnetization
        reg["magnetization"] = np.array(iron.magnetization, float)
        reg["solution"] = result
        reg["state"] = ""

    returned["field_contract"] = (
        "radia.Field evaluates the persistent C++ HDiv charge field; IMA reflects the solution without "
        "piecewise-constant image objects"
    )
    returned["hdiv_body_count"] = len(body_results)
    return returned
