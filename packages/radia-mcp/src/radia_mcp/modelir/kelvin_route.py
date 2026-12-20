"""Linear magnetostatics on an identified Kelvin mesh."""

import math

from .solve import RELATIVE_LIMIT, ModelIRNotConverged, _coil_objects, _requested_points


def solve_kelvin_linear(model, case_directory, *, handles=None):
    import ngsolve as ng
    import radia
    from radia.kelvin_material import MU_0
    from radia.kelvin_solver import (
        ProjectSourceInterfacePotential,
        SolveMagnetostaticMixedTotalReducedOmegaKelvin,
    )
    from radia.kelvin_source import EvaluateKelvinExterior

    boundary = model.open_boundary
    if boundary.method != "kelvin" or model.length_unit != "m":
        raise ValueError("The Kelvin route requires Kelvin open boundary and metre coordinates")
    if model.mesh.symmetry_fraction != 1.0:
        raise ValueError("The Kelvin route requires a full mesh")
    if any(material.kind not in {"air", "linear"} for material in model.materials):
        raise ValueError("The linear Kelvin route requires linear materials")
    if not model.sources or any(source.kind != "coil" for source in model.sources):
        raise ValueError("The Kelvin route requires coil sources")
    if model.boundary_conditions:
        raise ValueError("Specify Kelvin boundary conditions through the Kelvin mesh labels")

    mesh = ng.Mesh(str(case_directory / model.geometry["mesh"]))
    settings = model.geometry["kelvin"]
    reduced = tuple(settings["reduced_materials"])
    total = tuple(settings["total_materials"])
    exterior = tuple(settings["exterior_materials"])
    interface = settings["interface_boundary"]
    outer_interface = settings["kelvin_interface_boundary"]
    order = model.mesh.element_order
    coil = radia.Compound([part for source in model.sources for part in _coil_objects(source)])
    source_h = radia.FieldCoefficient(coil, "h")
    offset = settings["offset"]
    kelvin_center = [position + shift for position, shift in zip(boundary.center, offset, strict=True)]
    radius = boundary.inner_radius
    projection_tolerance = settings["projection_relative_tolerance"]

    with ng.TaskManager():
        source = ProjectSourceInterfacePotential(
            mesh, source_h, interface, order=order, relative_tolerance=projection_tolerance
        )
        outer = ProjectSourceInterfacePotential(
            mesh, source_h, outer_interface, order=order, relative_tolerance=projection_tolerance
        )
        try:
            result = SolveMagnetostaticMixedTotalReducedOmegaKelvin(
                mesh, source_h, source["potential"], radius, kelvin_center,
                mu_r_by_material={material.domain: material.mu_r for material in model.materials},
                reduced_materials=reduced, total_materials=total, interface_boundary=interface,
                order=order, dirichlet_bbbnd=settings.get("gauge", "GND"), kelvin_mats=exterior,
                kelvin_interface_boundary=outer_interface, kelvin_source_potential=outer["potential"],
            )
        except RuntimeError as error:
            if "mixed Omega direct FE true relative residual" in str(error):
                raise ModelIRNotConverged(str(error)) from error
            raise
        free = result["linear_residual"]["free_dofs"]
        residual = free["residual_l2"] / max(free["effective_load_l2"], 1e-300)
        if not math.isfinite(residual) or residual > RELATIVE_LIMIT:
            raise ModelIRNotConverged(f"Kelvin true relative residual: {residual:.3e}")

        if handles is not None:
            handles.update(
                mesh=mesh, solution=result["solution"], phi_reduced=result["phi_reduced"],
                phi_total=result["phi_total"], B=result["B_cf"], H=result["H_cf"],
            )
        integrals = {}
        fields = []
        for request in model.outputs:
            if request.kind == "energy":
                energy = ng.Integrate(0.5 * ng.InnerProduct(result["B_cf"], result["H_cf"]), mesh)
                integrals["energy"] = {"value": float(energy), "unit": "J"}
                continue
            points = _requested_points(request)
            b_values, h_values = [], []
            for point in points:
                if math.dist(point, boundary.center) <= radius:
                    coordinate = mesh(*point)
                    b_values.append(list(result["B_cf"](coordinate)))
                    h_values.append(list(result["H_cf"](coordinate)))
                else:
                    h = EvaluateKelvinExterior(
                        result["H_cf"], mesh, [point], kelvin_center=kelvin_center,
                        physical_center=boundary.center, radius=radius, form="field_strength"
                    )[0]
                    h_values.append(h.tolist())
                    b_values.append((MU_0 * h).tolist())
            fields.append({"name": request.name, "points": points, "B": b_values, "H": h_values})
    return fields, integrals, residual
