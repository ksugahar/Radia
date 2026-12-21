"""Reduced-vector-potential nonlinear magnetostatics for a ModelIR case."""

from dataclasses import asdict
import json
import math


def relative_volume_field_error(field, reference, mesh):
    """Compute relative volume L2 error against a reference GridFunction."""
    import ngsolve as ng

    if reference.space.mesh != mesh:
        raise ValueError("The reference GridFunction must use the solved mesh")
    difference = field - reference
    numerator = float(ng.Integrate(ng.InnerProduct(difference, difference), mesh))
    denominator = float(ng.Integrate(ng.InnerProduct(reference, reference), mesh))
    if denominator <= 0:
        raise ValueError("The reference field has zero volume L2 norm")
    return math.sqrt(numerator / denominator)


def solve_nonlinear_bh(model, directory, *, handles=None):
    import ngsolve as ng
    import radia
    from ..solve import (
        RELATIVE_LIMIT, ModelIREnvironmentUnavailable, ModelIRNotConverged,
        _coil_objects, _requested_points,
    )

    try:
        from radia.vector_potential_solver import PicardConvergenceError
    except ImportError as error:
        raise ModelIREnvironmentUnavailable(
            "Nonlinear BH requires Picard diagnostics from a Radia release after 5.6.0."
        ) from error
    from radia.vector_potential_solver import VectorPotentialSolver

    if model.length_unit != "m" or model.mesh.symmetry_fraction != 1 or model.open_boundary:
        raise ValueError("Nonlinear BH currently requires a complete bounded mesh in metres")
    nonlinear = [material for material in model.materials if material.kind == "nonlinear_BH"]
    if not nonlinear or any(material.kind not in {"air", "nonlinear_BH"} for material in model.materials):
        raise ValueError("The nonlinear BH route requires air and nonlinear BH materials")
    tables = [[table.samples for table in material.property_tables
               if (table.independent_quantity, table.dependent_quantity) == ("H", "B")]
              for material in nonlinear]
    if any(len(table) != 1 or table != tables[0] for table in tables):
        raise ValueError("Nonlinear regions must share one tabulated H-to-B property")
    if any(bc.kind != "magnetic_insulation" or bc.value not in (None, 0)
           for bc in model.boundary_conditions):
        raise ValueError("Only homogeneous magnetic insulation is supported on this route")
    settings = model.geometry.get("nonlinear", {})
    mesh = ng.Mesh(str(directory / model.geometry["mesh"]))
    regions = [material.domain for material in nonlinear]
    if not set(regions) <= set(mesh.GetMaterials()):
        raise ValueError("Nonlinear material domains do not match the mesh")
    requested = [(output, _requested_points(output)) for output in model.outputs]
    with ng.TaskManager():
        solver = VectorPotentialSolver(mesh, iron_domains=regions, order=model.mesh.element_order)
        if model.sources:
            if any(source.kind != "coil" for source in model.sources):
                raise ValueError("Only coil sources are supported")
            if "background_field_t" in settings:
                raise ValueError("Select either coils or a uniform background field")
            coil = radia.Compound([part for source in model.sources for part in _coil_objects(source)])
            source_field = radia.FieldCoefficient(coil, "b")
        else:
            background = settings.get("background_field_t", [])
            if len(background) != 3 or not all(map(math.isfinite, background)):
                raise ValueError("Uniform background_field_t requires three finite components")
            source_field = ng.CoefficientFunction(tuple(background))
        solver.SetSourceCoefficientFunction(source_field)
        try:
            solver.SolveNonlinear(
                tables[0][0],
                tol=settings.get("nonlinear_tolerance", 1e-4),
                maxiter=settings.get("maximum_iterations", 50),
                anderson_depth=settings.get("anderson_depth", 3),
                dirichlet="|".join(bc.boundary for bc in model.boundary_conditions) or "default",
                solver="sparsecholesky", verbose=False,
            )
        except PicardConvergenceError as error:
            raise ModelIRNotConverged(json.dumps(asdict(error.Diagnostics), sort_keys=True)) from error
        diagnostics = asdict(solver.PicardDiagnostics)
        residual = diagnostics["LinearRelativeResidual"]
        if (not diagnostics["Converged"] or residual is None
                or not math.isfinite(residual) or residual > RELATIVE_LIMIT):
            raise ModelIRNotConverged(json.dumps(diagnostics, sort_keys=True))

        b, h = solver.GetFluxDensity(), solver.GetFieldStrength()
        if handles is not None:
            handles.update(mesh=mesh, vector_potential=solver.GetVectorPotential(), B=b, H=h)
        fields = []
        for request, points in requested:
            locations = [mesh(*point) for point in points]
            fields.append({"name": request.name, "points": points,
                           "B": [list(b(point)) for point in locations],
                           "H": [list(h(point)) for point in locations]})
    return fields, diagnostics, ng.ngsglobals.numthreads
