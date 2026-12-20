"""Body-only linear HDiv demagnetization from a ModelIR layer."""

import math


def solve_hdiv_demag(model, directory, *, handles=None):
    import ngsolve as ng
    import radia

    from ..solve import ModelIRNotConverged

    settings = model.geometry["hdiv_demag"]
    applied = tuple(map(float, settings["applied_field_a_per_m"]))
    tolerance = float(settings.get("solver_tolerance", 1e-9))
    if (len(applied) != 3 or not all(map(math.isfinite, applied)) or not any(applied)
            or not math.isfinite(tolerance) or tolerance <= 0):
        raise ValueError("Expected a finite nonzero applied field and a positive finite tolerance")
    materials = {material.domain: material.mu_r for material in model.materials}
    if (len(materials) != len(model.materials)
            or any(material.kind != "linear" for material in model.materials)
            or any(not math.isfinite(mu) or mu <= 1 for mu in materials.values())):
        raise ValueError("HDiv demagnetization requires linear materials with relative permeability above one")

    mesh = ng.Mesh(str(directory / model.geometry["mesh"]))
    if mesh.dim != 3 or set(mesh.GetMaterials()) != set(materials):
        raise ValueError("Expected a body-only 3D mesh with matching magnetic material labels")
    with ng.TaskManager():
        try:
            solution = radia.Solve(
                mesh, mu_r=materials, H_ext=ng.CF(applied),
                order=model.mesh.element_order, tol=tolerance,
            )
        except RuntimeError as error:
            if "converge" in str(error).lower() or "residual" in str(error).lower():
                raise ModelIRNotConverged(str(error)) from error
            raise
        field = solution["gfM"]
        volumes = {}
        means = {}
        for name in materials:
            region = mesh.Materials(name)
            volume = float(ng.Integrate(ng.CF(1), mesh, definedon=region))
            if volume <= 0:
                raise ValueError(f"Magnetic region has no volume: {name}")
            volumes[name] = volume
            means[name] = [float(ng.Integrate(field[i], mesh, definedon=region) / volume)
                           for i in range(3)]
    factor = float(solution["demag"])
    if not math.isfinite(factor) or not all(math.isfinite(v) for mean in means.values() for v in mean):
        raise ModelIRNotConverged("HDiv solve returned nonfinite magnetization or demag factor")
    if handles is not None:
        handles.update(mesh=mesh, magnetization=field)
    return {
        "demag_factor": factor, "material_volumes_m3": volumes, "mean_magnetization_a_per_m": means,
        "applied_field_a_per_m": list(applied), "iterations": int(solution["iters"]),
        "degrees_of_freedom": int(solution["ndof"]), "elements": int(mesh.ne),
    }, ng.ngsglobals.numthreads
