"""Manufactured uniform flux solution in a homogeneous nonlinear cube."""

import math
from pathlib import Path

from netgen.csg import CSGeometry, OrthoBrick, Pnt

from radia_mcp.modelir import Material, Mesh, ModelIR, Output, PropertyTable
from radia_mcp.modelir.entry import modelir_solve
from radia_mcp.modelir.routes.nonlinear_bh import relative_volume_field_error
from radia_mcp.modelir.solve import SolveModelIRNative
from radia_mcp.modelir.usd_io import write_model


def validate_uniform_cube(directory):
    # For a homogeneous cube with homogeneous tangential reaction-potential
    # boundary conditions, uniform impressed B has zero curl-curl reaction.
    # Its uniform H follows directly from the prescribed constitutive knot.
    geometry = CSGeometry()
    geometry.Add(OrthoBrick(Pnt(0, 0, 0), Pnt(0.1, 0.1, 0.1)).mat("iron").bc("outer"))
    geometry.GenerateMesh(maxh=0.07).Save(str(directory / "cube.vol"))
    flux, field = 0.5, 1500.0
    settings = {"background_field_t": [0, 0, flux]}
    model = ModelIR(
        "Uniform nonlinear cube",
        geometry={"mesh": "cube.vol", "nonlinear": settings},
        materials=[Material("iron", "iron", kind="nonlinear_BH", property_tables=[
            PropertyTable("H", "B", [[0, 0], [500, 0.3], [field, flux], [8000, 0.8]]),
        ])],
        mesh=Mesh(element_order=1),
        outputs=[Output("interior", "B_at_point", points=[[0.04, 0.05, 0.06]])],
    )
    path = directory / "cube.usda"
    write_model(path, model)
    import ngsolve as ng

    native = SolveModelIRNative(path)
    result = native.result
    mesh = native.handles["mesh"]
    reference = ng.GridFunction(ng.VectorH1(mesh, order=1))
    reference.Set(ng.CoefficientFunction((0, 0, flux)))
    volume_error = relative_volume_field_error(native.handles["B"], reference, mesh)
    print(f"Volume relative B error: {volume_error:.7g}")
    diagnostic = result["provenance"]["picard_diagnostics"]
    sample, = result["fields"]
    b_error = math.dist(sample["B"][0], [0, 0, flux]) / flux
    h_error = math.dist(sample["H"][0], [0, 0, field]) / field
    assert diagnostic["Converged"]
    print(f"Uniform solution relative errors: B={b_error:.7g}, H={h_error:.7g}")
    print(f"Picard diagnostics: {diagnostic}")
    settings["maximum_iterations"] = 1
    write_model(path, model)
    error = modelir_solve(str(path))
    assert error.is_error
    assert error.content[0].text.startswith("radia:solve:not_converged")
    assert "LinearRelativeResidual" in error.content[0].text
    print(error.content[0].text)


if __name__ == "__main__":
    import sys

    validate_uniform_cube(Path(sys.argv[1]))
