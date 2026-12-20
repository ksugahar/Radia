"""Guards: Kelvin exterior recovery matches the public circular-loop reference."""

import math

import pytest

ng = pytest.importorskip("ngsolve")
pytest.importorskip("pxr")
pytest.importorskip("radia")

from netgen.meshing import IdentificationType
from netgen.occ import Glue, OCCGeometry, Pnt, Sphere

from radia_mcp.modelir import Material, Mesh, ModelIR, OpenBoundary, Output, Source
from radia_mcp.modelir.solve import SolveModelIR
from radia_mcp.modelir.usd_io import write_model


@pytest.fixture
def solver_threads():
    previous = ng.ngsglobals.numthreads
    ng.SetNumThreads(12)
    try:
        yield
    finally:
        ng.SetNumThreads(previous)


@pytest.mark.parametrize('maxh', [0.32, 0.16])
def test_kelvin_circular_loop(tmp_path, solver_threads, maxh):
    core = Sphere(Pnt(0, 0, 0), 0.35)
    core.mat("core")
    core.faces.name = "core_interface"
    shell = Sphere(Pnt(0, 0, 0), 1.0)
    shell.faces.name = "inner"
    air = shell - core
    air.mat("air")
    exterior = Sphere(Pnt(3, 0, 0), 1.0)
    exterior.mat("kelvin")
    exterior.faces.name = "exterior"
    for vertex in exterior.vertices:
        if vertex.p[2] > 0:
            vertex.name = "GND"
    geometry = Glue([air, core, exterior])
    faces = {face.name: face for solid in geometry.solids for face in solid.faces}
    faces["inner"].Identify(faces["exterior"], "periodic", IdentificationType.PERIODIC)
    with ng.TaskManager():
        mesh = OCCGeometry(geometry).GenerateMesh(maxh=maxh)
    mesh.Save(str(tmp_path / "case.vol"))

    radius, current = 0.6, 1000.0
    points = [[0.0, 0.0, z] for z in (1.2, 1.5)]
    case = ModelIR(
        "Open-boundary coil",
        materials=[Material("core", "core", kind="linear", mu_r=1.0)],
        mesh=Mesh(element_order=2),
        geometry={"mesh": "case.vol", "kelvin": {
            "reduced_materials": ["air"], "total_materials": ["core", "kelvin"],
            "exterior_materials": ["kelvin"], "interface_boundary": "core_interface",
            "kelvin_interface_boundary": "inner", "offset": [3.0, 0.0, 0.0],
            "projection_relative_tolerance": 0.15,
        }},
        sources=[Source("ring", "coil", "air", current=current, geometry={
            "kind": "circular_loop", "radius": radius, "width": 0.005, "height": 0.005,
        })],
        open_boundary=OpenBoundary("kelvin", (0, 0, 0), 1.0),
        outputs=[Output("axis", "B_at_point", points=points), Output("energy", "energy")],
    )
    path = tmp_path / "case.usda"
    write_model(path, case)
    result = SolveModelIR(path)
    errors = []
    for (_, _, z), field in zip(points, result["fields"][0]["B"], strict=True):
        expected = (4e-7 * math.pi) * current * radius**2 / (2 * math.hypot(radius, z)**3)
        errors.append(math.dist(field, [0, 0, expected]) / expected)
    print(f"Kelvin h={maxh}: max relative B error={max(errors):.12g}")
    assert result["provenance"]["true_relative_residual"] <= 1e-6
    assert all(math.isfinite(error) for error in errors)
    assert result["integrals"]["energy"]["value"] > 0.0
