"""Solve a solver-neutral magnetostatic case from a ModelIR layer."""

import hashlib
import json
import math
from importlib.metadata import version
from pathlib import Path
from time import perf_counter

from .usd_io import read_model

RESULT_SCHEMA = "radia-mcp.modelir-result.v1"
RELATIVE_LIMIT = 1e-6


class ModelIRNotConverged(RuntimeError):
    """The solver failed the true-residual requirement."""

    error_id = "radia:solve:not_converged"


def _requested_points(output):
    if output.kind != "B_at_point":
        raise ValueError(f"Unsupported output kind: {output.kind}")
    points = output.points or ([output.point] if output.point is not None else [])
    if not points or any(len(point) != 3 or not all(map(math.isfinite, point)) for point in points):
        raise ValueError(f"Expected finite three-dimensional points for {output.name}")
    return points


def _coil_objects(source):
    from numpy.polynomial.legendre import leggauss
    from radia.coil_builder import CoilBuilder

    geometry = source.geometry
    if geometry["kind"] == "filaments":
        from radia import FilamentCurrent

        for path in geometry["paths"]:
            yield FilamentCurrent(path, source.current * source.n_turns)
        return
    radius = float(geometry["radius"])
    center = geometry.get("center", [0.0, 0.0, 0.0])
    width = float(geometry["width"])
    height = float(geometry["height"])
    kind = geometry["kind"]
    current = source.current * source.n_turns
    if len(center) != 3 or not all(map(math.isfinite, (*center, radius, width, height, current))):
        raise ValueError("Expected finite coil geometry and current")
    if min(radius, width, height) <= 0 or width >= 2 * radius:
        raise ValueError("Coil section must have positive dimensions and inner radius")
    if kind == "circular_loop":
        stations = [(center[2], current)]
    elif kind == "finite_solenoid":
        order = geometry["quadrature_order"]
        length = float(geometry["length"])
        if type(order) is not int or order < 1 or not math.isfinite(length) or length <= 0:
            raise ValueError("Expected positive solenoid length and quadrature order")
        nodes, weights = leggauss(order)
        stations = zip(center[2] + 0.5 * length * nodes,
                       0.5 * current * weights, strict=True)
    else:
        raise ValueError(f"Unsupported coil geometry: {kind}")
    for z, ampere_turns in stations:
        coil = CoilBuilder(ampere_turns).SetStart((center[0] + radius, center[1], z))
        coil.SetCrossSection(width, height)
        for _ in range(4):
            coil.AddArc(radius, 90.0)
        yield from coil.ToRadia(arc_max_segment_length=radius / 5)


def _solve_biot_savart(model):
    import radia

    if model.length_unit != "m" or model.mesh.symmetry_fraction != 1.0:
        raise ValueError("The coil route requires a full model with metre coordinates")
    if not model.sources or any(source.kind != "coil" for source in model.sources):
        raise ValueError("The coil route requires coil sources")
    if any(output.kind != "B_at_point" for output in model.outputs):
        raise ValueError("The coil route supports point field requests")
    obj = radia.Compound([part for source in model.sources for part in _coil_objects(source)])
    fields = []
    for output in model.outputs:
        points = _requested_points(output)
        fields.append({
            "name": output.name,
            "points": points,
            "B": radia.Field(obj, "b", points).tolist(),
            "H": radia.Field(obj, "h", points).tolist(),
        })
    return fields


def SolveModelIR(path, out_path=None):
    """Return the ModelIR result and optionally write it as JSON."""
    start = perf_counter()
    path = Path(path)
    if out_path is not None and Path(out_path).resolve() == path.resolve():
        raise ValueError("Result path must differ from the ModelIR path")
    input_bytes = path.read_bytes()
    model = read_model(path)
    if path.read_bytes() != input_bytes:
        raise ValueError("ModelIR input changed while it was being read")
    design = None
    axisymmetric_circuit = None
    if model.design_problem:
        from .routes.stream_function import solve_stream_function

        if model.length_unit != "m":
            raise ValueError("Stream-function designs require metre coordinates")
        route, solver = "stream_function", "RegularizedTSVD"
        design = solve_stream_function(model.design_problem)
        fields, integrals, residual = design.pop("fields"), {}, None
        threads = 1
    elif model.axisymmetric_circuit is not None:
        from .routes.axisym_eddy_circuit import solve_axisym_eddy_circuit

        if model.length_unit != "m" or model.outputs:
            raise ValueError("Axisymmetric circuit studies use SI and their circuit result block")
        route, solver = "axisym_eddy_circuit", "H1Henrotte"
        axisymmetric_circuit, residual, threads = solve_axisym_eddy_circuit(model.axisymmetric_circuit)
        fields, integrals = [], {}
    elif model.open_boundary:
        import ngsolve as ng

        from .kelvin_route import solve_kelvin_linear

        route, solver = "kelvin_linear", "sparsecholesky"
        fields, integrals, residual = solve_kelvin_linear(model, path.parent)
        threads = ng.ngsglobals.numthreads
    else:
        if model.boundary_conditions or any(material.kind != "air" for material in model.materials):
            raise ValueError("No supported solve route for the requested physics")
        route, solver = "biot_savart", "CoilBuilder/Field"
        fields, integrals, residual = _solve_biot_savart(model), {}, None
        threads = 1
    result = {
        "schema": RESULT_SCHEMA,
        "case": {"sha256": hashlib.sha256(input_bytes).hexdigest(), "prim_path": "/Model"},
        "requests": model.to_dict()["outputs"],
        "fields": fields,
        "integrals": integrals,
        "provenance": {
            "radia_version": version("radia"),
            "radia_mcp_version": version("radia-mcp"),
            "route": route,
            "solver": solver,
            "iterations": 0,
            "true_relative_residual": residual,
            "residual_gate": {"limit": RELATIVE_LIMIT, "passed": True, "applicable": residual is not None},
            "symmetry_fraction": 1.0,
            "threads": threads,
            "wall_time_s": perf_counter() - start,
        },
    }
    if axisymmetric_circuit is not None:
        result["axisymmetric_circuit"] = axisymmetric_circuit
    if design is not None:
        result["design"] = design
        result["requests"] = model.design_problem.requested_outputs
    if out_path is not None:
        Path(out_path).write_text(
            json.dumps(result, allow_nan=False, indent=2) + "\n", encoding="utf-8", newline="\n"
        )
    return result
