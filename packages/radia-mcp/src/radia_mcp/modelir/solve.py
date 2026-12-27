"""Solve a solver-neutral magnetostatic case from a ModelIR layer."""

import hashlib
import json
import math
from dataclasses import dataclass
from importlib.metadata import version
from pathlib import Path
from time import perf_counter

from pxr import Usd

from .names import _INTRODUCED_IN
from .usd_io import _read_model_with_stage, _stage_version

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


def _coil_frame(geometry):
    import numpy as np

    axis = np.asarray(geometry.get("axis", [0.0, 0.0, 1.0]), dtype=float)
    radial = np.asarray(geometry.get("radial_reference", [1.0, 0.0, 0.0]), dtype=float)
    if (axis.shape != (3,) or radial.shape != (3,)
            or not np.isfinite(axis).all() or not np.isfinite(radial).all()
            or abs(np.linalg.norm(axis) - 1) > 1e-9
            or abs(np.linalg.norm(radial) - 1) > 1e-9
            or abs(axis @ radial) > 1e-9):
        raise ValueError("Coil axis and radial_reference must be orthogonal unit three-vectors")
    return np.stack((radial, np.cross(axis, radial), axis))


def _coil_objects(source):
    import numpy as np
    from numpy.polynomial.legendre import leggauss
    from radia import ArcCurrent, Rotation, Translation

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
    frame = _coil_frame(geometry)
    radial, _, axis = frame
    rotation_axis = np.cross([0.0, 0.0, 1.0], axis)
    sine = np.linalg.norm(rotation_axis)
    angle = math.atan2(sine, axis[2])
    if sine == 0:
        rotation_axis = radial
    else:
        rotation_axis /= sine
    if kind == "circular_loop":
        stations = [(0.0, current)]
    elif kind == "finite_solenoid":
        order = geometry["quadrature_order"]
        length = float(geometry["length"])
        if type(order) is not int or order < 1 or not math.isfinite(length) or length <= 0:
            raise ValueError("Expected positive solenoid length and quadrature order")
        nodes, weights = leggauss(order)
        stations = zip(0.5 * length * nodes,
                       0.5 * current * weights, strict=True)
    else:
        raise ValueError(f"Unsupported coil geometry: {kind}")
    for offset, ampere_turns in stations:
        # Preserve the annulus geometry without changing Radia's process defaults.
        coil = ArcCurrent(
            [0, 0, 0], [radius - width / 2, radius + width / 2],
            [0, math.tau], height, 40, "man", "z", ampere_turns / (width * height),
            Perturb=False,
        )
        transform = Translation((np.asarray(center) + offset * axis).tolist())
        if angle:
            transform = transform * Rotation([0, 0, 0], rotation_axis.tolist(), angle)
        coil.Transform(transform)
        yield coil


def _solve_biot_savart(model):
    from dataclasses import replace

    import numpy as np
    import radia

    if model.length_unit != "m" or model.mesh.symmetry_fraction != 1.0:
        raise ValueError("The coil route requires a full model with metre coordinates")
    if not model.sources or any(source.kind != "coil" for source in model.sources):
        raise ValueError("The coil route requires coil sources")
    if any(output.kind != "B_at_point" for output in model.outputs):
        raise ValueError("The coil route supports point field requests")
    global_parts, local_sources = [], []
    for source in model.sources:
        geometry = source.geometry
        if geometry["kind"] in {"circular_loop", "finite_solenoid"}:
            frame = _coil_frame(geometry)
            if not np.array_equal(frame, np.eye(3)):
                # Evaluate native arc quadrature in its canonical chart for
                # numerical rotation covariance, then rotate the vector result.
                canonical = {key: value for key, value in geometry.items()
                             if key not in {"axis", "radial_reference", "center"}}
                obj = radia.Compound(list(_coil_objects(replace(source, geometry=canonical))))
                center = np.asarray(geometry.get("center", [0, 0, 0]), dtype=float)
                if center.shape != (3,) or not np.isfinite(center).all():
                    raise ValueError("Expected a finite coil center")
                local_sources.append((obj, center, frame))
                continue
        global_parts.extend(_coil_objects(source))
    global_coil = radia.Compound(global_parts) if global_parts else None

    def evaluate(kind, points):
        field = (radia.Field(global_coil, kind, points) if global_coil is not None
                 else np.zeros((len(points), 3)))
        for obj, center, frame in local_sources:
            local_points = ((np.asarray(points) - center) @ frame.T).tolist()
            field += radia.Field(obj, kind, local_points) @ frame
        return field.tolist()
    fields = []
    for output in model.outputs:
        points = _requested_points(output)
        fields.append({
            "name": output.name,
            "points": points,
            "B": evaluate("b", points),
            "H": evaluate("h", points),
        })
    return fields


@dataclass(frozen=True)
class ModelIRNativeResult:
    """An in-process solve result with route-specific native objects."""
    result: dict
    handles: dict


def SolveModelIRNative(path):
    """Solve a ModelIR layer and retain its native field objects in process."""
    handles = {}
    return ModelIRNativeResult(_solve_modelir(path, None, handles), handles)


def SolveModelIR(path, out_path=None):
    """Return the ModelIR result and optionally write it as JSON."""
    return _solve_modelir(path, out_path, None)


def _solve_modelir(path, out_path, handles):
    start = perf_counter()
    path = Path(path)
    if out_path is not None and Path(out_path).resolve() == path.resolve():
        raise ValueError("Result path must differ from the ModelIR path")
    input_bytes = path.read_bytes()
    model, stage = _read_model_with_stage(path)
    unsupported = {
        name for name in ("time_multiplier", "amplitude_envelope")
        if any(getattr(source, name) is not None for source in model.sources)
    }
    unsupported_boundary_kinds = {"surface_radiation", "floating_conductor", "terminal_current"}
    unsupported.update(boundary.kind for boundary in model.boundary_conditions
                       if boundary.kind in unsupported_boundary_kinds)
    usd_boundary_kinds = {"surface_radiation"}
    current_rules = _stage_version(stage) >= (1, 2, 0)
    if current_rules:
        usd_boundary_kinds.update(("floating_conductor", "prescribed_current", "rigid_coupling", "good_conductor_wall"))
    frequency_formulations = {"electric_currents", "electromagnetic_waves"}
    frequency_studies = [
        prim for prim in stage.Traverse()
        if prim.HasAPI("StudyAPI") and prim.GetAttribute("study:kind").Get() == "frequency"
    ] if current_rules else []
    for prim in stage.Traverse():
        if frequency_studies and prim.HasAPI("FieldAPI"):
            formulation = prim.GetAttribute("field:formulation").Get()
            if formulation in frequency_formulations and any(
                not targets or prim.GetPath() in targets
                for study in frequency_studies
                for targets in [study.GetRelationship("study:fields").GetTargets()]
            ):
                unsupported.add(formulation)
        distribution = prim.GetAttribute("coil:currentDistribution")
        if current_rules and distribution:
            for time in [Usd.TimeCode.Default(), *distribution.GetTimeSamples()]:
                mode = distribution.Get(time)
                if mode in ("stationary_conduction_by_material", "projected_angle_gradient"):
                    unsupported.add(f"coil:currentDistribution={mode}")
        scheme = prim.GetAttribute("study:timeIntegrationScheme")
        if scheme and any(scheme.Get(time) == "backward_euler"
                          for time in [Usd.TimeCode.Default(), *scheme.GetTimeSamples()]):
            unsupported.add("study:timeIntegrationScheme=backward_euler")
        stress = prim.GetAttribute("coupling:forceStress")
        if current_rules and stress and stress.Get() == "maxwell_de":
            unsupported.add("coupling:forceStress=maxwell_de")
        # No route implements a name introduced after ModelIR 1.1.0.
        for name in _INTRODUCED_IN:
            relation = prim.GetRelationship(name)
            if current_rules and relation and relation.HasAuthoredTargets():
                unsupported.add(name)
            option = prim.GetAttribute(name)
            if option and option.HasAuthoredValueOpinion():
                unsupported.add(f"{name}={option.Get()}")
        for name, feature in (("source:timeFunction", "time_multiplier"),
                              ("source:amplitudeEnvelope", "amplitude_envelope")):
            relationship = prim.GetRelationship(name)
            if relationship and relationship.HasAuthoredTargets():
                unsupported.add(feature)
        equal = prim.GetAttribute("boundary:equalDisplacement")
        if current_rules and equal and equal.Get() is True:
            unsupported.add("boundary:equalDisplacement=true")
        kind = prim.GetAttribute("boundary:kind")
        if current_rules and kind:
            if (kind.Get() == "normal_particle_velocity"
                    and prim.GetAttribute("boundary:excitationForm").Get() == "incident_wave"):
                unsupported.add("boundary:excitationForm=incident_wave")
            if (kind.Get() == "prescribed_rotation"
                    and prim.GetAttribute("boundary:rotationRadiusFixed").Get() is not None):
                radius_fixed = prim.GetAttribute("boundary:rotationRadiusFixed").Get()
                if not radius_fixed:
                    raise ValueError("boundary:rotationRadiusFixed=false has no defined meaning")
                unsupported.add("boundary:rotationRadiusFixed=true")
        if kind and kind.Get() in usd_boundary_kinds:
            unsupported.add(kind.Get())
    if unsupported:
        raise ValueError(f"This solver does not support ModelIR features: {', '.join(sorted(unsupported))}")
    if current_rules and model.study.kind == "frequency" and model.formulation in frequency_formulations:
        raise ValueError(f"This solver does not support ModelIR features: {model.formulation}")
    if any(source.phase_rad for source in model.sources):
        raise ValueError("This solver does not support nonzero phase_rad")
    if path.read_bytes() != input_bytes:
        raise ValueError("ModelIR input changed while it was being read")
    design = None
    axisymmetric_circuit = None
    picard = None
    periodic_motor = None
    lattice_topology = None
    hdiv_demag = None
    if model.design_problem:
        from .routes.stream_function import solve_stream_function

        if model.length_unit != "m":
            raise ValueError("Stream-function designs require metre coordinates")
        route, solver = "stream_function", "RegularizedTSVD"
        design = solve_stream_function(model.design_problem)
        fields, integrals, residual = design.pop("fields"), {}, None
        threads = 1
    elif "hdiv_demag" in model.geometry:
        from .routes.hdiv_demag import solve_hdiv_demag

        if model.length_unit != "m" or model.outputs or model.mesh.symmetry_fraction != 1:
            raise ValueError("HDiv demagnetization uses a full SI body and its demag result block")
        route, solver = "hdiv_demag", "HDiv/ChargeGram"
        hdiv_demag, threads = solve_hdiv_demag(model, path.parent, handles=handles)
        fields, integrals, residual = [], {}, None
    elif "lattice_topology" in model.geometry:
        from .routes.lattice_topology import solve_lattice_topology

        if model.length_unit != "m" or model.outputs:
            raise ValueError("Lattice topology uses SI and its design result block")
        route = "lattice_topology"
        lattice_topology, threads = solve_lattice_topology(model, path.parent)
        solver = {"design": "OptimizeLatticeShape", "verify": "VerifyLatticeShape"}[
            lattice_topology["operation"]
        ]
        fields, integrals, residual = [], {}, None
    elif "periodic_motor" in model.geometry:
        from .routes.periodic_motor import solve_periodic_motor

        if model.length_unit != "m" or model.outputs:
            raise ValueError("Periodic motor studies use SI and their torque trace")
        route, solver = "periodic_motor_transient", "PeriodicStepReuseSolver"
        periodic_motor, residual, threads = solve_periodic_motor(model, path.parent)
        fields, integrals = [], {}
    elif model.axisymmetric_circuit is not None:
        from .routes.axisym_eddy_circuit import solve_axisym_eddy_circuit

        if model.length_unit != "m" or model.outputs:
            raise ValueError("Axisymmetric circuit studies use SI and their circuit result block")
        route, solver = "axisym_eddy_circuit", "H1Henrotte"
        axisymmetric_circuit, residual, threads = solve_axisym_eddy_circuit(model.axisymmetric_circuit, handles=handles)
        fields, integrals = [], {}
    elif any(material.kind == "nonlinear_BH" for material in model.materials):
        from .routes.nonlinear_bh import solve_nonlinear_bh

        route, solver = "nonlinear_bh", "Picard/Anderson/sparsecholesky"
        fields, picard, threads = solve_nonlinear_bh(model, path.parent, handles=handles)
        residual = picard["LinearRelativeResidual"]
        integrals = {}
    elif model.open_boundary:
        import ngsolve as ng

        from .kelvin_route import solve_kelvin_linear

        route, solver = "kelvin_linear", "sparsecholesky"
        fields, integrals, residual = solve_kelvin_linear(model, path.parent, handles=handles)
        threads = ng.ngsglobals.numthreads
    else:
        if model.boundary_conditions or any(material.kind != "air" for material in model.materials):
            raise ValueError("No supported solve route for the requested physics")
        route, solver = "biot_savart", "ArcCurrent/FilamentCurrent/Field"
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
    if route in {"biot_savart", "kelvin_linear", "nonlinear_bh"} and any(
        source.geometry.get("kind") in {"circular_loop", "finite_solenoid"}
        for source in model.sources
    ):
        result["provenance"]["arc_geometry"] = "exact"
    if hdiv_demag is not None:
        result["hdiv_demag"] = hdiv_demag
        result["provenance"]["iterations"] = hdiv_demag["iterations"]
    if lattice_topology is not None:
        result["lattice_topology"] = lattice_topology
    if periodic_motor is not None:
        result["periodic_motor"] = periodic_motor
    if picard is not None:
        result["provenance"]["iterations"] = picard["Iterations"]
        result["provenance"]["picard_diagnostics"] = picard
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
