"""Executable Kelvin-transform validation for static open boundaries."""

from __future__ import annotations

import hashlib
import json
import math
import re
import time
from collections.abc import Mapping, Sequence
from typing import Any
from functools import partial
from radia_mcp._shared.numbers import finite_number

_finite_positive = partial(finite_number, positive=True)


SCHEMA = "radia.kelvin-open-boundary-validation.v1"


def _sha256(value: object) -> str:
    raw = json.dumps(
        value, ensure_ascii=True, sort_keys=True, separators=(",", ":")
    ).encode("ascii")
    return hashlib.sha256(raw).hexdigest()


def run_kelvin_open_boundary_validation(request: Mapping[str, Any]) -> dict[str, Any]:
    """Run 2-D mode and genuine 3-D two-sphere Kelvin validations."""

    if not isinstance(request, Mapping):
        raise ValueError("request must be an object")
    if str(request.get("method", "kelvin_transform")).lower() != "kelvin_transform":
        raise ValueError("magnetostatic retirement evidence requires kelvin_transform")
    if bool(request.get("pml", False)):
        raise ValueError("PML is not accepted for the static open-boundary policy")
    if str(request.get("physics_regime", "magnetostatic")).lower() not in {
        "magnetostatic",
        "static_poisson",
    }:
        raise ValueError("Kelvin validation is static-only and cannot validate wave radiation")
    if str(request.get("wave_boundary_inference", "forbidden")).lower() != "forbidden":
        raise ValueError("wave-boundary inference from static Kelvin evidence is forbidden")

    formulation = request.get("formulation", "scalar")
    if formulation == "reduced_a_newton":
        if str(request.get("physics_regime", "magnetostatic")).lower() != "magnetostatic":
            raise ValueError("reduced_a_newton requires magnetostatics")
        return _validate_reduced_a_newton(request)
    if formulation != "scalar":
        raise ValueError("formulation must be scalar or reduced_a_newton")

    degrees_raw = request.get("degrees_2d", [1, 2, 3])
    if not isinstance(degrees_raw, Sequence) or isinstance(degrees_raw, (str, bytes)):
        raise ValueError("degrees_2d must be a list")
    degrees = [int(value) for value in degrees_raw]
    if not degrees or len(degrees) != len(set(degrees)) or any(value < 1 or value > 8 for value in degrees):
        raise ValueError("degrees_2d must contain unique integers in [1, 8]")
    order_2d = int(request.get("order_2d", max(degrees)))
    if order_2d < max(degrees):
        raise ValueError("order_2d must be at least the maximum requested degree")
    maxh_2d = _finite_positive(request.get("maxh_2d", 0.35), "maxh_2d")
    max_mode_error = _finite_positive(
        request.get("max_mode_relative_error", 0.005), "max_mode_relative_error"
    )
    max_3d_error = _finite_positive(
        request.get("max_three_dimensional_relative_error", 0.025),
        "max_three_dimensional_relative_error",
    )
    max_residual = _finite_positive(
        request.get("max_free_residual_inf", 1.0e-10), "max_free_residual_inf"
    )

    normalized_request = {
        "method": "kelvin_transform",
        "physics_regime": str(request.get("physics_regime", "magnetostatic")).lower(),
        "wave_boundary_inference": "forbidden",
        "degrees_2d": degrees,
        "order_2d": order_2d,
        "maxh_2d": maxh_2d,
        "max_mode_relative_error": max_mode_error,
        "three_dimensional": {
            "inner_radius": _finite_positive(request.get("inner_radius", 0.5), "inner_radius"),
            "outer_radius": _finite_positive(request.get("outer_radius", 1.0), "outer_radius"),
            "offset": _finite_positive(request.get("offset", 3.0), "offset"),
            "maxh": _finite_positive(request.get("maxh_3d", 0.18), "maxh_3d"),
            "order": int(request.get("order_3d", 2)),
            "curve_order": int(request.get("curve_order_3d", 3)),
        },
        "max_three_dimensional_relative_error": max_3d_error,
        "max_free_residual_inf": max_residual,
    }
    three = normalized_request["three_dimensional"]
    if three["inner_radius"] >= three["outer_radius"]:
        raise ValueError("inner_radius must be smaller than outer_radius")
    if three["offset"] <= 2.0 * three["outer_radius"]:
        raise ValueError("offset must keep the physical and Kelvin spheres disjoint")
    if three["order"] < 1 or three["curve_order"] < 1:
        raise ValueError("3-D field and curve orders must be positive")

    # Invalid requests must fail without loading numerical dependencies.
    from .fem_bem_coupling import (
        kelvin_dtn_eigenvalue,
        kelvin_twosphere_shell_dipole,
    )

    started = time.perf_counter()
    mode_rows = [
        kelvin_dtn_eigenvalue(
            R=three["outer_radius"],
            degree=degree,
            maxh=maxh_2d,
            order=order_2d,
            dim=2,
        )
        for degree in degrees
    ]
    modes_done = time.perf_counter()
    three_dimensional = kelvin_twosphere_shell_dipole(
        R_inner=three["inner_radius"],
        R_outer=three["outer_radius"],
        offset=three["offset"],
        maxh=three["maxh"],
        order=three["order"],
        curve_order=three["curve_order"],
    )
    solved = time.perf_counter()
    finite_modes = all(
        math.isfinite(float(row["rel_err"]))
        and math.isfinite(float(row["lam"]))
        and math.isfinite(float(row["lam_exact"]))
        for row in mode_rows
    )
    checks = {
        "static_kelvin_policy_without_pml": True,
        "two_dimensional_modes_are_finite": finite_modes,
        "two_dimensional_modes_match_exact_dtn": finite_modes
        and max(float(row["rel_err"]) for row in mode_rows) <= max_mode_error,
        "three_dimensional_two_sphere_periodic_solve": three_dimensional["ndof"] > 0
        and three_dimensional["mesh"]["volume_elements"] > 0,
        "three_dimensional_dipole_matches_exact_exterior": math.isfinite(
            float(three_dimensional["rel_err"])
        )
        and float(three_dimensional["rel_err"]) <= max_3d_error,
        "three_dimensional_free_residual_is_bounded": float(
            three_dimensional["free_residual_inf"]
        )
        <= max_residual,
        "mesh_and_operator_are_content_addressed": all(
            len(str(three_dimensional[name])) == 64
            for name in ("mesh_sha256", "operator_sha256")
        ),
        "periodic_map_direction_is_explicit": three_dimensional["mesh"]["periodic_map"]
        == "kelvin_ext_to_kelvin_int_inverse_translation",
    }
    result_core = {
        "schema": SCHEMA,
        "request_sha256": _sha256(normalized_request),
        "request": normalized_request,
        "mode_rows_2d": mode_rows,
        "three_dimensional": three_dimensional,
        "checks": checks,
        "validated_capabilities": ["kelvin_open_boundary", "open_boundary"],
        "wave_boundary_policy": "not_applicable_do_not_infer_from_static_kelvin",
    }
    result_sha = _sha256(result_core)
    expected_sha = str(request.get("expected_result_sha256", "")).lower()
    identity_matches = not expected_sha or expected_sha == result_sha
    checks["expected_result_identity_matches"] = identity_matches
    passed = all(checks.values())
    return {
        **result_core,
        "result_sha256": result_sha,
        "status": "verified" if passed else "needs_attention",
        "pass": passed,
        "issues": [name for name, ok in checks.items() if not ok],
        "solver_launched": True,
        "owned_worker_required": True,
        "timing_seconds": {
            "two_dimensional_modes": modes_done - started,
            "three_dimensional_solve": solved - modes_done,
            "validation_and_hash": time.perf_counter() - solved,
            "total": time.perf_counter() - started,
        },
    }


def _validate_reduced_a_newton(request):
    """Compare production HCurl Newton to the uniform-field sphere solution."""
    radius = _finite_positive(request.get("outer_radius", 1.0), "outer_radius")
    inner = _finite_positive(request.get("inner_radius", 0.35), "inner_radius")
    offset = _finite_positive(request.get("offset", 3.0), "offset")
    maxh = _finite_positive(request.get("maxh_3d", 0.32), "maxh_3d")
    order = int(request.get("order_3d", 2))
    curve_order = int(request.get("curve_order_3d", 2))
    limit = _finite_positive(request.get("max_three_dimensional_relative_error", 0.025),
                             "max_three_dimensional_relative_error")
    if inner >= radius or offset <= 2 * radius:
        raise ValueError("inner radius must be smaller and the Kelvin spheres disjoint")
    if not 1 <= order <= 3 or not 1 <= curve_order <= 3:
        raise ValueError("field and curve orders must be in [1, 3]")

    import radia

    required = "Radia >= 5.5.1 with Kelvin reduced-A Newton (commit 9e16dc212)"
    release = re.match(r"^(\d+)\.(\d+)\.(\d+)", radia.__version__)
    if release is None or tuple(map(int, release.groups())) < (5, 5, 1):
        raise ValueError(f"reduced_a_newton requires {required}; found {radia.__version__}")

    import ngsolve as ng
    from netgen import occ
    from radia.vector_potential_solver import MU_0, VectorPotentialSolver

    iron = occ.Sphere(occ.Pnt(0, 0, 0), inner)
    iron.mat("iron")
    iron.maxh = maxh / 2
    physical = occ.Sphere(occ.Pnt(0, 0, 0), radius)
    physical.faces.name = "kelvin_int"
    air = physical - iron
    air.mat("air")
    center = (offset, 0, 0)
    exterior = occ.Sphere(occ.Pnt(*center), radius)
    exterior.mat("kelvin")
    exterior.faces.name = "kelvin_ext"
    geometry = occ.Glue([air, iron, exterior])
    faces = {face.name: face for solid in geometry.solids for face in solid.faces}
    faces["kelvin_int"].Identify(
        faces["kelvin_ext"], "periodic", occ.IdentificationType.PERIODIC)

    mu_r, background = 5.0, 0.01
    bh = [(b / (MU_0 * mu_r), b) for b in (0.0, 0.5, 1.0, 1.5)]
    exact = 3 * mu_r / (mu_r + 2) * background
    started = time.perf_counter()
    with ng.TaskManager():
        mesh = ng.Mesh(occ.OCCGeometry(geometry).GenerateMesh(maxh=maxh, grading=0.6))
        mesh.Curve(curve_order)
        solver = VectorPotentialSolver(
            mesh, iron_domains="iron", order=order, kelvin_region="kelvin",
            kelvin_radius=radius, kelvin_center=center,
        )
        solver.SetSourceCoefficientFunction(ng.CF((0.0, 0.0, background)))
        try:
            solution = solver.SolveNonlinearNewton(
                bh, solver="sparsecholesky", tol=1e-12, verbose=False
            )
        except NotImplementedError as exc:
            raise ValueError(f"reduced_a_newton requires {required}; found {radia.__version__}") from exc
        region = mesh.Materials("iron")
        volume = ng.Integrate(ng.CF(1.0), mesh, definedon=region)
        delta = solver.GetFluxDensity() - ng.CF((0.0, 0.0, exact))
        relative_error = math.sqrt(
            ng.Integrate(ng.InnerProduct(delta, delta), mesh, definedon=region,
                         order=2 * order + 4) / volume
        ) / exact

    normalized = {
        "formulation": "reduced_a_newton", "inner_radius": inner, "outer_radius": radius,
        "offset": offset, "maxh_3d": maxh, "order_3d": order, "curve_order_3d": curve_order,
        "max_three_dimensional_relative_error": limit,
    }
    core = {
        "schema": SCHEMA,
        "request": normalized,
        "request_sha256": _sha256(normalized),
        "three_dimensional": {
            "route": "VectorPotentialSolver.SolveNonlinearNewton",
            "linear_solver": "sparsecholesky", "radia_version": radia.__version__,
            "ndof": solution.space.ndof, "volume_elements": mesh.ne,
            "exact_iron_Bz_T": exact, "relative_iron_field_l2": relative_error,
        },
        "validated_capabilities": ["kelvin_reduced_a_linear_constitutive_limit"],
        "wave_boundary_policy": "not_applicable_do_not_infer_from_static_kelvin",
    }
    result_sha = _sha256(core)
    expected_sha = str(request.get("expected_result_sha256", "")).lower()
    checks = {
        "sphere_matches_analytic_field": math.isfinite(relative_error) and relative_error <= limit,
        "expected_result_identity_matches": not expected_sha or expected_sha == result_sha,
    }
    passed = all(checks.values())
    return {
        **core, "result_sha256": result_sha, "checks": checks, "pass": passed,
        "status": "verified" if passed else "needs_attention",
        "issues": [name for name, ok in checks.items() if not ok],
        "solver_launched": True, "owned_worker_required": True,
        "timing_seconds": {"total": time.perf_counter() - started},
    }
