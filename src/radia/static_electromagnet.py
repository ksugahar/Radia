"""H1 mixed total/reduced Omega route for electromagnets.

The formulation is the total/reduced scalar-potential split: a total potential
in the iron, a reduced potential carrying the source field in the air, and an
interface condition between them.  It is due to Simkin and Trowbridge, who
introduced the total scalar potential for this purpose in 1979 [1] and gave
the nonlinear three-dimensional treatment in 1980 [2].  The cancellation the
split exists to avoid -- a large source field minus a nearly equal gradient,
inside high-permeability iron -- is the reason a single reduced potential is
not used everywhere.

    [1] J. Simkin and C. W. Trowbridge, "On the use of the total scalar
        potential in the numerical solution of field problems in
        electromagnetics", Int. J. Numer. Methods Eng. 14(3), 423-440, 1979.
        doi:10.1002/nme.1620140308  (bibliography key ``simkin1979use``)
    [2] J. Simkin and C. W. Trowbridge, "Three-dimensional nonlinear
        electromagnetic field computations, using scalar potentials", IEE
        Proc. B 127(6), 368-374, 1980.  doi:10.1049/ip-b.1980.0052
        (bibliography key ``simkin1980three``)

This module itself is deliberately a small adapter around NGSolve-owned
finite-element spaces and the Kelvin solver.  It fixes the physical partition
and source trace contract shared by every static-electromagnet acceptance
calculation.
"""
from __future__ import annotations

from radia._region_names import exact_pattern

import functools
from dataclasses import dataclass
from typing import Iterable


MIXED_TOTAL_REDUCED_OMEGA = "mixed_total_reduced_omega"
MIXED_TOTAL_REDUCED_OMEGA_LABEL = "H1 mixed total/reduced Omega"


def _unique_names(names: Iterable[str], *, field: str) -> tuple[str, ...]:
    values = tuple(str(name) for name in names)
    if not values:
        raise ValueError(f"{field} must name at least one mesh material")
    if len(values) != len(set(values)):
        raise ValueError(f"{field} must not contain duplicate material names")
    if any(not name for name in values):
        raise ValueError(f"{field} must not contain an empty material name")
    return values


@dataclass(frozen=True)
class StaticElectromagnetMixedDomain:
    """Explicit source/reduced and total-potential material partition.

    The physical air holding the CoilBuilder source is the reduced region;
    iron and Kelvin exterior are total-potential regions.  The Kelvin gauge is
    a ``BBND`` point constraint, never an ordinary surface label.
    """

    reduced_materials: tuple[str, ...]
    total_materials: tuple[str, ...]
    nonlinear_materials: tuple[str, ...]
    reduced_total_interface: str = "iron_air_interface"
    kelvin_interface: str = "kelvin_int"
    ground_boundary: str = "GND"
    kelvin_materials: tuple[str, ...] = ("kelvin",)

    def __post_init__(self) -> None:
        reduced = _unique_names(self.reduced_materials, field="reduced_materials")
        total = _unique_names(self.total_materials, field="total_materials")
        nonlinear = tuple(str(name) for name in self.nonlinear_materials)
        kelvin = _unique_names(self.kelvin_materials, field="kelvin_materials")
        if len(nonlinear) != len(set(nonlinear)):
            raise ValueError("nonlinear_materials must not contain duplicates")
        if not set(nonlinear) <= set(total):
            raise ValueError("nonlinear_materials must be contained in total_materials")
        if set(reduced) & set(total):
            raise ValueError("reduced_materials and total_materials must be disjoint")
        if not set(kelvin) <= set(total):
            raise ValueError("kelvin_materials must be contained in total_materials")
        for name in (
            "reduced_total_interface",
            "kelvin_interface",
            "ground_boundary",
        ):
            if not str(getattr(self, name)).strip():
                raise ValueError(f"{name} must be a non-empty boundary name")

    def _validate_mesh_labels(
        self,
        materials: Iterable[str],
        boundaries: Iterable[str],
        bbboundaries: Iterable[str] = (),
    ) -> None:
        """Reject a mesh that cannot represent this physical split."""
        material_set = {str(name) for name in materials}
        expected = set(self.reduced_materials) | set(self.total_materials)
        if material_set != expected:
            raise ValueError(
                "mixed total/reduced Omega requires an exhaustive declared "
                f"material partition; undeclared_mesh_materials="
                f"{sorted(material_set - expected)}, "
                f"declared_but_absent_materials={sorted(expected - material_set)}"
            )
        boundary_set = {str(name) for name in boundaries}
        missing_boundaries = sorted(
            {self.reduced_total_interface, self.kelvin_interface} - boundary_set
        )
        missing_bbboundaries = sorted(
            {self.ground_boundary} - {str(name) for name in bbboundaries}
        )
        if missing_boundaries or missing_bbboundaries:
            raise ValueError(
                "mixed total/reduced Omega requires explicit source/total and "
                "Kelvin trace BNDs plus its point GND constraint; "
                f"missing_boundaries={missing_boundaries}, "
                f"missing_bbboundaries={missing_bbboundaries}"
            )

    def AsDictionary(self) -> dict[str, object]:
        return {
            "formulation": MIXED_TOTAL_REDUCED_OMEGA_LABEL,
            "reduced_materials": list(self.reduced_materials),
            "total_materials": list(self.total_materials),
            "nonlinear_materials": list(self.nonlinear_materials),
            "reduced_total_interface": self.reduced_total_interface,
            "kelvin_interface": self.kelvin_interface,
            "ground_boundary": self.ground_boundary,
            "kelvin_materials": list(self.kelvin_materials),
        }


def _memoized_coil(function):
    """Evaluate a FieldCoefficient source once per point for the whole solve.

    The source projections, their gates and flux diagnostics, and the linear
    load all integrate the coil on the same boundary quadrature points; on
    ESRF Example 6 those repeats took 810 of the 1193 s of a Newton solve.  A
    memoising FieldCoefficient returns the identical value on a repeat.  Other
    coefficient types are untouched, and the cache is cleared afterwards.
    """
    @functools.wraps(function)
    def wrapper(mesh, source_h, *args, **kwargs):
        from radia.kelvin_solver import _memoized_source

        with _memoized_source(source_h):
            return function(mesh, source_h, *args, **kwargs)
    return wrapper


@_memoized_coil
def SolveStaticElectromagnetMixedTotalReducedOmega(
    mesh,
    source_h,
    domain: StaticElectromagnetMixedDomain,
    kelvin_radius: float,
    kelvin_offset,
    *,
    order: int,
    linear_mu_r_by_material: dict[str, float] | None = None,
    bh_table=None,
    source_trace_tolerance: float | None = None,
    source_potential_contract: str = "surface_trace",
    source_projection_order: int | None = None,
    nonlinear_tolerance: float = 2.0e-5,
    nonlinear_max_iterations: int = 80,
    kelvin_source_h=None,
    nonlinear_mu_r_initial: float = 1000.0,
    nonlinear_observation_points=None,
    nonlinear_residual_tolerance: float = 1e-8,
    nonlinear_material_bonus_intorder: int | None = None,
    nonlinear_progress_callback=None,
    inverse: str = "sparsecholesky",
    linear_solver: str = "cg",
    bonus_intorder: int = 4,
    reduced_source_load: str = "auto",
    source_representation: str = "exact",
    source_interpolation_order: int = 2,
) -> dict[str, object]:
    """Solve one static electromagnet through the required H1 formulation.

    With ``bh_table`` the nonlinear iron is solved by the quadrature PCHIP
    Newton of :func:`radia.mixed_omega_newton.SolveMagnetostaticMixedTotalReducedOmegaNewtonKelvin`
    (orders one and two, residual backtracking; it replaced the Picard lanes on
    2026-09-30).  ``nonlinear_mu_r_initial`` is the scalar starting permeability,
    ``nonlinear_residual_tolerance`` bounds the free-DOF equation residual and
    ``nonlinear_tolerance`` the relative field change.
    ``nonlinear_material_bonus_intorder`` sets the quadrature bonus of the B(H)
    co-energy separately from ``bonus_intorder``; ``None`` keeps
    ``bonus_intorder``.  ``nonlinear_observation_points`` records the field at
    the points where the result is consumed.  Non-convergence raises
    :class:`radia.mixed_omega_newton.MixedOmegaNewtonNotConverged`.

    ``linear_solver="cg"`` (default) solves the volume systems (the iron source
    projection, the linear solve and every Newton tangent) by AMG-preconditioned
    CG with a true-residual check; ``"direct"`` factorizes them.  Interface trace
    systems are small and always factorized.

    ``source_potential_contract="total_hodge"`` is the general CoilBuilder
    route.  The iron is solved with total Omega, ``H = -grad(phi_total)``.
    ``source_trace_tolerance`` is required: it bounds the boundary tangential
    residual of the coil field on the iron.  A coil that links the iron has no
    single-valued potential there and raises ``SurfaceFluxGateFailed``; use a
    vector potential formulation for it.
    ``"surface_trace"`` is the strict scalar-only contract for simply connected
    interfaces.  Fixed permanent magnetization may use ``"global_physical"``.
    The total-Hodge projection defaults to the response order: a higher-order
    lift is not generally representable in a lower-order total space, even in
    vacuum. Explicit over-order projections remain available for convergence
    studies and carry a discretization warning. Other trace contracts retain
    their at-least-order-two projection default.

    ``reduced_source_load`` selects how the coil source enters the air load:
    ``"volume"`` integrates ``H_s`` over the region, ``"surface_flux"`` uses
    the equal boundary normal-flux form (``div H_s = 0``, constant mu0) and
    evaluates the source on faces only.  ``"auto"`` uses ``"surface_flux"``
    under ``total_hodge`` with the exact source and ``"volume"`` otherwise.

    ``source_representation="nodal"`` replaces the coil field in every load
    (reduced load, source traces and iron projection) by its
    nodal H1 interpolant of ``source_interpolation_order`` on the region each
    load integrates over: the region's volume for a volume load, its enclosing
    boundary for a surface-flux load.  The reported reduced field keeps the
    exact source.  The interpolant adds an ``O(h^{p+1})`` source error that
    grows where the mesh does not resolve the coil's proximity, so it must be
    validated per mesh.  Linear only.
    """
    from radia.kelvin_solver import SOURCE_LOADS, _check_linear_solver

    _check_linear_solver(linear_solver)
    if reduced_source_load != "auto" and reduced_source_load not in SOURCE_LOADS:
        raise ValueError(
            f"reduced_source_load must be 'auto' or one of {SOURCE_LOADS}; got {reduced_source_load!r}")
    if source_potential_contract == "total_hodge" and source_trace_tolerance is None:
        raise ValueError(
            "source_potential_contract='total_hodge' requires source_trace_tolerance: "
            "it detects a coil that links the iron, which total Omega cannot represent")
    load_selection = {"requested": {"reduced": reduced_source_load}}
    if reduced_source_load == "auto":
        reduced_source_load = (
            "surface_flux" if source_potential_contract == "total_hodge"
            and source_representation == "exact" else "volume")
    if source_representation not in ("exact", "nodal"):
        raise ValueError("source_representation must be 'exact' or 'nodal'")
    if source_representation == "nodal" and bh_table is not None:
        raise ValueError("source_representation='nodal' is implemented for the linear solve only")
    if source_representation == "nodal" and source_potential_contract == "global_physical":
        raise ValueError("source_representation='nodal' does not cover the global_physical contract")
    if int(order) < 1:
        raise ValueError("order must be positive")
    if nonlinear_material_bonus_intorder is not None and bh_table is None:
        raise ValueError(
            "nonlinear_material_bonus_intorder applies to a nonlinear (bh_table) solve only")
    if source_projection_order is None:
        source_projection_order = (
            int(order) if source_potential_contract == "total_hodge"
            else max(2, int(order)))
    if int(source_projection_order) < 1:
        raise ValueError("source_projection_order must be positive")
    if float(kelvin_radius) <= 0.0:
        raise ValueError("kelvin_radius must be positive")
    if linear_mu_r_by_material is None and bh_table is None:
        raise ValueError(
            "supply linear_mu_r_by_material or bh_table (or both for hybrid materials) for "
            "mixed total/reduced Omega"
        )
    if source_potential_contract not in {
            "surface_trace", "total_hodge", "global_physical"}:
        raise ValueError(
            "source_potential_contract must be 'surface_trace', "
            "'total_hodge', or 'global_physical'"
        )
    domain._validate_mesh_labels(
        mesh.GetMaterials(), mesh.GetBoundaries(), mesh.GetBBBoundaries()
    )

    reduced_load_h = None
    iron_source_h = source_h
    interpolation = {}
    if source_representation == "nodal":
        from radia.kelvin_solver import InterpolateSourceField, MaterialSetBoundarySigns

        def load_region(materials, load):
            if load == "volume":
                return mesh.Materials(exact_pattern(materials))
            return mesh.Boundaries(exact_pattern(sorted(
                MaterialSetBoundarySigns(mesh, materials))))

        reduced_interpolant = InterpolateSourceField(
            mesh, source_h, load_region(tuple(domain.reduced_materials), reduced_source_load),
            order=int(source_interpolation_order))
        reduced_load_h = reduced_interpolant["field"]
        interpolation["reduced"] = {key: reduced_interpolant[key]
                                    for key in ("nodes", "order", "timings_seconds")}
        if source_potential_contract == "total_hodge":
            iron_materials = tuple(name for name in domain.total_materials
                                   if name not in domain.kelvin_materials)
            iron_interpolant = InterpolateSourceField(
                mesh, source_h, load_region(iron_materials, "surface_flux"),
                order=int(source_interpolation_order))
            iron_source_h = iron_interpolant["field"]
            interpolation["total"] = {key: iron_interpolant[key]
                                      for key in ("nodes", "order", "timings_seconds")}
    trace_source_h = source_h if reduced_load_h is None else reduced_load_h

    from radia.kelvin_solver import (
        ProjectSourceTotalHodge,
        _project_source_physical_potential,
        ProjectSourceInterfacePotential,
        SolveMagnetostaticMixedTotalReducedOmegaKelvin,
    )

    def literal(label):
        return None if label is None else exact_pattern((label,))

    if source_potential_contract == "surface_trace":
        source_trace = ProjectSourceInterfacePotential(
            mesh,
            trace_source_h,
            literal(domain.reduced_total_interface),
            order=int(source_projection_order),
            relative_tolerance=source_trace_tolerance,
        )
        kelvin_trace = ProjectSourceInterfacePotential(
            mesh,
            trace_source_h,
            literal(domain.kelvin_interface),
            order=int(source_projection_order),
            relative_tolerance=source_trace_tolerance,
        )
        source_potential = source_trace["potential"]
        kelvin_source_potential = kelvin_trace["potential"]
        source_diagnostics = {
            "contract": source_potential_contract,
            "projection_order": int(source_projection_order),
            "iron_air_relative_tangential_residual": float(
                source_trace["relative_tangential_residual"]
            ),
            "kelvin_relative_tangential_residual": float(
                kelvin_trace["relative_tangential_residual"]
            ),
            "relative_tolerance": source_trace_tolerance,
        }
    elif source_potential_contract == "total_hodge":
        iron_materials = tuple(
            name for name in domain.total_materials
            if name not in domain.kelvin_materials
        )
        source_hodge = ProjectSourceTotalHodge(
            mesh,
            iron_source_h,
            exact_pattern(iron_materials),
            order=int(source_projection_order),
            bonus_intorder=bonus_intorder,
            linear_solver=linear_solver,
            tangential_tolerance=source_trace_tolerance,
        )
        # The exact pulled-back exterior source needs no interface trace at
        # all, so the projection is skipped rather than computed and dropped.
        kelvin_trace = (
            None if kelvin_source_h is not None
            else ProjectSourceInterfacePotential(
                mesh,
                trace_source_h,
                literal(domain.kelvin_interface),
                order=int(source_projection_order),
                relative_tolerance=source_trace_tolerance,
            )
        )
        source_potential = source_hodge["potential"]
        kelvin_source_potential = (
            None if kelvin_trace is None else kelvin_trace["potential"])
        source_diagnostics = {
            "contract": source_potential_contract,
            "projection_order": int(source_projection_order),
            "source_projection_materials": list(iron_materials),
            "iron_relative_tangential_residual": source_hodge[
                "relative_tangential_residual"],
            "reduced_source_load": reduced_source_load,
            "projection_bonus_intorder": source_hodge["bonus_intorder"],
            "projection_linear_solver": source_hodge.get("linear_solver"),
            "projection_linear_iterations": source_hodge.get("linear_iterations"),
            "kelvin_exterior_source": (
                "exact pulled-back field" if kelvin_trace is None
                else "projected interface trace"),
            "relative_tolerance": source_trace_tolerance,
        }
        if kelvin_trace is not None:
            source_diagnostics["kelvin_relative_tangential_residual"] = float(
                kelvin_trace["relative_tangential_residual"])
    else:
        physical_materials = tuple(
            name for name in domain.reduced_materials + domain.total_materials
            if name not in domain.kelvin_materials
        )
        source_volume = _project_source_physical_potential(
            mesh,
            source_h,
            physical_materials,
            order=int(source_projection_order),
            relative_tolerance=source_trace_tolerance,
        )
        source_potential = source_volume["potential"]
        kelvin_source_potential = source_potential
        source_diagnostics = {
            "contract": source_potential_contract,
            "projection_order": int(source_projection_order),
            "physical_materials": list(physical_materials),
            "relative_volume_residual": float(
                source_volume["relative_volume_residual"]
            ),
            "relative_tolerance": source_trace_tolerance,
        }
    common = {
        "reduced_materials": exact_pattern(domain.reduced_materials),
        "total_materials": exact_pattern(domain.total_materials),
        "interface_boundary": literal(domain.reduced_total_interface),
        "order": int(order),
        "dirichlet_bbbnd": literal(domain.ground_boundary),
        "bonus_intorder": int(bonus_intorder),
        "inverse": inverse,
        "linear_solver": linear_solver,
        "kelvin_mats": tuple(literal(name) for name in domain.kelvin_materials),
        "kelvin_interface_boundary": literal(domain.kelvin_interface),
        "kelvin_source_potential": (None if kelvin_source_h is not None
                                    else kelvin_source_potential),
        "kelvin_source_h": kelvin_source_h,
    }
    if bh_table is None:
        result = SolveMagnetostaticMixedTotalReducedOmegaKelvin(
            mesh,
            source_h,
            source_potential,
            float(kelvin_radius),
            kelvin_offset,
            mu_r_by_material=dict(linear_mu_r_by_material),
            reduced_source_load=reduced_source_load,
            load_source_h=reduced_load_h,
            **common,
        )
    else:
        if not domain.nonlinear_materials:
            raise ValueError("bh_table requires declared nonlinear_materials")
        from .mixed_omega_newton import SolveMagnetostaticMixedTotalReducedOmegaNewtonKelvin

        iteration_options = dict(residual_tolerance=float(nonlinear_residual_tolerance),
                                 material_bonus_intorder=nonlinear_material_bonus_intorder)
        if reduced_source_load != "volume":
            # Newton forwards it to its linear solve.
            iteration_options["reduced_source_load"] = reduced_source_load
        result = SolveMagnetostaticMixedTotalReducedOmegaNewtonKelvin(
            mesh,
            source_h,
            source_potential,
            float(kelvin_radius),
            kelvin_offset,
            bh_table=bh_table,
            mu_r_by_material=linear_mu_r_by_material,
            nonlinear_materials=exact_pattern(domain.nonlinear_materials),
            tolerance=float(nonlinear_tolerance),
            max_iterations=int(nonlinear_max_iterations),
            mu_r_initial=float(nonlinear_mu_r_initial),
            observation_points=nonlinear_observation_points,
            progress_callback=nonlinear_progress_callback,
            **iteration_options,
            **common,
        )
    source_diagnostics["source_representation"] = source_representation
    source_diagnostics["load_selection"] = {
        **load_selection, "reduced": reduced_source_load}
    if interpolation:
        source_diagnostics["interpolation"] = interpolation
    trace_gate_applied = source_trace_tolerance is not None and (
        source_potential_contract != "total_hodge" or kelvin_trace is not None)
    source_diagnostics["gate_enabled"] = trace_gate_applied
    source_diagnostics["acceptance"] = "passed" if trace_gate_applied else "not_evaluated"
    source_diagnostics["gate_scope"] = (
        "kelvin_trace_only" if source_potential_contract == "total_hodge"
        else source_potential_contract)
    if source_potential_contract == "total_hodge":
        source_diagnostics["response_order"] = int(order)
        source_diagnostics["lift_order_compatible"] = int(source_projection_order) <= int(order)
        source_diagnostics["split_invariance_verified"] = False
        if int(source_projection_order) > int(order):
            source_diagnostics["discretization_warning"] = (
                "source lift exceeds the response space; a smaller source projection "
                "residual does not imply a more accurate physical field. Run a vacuum "
                "split-invariance test or increase response order.")
    result["static_electromagnet_contract"] = domain.AsDictionary()
    result["static_electromagnet_contract"]["source_trace"] = source_diagnostics
    return result
