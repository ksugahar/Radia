"""Guard against new Radia imports that bypass ModelIR."""

import ast
from collections import Counter
import json
from pathlib import Path

SOURCE = Path(__file__).resolve().parents[1] / "src" / "radia_mcp"
PENDING = Path(__file__).with_name("modelir_pending_imports.json")

# Each utility permission is limited to its Radia API and importing module.
UTILITY_IMPORTS = {
    # CoilBuilder builds geometry objects without solving.
    "cad_mesh/_coils.py": {"radia.coil_builder.CoilBuilder"},
    "motor/server.py": {
        "radia.analytical_formulas.spm_slotless_airgap.SlotlessSurfaceMountedPermanentMagnetAirgapField",
    },
    "maglev/server.py": {
        "radia.analytical_formulas.cuboid_magnet_force.CuboidMagnetForce",
    },
    "radia_ngsolve/knowledge/urn.py": {
        "radia.urn.URNConfig",
        "radia.urn.GenerateSimulationProgramWithIntegratedCircuitEmphasisNetlist",
        "radia.urn.TrainURN",
    },
    "build123d/pipeline.py": {
        "radia.gmsh_post_export.GmshPostExport",
        "radia.gmsh_post_export.PayloadV42",
        "radia.vol_check.LoadCheckedMesh",
    },
    "cubit/session.py": {
        "radia.cubit_locator",
    },
    "cubit/smoke_test.py": {
        "radia.vol_check.LoadCheckedMesh",
        "radia.vol_check.REPORT_SCHEMA",
    },
    "cubit/vol_mesh.py": {
        "radia.cubit_to_netgen",
    },
    "electromagnet/server.py": {
        "radia.coil_builder.AuditCoilFieldConsistency",
        "radia.coil_builder.AuditCoilYokeClearance",
    },
    "force/server.py": {
        "radia.force",
    },
    "gmsh/equal_flux.py": {
        "radia.field_lines",
        "radia.field_lines.FieldLine",
        "radia.field_lines.FluxAccount",
        "radia.flux_seeding.BalancedCellFluxQuadrature",
        "radia.flux_seeding.BalancedEqualFluxSeeds",
        "radia.flux_seeding.BuildAnnularPatch",
        "radia.flux_seeding.BuildCylindricalPatch",
        "radia.flux_seeding.BuildPlanarPatch",
        "radia.flux_seeding.CellFluxQuadrature",
        "radia.flux_seeding.ComputeEqualFluxSeeds",
        "radia.flux_seeding.SampleBudget",
    },
    "gmsh/flux_tube_mesh.py": {
        "radia.field_lines.TraceFieldLines",
        "radia.gmsh_post_export.DataField",
        "radia.gmsh_post_export.ElementBlock",
        "radia.gmsh_post_export.Entity",
        "radia.gmsh_post_export.NodeBlock",
        "radia.gmsh_post_export.PayloadV42",
        "radia.gmsh_post_export.PhysicalGroup",
        "radia.gmsh_post_export._emit_v42_msh",
    },
    "gmsh/sampling_surface.py": {
        "radia.gmsh_post_export.DataField",
        "radia.gmsh_post_export.ElementBlock",
        "radia.gmsh_post_export.Entity",
        "radia.gmsh_post_export.NodeBlock",
        "radia.gmsh_post_export.PayloadV42",
        "radia.gmsh_post_export.PhysicalGroup",
        "radia.gmsh_post_export._emit_v42_msh",
    },
    "induction_heating/peec_knowledge.py": {
        "radia.fin_volume._FIN_VOLUME_RANGE",
    },
    "mesh_viewer/post_view.py": {
        "radia.gmsh_post_export",
    },
    "radia_ngsolve/force.py": {
        "radia.force.AirGapHoldingForce",
        "radia.force.AirGapMaxwellPressure",
        "radia.force.AirGapShearStress",
        "radia.force.AirGapShearTorque",
        "radia.force.AirGapShearTorqueFromAngleSamples",
        "radia.force.CoenergyTorqueFromAngleSamples",
        "radia.force.VirtualWorkForceFromDisplacementSamples",
        "radia.force_ngsolve.TimeAverageMaxwellSurfaceForce",
    },
    "radia_ngsolve/server.py": {
        "radia.AddKelvinIdentification",
        "radia.DetectKelvinOffset",
        "radia.HasKelvinIdentification",
    },
    "radia_ngsolve/solve.py": {
        "radia.lamination.LaminatedEffectivePermeability",
    },
    "radia_ngsolve/vol2d_postprocess.py": {
        "radia.gmsh_post_export.GmshPostExport",
    },
    "radia_ngsolve/vol2d_scalar.py": {
        "radia.gmsh_post_export.GmshPostExport",
    },
}


# Formulation verification compares independent ways of evaluating the benchmark.
FORMULATION_VERIFICATION = {
    ("radia_ngsolve/_validation_tools.py", "ellipsoid_delta_benchmark"): {
        # Compare the ellipsoid formulations at one resolution.
        "radia.dual_fem_delta.EllipsoidDeltaBenchmark",
    },
    ("radia_ngsolve/_validation_tools.py", "ellipsoid_delta_series"): {
        # Compare the formulation gap over mesh refinement.
        "radia.dual_fem_delta.EllipsoidDeltaSeries",
    },
    ("radia_ngsolve/_validation_tools.py", "dual_fem_reference_estimate"): {
        # Derive a reference bracket from the two formulations.
        "radia.dual_fem_delta.DualBracketReference",
    },
    ("radia_ngsolve/kelvin_open_boundary_validation.py", "_validate_reduced_a_newton"): {
        # Compare the Kelvin Newton solution with the analytic sphere field.
        "radia",
        "radia.vector_potential_solver.MU_0",
        "radia.vector_potential_solver.VectorPotentialSolver",
    },
    ("motor/periodic_step_reuse_worker.py", "_provenance"): {
        # Record the solver version for the matrix reuse audit.
        "radia",
    },
    ("motor/periodic_step_reuse_worker.py", "run"): {
        # Audit setup reuse and independently check the residual on each step.
        "radia.periodic_step_reuse",
        "radia._residual_gate.RELATIVE_LIMIT",
        "radia._residual_gate.residual_scale",
    },
}


def _radia_imports(node):
    if isinstance(node, ast.Import):
        names = [alias.name for alias in node.names]
    elif isinstance(node, ast.ImportFrom) and not node.level and node.module:
        names = [f"{node.module}.{alias.name}" for alias in node.names]
    elif (
        isinstance(node, ast.Call)
        and node.args
        and isinstance(node.args[0], ast.Constant)
        and isinstance(node.args[0].value, str)
        and ast.unparse(node.func).split(".")[-1] in {"import_module", "__import__"}
    ):
        names = [node.args[0].value]
    else:
        return ()
    return tuple(name for name in names if name.split(".")[0] == "radia")


def test_radia_solver_imports_go_through_modelir():
    actual = Counter()
    for path in SOURCE.rglob("*.py"):
        module = path.relative_to(SOURCE).as_posix()
        if module.startswith("modelir/"):
            continue
        tree = ast.parse(path.read_text(encoding="utf-8"), filename=module)
        parents = {child: parent for parent in ast.walk(tree) for child in ast.iter_child_nodes(parent)}
        for node in ast.walk(tree):
            names = _radia_imports(node)
            if not names:
                continue
            owner = parents.get(node)
            while owner is not None and not isinstance(owner, (ast.FunctionDef, ast.AsyncFunctionDef)):
                owner = parents.get(owner)
            callable_name = owner.name if owner is not None else None
            for name in names:
                if name in UTILITY_IMPORTS.get(module, ()):
                    continue
                if name in FORMULATION_VERIFICATION.get((module, callable_name), ()):
                    continue
                actual[module, callable_name, name] += 1

    expected = Counter(
        (site["path"], site["callable"], name)
        for site in json.loads(PENDING.read_text(encoding="utf-8"))
        for name in site["imports"]
    )
    assert actual == expected, (
        f"New Radia imports outside ModelIR: {dict(actual - expected)}\n"
        f"Remove obsolete pending entries: {dict(expected - actual)}"
    )
