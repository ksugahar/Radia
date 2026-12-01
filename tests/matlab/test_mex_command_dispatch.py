"""Guards: MATLAB gateway command literals resolve to native dispatch entries."""

import re
from collections import defaultdict
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
NATIVE = ROOT / "packages/radia-simulink/native/cpu_mex"
MATLAB_ROOTS = (
    "packages/radia-simulink",
    "tests/matlab",
    "validation_test",
)
COMMAND = r"[A-Za-z][\w]*(?:\.[A-Za-z_]\w*)+"
CALL = re.compile(
    rf"""\b(?:callMex|radia_mex)\s*\(\s*(?:\.\.\.[^\n]*\n\s*)*
    (?P<quote>['"])(?P<name>{COMMAND})(?P=quote)\s*(?:,|\))""",
    re.VERBOSE,
)
ROUTE = re.compile(rf'(?:\bcommand\s*==\s*|\{{\s*)"({COMMAND})"')


# Only commands awaiting a family decision. Remove entries as routes land.
PENDING_COMMANDS = {
    # beam.equation
    "beam.equation.rhs",
    # beam.field
    "beam.field.sample",
    # beam.reference_particle
    "beam.reference_particle.from_kinetic_energy_ev",
    # beam.species
    "beam.species.electron",
    "beam.species.proton",
    # beam.track
    "beam.track.grid_function",
    # hcurl
    "hcurl.eddy.native_basis",
    "hcurl.tet_reduced_gram",
    "hcurl.topopt.activation_multifrequency_joule",
    "hcurl.topopt.cell_curl_grams",
    "hcurl.topopt.multifrequency_joule",
    "hcurl.topopt.operator.activation_contractions",
    "hcurl.topopt.operator.activation_matvec",
    "hcurl.topopt.operator.activation_to_dense",
    "hcurl.topopt.operator.create",
    "hcurl.topopt.operator.destroy",
    "hcurl.topopt.operator.directional_contractions",
    "hcurl.topopt.operator.info",
    "hcurl.topopt.operator.matvec",
    "hcurl.topopt.operator.to_dense",
    "hcurl.topopt.resistance_shape_tangents",
    "hcurl.topopt.sample_subtet_velocities",
    # ih.eddy
    "ih.eddy.create",
    "ih.eddy.destroy",
    "ih.eddy.output",
    "ih.eddy.reset",
    # ih.thermal
    "ih.thermal.create",
    "ih.thermal.destroy",
    "ih.thermal.output",
    "ih.thermal.reset",
    "ih.thermal.update",
    # radia
    "radia.AverageBInBox",
    "radia.AverageDemagTensor",
    "radia.BuildMatrix",
    "radia.FldCmpCrt",
    "radia.FldCmpPrc",
    "radia.FldFrc",
    "radia.FldFrcShpRtg",
    "radia.FldInt",
    "radia.FldLenRndSw",
    "radia.FldLenTol",
    "radia.FldLst",
    "radia.GetClusterStrategy",
    "radia.GetFaceGeom",
    "radia.GetInteractMatrix",
    "radia.GetSolveStats",
    "radia.GetSolverConfig",
    "radia.MatApl",
    "radia.MatEnergyHysteresis",
    "radia.MatHysCommitBatch",
    "radia.MatHysCommitState",
    "radia.MatHysForwardBatch",
    "radia.MatHysGetNuRev",
    "radia.MatHysIrreversible",
    "radia.MatHysRestoreState",
    "radia.MatHysSaveState",
    "radia.MatLin",
    "radia.MatMvsH",
    "radia.MatPM",
    "radia.MatPlayHysteresis",
    "radia.MatSatAniso",
    "radia.MatSatIsoFrm",
    "radia.MatSatIsoTab",
    "radia.MatSatLamFrm",
    "radia.MatSatLamTab",
    "radia.ObjAddToCnt",
    "radia.ObjArcCur",
    "radia.ObjArcPgnMag",
    "radia.ObjBckg",
    "radia.ObjCenFld",
    "radia.ObjCnt",
    "radia.ObjCntSize",
    "radia.ObjCntStuf",
    "radia.ObjCylMag",
    "radia.ObjDegFre",
    "radia.ObjDpl",
    "radia.ObjFlmCur",
    "radia.ObjGeoVol",
    "radia.ObjHexahedron",
    "radia.ObjM",
    "radia.ObjPyramid",
    "radia.ObjRaceTrk",
    "radia.ObjRecCur",
    "radia.ObjScaleCur",
    "radia.ObjSetM",
    "radia.ObjTetrahedron",
    "radia.ObjTetrahedronCurrent",
    "radia.ObjThckPgn",
    "radia.ObjWedge",
    "radia.PlanarChargeAz",
    "radia.PlanarChargeField",
    "radia.PlanarMaxwellForceCircle",
    "radia.PlanarMaxwellTorqueCircle",
    "radia.Solve",
    "radia.SolveNonl",
    "radia.SolverConfig",
    "radia.TrfCmbL",
    "radia.TrfCmbR",
    "radia.TrfInv",
    "radia.TrfOrnt",
    "radia.TrfRot",
    "radia.TrfTrsl",
    "radia.UtiDel",
    "radia.UtiDelAll",
    "radia.UtiVer",
    # reactor
    "reactor.create",
    "reactor.destroy",
    "reactor.output",
    "reactor.reset",
    "reactor.restore",
    "reactor.snapshot",
    "reactor.update",
    # topopt
    "topopt.abe_element_fill_plan",
}

# Commands constructed or forwarded by HACApKChargeGram.
CHARGE_GRAM_COMMANDS = (
    "hacapk.charge_gram.apply_configured_linear_material_operator_many",
    "hacapk.charge_gram.configured_field_functional_rows_directional_derivative",
    "hacapk.charge_gram.configured_field_values_shape_derivative",
    "hacapk.charge_gram.configured_linear_material_candidate_clusters",
    "hacapk.charge_gram.configured_linear_material_element_blocks",
    "hacapk.charge_gram.reduce_configured_candidate_directional_schur",
    "hacapk.charge_gram.solve_configured_linear_material_auto_prec_many",
    "hacapk.charge_gram.matvec",
    "hacapk.charge_gram.matvec_transpose",
    "hacapk.charge_gram.matvec_sym",
)


# TODO: Remove each command in the commit that restores its native route.
RESTORE_TODO = {
    "axifem.q1_magnetic_element_matrices",
    "axifem.q2_magnetic_element_matrices",
    "beam.hamiltonian.canonical_body_jet",
    "beam.lie.apply_dragt_finn_batch",
    "beam.lie.dragt_finn_factorize",
    "beam.lie.map_tensors_spoly",
    "beam.orbit.track_reference_3d",
    "beam.orbit.track_reference_to_plane",
    "beam.step",
    "beam.track",
    "beam.transfer.from_grid_function",
    "beam.transfer.multipole_from_grid_function",
    "beam.transfer.propagate_variational",
    "bem.assemble_sldl",
    "bem.assemble_sldl_p2",
    "biot_savart.a_segments_complex",
    "biot_savart.a_triangles_complex",
    "biot_savart.b_triangles_complex",
    "energy_stop.commit",
    "energy_stop.create",
    "energy_stop.destroy",
    "energy_stop.forward",
    "energy_stop.info",
    "energy_stop.state0",
    "energy_stop.stored_energy",
    "equivalence.harmonic",
    "equivalence.static_h",
    "evrs.tmethod",
    "hacapk.bem.build",
    "hacapk.bem.create",
    "hacapk.bem.destroy",
    "hacapk.bem.info",
    "hacapk.bem.matvec",
    "hacapk.charge_gram.apply_configured_linear_material_operator",
    "hacapk.charge_gram.apply_configured_linear_material_operator_many",
    "hacapk.charge_gram.build",
    "hacapk.charge_gram.configure_charge_map",
    "hacapk.charge_gram.configure_geometry_mass_matrix",
    "hacapk.charge_gram.configure_geometry_mass_matrix_ngsolve",
    "hacapk.charge_gram.configure_mass_matrix",
    "hacapk.charge_gram.configure_mass_matrix_ngsolve",
    "hacapk.charge_gram.configure_vector_charge_map",
    "hacapk.charge_gram.configured_active_hmatrix_stats",
    "hacapk.charge_gram.configured_field_functional_rows",
    "hacapk.charge_gram.configured_field_functional_rows_directional_derivative",
    "hacapk.charge_gram.configured_field_values_shape_derivative",
    "hacapk.charge_gram.configured_linear_material_candidate_clusters",
    "hacapk.charge_gram.configured_linear_material_element_blocks",
    "hacapk.charge_gram.create_analytic_polytope",
    "hacapk.charge_gram.create_analytic_tet",
    "hacapk.charge_gram.create_curved_high_order_tet",
    "hacapk.charge_gram.create_curved_polytope",
    "hacapk.charge_gram.create_field_evaluator",
    "hacapk.charge_gram.create_hex",
    "hacapk.charge_gram.create_high_order_tet",
    "hacapk.charge_gram.create_local_polynomials",
    "hacapk.charge_gram.create_monopole",
    "hacapk.charge_gram.create_planar_2d",
    "hacapk.charge_gram.create_planar_field_evaluator",
    "hacapk.charge_gram.create_sampled_laplace",
    "hacapk.charge_gram.create_sampled_planar_log",
    "hacapk.charge_gram.create_wedge",
    "hacapk.charge_gram.demag_apply",
    "hacapk.charge_gram.demag_matrix",
    "hacapk.charge_gram.destroy",
    "hacapk.charge_gram.directional_derivative_contractions",
    "hacapk.charge_gram.directional_derivative_contractions_many",
    "hacapk.charge_gram.directional_derivative_operator",
    "hacapk.charge_gram.entry",
    "hacapk.charge_gram.geometry_mass_apply",
    "hacapk.charge_gram.hex_directional_derivative",
    "hacapk.charge_gram.hex_face_self_block_directional_derivative",
    "hacapk.charge_gram.hex_state_breakdown",
    "hacapk.charge_gram.hex_state_check",
    "hacapk.charge_gram.hex_stored_nodes",
    "hacapk.charge_gram.hex_volume_self_block_directional_derivative",
    "hacapk.charge_gram.info",
    "hacapk.charge_gram.mass_riesz",
    "hacapk.charge_gram.matvec",
    "hacapk.charge_gram.matvec_sym",
    "hacapk.charge_gram.matvec_transpose",
    "hacapk.charge_gram.operator_info",
    "hacapk.charge_gram.reduce_configured_candidate_directional_schur",
    "hacapk.charge_gram.reduce_configured_candidate_schur",
    "hacapk.charge_gram.restore_geometry_mass_matrix",
    "hacapk.charge_gram.set_configured_constraints",
    "hacapk.charge_gram.set_image_rotations",
    "hacapk.charge_gram.solve_configured_linear_material",
    "hacapk.charge_gram.solve_configured_linear_material_auto_prec",
    "hacapk.charge_gram.solve_configured_linear_material_auto_prec_many",
    "hacapk.charge_gram.stats",
    "hacapk.charge_gram.tet_charge_map_row_directional_rates",
    "hacapk.charge_gram.tet_directional_derivative",
    "hacapk.charge_gram.tet_face_self_block_directional_derivative",
    "hacapk.charge_gram.tet_volume_self_block_directional_derivative",
    "hacapk.charge_gram.wedge_directional_derivative",
    "hacapk.charge_gram.wedge_face_self_block_directional_derivative",
    "hacapk.charge_gram.wedge_volume_self_block_directional_derivative",
    "hacapk.charge_gram_derivative.destroy",
    "hacapk.charge_gram_derivative.entry",
    "hacapk.charge_gram_derivative.info",
    "hacapk.charge_gram_derivative.matvec_sym",
    "hacapk.peec.build",
    "hacapk.peec.create",
    "hacapk.peec.destroy",
    "hacapk.peec.info",
    "hacapk.peec.matvec",
    "hdiv.affine_cell_self_energy_shape_derivative",
    "hdiv.field_evaluator.as_coefficient",
    "hdiv.field_evaluator.candidate_algorithm",
    "hdiv.field_evaluator.destroy",
    "hdiv.field_evaluator.field",
    "hdiv.field_evaluator.field_gradient",
    "hdiv.field_evaluator.from_cloud",
    "hdiv.field_evaluator.from_curved_tet",
    "hdiv.field_evaluator.from_tet",
    "hdiv.field_evaluator.last_algorithm",
    "hdiv.field_evaluator.stats",
    "hdiv.planar_evaluator.as_coefficient",
    "hdiv.planar_evaluator.az",
    "hdiv.planar_evaluator.create",
    "hdiv.planar_evaluator.destroy",
    "hdiv.planar_evaluator.field",
    "hdiv.planar_evaluator.stats",
    "hybrid_vim.schur",
    "hybrid_vim.sibc_admittance_tail",
    "hybrid_vim.sibc_termination_admittance",
    "hybrid_vim.sibc_termination_impedance",
    "hybrid_vim.skin_impedance",
    "hybrid_vim.solve",
    "simulink.state_space.create",
    "simulink.state_space.destroy",
    "simulink.state_space.info",
    "simulink.state_space.output",
    "simulink.state_space.reset",
    "simulink.state_space.restore",
    "simulink.state_space.snapshot",
    "simulink.state_space.step",
    "simulink.state_space.update",
    "stream.aca_tsvd",
}


def dispatch_names(read_source):
    names = set()
    for filename in ("gateway.cpp", "ngsolve_adapter.cpp"):
        names.update(ROUTE.findall(read_source(filename)))
    return names


def matlab_calls():
    callers = defaultdict(set)
    for directory in MATLAB_ROOTS:
        for path in (ROOT / directory).rglob("*.m"):
            source = path.read_text(encoding="utf-8-sig")
            for match in CALL.finditer(source):
                line = source.count("\n", 0, match.start()) + 1
                callers[match["name"]].add(f"{path.relative_to(ROOT).as_posix()}:{line}")
    charge_gram = "packages/radia-simulink/matlab/+radia/HACApKChargeGram.m"
    for command in CHARGE_GRAM_COMMANDS:
        callers[command].add(charge_gram)
    return callers


def test_matlab_commands_have_native_routes():
    callers = matlab_calls()
    dispatched = dispatch_names(lambda name: (NATIVE / name).read_text(encoding="utf-8"))
    unresolved = callers.keys() - dispatched
    allowed = PENDING_COMMANDS | RESTORE_TODO
    assert not (PENDING_COMMANDS & RESTORE_TODO)
    stale = allowed - unresolved
    missing = unresolved - allowed
    assert not (missing or stale), "\n".join(
        [f"Stale pending commands: {sorted(stale)}", "Missing commands and callers:"]
        + [f"{name}: {', '.join(sorted(callers[name]))}" for name in sorted(missing)]
    )
