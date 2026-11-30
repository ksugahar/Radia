import hashlib,json,os,re,shutil,subprocess
from collections import Counter
from pathlib import Path
HERE=Path(__file__).parent; EXT=HERE/"extensions/radia-matlab-tools.json"; MATLAB=HERE/"matlab"
PROFILES={"existing":("existing","desktop"),"auto_nodesktop":("auto","nodesktop"),"new_nodesktop":("new","nodesktop")}
def matlab_extension_path():
    if not EXT.is_file(): raise FileNotFoundError(EXT)
    return EXT
def matlab_extension_contract():
    raw=matlab_extension_path().read_bytes(); data=json.loads(raw); tools=data.get("tools",[]); sig=data.get("signatures",{}); files=list((MATLAB/"+radia_mcp_matlab").glob("*.m")); names={p.stem for p in files}; errors=[]
    if len(tools)!=43 or len(sig)!=43: errors.append("expected 43 tools/signatures")
    if len(files)!=86: errors.append("expected 86 MATLAB functions")
    if any(not t["name"].startswith("matlab_") for t in tools): errors.append("invalid tool prefix")
    for p in files:
        text=p.read_text(encoding="utf-8")
        if "acoustic" in text.lower() or "fembem" in text.lower(): errors.append(f"{p.name}: namespace leak")
        errors += [f"{p.name}: missing {d}" for d in re.findall(r"radia_mcp_matlab\.([A-Za-z]\w*)",text) if d not in names]
    return {"schema":"radia-mcp.matlab-extension/v1","ok":not errors,"status":"ok" if not errors else "error","runtime_owner":"MathWorks MATLAB MCP Server","extension_file":str(EXT),"matlab_root":str(MATLAB),"sha256":hashlib.sha256(raw).hexdigest(),"tool_count":len(tools),"tool_names":[t["name"] for t in tools],"signature_count":len(sig),"matlab_function_count":len(files),"errors":errors}
def _official_server_candidates():
    toolkit_bin = Path.home()/".matlab"/"agentic-toolkits"/"bin"
    candidates = [toolkit_bin/"matlab-mcp-server.exe",
                  toolkit_bin/"matlab-windows-x64.exe"]
    candidates += [Path(found) for name in (
        "matlab-mcp-server", "matlab-windows-x64.exe",
        "matlab-mcp-core-server", "matlab-mcp-core-server-win64.exe",
    ) if (found := shutil.which(name))]
    return candidates


def matlab_official_server_config(profile="existing",*,include_generic_extension=False):
    if profile not in PROFILES: raise ValueError(profile)
    session,display=PROFILES[profile]; args=[f"--matlab-session-mode={session}"]; files=[]; setup=""
    if include_generic_extension:
        c=matlab_extension_contract()
        if not c["ok"]: raise RuntimeError(c["errors"])
        files=[c["extension_file"]]; args += [f"--extension-file={c['extension_file']}"]; setup=f"addpath('{c['matlab_root']}');"
    if display=="nodesktop": args.append("--matlab-display-mode=nodesktop")
    candidates = _official_server_candidates()
    cmd=os.getenv("RADIA_MATLAB_MCP_SERVER") or next((str(x) for x in candidates if x.is_file()),"matlab-mcp-server")
    return {"schema":"radia-mcp.matlab-server-config/v1","status":"ok","runtime_owner":"MathWorks MATLAB MCP Server","integration_owner":"radia-mcp.matlab","command_id":"matlab-mcp-server","command":cmd,"profile":profile,"args":args,"extension_files":files,"matlab_setup_code":setup}
def matlab_radia_acoustic_interface_contract(): return {"runtime_owner":"MathWorks MATLAB MCP Server","matlab_workflow_owner":"MathWorks MATLAB Agentic Toolkit","simulink_workflow_owner":"MathWorks Simulink Agentic Toolkit","generic_operations_owner":"radia_mcp.matlab","generic_matlab_package":"radia_mcp_matlab","production_owner":"radia.acoustics","education_solver_owner":"radia_mcp.acoustic_fembem","radia_extension_scope":["Radia MATLAB/MEX domain APIs"]}


def _agentic_toolkit_status():
    config_path = Path.home()/".matlab"/"agentic-toolkits"/"config.json"
    result = {"available": False, "path": str(config_path), "toolkits": {}}
    try:
        payload = json.loads(config_path.read_text(encoding="utf-8-sig"))
        if not isinstance(payload, dict) or not isinstance(payload.get("matlab", {}), dict):
            raise ValueError("Toolkit configuration must contain an object and a MATLAB object")
    except FileNotFoundError:
        return result
    except (OSError, UnicodeError, ValueError) as exception:
        return {**result, "error": str(exception)}
    return {
        **result, "available": True,
        "mcp_server_version": str(payload.get("mcpServerVersion", "")),
        "matlab_version": str(payload.get("matlab", {}).get("version", "")),
        "last_updated": str(payload.get("lastUpdated", "")),
        "session_mode": str(payload.get("sessionMode", "")),
        "toolkits": payload.get("toolkits", {}),
    }


def matlab_official_server_status():
    """Inventory the installed MathWorks foundation without starting MATLAB."""
    command = str(matlab_official_server_config()["command"])
    resolved = Path(command)
    if not resolved.is_file():
        located = shutil.which(command)
        resolved = Path(located) if located else resolved
    available = resolved.is_file()
    version = ""
    error = ""
    if available:
        try:
            probe = subprocess.run(
                [str(resolved), "--version"], capture_output=True, check=False,
                text=True, encoding="utf-8", errors="replace", timeout=15,
            )
            version = (probe.stdout or probe.stderr).strip()
            if probe.returncode != 0:
                error = f"version probe returned {probe.returncode}"
            elif not version:
                error = "version probe returned no version text"
        except (OSError, subprocess.SubprocessError) as exception:
            error = str(exception)
    toolkit = _agentic_toolkit_status()
    return {
        "schema": "radia-mcp.matlab-official-server-status/v1",
        "status": "ready" if available and not error and not toolkit.get("error") else "needs_attention",
        "runtime_owner": "MathWorks MATLAB MCP Server",
        "command": str(resolved) if available else command,
        "available": available, "version": version, "version_probe_error": error,
        "agentic_toolkits": toolkit,
        "generic_operations_owner": "MathWorks MATLAB MCP Server and Simulink Agentic Toolkit",
        "generic_operations": ["model_read", "model_edit", "model_check", "model_test"],
        "radia_role": "domain-specific MEX, artifact, and CAE workflow extension",
        "update_policy": "Report installed versions; check official release notes and focused regressions before upgrading. This inventory does not claim upstream currency.",
    }


def _radia_repo_root():
    configured = os.environ.get("RADIA_REPO_ROOT", "").strip()
    candidates = ([Path(configured)] if configured else []) + list(HERE.resolve().parents)
    return next((root for root in candidates if (root / "src/lib/radia_pybind.cpp").is_file()), None)


def _pybind_public_names():
    root = _radia_repo_root()
    if root is None:
        return []
    source = root / "src" / "lib" / "radia_pybind.cpp"
    if not source.is_file():
        return []
    text = source.read_text(encoding="utf-8")
    return [
        name for name in re.findall(r'\bm\.def\s*\(\s*"([^"]+)"', text)
        if not name.startswith("_")
    ]


def _pybind_all_top_level_names():
    root = _radia_repo_root()
    if root is None:
        return []
    source = root / "src" / "lib" / "radia_pybind.cpp"
    if not source.is_file():
        return []
    text = source.read_text(encoding="utf-8")
    return re.findall(r'(?m)^\s{4}m\.def\s*\(\s*"([^"]+)"', text)


def _pybind_class_surface():
    """Return class/member names declared by the Radia pybind translation unit."""
    root = _radia_repo_root()
    if root is None:
        return []
    source = root / "src" / "lib" / "radia_pybind.cpp"
    if not source.is_file():
        return []
    text = source.read_text(encoding="utf-8")
    starts = list(re.finditer(r'(?m)^\s{4}(?=py::class_|m\.def\s*\()', text))
    surface = []
    for index, start in enumerate(starts):
        end = starts[index + 1].start() if index + 1 < len(starts) else len(text)
        chunk = text[start.start():end]
        if not chunk.lstrip().startswith("py::class_"):
            continue
        match = re.search(r'\bm\s*,\s*"([^"]+)"', chunk)
        if match is None:
            continue
        class_name = match.group(1)
        surface.append(f"{class_name}.__binding__")
        if re.search(r'\.def\s*\(\s*py::init', chunk):
            surface.append(f"{class_name}.__init__")
        for pattern in (
            r'\.def\s*\(\s*"([^"]+)"',
            r'\.def_static\s*\(\s*"([^"]+)"',
            r'\.def_property(?:_readonly)?\s*\(\s*"([^"]+)"',
            r'\.def_read(?:only|write)?\s*\(\s*"([^"]+)"',
        ):
            surface.extend(
                f"{class_name}.{member}" for member in re.findall(pattern, chunk)
            )
    return sorted(set(surface))


_PYBIND_INTERNAL_NUMERICAL_COMMANDS = {
    "_EVRSTMethodAlgebra": ("evrs.tmethod",),
    "_HybridVIMSchurComplement": ("hybrid_vim.schur",),
    "_HybridVIMSolve": ("hybrid_vim.solve",),
    "_SkinImpedance": ("hybrid_vim.skin_impedance",),
    "_SIBCAdmittanceTail": ("hybrid_vim.sibc_admittance_tail",),
    "_SIBCSchurTerminationImpedance": ("hybrid_vim.sibc_termination_impedance",),
    "_SIBCSchurTerminationAdmittance": ("hybrid_vim.sibc_termination_admittance",),
    "_TetHCurlReducedGram": ("hcurl.tet_reduced_gram",),
    "_AffineCellSelfEnergyShapeDerivative": ("hdiv.affine_cell_self_energy_shape_derivative",),
    "_AssembleSLDL_Galerkin": ("bem.assemble_sldl",),
    "_AssembleSLDL_Galerkin_P2": ("bem.assemble_sldl_p2",),
    "_HFromSegmentsComplex": ("biot_savart.h_segments_complex",),
    "_AFromSegmentsComplex": ("biot_savart.a_segments_complex",),
    "_AFromTrianglesComplex": ("biot_savart.a_triangles_complex",),
    "_BFromTrianglesComplex": ("biot_savart.b_triangles_complex",),
    "_EquivalenceSourceStaticH": ("equivalence.static_h",),
    "_EquivalenceSourceHarmonic": ("equivalence.harmonic",),
    "_average_B_in_box": ("radia.AverageBInBox",),
    "_average_demag_tensor": ("radia.AverageDemagTensor",),
    "_evaluate_ngsolve_coefficient_at_point": (
        "ngsolve.coefficient_function.evaluate",
    ),
    "_stream_aca_tsvd": ("stream.aca_tsvd",),
}

_PYBIND_INTERNAL_EXCLUSIONS = {
    "_CreateP1HACApKGeometry": (
        "private Python scalar-P1 assembly boundary; MATLAB IH consumes its frozen "
        "operator artifact through the existing assembly workflow; native MATLAB "
        "dense-entry hacapk.bem handles retain their declared interface"),
    "_periodic_h1_single_interface": (
        "NGSolve-owned periodic H1 space construction; MATLAB uses "
        "radia.python.periodicH1 under the periodic-h1-space Python fallback "
        "contract, not a standalone numerical MEX kernel"
    ),
    "_compute_ho_bnd_nodes": "NGSolve-owned mesh/high-order boundary plumbing",
    "_volume_element_vertex_counts": "NGSolve-owned mesh inspection plumbing",
    "_TestPEECHACApKSanity": "Python regression-test helper, not a user API",
}

_RETIRED_UNSAFE_CONSTRUCTORS = (
    "radia.ObjMltExtPgn",
    "radia.ObjMltExtRtg",
    "radia.ObjMltExtTri",
)

_RETIRED_UNSAFE_C_ABI_SYMBOLS = (
    "RadObjMltExtPgn",
    "RadObjMltExtRtg",
    "RadObjMltExtTri",
)

_PYBIND_CLASS_EXCLUSIONS = {
    **{
        f"{name}.{member}": (
            "NGSolve CoefficientFunction adapter for Kelvin-transformed Radia "
            "fields; MATLAB owns this batch-only NGSolve composition through "
            "radia.python.openBoundary and the declared open-boundary "
            "python-fallback contract"
        )
        for name in (
            "KelvinRadiaVectorPotential",
            "KelvinRadiaFluxDensity",
            "KelvinRadiaFieldStrength",
            "KelvinRadiaScalarPotential",
        )
        for member in ("__binding__", "__init__")
    },
    "_PEECBuilderInternal.__binding__": "implementation holder",
    "_HACApKPEECManagerInternal.__binding__": "implementation holder",
    "_HACApKBEMManagerInternal.__binding__": "implementation holder",
    **{f"_P1EntryProvider.{member}": (
        "private Python on-demand quadrature holder and validation introspection; "
        "MATLAB IH consumes the assembled frozen artifact")
       for member in ("__binding__", "Entry", "GetStats")},
    "HACApKBEMManager.ReleaseDenseEntries": (
        "drops the pybind11 reference to the Python-owned NumPy entry table "
        "after compression; MATLAB hacapk.bem handles hold no Python arrays"),
    "_HDivVectorPotentialCoefficient.__binding__": (
        "private radia.vim adapter that materializes an NGSolve-owned Python "
        "CoefficientFunction; MATLAB uses the declared vim-public Python "
        "boundary for construction and the projected HCurl .sol beam MEX "
        "contract for native tracking"),
    "_HDivVectorPotentialCoefficient.__init__": (
        "private radia.vim adapter that materializes an NGSolve-owned Python "
        "CoefficientFunction; MATLAB uses the declared vim-public Python "
        "boundary for construction and the projected HCurl .sol beam MEX "
        "contract for native tracking"),
    "_HDivVectorPotentialCoefficient.source_count": (
        "diagnostic on the private NGSolve CoefficientFunction adapter; source "
        "construction remains in the declared vim-public Python boundary"),
    "_HDivExactVectorPotentialCoefficient.__binding__": (
        "private radia.vim adapter for the analytic equivalent-current A "
        "source (construction=\"exact\"); it materializes an NGSolve-owned "
        "Python CoefficientFunction, so MATLAB uses the declared vim-public "
        "Python boundary for construction and the projected HCurl .sol beam "
        "MEX contract for native tracking"),
    "_HDivExactVectorPotentialCoefficient.__init__": (
        "private radia.vim adapter for the analytic equivalent-current A "
        "source; same vim-public Python / projected-HCurl MEX boundary as "
        "_HDivVectorPotentialCoefficient"),
    "_HDivExactVectorPotentialCoefficient.tetrahedron_count": (
        "diagnostic on the private analytic equivalent-current adapter; the "
        "source statistics are already reported through the vim-public "
        "vector_potential_coefficient_stats result entry"),
    "_HDivExactVectorPotentialCoefficient.triangle_count": (
        "diagnostic on the private analytic equivalent-current adapter; the "
        "source statistics are already reported through the vim-public "
        "vector_potential_coefficient_stats result entry"),
    "_HDivFieldCoefficient.reflection_normal": (
        "introspection-only mirror of the FieldCoefficientFromSolution "
        "reflection_normal argument on the private NGSolve adapter; the "
        "physical field MATLAB consumes flows through the projected .sol "
        "beam MEX contract"),
    "_HDivFieldCoefficient.reflection_symmetrized": (
        "introspection-only flag on the private NGSolve adapter; same "
        "projected-.sol MEX boundary as reflection_normal"),
    "_ChargeGramHMatrix.charge_sigma": (
        "sigma-normalization diagnostic for the roundoff-amplification "
        "regression tests (empty before BuildHMatrix; every public apply "
        "already wraps S back, so MATLAB sees the physical Gram)"),
    "_ChargeGramHMatrix.raw_symmetric_quadratic_form": (
        "diagnostic-only O(n^2) exact-entry Rayleigh form used to localize "
        "H-matrix roundoff and positive-semidefinite failures; it is not a "
        "user-facing solver operation"),
    "_ChargeGramHMatrix.symmetric_leaf_quadratics": (
        "diagnostic-only H-matrix leaf decomposition used by regression and "
        "validation tooling; MATLAB consumes the checked physical Gram apply"),
    "_ChargeGramHMatrix.build_exact_dense_normalized_gram": (
        "private bounded-memory Python VIM safety fallback for validation-sized "
        "meshes; it changes internal Gram storage but adds no MATLAB solver "
        "semantics beyond the existing entry and matvec contracts"),
    "_ChargeGramHMatrix.uses_exact_dense_normalized_gram": (
        "introspection-only flag for the private exact-dense validation "
        "fallback; backend diagnostics are reported through public result "
        "artifacts rather than a separate MEX property"),
    "_ChargeGramHMatrix._reduce_configured_candidate_directional_schur": (
        "private proposal-only acceleration used by the Python topology "
        "optimizer; it is not a public pybind capability, and MATLAB uses "
        "the public reduce_configured_candidate_schur MEX contract"),
}


def _class_commands(prefix, members, info_command):
    return {f"{prefix}.{member}": (info_command,) for member in members}


_PYBIND_CLASS_COMMANDS = {
    "_EnergyStopMaterial.__binding__": ("energy_stop.create",),
    "_EnergyStopMaterial.__init__": ("energy_stop.create",),
    "_EnergyStopMaterial.state0": ("energy_stop.state0",),
    "_EnergyStopMaterial.forward_batch": ("energy_stop.forward",),
    "_EnergyStopMaterial.commit_batch": ("energy_stop.commit",),
    "_EnergyStopMaterial.stored_energy_batch": ("energy_stop.stored_energy",),
    **_class_commands("_EnergyStopMaterial", (
        "branch_count", "state_size", "alpha", "b_max", "nu_bound", "eta", "gamma"),
        "energy_stop.info"),
    "_HDivFieldEvaluator.__binding__": ("hdiv.field_evaluator.from_tet",),
    "_HDivFieldEvaluator.from_tet": ("hdiv.field_evaluator.from_tet",),
    "_HDivFieldEvaluator.from_cloud": ("hdiv.field_evaluator.from_cloud",),
    "_HDivFieldEvaluator.field": ("hdiv.field_evaluator.field",),
    "_HDivFieldEvaluator.field_gradient": ("hdiv.field_evaluator.field_gradient",),
    "_HDivFieldEvaluator.candidate_algorithm_for": ("hdiv.field_evaluator.candidate_algorithm",),
    "_HDivFieldEvaluator.last_algorithm": ("hdiv.field_evaluator.last_algorithm",),
    "_HDivFieldEvaluator.stats": ("hdiv.field_evaluator.stats",),
    "_PlanarHDivFieldEvaluator.__binding__": ("hdiv.planar_evaluator.create",),
    "_PlanarHDivFieldEvaluator.field": ("hdiv.planar_evaluator.field",),
    "_PlanarHDivFieldEvaluator.az": ("hdiv.planar_evaluator.az",),
    "_PlanarHDivFieldEvaluator.stats": ("hdiv.planar_evaluator.stats",),
    "_HDivFieldCoefficient.__binding__": ("hdiv.field_evaluator.as_coefficient",),
    "_HDivFieldCoefficient.__init__": ("hdiv.field_evaluator.as_coefficient",),
    "_HDivFieldCoefficient.algorithm": ("ngsolve.coefficient_function.info",),
    "_PlanarHDivFieldCoefficient.__binding__": ("hdiv.planar_evaluator.as_coefficient",),
    "_PlanarHDivFieldCoefficient.__init__": ("hdiv.planar_evaluator.as_coefficient",),
    "_PlanarHDivFieldCoefficient.source_angle": ("ngsolve.coefficient_function.info",),
    "_PlanarHDivFieldCoefficient.target_angle": ("ngsolve.coefficient_function.info",),
    "_HDivDemagMatrix.__binding__": ("hacapk.charge_gram.demag_matrix",),
    "_ComplexDiagonalInverseMatrix.__binding__": ("ngsolve.matrix.diagonal_preconditioner",),
    "_ProjectedBaseMatrix.__binding__": ("ngsolve.matrix.projected_create",),
    "_ProjectedBaseMatrix.__init__": ("ngsolve.matrix.projected_create",),
    "_ReducedBlockMatrix.__binding__": ("ngsolve.matrix.reduced_block_create",),
    "_ReducedBlockMatrix.__init__": ("ngsolve.matrix.reduced_block_create",),
    "_ReducedBlockMatrix.diagonal_preconditioner": ("ngsolve.matrix.diagonal_preconditioner",),
    "_ReducedBlockMatrix.term_count": ("ngsolve.matrix.term_count",),
    "_ChargeGramHMatrix.__binding__": ("hacapk.charge_gram.create_monopole",),
    "_ChargeGramHMatrix.__init__": (
        "hacapk.charge_gram.create_monopole", "hacapk.charge_gram.create_analytic_tet",
        "hacapk.charge_gram.create_analytic_polytope", "hacapk.charge_gram.create_high_order_tet",
        "hacapk.charge_gram.create_curved_high_order_tet", "hacapk.charge_gram.create_curved_polytope",
        "hacapk.charge_gram.create_hex", "hacapk.charge_gram.create_wedge",
        "hacapk.charge_gram.create_planar_2d"),
    "_ChargeGramHMatrix.ndof": ("hacapk.charge_gram.info",),
    "_ChargeGramHMatrix.set_image_rotations": ("hacapk.charge_gram.set_image_rotations",),
    "_ChargeGramHMatrix.build_hmatrix": ("hacapk.charge_gram.build",),
    "_ChargeGramHMatrix.matvec": ("hacapk.charge_gram.matvec",),
    "_ChargeGramHMatrix.matvec_transpose": ("hacapk.charge_gram.matvec_transpose",),
    "_ChargeGramHMatrix.matvec_sym": ("hacapk.charge_gram.matvec_sym",),
    "_ChargeGramHMatrix.entry": ("hacapk.charge_gram.entry",),
    "_ChargeGramHMatrix.hex_volume_self_block_directional_derivative": ("hacapk.charge_gram.hex_volume_self_block_directional_derivative",),
    "_ChargeGramHMatrix.hex_face_self_block_directional_derivative": ("hacapk.charge_gram.hex_face_self_block_directional_derivative",),
    "_ChargeGramHMatrix.hex_charge_gram_directional_derivative": ("hacapk.charge_gram.hex_directional_derivative",),
    "_ChargeGramHMatrix.tet_volume_self_block_directional_derivative": ("hacapk.charge_gram.tet_volume_self_block_directional_derivative",),
    "_ChargeGramHMatrix.tet_face_self_block_directional_derivative": ("hacapk.charge_gram.tet_face_self_block_directional_derivative",),
    "_ChargeGramHMatrix.tet_charge_gram_directional_derivative": ("hacapk.charge_gram.tet_directional_derivative",),
    "_ChargeGramHMatrix.tet_charge_map_row_directional_rates": ("hacapk.charge_gram.tet_charge_map_row_directional_rates",),
    "_ChargeGramHMatrix.wedge_volume_self_block_directional_derivative": ("hacapk.charge_gram.wedge_volume_self_block_directional_derivative",),
    "_ChargeGramHMatrix.wedge_face_self_block_directional_derivative": ("hacapk.charge_gram.wedge_face_self_block_directional_derivative",),
    "_ChargeGramHMatrix.wedge_charge_gram_directional_derivative": ("hacapk.charge_gram.wedge_directional_derivative",),
    "_ChargeGramHMatrix.directional_derivative_operator": ("hacapk.charge_gram.directional_derivative_operator",),
    "_ChargeGramHMatrix.directional_derivative_contractions": ("hacapk.charge_gram.directional_derivative_contractions",),
    "_ChargeGramHMatrix.directional_derivative_contractions_many": ("hacapk.charge_gram.directional_derivative_contractions_many",),
    "_ChargeGramHMatrix.hex_state_check": ("hacapk.charge_gram.hex_state_check",),
    "_ChargeGramHMatrix.hex_stored_nodes": ("hacapk.charge_gram.hex_stored_nodes",),
    "_ChargeGramHMatrix.hex_state_breakdown": ("hacapk.charge_gram.hex_state_breakdown",),
    "_ChargeGramHMatrix.configure_charge_map": ("hacapk.charge_gram.configure_charge_map",),
    "_ChargeGramHMatrix.configure_vector_charge_map": ("hacapk.charge_gram.configure_vector_charge_map",),
    "_ChargeGramHMatrix.configure_mass_matrix": ("hacapk.charge_gram.configure_mass_matrix",),
    "_ChargeGramHMatrix.configure_mass_matrix_ngsolve": ("hacapk.charge_gram.configure_mass_matrix_ngsolve",),
    "_ChargeGramHMatrix.configure_geometry_mass_matrix": ("hacapk.charge_gram.configure_geometry_mass_matrix",),
    "_ChargeGramHMatrix.configure_geometry_mass_matrix_ngsolve": ("hacapk.charge_gram.configure_geometry_mass_matrix_ngsolve",),
    "_ChargeGramHMatrix.restore_geometry_mass_matrix": ("hacapk.charge_gram.restore_geometry_mass_matrix",),
    "_ChargeGramHMatrix.set_configured_constraints": ("hacapk.charge_gram.set_configured_constraints",),
    "_ChargeGramHMatrix.configured_active_hmatrix_stats": ("hacapk.charge_gram.configured_active_hmatrix_stats",),
    "_ChargeGramHMatrix.demag_matrix": ("hacapk.charge_gram.demag_matrix",),
    "_ChargeGramHMatrix.apply_configured_demag": ("hacapk.charge_gram.demag_apply",),
    "_ChargeGramHMatrix.apply_configured_geometry_mass": ("hacapk.charge_gram.geometry_mass_apply",),
    "_ChargeGramHMatrix.apply_configured_linear_material_operator": ("hacapk.charge_gram.apply_configured_linear_material_operator",),
    "_ChargeGramHMatrix.apply_configured_linear_material_operator_many": ("hacapk.charge_gram.apply_configured_linear_material_operator_many",),
    "_ChargeGramHMatrix.configured_linear_material_element_blocks": ("hacapk.charge_gram.configured_linear_material_element_blocks",),
    "_ChargeGramHMatrix.configured_linear_material_candidate_clusters": ("hacapk.charge_gram.configured_linear_material_candidate_clusters",),
    "_ChargeGramHMatrix.reduce_configured_candidate_schur": ("hacapk.charge_gram.reduce_configured_candidate_schur",),
    "_ChargeGramHMatrix._reduce_configured_candidate_directional_schur": ("hacapk.charge_gram.reduce_configured_candidate_directional_schur",),
    "_ChargeGramHMatrix.apply_configured_mass_riesz": ("hacapk.charge_gram.mass_riesz",),
    "_ChargeGramHMatrix.solve_configured_linear_material_mass_riesz": ("hacapk.charge_gram.solve_configured_linear_material",),
    "_ChargeGramHMatrix.solve_configured_linear_material_auto_prec": ("hacapk.charge_gram.solve_configured_linear_material_auto_prec",),
    "_ChargeGramHMatrix.solve_configured_linear_material_auto_prec_many": ("hacapk.charge_gram.solve_configured_linear_material_auto_prec_many",),
    "_ChargeGramHMatrix.configured_field_functional_rows": ("hacapk.charge_gram.configured_field_functional_rows",),
    "_ChargeGramHMatrix.configured_field_functional_rows_directional_derivative": ("hacapk.charge_gram.configured_field_functional_rows_directional_derivative",),
    "_ChargeGramHMatrix.configured_field_values_shape_derivative": ("hacapk.charge_gram.configured_field_values_shape_derivative",),
    "_ChargeGramHMatrix.create_field_evaluator": ("hacapk.charge_gram.create_field_evaluator",),
    "_ChargeGramHMatrix.create_planar_field_evaluator": ("hacapk.charge_gram.create_planar_field_evaluator",),
    "_ChargeGramHMatrix.stats": ("hacapk.charge_gram.stats",),
    "_ChargeGramHMatrix.from_sampled_laplace": ("hacapk.charge_gram.create_sampled_laplace",),
    "_ChargeGramHMatrix.from_sampled_planar_log": ("hacapk.charge_gram.create_sampled_planar_log",),
    "_ChargeGramHMatrix.from_local_polynomials": ("hacapk.charge_gram.create_local_polynomials",),
    "_ChargeGramHMatrix.operator_configured": ("hacapk.charge_gram.operator_info",),
    "_ChargeGramHMatrix.constraint_count": ("hacapk.charge_gram.operator_info",),
    "HACApKChargeGramDerivative.__binding__": ("hacapk.charge_gram.directional_derivative_operator",),
    "HACApKChargeGramDerivative.ndof": ("hacapk.charge_gram_derivative.info",),
    "HACApKChargeGramDerivative.entry": ("hacapk.charge_gram_derivative.entry",),
    "HACApKChargeGramDerivative.matvec_sym": ("hacapk.charge_gram_derivative.matvec_sym",),
    "HACApKChargeGramDerivative.stats": ("hacapk.charge_gram_derivative.info",),
    "RadiaField.__binding__": ("ngsolve.radia_field.create",),
    "RadiaField.__init__": ("ngsolve.radia_field.create",),
    "RadiaField.PrepareCache": ("ngsolve.radia_field.prepare_cache",),
    "RadiaField.ClearCache": ("ngsolve.radia_field.clear_cache",),
    "RadiaField.SetMemoize": ("ngsolve.radia_field.set_memoize",),
    "RadiaField.GetCacheStats": ("ngsolve.radia_field.cache_stats",),
    "RadiaField.as_voxel_cf": ("ngsolve.radia_field.as_voxel_coefficient",),
    **_class_commands("RadiaField", (
        "radia_obj", "field_type", "use_transform", "precision", "memoize"),
        "ngsolve.radia_field.info"),
    "HACApKPEECManager.__binding__": ("hacapk.peec.create",),
    "HACApKPEECManager.__init__": ("hacapk.peec.create",),
    "HACApKPEECManager.BuildHMatrix": ("hacapk.peec.build",),
    "HACApKPEECManager.MatVec": ("hacapk.peec.matvec",),
    **_class_commands("HACApKPEECManager", ("GetNDOF", "IsValid", "GetStats"),
        "hacapk.peec.info"),
    "HACApKBEMManager.__binding__": ("hacapk.bem.create",),
    "HACApKBEMManager.__init__": ("hacapk.bem.create",),
    "HACApKBEMManager.BuildHMatrix": ("hacapk.bem.build",),
    "HACApKBEMManager.MatVec": ("hacapk.bem.matvec",),
    **_class_commands("HACApKBEMManager", ("GetNDOF", "IsValid", "GetStats"),
        "hacapk.bem.info"),
}


def _pybind_command_name(name):
    # The beam Lie-map / reference-orbit surface groups its MEX commands
    # under beam.* rather than the default radia.<name>, so the audit needs
    # the mapping explicitly. Each pair below shares one C++ kernel
    # (rad_lie::LieMapTensorsFromSpolyArrays, DragtFinnFactorizeFourthOrder,
    # ApplyDragtFinnMapBatch, rad_orbit::TrackReferenceOrbit3D, and
    # rad_orbit::TrackReferenceOrbit3DToPlane), which is what makes the
    # coverage claim true rather than name-level.
    beam_names = {
        "lie_map_tensors_spoly": "beam.lie.map_tensors_spoly",
        "lie_dragt_finn_factorize": "beam.lie.dragt_finn_factorize",
        "lie_apply_dragt_finn_batch": "beam.lie.apply_dragt_finn_batch",
        "track_reference_orbit_native": "beam.orbit.track_reference_3d",
        "track_reference_orbit_to_plane_native": "beam.orbit.track_reference_to_plane",
    }
    if name in beam_names:
        return beam_names[name]
    hlu_names = {
        "HLUSetTruncTol": "hlu.set_trunc_tol",
        "HLUGetTruncTol": "hlu.get_trunc_tol",
        "HLULastTimings": "hlu.last_timings",
        "HLUMaterializeStats": "hlu.materialize_stats",
        "HLUSetParallel": "hlu.set_parallel",
        "HLUGetParallel": "hlu.get_parallel",
        "HLUSetParCutoff": "hlu.set_par_cutoff",
        "HLUMaxThreads": "hlu.max_threads",
        "HLUSetAccumCap": "hlu.set_accum_cap",
        "HLUGetAccumCap": "hlu.get_accum_cap",
        "HLUMixedBreakdown": "hlu.mixed_breakdown",
        "HLUSelfTest": "hlu.self_test",
        "HLUSelfTestRk": "hlu.self_test_rk",
        "HLUSelfTestAddmulRkRk": "hlu.self_test_addmul_rkrk",
        "HLUSelfTestRadiaExactWithMatrix": "hlu.self_test_radia_exact_with_matrix",
        "HLUSelfTestRadiaExactDiag": "hlu.self_test_radia_exact_diag",
        "HLUSelfTestRadiaExact": "hlu.self_test_radia_exact",
        "HLUSelfTestDepth3Asymmetric": "hlu.self_test_depth3_asymmetric",
        "HLUSelfTestMixedSiblingViaConversion": "hlu.self_test_mixed_sibling_via_conversion",
        "HLUSelfTestMixedSiblingNonUniform": "hlu.self_test_mixed_sibling_nonuniform",
        "HLUSelfTestMixedSibling": "hlu.self_test_mixed_sibling",
        "HLUSelfTestRkDeep": "hlu.self_test_rk_deep",
    }
    return hlu_names.get(name, f"radia.{name}")


def _radia_mex_group(command):
    prefix = command.split(".", 1)[0]
    if prefix == "radia":
        return "radia-core"
    if prefix == "hlu":
        return "hacapk-hlu"
    return prefix


def matlab_radia_mex_contract(topic="all"):
    """Describe supported GPU execution and the retired CPU MEX boundary."""
    topic = str(topic).lower().strip()
    allowed = {"all", "mex", "ngsolve", "simulink", "limitations"}
    if topic not in allowed:
        raise ValueError(f"unknown topic: {topic}; available: {', '.join(sorted(allowed))}")
    root = _radia_repo_root()
    source = root / "packages/radia-simulink/native/radia_cuda_csr_pcg.cu" if root else None
    sections = {
        "mex": {"owner": "radia-simulink", "entrypoint": "radia_cuda_csr_pcg",
                "matlab_entrypoint": "radia.gpu.csrPCG", "kernel": "CUDA FP64 CSR Jacobi-PCG",
                "argument_contract": "GPU int32 CSR indices, GPU FP64 values/RHS/inverse diagonal, host tolerance/max iterations",
                "native_build": "Build.ps1 -CudaMexOnly -RequireNativeProvenance"},
        "ngsolve": {"owner": "NGSolve", "distribution": "radia", "cpu_execution": "Python/pybind11/NGSolve",
                    "gpu_boundary": "Caller-assembled CSR operators; NGSolve retains FE ownership",
                    "true_relative_residual_limit": 1e-6},
        "simulink": {"owner": "radia-simulink", "builder": "radia.simulink.buildCudaPCGBlock",
                     "adapter": "readable Level-2 MATLAB S-Function",
                     "legacy_models": "Source-only until ported and validated; no CPU MEX support"},
        "limitations": {"items": ["No CPU Radia MEX support or implicit CPU/Python solver fallback.",
                                   "Poisson acceptance does not certify GPU AMS, ICCG or HDiv-MMM.",
                                   "External MATLAB, Simulink and NVIDIA products are not bundled.",
                                   "Deploy radia-simulink to 100 and A100, never 102; unavailable A100 remains pending."]},
    }
    return {"schema": "radia-mcp.matlab-radia-mex/v2", "topic": topic,
            "status": "source_available" if source and source.is_file() else "source_unavailable",
            "runtime_checked": False, "cpu_mex_supported": False,
            "parity_status": "unverified" if source and source.is_file() else "incomplete",
            "source_of_truth": "packages/radia-simulink/native/radia_cuda_csr_pcg.cu",
            "mex_entrypoint": "radia_cuda_csr_pcg", "command_count": 0, "command_names": [],
            "topic_data": {"sections": sections} if topic == "all" else sections[topic]}


def matlab_simulink_library_contract():
    """Return the installation and compatibility contract for Radia blocks."""
    result = {
        "schema": "radia-mcp.matlab-simulink-library/v5",
        "status": "ready",
        "library": "radia_simulink_library",
        "browser_name": "Radia",
        "registration_code": [
            "radia.simulink.buildLibrary",
            "sl_refresh_customizations",
        ],
        "registration_timing": "Run once after installation or after replacing the packaged library.",
        "blocks": [
            "Applications/Electromagnet",
            "Applications/PCB PEEC",
            "Applications/Motor",
            "Applications/Stream Function",
            "Applications/Induction Heating",
            "Applications/Magnetic Levitation",
            "Applications/Field Study",
            "Material Models/Material Dictionary",
            "Coupling/Winding Dictionary",
            "Coupling/Field Study Configuration",
        ],
        "applications": {
            "runner": "radia_simulink.simulink.application",
            "matlab_entry_point": "radia.simulink.runApplication",
            "config_writer": "radia.simulink.writeApplicationConfig",
            "config_schema": "radia.simulink.application_config.v1",
            "result_schema": "radia.simulink.application_run.v1",
            "trigger": "one batch solve on a Boolean rising edge",
            "initial_backend": "python-headless-cli",
            "per_step_python": "forbidden",
            "mex_policy": (
                "optional only after numerical parity, error propagation, "
                "state lifecycle, repeated-run, and long-run stability tests"
            ),
            "notebook_policy": (
                "notebook workbenches are retired for every application, "
                "including IH; docs notebooks are result-bearing examples "
                "whose field scenes use Draw(field, mesh, name=..., ...)"
            ),
            "spatial_artifact": {
                "format": "GMSH .msh v4.2",
                "location": "application run directory",
                "required_when": "the selected mode computes a spatial field",
                "result_index": "radia_result.artifacts.gmsh",
                "scalar_only": "not-applicable",
                "purpose": "visualization and post-processing only",
            },
            "mesh_preflight": {
                "input_format": "Netgen .vol",
                "checker": "check-vol",
                "timing": "after export and before solver initialization",
                "required_when": "the selected mode consumes a .vol mesh",
                "label_contract_schema": "radia.vol-label-contract.v1",
                "report_schema": "radia.vol-check.v1",
                "material_constants": (
                    "validated by DesignSpec/configuration and never inferred "
                    "from labels"
                ),
            },
        },
        "material_dictionary": {
            "setup_type": "MATLAB dictionary with scalar-cell material structs",
            "material_constructor": "radia.simulink.makeMaterialSpec",
            "compiler": "radia.simulink.compileMaterialDictionary",
            "mesh_inventory": "radia.simulink.inspectVolMaterials",
            "mesh_format": "Netgen .vol",
            "region_policy": "exact named coverage; no guessed material constants",
            "runtime_bus": "RadiaMaterialBus",
            "runtime_shape": "fixed-width numeric and logical fields",
            "per_step_dictionary_lookup": False,
            "per_step_strings": False,
            "per_step_python": False,
            "supported_properties": [
                "linear and tabulated nonlinear magnetic",
                "conductivity",
                "relative permittivity",
                "remanence vector",
                "density, specific heat, and thermal conductivity",
                "B-input energy hysteresis parameters",
            ],
        },
        "field_study": {
            "application_block": "Applications/Field Study",
            "configuration_block": "Coupling/Field Study Configuration",
            "study_constructor": "radia.simulink.makeFieldStudySpec",
            "study_compiler": "radia.simulink.compileFieldStudy",
            "request_writer": "radia.simulink.writeFieldStudyRequest",
            "runtime_bus": "RadiaStudyBus",
            "mesh_format": "Netgen .vol",
            "physics": [
                "electrostatic",
                "current_flow (DC or harmonic lossy dielectric)",
                "steady_heat",
                "harmonic_eddy",
            ],
            "formulations": ["planar", "axisymmetric"],
            "harmonic_eddy_operator": "(K + j*omega*M_sigma) a = S i",
            "harmonic_eddy_gates": [
                "frequency_hz > 0",
                "linear non-hysteretic permeability",
                "one nonzero current per compiled winding identity",
                "branch real power closes 0.5*omega^2*a^H*M_sigma*a",
            ],
            "scalar_gates": [
                "complete material-region coverage",
                "Dirichlet or positive thermal Robin constraint",
                "terminal reaction and energy/power balance",
            ],
            "execution": "one owned Python/NGSolve batch worker per rising trigger",
            "per_step_python": False,
            "artifacts": ["versioned JSON", "timing breakdown", "Gmsh .msh v4.2", ".geo/.opt companions"],
            "retirement_claim": (
                "FEMM physics are exposed through the default Simulink interface; "
                "full retirement still requires frozen live solver artifacts for every lane"
            ),
        },
        "circuit_field_coupling": {
            "native_backend": "exact-ZOH reduced field/circuit MEX S-Function",
            "shared_identity": [
                "winding terminal names",
                "turn count and polarity",
                "series/parallel connection",
                "voltage/current sign convention",
                "mechanical position and speed state",
            ],
            "purpose": "control, power circuit, motor, loss, and thermal co-simulation",
            "winding_constructor": "radia.simulink.makeWindingSpec",
            "winding_compiler": "radia.simulink.compileWindingDictionary",
            "winding_bus": "RadiaWindingBus",
            "coil_side_sign": "one RegionPolarity value per .vol winding region",
            "command_bus": "RadiaMachineCommandBus",
            "response_bus": "RadiaMachineResponseBus",
            "mechanical_owner": "Simulink or Simscape",
            "motion_coordinates": [
                "rotor angle and angular speed",
                "3-D translation position and velocity",
                "load torque and force",
            ],
            "field_outputs": [
                "terminal current",
                "flux linkage",
                "back EMF",
                "electromagnetic torque and force",
                "copper, iron, and eddy-current losses",
            ],
        },
        "execute_with": "official MATLAB MCP evaluate_matlab_code",
    }
    result["status"] = "source-only"
    result["distribution"] = "radia-simulink"
    result["runtime_checked"] = False
    result["cpu_radia_mex_supported"] = False
    result["historical_library"] = {
        "library": result.pop("library"),
        "registration_code": result.pop("registration_code"),
        "blocks": result.pop("blocks"),
        "status": "source-only; not shipped as an accepted GPU application library",
    }
    result["blocks"] = ["CUDA CSR PCG"]
    result["registration_code"] = []
    result["builders"] = ["radia.simulink.buildCudaPCGBlock"]
    result["applications"]["support_status"] = "historical source; migration/acceptance pending"
    result["applications"]["mex_policy"] = "CPU Radia MEX unsupported; require explicit validated CUDA kernels"
    result["circuit_field_coupling"]["support_status"] = "historical source; CPU MEX unsupported"
    return result
