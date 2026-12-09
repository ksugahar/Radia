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
                                   "Deploy the radia-simulink CPU MEX on the build host only, during the Simulink phase."]},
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
