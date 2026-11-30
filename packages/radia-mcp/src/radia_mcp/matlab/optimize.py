"""Executable-manual helpers for MATLAB/Simulink optimization."""

from __future__ import annotations

import json
import re
from typing import Any, Mapping

from ..common.scratch import scratch_root


_FUNCTION = re.compile(r"^[A-Za-z]\w*(?:\.[A-Za-z]\w*)*$")


def matlab_cad_topology_build(spec: Mapping[str, Any] | str) -> dict[str, Any]:
    """Generate a Cubit + linearized-Radia-VIM + LP optimization workflow."""
    if isinstance(spec, str):
        spec=json.loads(spec)
    if not isinstance(spec,Mapping):
        raise ValueError("CAD topology spec must be a JSON object")
    design_data=str(spec.get("design_data", ""))
    if not design_data:
        raise ValueError("design_data MAT-file is required")
    linearize=_function(spec.get("linearize_fcn"),"linearize_fcn")
    weights=spec.get("objective_weights")
    if not isinstance(weights,list) or not weights:
        raise ValueError("objective_weights must be a non-empty numeric array")
    weights=[float(value) for value in weights]
    volume_fraction=float(spec.get("volume_fraction",0.5))
    if not 0<volume_fraction<=1:
        raise ValueError("volume_fraction must be in (0,1]")
    move_limit=float(spec.get("move_limit",0.2)); iterations=int(spec.get("max_iterations",30))
    journal=str(spec.get("output_journal") or scratch_root()/"radia_topopt_density.jou")
    threshold=float(spec.get("threshold",0.5))
    weight_expr="["+";".join(f"{value:.17g}" for value in weights)+"]"
    code=(
        f"data=load('{_quote(design_data)}');\n"
        f"result=radia.topopt.optimizeVIMLP(data.initialDensity,data.cellVolumes,{volume_fraction:.17g},@{linearize},"
        f"ObjectiveWeights={weight_expr},MoveLimit={move_limit:.17g},MaxIterations={iterations});\n"
        f"cubit=radia.topopt.writeCubitJournal('{_quote(journal)}',data.elementIds,result.density,Threshold={threshold:.17g});\n"
    )
    return {
        "schema":"radia-mcp.matlab-cad-topology-build/v1",
        "status":"ready",
        "runtime_owner":"MathWorks MATLAB MCP Server",
        "domain_owner":"radia-mcp.matlab.optimize",
        "method":"Cubit design cells -> analytic Radia-VIM linearization -> bounded LP -> Cubit material blocks",
        "gradient_policy":"no cell-wise finite differences; solve A*dm_i=db_i-dA_i*m for all design cells",
        "matlab_code":code,
        "design_data_contract":{
            "initialDensity":"n-by-1 values in [0,1]",
            "cellVolumes":"n-by-1 positive CAD/mesh cell volumes",
            "elementIds":"n-by-1 unique positive Cubit hex IDs",
        },
        "execute_with":"official MATLAB MCP evaluate_matlab_code",
    }

def matlab_sheet_metal_topology_build(spec: Mapping[str, Any] | str) -> dict[str, Any]:
    """Generate the two-level GetTrafo/Cubit sheet-topology workflow."""
    if isinstance(spec,str): spec=json.loads(spec)
    if not isinstance(spec,Mapping): raise ValueError("sheet-metal topology spec must be a JSON object")
    design_data=str(spec.get("design_data",""))
    if not design_data: raise ValueError("design_data MAT-file is required")
    mesh_path=str(spec.get("mesh_path",""))
    if not mesh_path: raise ValueError("mesh_path VOL-file is required")
    linearize=_function(spec.get("linearize_fcn"),"linearize_fcn")
    deformation=_function(spec.get("deformation_fcn"),"deformation_fcn")
    objective=_function(spec.get("objective_fcn"),"objective_fcn")
    rebuild_hmatrix=_function(spec.get("rebuild_hmatrix_fcn"),"rebuild_hmatrix_fcn")
    cubit_rebuild=_function(spec.get("cubit_rebuild_fcn"),"cubit_rebuild_fcn")
    inner_iterations=int(spec.get("inner_iterations",10))
    max_outer_iterations=int(spec.get("max_outer_iterations",10))
    activation_remove_threshold=float(spec.get("activation_remove_threshold",0.35))
    activation_restore_threshold=float(spec.get("activation_restore_threshold",0.65))
    cubit_batch_interval=int(spec.get("cubit_batch_interval",5))
    cubit_batch_fraction=float(spec.get("cubit_batch_fraction",0.05))
    if not 5<=inner_iterations<=20: raise ValueError("inner_iterations must be between 5 and 20")
    if max_outer_iterations<1: raise ValueError("max_outer_iterations must be positive")
    if not 0<=activation_remove_threshold<activation_restore_threshold<=1:
        raise ValueError("activation hysteresis must satisfy 0 <= remove < restore <= 1")
    if cubit_batch_interval<1 or not 0<cubit_batch_fraction<=1:
        raise ValueError("invalid Cubit batching controls")
    work_directory=str(spec.get("work_directory") or scratch_root()/"radia_hex_topopt")
    code=(
        f"data=load('{_quote(design_data)}');\n"
        f"mesh=radia.ngsolve.Mesh.create('{_quote(mesh_path)}');\n"
        "initialState=struct('mesh',mesh,'model',data.model,"
        "'normal_displacement',data.normalDisplacement,'thickness',data.thickness,"
        "'activation',data.activation,'objective',data.objective);\n"
        "result=radia.topopt.optimizeHexSheetTopology(initialState,"
        f"@{linearize},@{deformation},@{objective},@{rebuild_hmatrix},@{cubit_rebuild},"
        f"data.elementSizes,InnerIterations={inner_iterations},"
        f"MaxOuterIterations={max_outer_iterations},"
        f"ActivationRemoveThreshold={activation_remove_threshold:.17g},"
        f"ActivationRestoreThreshold={activation_restore_threshold:.17g},"
        f"CubitBatchInterval={cubit_batch_interval},"
        f"CubitBatchFraction={cubit_batch_fraction:.17g},"
        f"WorkDirectory='{_quote(work_directory)}');\n"
    )
    return {
        "schema":"radia-mcp.matlab-sheet-metal-topology-build/v3","status":"ready",
        "runtime_owner":"MathWorks MATLAB MCP Server","domain_owner":"radia-mcp.matlab.optimize",
        "method":"5-20 continuous-activation GetTrafo iterations -> conditional Cubit topology commit -> one H-matrix rebuild",
        "matlab_code":code,"execute_with":"official MATLAB MCP evaluate_matlab_code",
        "mesh_routes":["ngsolve_deform","ngsolve_refine","cubit_rebuild"],
        "inner_iteration_range":[5,20],
        "activation_hysteresis":{
            "remove_threshold":activation_remove_threshold,
            "restore_threshold":activation_restore_threshold,
        },
        "cubit_batching":{
            "maximum_pending_iterations":cubit_batch_interval,
            "pending_fraction":cubit_batch_fraction,
        },
        "hmatrix_rebuild_policy":"exactly once after a successful Cubit rebuild; never inside the GetTrafo inner loop",
        "design_data_contract":{"model":"current VIM/H-matrix model","normalDisplacement":"n-by-1","thickness":"n-by-1","activation":"n-by-1 continuous values in [0,1]","objective":"finite scalar","elementSizes":"n-by-1 positive values"},
    }

def _function(value, field):
    text = str(value or "")
    if not _FUNCTION.fullmatch(text):
        raise ValueError(f"{field} must be a qualified MATLAB function name")
    return text

def _quote(value):
    """Escape for a MATLAB single-quoted char array ('...')."""
    return str(value).replace("'", "''")
