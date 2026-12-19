import json,sys
from radia_mcp.common.mcp_sdk import MCPServer
from radia_mcp.common import register_status_tool
from radia_mcp.common.tool_group import CoarseToolRegistry
from radia_mcp.matlab_agentic_ml import (
    matlab_agentic_ml_guide as _ml_guide,
    validate_matlab_ml_rl_artifact as _validate_ml_rl_artifact,
    validate_aicia_catalog as _validate_aicia_catalog,
)
from . import matlab_agent_guide as _guide
from .optimize import matlab_cad_topology_build as _cad_topology_build, matlab_sheet_metal_topology_build as _sheet_metal_topology_build
from .runtime import (
    matlab_extension_contract as _contract,
    matlab_official_server_config as _config,
    matlab_official_server_status as _official_status,
    matlab_radia_acoustic_interface_contract as _boundary,
    matlab_radia_mex_contract as _mex_contract,
    matlab_simulink_library_contract as _simulink_library_contract,
)
mcp=MCPServer("matlab-mcp-lab")
_validation = CoarseToolRegistry(mcp, namespace="matlab")
@mcp.tool()
def matlab_agent_guide()->str: return _guide()
@mcp.tool()
def matlab_agentic_ml_guide()->str: return _ml_guide()
@_validation.tool()
def matlab_ml_rl_artifact_gate(artifact_json:str)->str:
    artifact=json.loads(artifact_json)
    return json.dumps(_validate_ml_rl_artifact(artifact),ensure_ascii=False,indent=2)
@_validation.tool()
def matlab_aicia_catalog_gate(catalog_json:str)->str:
    """Validate full-channel metadata scope and solver-gated CAE promotion."""
    return json.dumps(_validate_aicia_catalog(json.loads(catalog_json)),ensure_ascii=False,indent=2)
@mcp.tool()
def matlab_extension_contract()->str: return json.dumps(_contract(),ensure_ascii=False,indent=2)
@mcp.tool()
def matlab_official_server_config(profile:str="existing",include_generic_extension:bool=False)->str: return json.dumps(_config(profile,include_generic_extension=include_generic_extension),ensure_ascii=False,indent=2)
@mcp.tool()
def matlab_radia_acoustic_interface_contract()->str: return json.dumps(_boundary(),ensure_ascii=False,indent=2)
@mcp.tool()
def matlab_radia_mex_contract(topic:str="all")->str:
    """Expose the shared Radia/NGSolve Python-to-MATLAB MEX capability contract."""
    return json.dumps(_mex_contract(topic),ensure_ascii=False,indent=2)
@mcp.tool()
def matlab_official_server_status()->str:
    """Report the installed official server and toolkit versions without starting MATLAB."""
    return json.dumps(_official_status(),ensure_ascii=False,indent=2)
@mcp.tool()
def matlab_simulink_library_contract()->str:
    """Describe Radia application blocks and Library Browser registration."""
    return json.dumps(_simulink_library_contract(),ensure_ascii=False,indent=2)
@mcp.tool()
def matlab_cad_topology_build(spec_json:str)->str:
    """Build a Cubit + Radia-VIM linearization + LP topology workflow."""
    return json.dumps(_cad_topology_build(spec_json),ensure_ascii=False,indent=2)
@mcp.tool()
def matlab_sheet_metal_topology_build(spec_json:str)->str:
    """Build a Radia-VIM + LP + adaptive NGSolve/Cubit sheet-metal workflow."""
    return json.dumps(_sheet_metal_topology_build(spec_json),ensure_ascii=False,indent=2)
_validation.install()

register_status_tool(mcp,server_name="matlab-mcp-lab", tool_name='radia_matlab_status',description="Official MATLAB MCP composition, Radia/NGSolve MEX bridge, Simulink, and generic ML/RL gates",subpackage="radia_mcp.matlab",related_servers=["radia-mcp.ngsolve"])
def main():
    if "--selftest" in sys.argv: c=_contract(); assert c["ok"] and c["tool_count"]==43; print("Radia MATLAB MCP server self-test: OK"); return
    mcp.run()
