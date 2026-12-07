"""MCP Server: radia_mcp.reluctance_network

Reluctance Network Analysis (RNA) / Magnetic Equivalent Circuit (MEC) knowledge.

Distilled from public-safe curated corpus (17 files, lab Sugahara 田中/羽根 lineage).

Cross-references:
- `radia_mcp.radia_ngsolve.hdiv_vim` — magnetic-material field coupling
- `radia_mcp.magnetic_materials.hysteresis_models.lab_core` — Play model

Usage:
    reluctance-network              # stdio
    reluctance-network --selftest   # self-test
"""
import sys
from mcp.server.fastmcp import FastMCP
from radia_mcp.common import register_status_tool, register_topics_tool
from .knowledge import get_knowledge, TOPICS

mcp = FastMCP("reluctance-network")


@mcp.tool()
def reluctance_network(topic: str = "overview") -> str:
    """
    Reluctance Network Analysis / Magnetic Equivalent Circuit.

    Args:
        topic: One of:
            "overview"                       - RNA / MEC landscape + lab lineage (DEFAULT)
            "mec_basics"                     - Reluctance, permeance, MMF, Hopkinson law
            "nodal_vs_mesh_analysis"         - Derbas 2009: KCL vs KVL, Jacobian
            "reluctance_network_construction" - flux tube, claw-pole example
            "lumped_extraction_fea"          - L, M from FEA (Lee 2005 TEAM-28)
            "rna_magnetic_coupling"               - Janet 2004-2005 mixed method, CT
            "electromechanical_coupling"     - State-space RNA + ODE (RK4)
            "team28_reduced_model"           - TEAM-28 in depth, 85h -> 1h speedup
            "topology_optimization"          - Yin 2023 grid RNA + AVM
            "vs_pec_peec"                    - Acronym map: RNA/MEC/PEEC/FEM/HDiv-VIM
            "all"                            - Everything
    """
    return get_knowledge(topic)




register_status_tool(
    mcp,
    server_name='reluctance-network',
    description='RNA / Magnetic Equivalent Circuit. ★ Lab specialty: Play-model hysteresis MEC',
    subpackage='radia_mcp.reluctance_network',
    related_servers=["magnetic-materials", "mor", "induction-heating"],
)


register_topics_tool(
    mcp,
    server_name='reluctance-network',
    topics=TOPICS,
)


def main():
    if "--selftest" in sys.argv:
        print("reluctance_network MCP server self-test:")
        print(f"  knowledge: {len(get_knowledge('all'))} chars")
        print("OK")
        return
    mcp.run()


if __name__ == "__main__":
    main()
