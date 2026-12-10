"""Regular IH tool guidance starts with the meridian workflow."""

import asyncio

from radia_mcp.induction_heating.server import mcp
from radia_mcp.induction_heating.ih_knowledge import get_induction_heating_documentation


def test_ih_prompt_and_thermal_tool_name_the_regular_route():
    command = "python -m radia.panels.calc_ih case.json"
    prompt = asyncio.run(mcp.get_prompt("new_ih_simulation", {"geometry": "rotating cylinder"}))
    text = prompt.messages[0].content.text
    assert text.index(command + "\n") < text.index(command + " --route 3d")
    thermal = get_induction_heating_documentation("thermal")
    assert command in thermal
    assert "explicit ``--route 3d`` option" in thermal
