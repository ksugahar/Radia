from radia_mcp.common.mcp_contract import SCHEMA
from radia_mcp import __version__
from radia_mcp.common.mcp_sdk import lowlevel_server

import pytest

from radia_mcp.motor.server import _decode_owned_worker_json, mcp


def test_owned_worker_decoder_tolerates_native_diagnostics_before_json():
    payload = _decode_owned_worker_json(
        b"native diagnostic line\nsecond line\n{\"status\":\"solved\",\"value\":3}\n"
    )
    assert payload == {"status": "solved", "value": 3}


@pytest.mark.parametrize("payload", [b"", b"native diagnostic only\n"])
def test_owned_worker_decoder_rejects_missing_json(payload):
    with pytest.raises(ValueError, match="JSON"):
        _decode_owned_worker_json(payload)


def test_motor_server_has_mathworks_style_runtime_contract():
    low_level = lowlevel_server(mcp)
    assert low_level.version == __version__
    assert low_level.instructions

    tools = mcp._tool_manager._tools
    assert tools
    for name, tool in tools.items():
        assert tool.title, name
        assert tool.annotations is not None, name
        assert tool.annotations.model_dump(by_alias=True)["readOnlyHint"] is not None, name
        assert tool.annotations.model_dump(by_alias=True)["destructiveHint"] is not None, name
        assert tool.annotations.model_dump(by_alias=True)["idempotentHint"] is not None, name
        assert tool.annotations.model_dump(by_alias=True)["openWorldHint"] is not None, name
        assert tool.meta["caeai.contract"] == SCHEMA


def test_circuit_age_plan_is_read_only_and_closed_world():
    tool = mcp._tool_manager._tools["motor_circuit_age_application_plan"]
    assert tool.annotations.model_dump(by_alias=True)["readOnlyHint"] is True
    assert tool.annotations.model_dump(by_alias=True)["destructiveHint"] is False
    assert tool.annotations.model_dump(by_alias=True)["idempotentHint"] is True
    assert tool.annotations.model_dump(by_alias=True)["openWorldHint"] is False

    analysis = mcp._tool_manager._tools["motor_circuit_field_analysis"]
    assert analysis.annotations.model_dump(by_alias=True)["readOnlyHint"] is True
    assert analysis.annotations.model_dump(by_alias=True)["destructiveHint"] is False
    assert analysis.annotations.model_dump(by_alias=True)["idempotentHint"] is True
    assert analysis.annotations.model_dump(by_alias=True)["openWorldHint"] is False

    vol_analysis = mcp._tool_manager._tools["motor_vol2d_circuit_analysis"]
    assert vol_analysis.annotations.model_dump(by_alias=True)["readOnlyHint"] is True
    assert vol_analysis.annotations.model_dump(by_alias=True)["destructiveHint"] is False
    assert vol_analysis.annotations.model_dump(by_alias=True)["idempotentHint"] is True
    assert vol_analysis.annotations.model_dump(by_alias=True)["openWorldHint"] is False

    dynamic = mcp._tool_manager._tools["motor_vol2d_dynamic_analysis"]
    assert dynamic.annotations.model_dump(by_alias=True)["readOnlyHint"] is True
    assert dynamic.annotations.model_dump(by_alias=True)["destructiveHint"] is False
    assert dynamic.annotations.model_dump(by_alias=True)["idempotentHint"] is True
    assert dynamic.annotations.model_dump(by_alias=True)["openWorldHint"] is False

    force = mcp._tool_manager._tools["motor_vol2d_force_analysis"]
    assert force.annotations.model_dump(by_alias=True)["readOnlyHint"] is True
    assert force.annotations.model_dump(by_alias=True)["destructiveHint"] is False
    assert force.annotations.model_dump(by_alias=True)["idempotentHint"] is True
    assert force.annotations.model_dump(by_alias=True)["openWorldHint"] is False

    periodic = mcp._tool_manager._tools["motor_age_periodic_motion_analysis"]
    assert periodic.annotations.model_dump(by_alias=True)["readOnlyHint"] is True
    assert periodic.annotations.model_dump(by_alias=True)["destructiveHint"] is False
    assert periodic.annotations.model_dump(by_alias=True)["idempotentHint"] is True
    assert periodic.annotations.model_dump(by_alias=True)["openWorldHint"] is False
