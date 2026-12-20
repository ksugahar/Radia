"""Boundary for the MCP 2.x SDK."""

import base64
import json
import logging

from mcp import types
from mcp.server.lowlevel import Server
from mcp.server.lowlevel.server import NotificationOptions
from mcp.server.stdio import stdio_server
from mcp.types import ToolAnnotations

from mcp.shared.exceptions import MCPError
from mcp.server.mcpserver import Context, MCPServer as _SDKServer
from mcp.server.mcpserver.exceptions import ToolError, UnexpectedToolError
from mcp.server.mcpserver.tools.base import Tool
from mcp.server.mcpserver.utilities.func_metadata import func_metadata


class MCPServer(_SDKServer):
    """Apply Radia's error contract to standalone and pack-dispatched calls."""

    async def call_tool(self, name, arguments, context=None):
        if context is None:
            return await super().call_tool(name, arguments)
        return await self.call_tool_for_transport(name, arguments, context)

    async def call_tool_for_transport(self, name, arguments, context=None):
        from .tool_errors import with_tool_errors

        grouped = getattr(self, "_radia_grouped_validations", ())
        call = super().call_tool(name, arguments, context)
        return await with_tool_errors(name, call, grouped_validation=name in grouped)


class ToolArgumentError(ToolError):
    """A schema refusal containing argument names and types only."""


class ToolInputError(ToolError, ValueError):
    """A caller-correctable input error for Python and MCP callers."""


def preserve_prompt_field_error(server, prompt_name: str, field: str):
    """Keep a known prompt argument refusal without exposing prompt crashes."""

    from pydantic import ValidationError

    class PromptInputError(MCPError, ValueError):
        pass

    original = server.get_prompt

    async def get_prompt(name, arguments=None, context=None):
        try:
            return await original(name, arguments, context)
        except ValueError as error:
            rendering_error = error.__cause__
            validation = getattr(rendering_error, "__cause__", None)
            if (
                name == prompt_name
                and isinstance(validation, ValidationError)
                and validation.title == prompt_name
                and all(item["loc"] == (field,) for item in validation.errors())
            ):
                raise PromptInputError(
                    code=0, message=f"Error rendering prompt {name}: {validation}"
                ) from error
            raise

    server.get_prompt = get_prompt


def tool_manager(server):
    return getattr(server, "_tool_manager", None)


def lowlevel_server(server):
    if isinstance(server, Server):
        return server
    return getattr(server, "_lowlevel_server", None)


def pack_server(pack, name, **options):
    async def list_tools(ctx, params):
        return types.ListToolsResult(tools=await pack.list_tools())

    async def call_tool(ctx, params):
        try:
            result = await pack.call_tool(params.name, params.arguments or {})
        except ToolError as error:
            return types.CallToolResult(
                content=[types.TextContent(type="text", text=str(error))],
                is_error=True,
            )
        except Exception:
            logging.getLogger(__name__).exception("Capability tool %r failed", params.name)
            return types.CallToolResult(
                content=[types.TextContent(type="text", text=f"Error executing tool {params.name}")],
                is_error=True,
            )
        if isinstance(result, dict):
            return types.CallToolResult(
                content=[types.TextContent(type="text", text=json.dumps(result, indent=2))],
                structured_content=result,
            )
        return result

    async def list_prompts(ctx, params):
        return types.ListPromptsResult(prompts=await pack.list_prompts())

    async def get_prompt(ctx, params):
        return await pack.get_prompt(params.name, params.arguments)

    async def list_resources(ctx, params):
        return types.ListResourcesResult(resources=await pack.list_resources())

    async def read_resource(ctx, params):
        result = await pack.read_resource(params.uri)
        if isinstance(result, types.InputRequiredResult):
            return result
        contents = []
        for item in result:
            if isinstance(item.content, bytes):
                contents.append(types.BlobResourceContents(
                    uri=params.uri, blob=base64.b64encode(item.content).decode("ascii"),
                    mime_type=item.mime_type or "application/octet-stream", meta=item.meta,
                ))
            else:
                contents.append(types.TextResourceContents(
                    uri=params.uri, text=item.content,
                    mime_type=item.mime_type or "text/plain", meta=item.meta,
                ))
        return types.ReadResourceResult(contents=contents)

    return Server(
        name, **options, on_list_tools=list_tools, on_call_tool=call_tool,
        on_list_prompts=list_prompts, on_get_prompt=get_prompt,
        on_list_resources=list_resources, on_read_resource=read_resource,
    )


def capture_request_sessions(server, capture):
    for method, entry in tuple(server._request_handlers.items()):
        async def capture_request(ctx, params, previous=entry.handler):
            capture(ctx.session._connection)
            return await previous(ctx, params)

        server.add_request_handler(method, entry.params_type, capture_request)
