"""MCP SDK boundary for the supported upstream majors.

When every lab runtime that installs radia-mcp is on MCP 2.x, delete the
1.x transition branch and raise the dependency floor to 2.
"""

import base64
from importlib.metadata import version
import json
import logging

from mcp import types
from mcp.server.lowlevel import Server
from mcp.server.lowlevel.server import NotificationOptions
from mcp.server.stdio import stdio_server
from mcp.types import ToolAnnotations

_MCP_MAJOR = int(version("mcp").split(".", 1)[0])

if _MCP_MAJOR >= 2:
    from mcp.shared.exceptions import MCPError
    from mcp.server.mcpserver import Context, MCPServer
    from mcp.server.mcpserver.exceptions import ToolError
    from mcp.server.mcpserver.tools.base import Tool
    from mcp.server.mcpserver.utilities.func_metadata import func_metadata
else:  # mcp1-transition
    from mcp.server.fastmcp import Context, FastMCP as MCPServer  # mcp1-transition
    from mcp.server.fastmcp.exceptions import ToolError  # mcp1-transition
    from mcp.server.fastmcp.tools.base import Tool  # mcp1-transition
    from mcp.server.fastmcp.utilities.func_metadata import func_metadata  # mcp1-transition


class ToolInputError(ToolError, ValueError):
    """A caller-correctable input error for Python and MCP callers."""


def preserve_prompt_field_error(server, prompt_name: str, field: str):
    """Keep a known prompt argument refusal without exposing prompt crashes."""
    if _MCP_MAJOR < 2:  # mcp1-transition
        return  # mcp1-transition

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
    if _MCP_MAJOR >= 2:
        return getattr(server, "_lowlevel_server", None)
    return getattr(server, "_mcp_server", None)  # mcp1-transition


def pack_server(pack, name, **options):
    if _MCP_MAJOR < 2:  # mcp1-transition
        server = Server(name, **options)  # mcp1-transition
        server.list_tools()(pack.list_tools)  # mcp1-transition
        server.call_tool()(pack.call_tool)  # mcp1-transition
        server.list_prompts()(pack.list_prompts)  # mcp1-transition
        server.get_prompt()(pack.get_prompt)  # mcp1-transition
        server.list_resources()(pack.list_resources)  # mcp1-transition
        server.read_resource()(pack.read_resource)  # mcp1-transition
        return server  # mcp1-transition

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
    if _MCP_MAJOR < 2:  # mcp1-transition
        for request_type, handler in tuple(server.request_handlers.items()):  # mcp1-transition
            async def capture_request(request, previous=handler):  # mcp1-transition
                capture(server.request_context.session)  # mcp1-transition
                return await previous(request)  # mcp1-transition

            server.request_handlers[request_type] = capture_request  # mcp1-transition
        return  # mcp1-transition

    for method, entry in tuple(server._request_handlers.items()):
        async def capture_request(ctx, params, previous=entry.handler):
            capture(ctx.session._connection)
            return await previous(ctx, params)

        server.add_request_handler(method, entry.params_type, capture_request)
