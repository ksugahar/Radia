"""Reload changed product modules and re-register their tools without a restart.

Development radia-mcp servers may use editable installs. An editable install only tells
Python which file to read at import time; a running server has already
imported its modules and holds the old function objects, MCPServer's tool
registry points at those objects, and the client froze the tool list when it
connected. Three things therefore have to happen inside the running process:

1. reload the modules whose source changed on disk (dependencies first);
2. replace every registered tool whose function object is now stale;
3. tell the client that the tool list changed
   (``notifications/tools/list_changed``), which the client only honours when
   the server declared ``tools.listChanged`` at initialisation.

``register_reload_tool`` does all three for a MCPServer instance. Reload order is
"deeper module first, ``tools`` and packages last", and the changed set is
reloaded twice so a module that imports a sibling reloaded after it still
ends up bound to the new objects. Module-level state (caches, sessions) is
re-created by a reload; a server that must keep such state across reloads
should hold it in a module that does not change.
"""
from __future__ import annotations

import asyncio
import importlib
import os
import sys
import time
from pathlib import Path
from types import ModuleType
from typing import Any

# Imported at module level on purpose: MCPServer evaluates the reload tool's
# annotations in this module's globals, and ``from __future__ import
# annotations`` turns ``Context`` into a string to look up here.
from radia_mcp.common.mcp_sdk import Context, tool_manager, lowlevel_server

# Source mtime each module had when the reload tool was registered or when it
# was last reloaded. Comparing two observations of the same source file keeps
# this correct even when a network file server's clock differs from the host.
# A module imported lazily after registration falls back to the process start.
_seen_mtimes: dict[str, int] = {}


def _source_mtime(module: ModuleType) -> int | None:
    path = getattr(module, "__file__", None)
    if not path or not path.endswith(".py"):
        return None
    try:
        return os.stat(path).st_mtime_ns
    except OSError:
        return None


def _reload_order(name: str) -> tuple[int, int, str]:
    parts = name.split(".")
    # Packages (``__init__``) and ``tools`` modules import everything else in
    # their tree, so they go last; deeper modules go first.
    last = parts[-1]
    tail_rank = 2 if last in {"tools", "server"} else 0
    return (-len(parts), tail_rank, name)


_RELOAD_METADATA = frozenset(
    {
        "__name__",
        "__loader__",
        "__package__",
        "__spec__",
        "__path__",
        "__file__",
        "__cached__",
        "__builtins__",
    }
)


def _clean_module_namespace(module: ModuleType) -> None:
    """Clear stale definitions while retaining import-system metadata."""
    namespace = module.__dict__
    metadata = {key: namespace[key] for key in _RELOAD_METADATA if key in namespace}
    namespace.clear()
    namespace.update(metadata)


def _restore_modules(snapshots: dict[str, dict[str, Any]]) -> None:
    for name, snapshot in snapshots.items():
        module = sys.modules.get(name)
        if module is None:
            continue
        module.__dict__.clear()
        module.__dict__.update(snapshot)


def _modules_owning_server(prefix: str) -> set[str]:
    """Modules that hold a live MCPServer instance (every domain ``server.py``).

    Re-executing any of them creates an orphaned server instead of updating
    the connected one. A capability pack hosts several domain servers in one
    process, so all of them are protected, not only the caller's own.
    """
    from radia_mcp.common.mcp_sdk import MCPServer

    owners: set[str] = set()
    for name, module in list(sys.modules.items()):
        if module is None or not (name == prefix or name.startswith(prefix + ".")):
            continue
        try:
            if any(isinstance(value, MCPServer) for value in module.__dict__.values()):
                owners.add(name)
        except RuntimeError:
            continue
    return owners


def _rebind_imported_names(
    prefix: str, reloaded: list[str], snapshots: dict[str, dict[str, Any]]
) -> list[str]:
    """Point ``from reloaded import name`` bindings in other modules at the new objects.

    A server module that is not itself reloaded keeps the function objects it
    imported by name; without this its tools would keep running the old code.
    Only functions and classes defined in a reloaded module are rebound.
    """
    fresh_by_old: dict[int, Any] = {}
    for name in reloaded:
        module = sys.modules.get(name)
        if module is None:
            continue
        for key, old in snapshots.get(name, {}).items():
            if not callable(old) or getattr(old, "__module__", None) != name:
                continue
            new = module.__dict__.get(key)
            if new is not None and new is not old:
                fresh_by_old[id(old)] = new
    rebound: list[str] = []
    if not fresh_by_old:
        return rebound
    reloaded_set = set(reloaded)
    for name, module in list(sys.modules.items()):
        if (module is None or name in reloaded_set
                or not (name == prefix or name.startswith(prefix + "."))):
            continue
        namespace = module.__dict__
        for key, value in list(namespace.items()):
            new = fresh_by_old.get(id(value))
            if new is not None:
                namespace[key] = new
                rebound.append(f"{name}.{key}")
    return sorted(rebound)


def _prime_mtimes(prefix: str) -> None:
    """Record the startup baseline for modules already imported by a server."""
    for name, module in list(sys.modules.items()):
        if module is None or not (name == prefix or name.startswith(prefix + ".")):
            continue
        mtime = _source_mtime(module)
        if mtime is not None:
            _seen_mtimes.setdefault(name, mtime)


def reload_changed_modules(
    prefix: str = "radia_mcp",
    *,
    protected_modules: set[str] | None = None,
) -> dict[str, Any]:
    """Reload every imported module under ``prefix`` whose file changed.

    The first call reloads what changed since the process started; later
    calls reload what changed since the previous call. Returns the module
    names reloaded and any reload errors (a module that fails to import is
    reported and every touched module is restored to its previous namespace).

    ``protected_modules`` are reported as requiring a process restart. This is
    used for a server module that owns the live MCPServer instance: re-executing
    that module would create a second, orphaned server instead of updating the
    connected one. The reload implementation module itself is protected for the
    same reason.
    """
    protected = set(protected_modules or ())
    protected.add(__name__)
    changed: dict[str, int] = {}
    restart_required: list[str] = []
    for name, module in list(sys.modules.items()):
        if module is None or not (name == prefix or name.startswith(prefix + ".")):
            continue
        mtime = _source_mtime(module)
        if mtime is None:
            continue
        seen = _seen_mtimes.get(name)
        if (seen is None and mtime > _PROCESS_START_NS) or (seen is not None and mtime != seen):
            if name in protected:
                restart_required.append(name)
            else:
                changed[name] = mtime
    order = sorted(changed, key=_reload_order)

    importlib.invalidate_caches()
    errors: dict[str, str] = {}
    compiled: dict[str, Any] = {}
    for name in order:
        module = sys.modules.get(name)
        path = getattr(module, "__file__", None) if module is not None else None
        if not path:
            continue
        try:
            source = Path(path).read_bytes()
            compiled[name] = compile(source, path, "exec")
        except Exception as exc:
            errors[name] = f"{type(exc).__name__}: {exc}"

    if errors:
        return {
            "reloaded": [],
            "errors": errors,
            "rolled_back": False,
            "restart_required": sorted(restart_required),
        }

    snapshots = {
        name: dict(sys.modules[name].__dict__)
        for name in order
        if name in sys.modules
    }
    try:
        # A clean namespace makes deleted definitions disappear. Two passes
        # refresh aliases imported from siblings that were reloaded later in
        # the first pass. Executing the already-compiled source also avoids the
        # same-second/same-size stale-pyc trap of importlib.reload().
        for _pass in range(2):
            for name in order:
                module = sys.modules.get(name)
                if module is None or name not in compiled:
                    continue
                _clean_module_namespace(module)
                exec(compiled[name], module.__dict__)
    except Exception as exc:  # pragma: no cover - exact import failure varies
        errors[name] = f"{type(exc).__name__}: {exc}"
        _restore_modules(snapshots)
        return {
            "reloaded": [],
            "errors": errors,
            "rolled_back": True,
            "restart_required": sorted(restart_required),
        }

    for name, mtime in changed.items():
        _seen_mtimes[name] = mtime
    return {
        "reloaded": list(order),
        "errors": {},
        "rolled_back": False,
        "restart_required": sorted(restart_required),
    }


def refresh_tools(
    mcp: Any,
    module_prefix: str = "radia_mcp",
    *,
    reloaded_modules: set[str] | None = None,
) -> dict[str, Any]:
    """Refresh registered tools only; new tools require normal server startup."""
    manager = tool_manager(mcp)
    updated: list[str] = []
    added: list[str] = []
    removed: list[str] = []
    skipped: list[str] = []
    selected_modules = set(reloaded_modules or ())
    registry = getattr(manager, "_tools", None)
    if not isinstance(registry, dict):
        raise RuntimeError("unsupported MCPServer ToolManager registry")
    registry_snapshot = dict(registry)

    try:
        for tool in list(manager.list_tools()):
            fn = getattr(tool, "fn", None)
            module_name = getattr(fn, "__module__", "") or ""
            if (
                not (module_name == module_prefix or module_name.startswith(module_prefix + "."))
                or module_name not in selected_modules
            ):
                continue
            module = sys.modules.get(module_name)
            if module is None:
                skipped.append(tool.name)
                continue
            # Closures such as the shared status/reload tools cannot be looked
            # up as module globals. Their global namespace is refreshed in
            # place when the owning module reloads, so leave them registered.
            if "<locals>" in getattr(fn, "__qualname__", ""):
                skipped.append(tool.name)
                continue
            fresh = getattr(module, fn.__name__, None)
            if fresh is None or not callable(fresh):
                mcp.remove_tool(tool.name)
                removed.append(tool.name)
                continue
            if fresh is fn:
                continue
            mcp.remove_tool(tool.name)
            mcp.add_tool(
                fresh,
                name=tool.name,
                title=getattr(tool, "title", None),
                annotations=getattr(tool, "annotations", None),
                icons=getattr(tool, "icons", None),
                meta=getattr(tool, "meta", None),
            )
            updated.append(tool.name)

    except Exception:
        registry.clear()
        registry.update(registry_snapshot)
        raise
    return {
        "updated": updated,
        "added": added,
        "removed": removed,
        "skipped": skipped,
        "added_tools_need_reconnect_for_server_policy": bool(added),
    }


def reload_and_refresh(mcp: Any, module_prefix: str = "radia_mcp") -> dict[str, Any]:
    module_snapshots = {
        name: dict(module.__dict__)
        for name, module in list(sys.modules.items())
        if module is not None
        and (name == module_prefix or name.startswith(module_prefix + "."))
    }
    seen_snapshot = dict(_seen_mtimes)
    protected = _modules_owning_server(module_prefix)
    report = reload_changed_modules(module_prefix, protected_modules=protected)
    report["rebound"] = []
    if report["errors"]:
        report.update(
            {
                "updated": [],
                "added": [],
                "removed": [],
                "skipped": [],
                "added_tools_need_reconnect_for_server_policy": False,
            }
        )
        return report
    try:
        report["rebound"] = _rebind_imported_names(
            module_prefix, report["reloaded"], module_snapshots)
        report.update(
            refresh_tools(
                mcp,
                module_prefix,
                reloaded_modules=set(report["reloaded"]),
            )
        )
    except Exception as exc:  # restore code and tools as one transaction
        _restore_modules(
            {
                name: module_snapshots[name]
                for name in {*report["reloaded"],
                             *(entry.rsplit(".", 1)[0] for entry in report["rebound"])}
                if name in module_snapshots
            }
        )
        _seen_mtimes.clear()
        _seen_mtimes.update(seen_snapshot)
        report.update(
            {
                "reloaded": [],
                "errors": {"tool_registry": f"{type(exc).__name__}: {exc}"},
                "rolled_back": True,
                "rebound": [],
                "updated": [],
                "added": [],
                "removed": [],
                "skipped": [],
                "added_tools_need_reconnect_for_server_policy": False,
            }
        )
    return report


def _declare_tool_list_changed(mcp: Any) -> None:
    """Make the server declare ``tools.listChanged`` at initialisation.

    MCPServer builds its initialisation options with default
    ``NotificationOptions`` (every ``*_changed`` False), so a client is
    entitled to ignore the notification. The instance's factory is wrapped so
    every transport declares the capability; nothing else changes.
    """
    from radia_mcp.common.mcp_sdk import NotificationOptions

    low = lowlevel_server(mcp)
    if getattr(low, "_radia_declares_tool_list_changed", False):
        return
    original = low.create_initialization_options

    def create_initialization_options(notification_options=None, experimental_capabilities=None):
        options = notification_options or NotificationOptions()
        options.tools_changed = True
        return original(options, experimental_capabilities)

    low.create_initialization_options = create_initialization_options
    low._radia_declares_tool_list_changed = True


def register_reload_tool(mcp: Any, tool_name: str, module_prefix: str = "radia_mcp") -> None:
    """Expose reload only for a verified editable install without an opt-out."""
    if os.environ.get("RADIA_MCP_HOT_RELOAD", "").strip() == "0":
        return
    # Import locally: status registration calls this function during server setup.
    from radia_mcp.common.status import _distribution_for_subpackage, _distribution_provenance

    try:
        distribution = _distribution_for_subpackage(module_prefix)
        editable = _distribution_provenance(distribution).get("editable") is True
    except (OSError, TypeError, ValueError, AttributeError):
        editable = False
    if not editable:
        return
    _prime_mtimes(module_prefix)
    _declare_tool_list_changed(mcp)
    reload_lock = asyncio.Lock()

    async def _reload(ctx: Context) -> dict:
        async with reload_lock:
            report = reload_and_refresh(mcp, module_prefix)
        notified = False
        try:
            await ctx.session.send_tool_list_changed()
            notified = True
        except Exception as exc:  # pragma: no cover - depends on transport
            report["notify_error"] = f"{type(exc).__name__}: {exc}"
        report["client_notified"] = notified
        report["note"] = (
            "Changed implementation modules were reloaded transactionally and "
            "their tools refreshed in this process. A changed server module, "
            "the reload implementation itself, or a newly added tool still "
            "requires reconnecting for normal registration and policy checks. Tool "
            "schemas refresh only if the client honours "
            "notifications/tools/list_changed."
        )
        return report

    _reload.__doc__ = (
        "Reload this product's modules whose source changed on disk and re-register "
        "their tools, without restarting this server (editable install). Call "
        "it after editing the package; the report lists reloaded modules, "
        "updated and added tools, and whether the client was told the tool "
        "list changed."
    )
    mcp.add_tool(_reload, name=tool_name)


_PROCESS_START_NS = time.time_ns()
