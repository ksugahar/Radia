"""Human mesh launcher; no meshing, solving or installation patches."""
from __future__ import annotations

import argparse
import hashlib
import importlib.metadata
import json
import os
from pathlib import Path
import re
import sys


def resolve_mesh_path(filename: str) -> Path:
    """Cheap path/extension checks; no model-content scan in the MCP server."""
    supplied = Path(filename).expanduser()
    if supplied.suffix.lower() not in {".vol", ".msh"}:
        raise ValueError("Specify one existing .vol or .msh file")
    path = supplied.resolve(strict=True)
    if not path.is_file() or path.suffix.lower() != supplied.suffix.lower():
        raise ValueError('Resolved mesh extension must match the supplied path')
    if path.suffix.lower() == ".msh":
        if any(p.exists() for p in (Path(str(path) + ".opt"), path.with_suffix(".opt"))):
            raise ValueError("Adjacent Gmsh option scripts are unsupported")
    return path


def validate_mesh_path(filename: str) -> Path:
    path = resolve_mesh_path(filename)
    if path.suffix.lower() == '.msh':
        from radia_mcp.gmsh.runtime import require_msh42
        require_msh42(path)
    return path


def _file_identity(filename) -> dict:
    path = Path(filename).resolve()
    return {"path": str(path), "sha256": hashlib.sha256(path.read_bytes()).hexdigest()}


def runtime_identity(path: Path) -> dict:
    """Read identities only; never run a write/read qualification probe."""
    if path.suffix.lower() == ".msh":
        from radia_mcp.gmsh.runtime import verify_runtime_identity
        runtime = verify_runtime_identity()
        return {"backend": "gmsh", "runtime": runtime, "python": sys.executable,
                "python_version": sys.version.split()[0],
                "launcher": _file_identity(__file__), "mesh": str(path)}
    requirements = importlib.metadata.requires('radia') or []
    pins = [match.group(1) for item in requirements
            if (match := re.fullmatch(r'netgen[-_]mesher[-_]radia\s*==\s*([^;\s]+)(?:\s*;.*)?', item, re.I))]
    if len(pins) != 1:
        raise RuntimeError('Installed radia metadata must declare one exact netgen-mesher-radia pin')
    version = importlib.metadata.version("netgen-mesher-radia")
    if version != pins[0]:
        raise RuntimeError(f"Netgen {pins[0]} required by radia metadata; installed {version}")
    import netgen
    if netgen.__version__ != version:
        raise RuntimeError("Netgen module/distribution version mismatch")
    runtime = {"netgen_version": version, "module": _file_identity(netgen.__file__),
               "native_module": _file_identity(netgen.libngpy.__file__)}
    backend = "netgen"
    return {"backend": backend, "runtime": runtime, "python": sys.executable,
            "python_version": sys.version.split()[0],
            "launcher": _file_identity(__file__), "mesh": str(path)}


def open_mesh(path: Path) -> None:
    """Display data in the existing viewer APIs without modifying installations."""
    if path.suffix.lower() == ".msh":
        import gmsh
        from radia_mcp.gmsh.runtime import supports_gmsh_version

        gmsh.initialize(["radia-mesh-viewer"], readConfigFiles=False)
        try:
            gmsh.option.setNumber("General.SaveOptions", 0)
            gmsh.option.setNumber("General.SaveSession", 0)
            if (not supports_gmsh_version(gmsh.option.getString("General.Version"))
                    or not supports_gmsh_version(gmsh.__version__)
                    or gmsh.option.getNumber("Mesh.MshFileVersion") != 4.2):
                raise RuntimeError("Gmsh 5.0.0 dev or newer and native default MSH 4.2 required")
            gmsh.option.setNumber("Mesh.VolumeEdges", 1)
            gmsh.option.setNumber("Mesh.SurfaceEdges", 1)
            gmsh.open(str(path))
            gmsh.fltk.run()
        finally:
            gmsh.finalize()
        return
    from netgen.gui import win
    closed = False
    def mark_root_destroyed(event):
        nonlocal closed
        if event.widget is win:
            closed = True
    win.bind("<Destroy>", mark_root_destroyed, add="+")
    def close_owned_window():
        win.destroy()
    win.protocol("WM_DELETE_WINDOW", close_owned_window)
    try:
        # Filename is exactly one Tcl argument, never an interpolated script.
        win.tk.call("Ng_LoadMesh", path.as_posix())
        win.tk.call("set", "selectvisual", "mesh")
        win.tk.call("Ng_SetVisParameters")
        win.tk.call("redraw")
        win.tk.call("Ng_ReadStatus")
        win.title("Mesh viewer - " + path.name)
        win.mainloop()
    finally:
        if not closed:
            win.destroy()


def require_interactive_desktop() -> dict:
    """Fail for services/locked desktops instead of reporting an invisible GUI."""
    if sys.platform != "win32":
        raise RuntimeError("This launcher requires an interactive Windows desktop")
    import ctypes as c
    from ctypes import wintypes as w
    kernel = c.WinDLL("kernel32", use_last_error=True)
    user = c.WinDLL("user32", use_last_error=True)
    session = w.DWORD()
    if not kernel.ProcessIdToSessionId(os.getpid(), c.byref(session)) or not session.value:
        raise RuntimeError("A non-service interactive session is required")
    user.OpenInputDesktop.argtypes = [w.DWORD, w.BOOL, w.DWORD]
    user.OpenInputDesktop.restype = w.HANDLE
    user.GetUserObjectInformationW.argtypes = [w.HANDLE, c.c_int, w.LPVOID, w.DWORD, c.POINTER(w.DWORD)]
    user.CloseDesktop.argtypes = [w.HANDLE]
    desktop = user.OpenInputDesktop(0, False, 1)
    if not desktop:
        raise RuntimeError("Interactive input desktop is unavailable; unlock the desktop")
    try:
        name = c.create_unicode_buffer(256)
        needed = w.DWORD()
        if not user.GetUserObjectInformationW(desktop, 2, name, c.sizeof(name), c.byref(needed)) or name.value.lower() != "default":
            raise RuntimeError("The interactive desktop is not unlocked")
        return {"session_id": session.value, "desktop": name.value}
    finally:
        user.CloseDesktop(desktop)


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mesh")
    parser.add_argument("--check", action="store_true", help="read-only preflight; no GUI")
    parser.add_argument("--post-output", help="Explicit VOL-to-MSH post-view destination")
    parser.add_argument("--checked-report")
    parser.add_argument("--source-sha256")
    parser.add_argument("--group-scope", choices=['materials', 'boundaries'])
    parser.add_argument('--expected-sha256', help='Bind a verified post-view artifact to preflight')
    args = parser.parse_args(argv)
    try:
        from ._worker_process import transaction_deadline
        deadline = transaction_deadline()
        path = validate_mesh_path(args.mesh)
        if args.expected_sha256:
            from .post_view import sha256
            if sha256(path) != args.expected_sha256:
                raise RuntimeError('Verified MSH hash changed before GUI launch')
        desktop = require_interactive_desktop()
        post = args.post_output is not None
        if post:
            if not all((args.checked_report, args.source_sha256, args.group_scope)):
                raise ValueError('Post-view requires checked-report, source-sha256 and group-scope')
            from .post_view import validate_post_request, prepare_post_view
            target, _ = validate_post_request(path, args.post_output, args.checked_report,
                                               args.source_sha256, args.group_scope, deadline=deadline)
            identity = {**runtime_identity(target), **desktop, 'post_source': str(path)}
        else:
            if any((args.checked_report, args.source_sha256, args.group_scope)):
                raise ValueError('Post-view options require post-output')
            identity = {**runtime_identity(path), **desktop}
            if args.check and path.suffix.lower() == '.msh' and not args.expected_sha256:
                # A post-view output (bound by --expected-sha256) was already read back
                # natively during conversion; any other MSH is read back here so the
                # preflight fails before a GUI that would only show a message box.
                from radia_mcp.gmsh.readback import require_native_readback
                identity['native_readback'] = require_native_readback(path)
        if args.check:
            print(json.dumps(identity, ensure_ascii=True))
        else:
            if post:
                result = prepare_post_view(path, args.post_output, args.checked_report,
                                           args.source_sha256, args.group_scope, deadline=deadline)
                path = validate_mesh_path(result['output'])
            open_mesh(path)
        return 0
    except Exception as error:
        if args.check or sys.platform != "win32":
            print(str(error), file=sys.stderr)
        else:
            import ctypes
            ctypes.windll.user32.MessageBoxW(None, str(error), "Mesh viewer error", 0x10)
        return 1
