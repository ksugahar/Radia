"""MCP Server: radia_mcp.blender  (3-D model animation through headless Blender)

Gmsh owns Radia mesh/field inspection and sections; this domain owns 3-D model
animation.  ``blender_field_lines`` draws traced field lines as tubes and checks
the reopened file.  ``blender_field_animation`` maps a solver
dataset (``radia.field-animation.v1`` HDF5: one solved vector field, J in A/m^2
or B in T, optionally with the magnet pose of the same solver steps) to a ``.blend``, preview frames and an MP4,
then reopens the ``.blend`` in a separate process and compares it with the
dataset.  The Blender worker is optional, runs in the configured
Blender executable and is not shipped in the wheel.  There is no
generic script execution and no socket listener.

Usage:
    radia-mcp serve radia-mcp.postprocess --profile blender
    python -m radia_mcp.blender.server --selftest   # no bpy needed
"""
import json
import sys

from radia_mcp.common.mcp_sdk import MCPServer

from radia_mcp.common import register_status_tool
from .knowledge import GUIDE

mcp = MCPServer("radia-mcp.blender")

@mcp.tool(meta={"caeai.maturity": "artifact_gate"})
def blender_field_animation(dataset_path: str, out_dir: str, spec_json: str = "{}") -> str:
    """Animate a solved vector field (J or B, optional moving magnet) in Blender, then verify it.

    Input: a `radia.field-animation.v1` HDF5 file (SI; /time_s, /magnet/center_m,
    /samples/id, /samples/point_m, exactly one of /field/J_A_per_m2 or /field/B_T,
    optional /magnet/center_m and /magnet/rotation), for
    example from docs/maglev/demos/rotating_magnet_eddy_animation_export.py.
    Writes <stem>.blend, <stem>_stepNNNN.png previews and <stem>.mp4 into
    out_dir, then reopens the .blend in a separate headless process and
    compares frame count, fps, physical time per frame, the fixed |J| scale,
    magnet pose and the signed J vector of every sample identifier.

    spec_json (optional keys): fps, samples, threads, resolution [w, h], title,
    arrow_length_m, arrow_width_m, glyph_stride, preview_steps [solver steps],
    video (bool), field_scale ("global" or a positive value in the field unit).

    Requires RADIA_BLENDER_EXE (the Blender executable) and, outside a source
    checkout, RADIA_BLENDER_WORKER.  Returns JSON with artifact paths, SHA-256,
    dataset provenance, timing and readback errors.  status "mismatch" means
    the reopened .blend did not reproduce the dataset.  Rendering quality is
    not numerical validation.
    """
    # Imported on use: the module needs numpy (optional), and tool discovery must
    # work under the minimum SDK without optional numeric dependencies.
    from .field_animation import BlenderExecutableError, BlenderWorkerError, field_animation

    try:
        spec = json.loads(spec_json or "{}")
        if not isinstance(spec, dict):
            raise ValueError("spec_json must be a JSON object")
        return json.dumps(field_animation(dataset_path, out_dir, spec), indent=1)
    except (BlenderWorkerError, ValueError, OSError, KeyError) as exc:
        kind = "environment" if isinstance(exc, BlenderExecutableError) else type(exc).__name__
        return json.dumps({"status": "error", "kind": kind, "message": str(exc)})


@mcp.tool(meta={"caeai.maturity": "artifact_gate"})
def blender_field_lines(dataset_path: str, out_dir: str, spec_json: str = "{}") -> str:
    """Draw traced magnetic field lines as colored tubes in Blender, then verify them.

    Input: a `radia.field-lines.v1` HDF5 file written by
    radia.field_lines.WriteFieldLinesHierarchicalDataFormat5 (SI; traced points, B at each point,
    optional body surfaces).  Writes <stem>.blend and <stem>_<camera>.png into
    out_dir, reopens the .blend in a separate headless process and compares
    tube positions, radius, colors, connections, B and bodies with the dataset.
    Lines are drawn as traced: no smoothing or resampling.

    spec_json (optional keys): tube_radius_m, tube_sides, field_scale ("global"
    or a positive value in T), colormap, cameras (list of isometric, top, front,
    side), up_axis ("y" or "z"), body_alpha, title, samples, threads,
    resolution [w, h], render (bool).

    Requires RADIA_BLENDER_EXE (the Blender executable) and, outside a source
    checkout, RADIA_BLENDER_WORKER.  status "mismatch" means the reopened
    .blend did not reproduce the dataset.
    """
    from .field_animation import BlenderExecutableError, BlenderWorkerError
    from .field_lines import field_lines

    try:
        spec = json.loads(spec_json or "{}")
        if not isinstance(spec, dict):
            raise ValueError("spec_json must be a JSON object")
        return json.dumps(field_lines(dataset_path, out_dir, spec), indent=1)
    except (BlenderWorkerError, ValueError, OSError, KeyError) as exc:
        kind = "environment" if isinstance(exc, BlenderExecutableError) else type(exc).__name__
        return json.dumps({"status": "error", "kind": kind, "message": str(exc)})


@mcp.tool(meta={"caeai.maturity": "artifact_gate"})
def blender_field_lines_video(manifest_path: str, out_dir: str, spec_json: str = "{}") -> str:
    """Render a clip of traced field lines (one dataset per solver step) to frames, an edit .blend and an MP4.

    Input: a `radia.field-lines-video.v1` manifest (JSON): fps, frames (list of
    `radia.field-lines.v1` HDF5 paths relative to the manifest; each holds
    points/B_T or points/E_V_per_m, optional bodies with rgb/alpha and optional
    surfaces/<name> scalar maps), the camera (one view {location_m, target_m, up,
    lens_mm}, or a list of such views with "frame" keys interpolated per frame) and text strips {name, body, x, y, size, start, end, rgba}.
    Frames are rendered WITHOUT text; the text strips live in <stem>_edit.blend
    (Video Sequencer), from which <stem>.mp4 is encoded, so wording can change
    without re-rendering.  Sampled frames are saved as check_NNNN.blend and
    reopened in a separate process; tubes, colours, the stored vector, bodies
    and surface colours are compared with that frame's dataset, and the edit
    and MP4 are reopened to compare strips, text and frame count.

    spec_json (optional keys): colormap, color_scale (linear|log), field_scale
    ("global" or [lo, hi]), log_decades, surface_colormap, surface_scale,
    tube_radius_m, tube_sides, line_emission, surface_emission, body_alpha,
    background_rgb, sun_energy, samples, threads (<= 8), workers (<= 6),
    resolution [w, h], check_frames, font_path.
    Requires RADIA_BLENDER_EXE.  status "mismatch" means a check failed.
    """
    from .field_animation import BlenderExecutableError, BlenderWorkerError
    from .field_lines_video import field_lines_video

    try:
        spec = json.loads(spec_json or "{}")
        if not isinstance(spec, dict):
            raise ValueError("spec_json must be a JSON object")
        return json.dumps(field_lines_video(manifest_path, out_dir, spec), indent=1)
    except (BlenderWorkerError, ValueError, OSError, KeyError) as exc:
        kind = "environment" if isinstance(exc, BlenderExecutableError) else type(exc).__name__
        return json.dumps({"status": "error", "kind": kind, "message": str(exc)})


@mcp.tool()
def blender_usage() -> str:
    """Usage, input contract, fidelity rules and headless verification for Blender animation."""
    return GUIDE


# Registered last: it attaches titles/annotations to the tools above.
register_status_tool(
    mcp,
    server_name="radia-mcp.blender", tool_name="blender_status",
    description="Solver-faithful 3-D model animation through an optional headless Blender worker",
    subpackage="radia_mcp.blender",
    related_servers=["radia-mcp.gmsh"],
    optional_deps=["h5py"],
)


def main():
    if "--selftest" in sys.argv:
        print("blender MCP server self-test:")
        print(f"  guide: {len(GUIDE)} chars")
        try:
            from .field_animation import BlenderWorkerError, resolve_worker
        except ModuleNotFoundError as exc:
            if exc.name not in {"numpy", "h5py"}:
                raise
            print(f"  worker: unavailable (optional dependency {exc.name} is not installed)")
            print("OK")
            return
        try:
            py, worker, version = resolve_worker()
            print(f"  worker: {worker} (bpy {version})")
        except BlenderWorkerError as exc:
            print(f"  worker: unavailable ({exc})")
        print("OK")
        return
    from radia_mcp.common.windows_stdio import run_stdio
    run_stdio(mcp)  # tools import NumPy on use: a plain stdin read stalls that on Windows


if __name__ == "__main__":
    main()
