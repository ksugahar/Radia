"""User-facing guidance for the Blender animation domain."""

GUIDE = """\
# Blender 3-D animation in radia-mcp

## Scope
radia_mcp.blender writes and verifies .blend files for Radia field lines,
field-line videos and field animations only. For general Blender work,
including live sessions, scene inspection, code execution and assets, use the
official Blender Lab MCP server (https://projects.blender.org/lab/blender_mcp,
Blender 5.1+). You can open and inspect the .blend files produced here in that
Blender session.

## Roles
- Gmsh: mesh and field inspection, cut planes and sections of Radia results.
- Blender: 3-D model visualisation and animation (blender_field_animation).
- The solver (Radia main) is the source of truth; Blender only maps its data.

## Input contract: radia.field-animation.v1 (HDF5, SI, index base 0)
/time_s (n)                      physical time of each solver step
/solver_step (n)                 solver step index (optional, provenance)
/magnet/center_m (n,3)           magnet centre of that step
/magnet/rotation (n,3,3)         columns = magnet body u, v, w axes (orthonormal)
/magnet/size_m (3), /magnet/magnetization_A_per_m (3, body frame)
/samples/id (m) unique stable ids, /samples/point_m (m,3)
Exactly one field (it keeps its own name and unit in the scene; never relabelled):
/field/J_A_per_m2 (n,m,3)  signed current density, region /conductor/box_min_m, box_max_m
/field/B_T (n,m,3)         signed flux density, region /body/box_min_m, box_max_m
Region attribute shape = "box" (default) or "sphere" (inscribed in the box).
/magnet/* is optional (a static scene, e.g. a sphere in a rotating field, has none).
Root attributes: schema, units, source script and its SHA-256, solver settings.
Example producer: docs/maglev/demos/rotating_magnet_eddy_animation_export.py
(rotating 1 mm NdFeB-like cube over a copper plate, full-FEM A-phi reference).

## Fidelity rules
- Magnet pose and J change only at solver steps: CONSTANT keyframes, no
  interpolation between samples.  One frame = one solver step.
- Fixed |J| colour scale for the whole clip (default: global max), shown in
  an on-screen legend with SI units.
- Arrow direction = in-plane direction of the computed J; length and colour
  are linear in |J| on the fixed scale.  Glyphs are drawn a small display
  offset above the plate top; the stored attribute keeps the solved point.
- Camera is static.  The playback rate (physical seconds per video second)
  is written on screen and in the scene properties.
- Nothing uncomputed is added: no field lines, sparks, levitation or extra motion.

## Text and labels (policy)
- Never burn text into rendered images in post-processing (PIL, OpenCV,
  ffmpeg drawtext).  Titles, labels, legends and time stamps are Blender
  objects (FONT objects, e.g. camera-parented HUD) or Video Sequencer text
  strips, saved in the .blend, so they can be edited in Blender later and
  read back for verification (as the time label is).
- Keep a text-free render of the frames, so wording, language or layout can
  change by re-encoding the sequencer edit instead of re-rendering.
- Post-processing may change pixels only uniformly (glow, tone mapping),
  never add information that is not in the .blend.

## Caller setup
- pip install "radia-mcp[blender]" (NumPy and h5py for the MCP process).

## Worker setup (optional, outside the wheel)
- RADIA_BLENDER_EXE = the Blender executable.  It brings its own Python and
  NumPy and starts headless with factory settings; no bpy package is needed.
- RADIA_BLENDER_WORKER = tools/blender/field_animation_worker.py; this may be
  omitted in an editable source checkout.  Missing settings give a clear error.
- Rendering uses Cycles; spec_json "device" is CPU (default), CUDA or OPTIX.
  A GPU type that the worker machine lacks raises.  "threads" sets CPU threads.
  On a GPU the denoiser runs on the GPU too (same OpenImageDenoise as on the CPU).

## Remote render hosts (optional)
- spec_json "hosts" lists where rendering runs: "local" (default) or names
  declared in the JSON file named by RADIA_BLENDER_REMOTE_HOSTS, e.g.
  {"gpu1": {"ssh": "gpu1", "exe": "C:/.../blender.exe", "device": "OPTIX"}}.
  Keep that file outside the repository.  blender_field_lines_video spreads
  its workers over the list (["gpu1", "local"] uses both); the single-render
  tools use the first entry.  A remote host renders with its own "device".
- A remote render host may also run interactive Blender sessions started by
  the official Blender Lab MCP for other users. Both use the host's GPU
  memory, so run large remote renders when the host is otherwise idle.
- Only rendering goes remote (write, write_lines, render_video).  Reopening,
  checks, the edit and the MP4 stay on the local Blender, so remote frames
  are verified by a second machine.
- The remote host runs Windows with OpenSSH, key login and PowerShell 7 as
  the SSH shell printing nothing on stdout.  Inputs go up with scp, Blender
  runs detached on the remote disk (a dropped link does not stop it), the
  caller polls with retries and fetches the outputs; no shared drive needed.

## Verification performed by the tool
A second process reopens the .blend without a UI and reports frame range,
fps, physical time per frame, |J| scale, camera animation, the magnet's world
pose and the stored (sample_id, J) of selected steps.  The server compares
these with the HDF5 dataset: J relative error <= 1e-6 (float32 storage),
centre <= 1e-8 m, rotation <= 1e-6, exactly one glyph object visible per
frame and the time label of that step.  The rendered arrows themselves are
also read back (evaluated mesh, per-vertex sample id): one arrow per nonzero
in-plane J, centred on the sample plus the declared display offset
(<= 1e-8 m), pointing along signed J (1 - cos <= 1e-6), length and colour
from |J| on the fixed scale, recomputed independently of the stored data.  Review the preview PNGs and MP4 for
readability; that judgement is separate from numerical validation.

## Design references (ideas reimplemented, no code copied)
- Scene summary fields (frame range, fps, engine,
  resolution, units, world bounding boxes), per-key interpolation choice
  (CONSTANT for stepped data), Blender 4.4+/5 slotted actions (channelbags),
  multi-frame camera-view checks.
- HoldMyBeer-gg/blenderwright, seehiong/blender-mcp-bridge, djeada/blender-mcp-server:
  typed animation/render operations, one-call multi-view/frame previews.

ahujasid/mcp-for-blender is not recommended for use (2026 security advisories
CVE-2026-10661 and CVE-2026-10662).

Deliberately NOT adopted: live-session sockets, execute-code tools, asset
download, generative content.  Here the reopened file is checked by
numbers (interpolation must be CONSTANT only; region bbox equals the
dataset), not by a vision judgement.

## Field lines (blender_field_lines)
For a radia.Field source, wrap the trace in ngsolve.TaskManager() to enable
parallel field evaluation. Trace with radia.field_lines.trace_field_lines, write with
radia.field_lines.WriteFieldLinesHierarchicalDataFormat5, then call blender_field_lines.  Gmsh is
not needed.  Each traced point is one tube ring; color is |B| on a fixed scale.

## Field-line clips (blender_field_lines_video)
One `radia.field-lines.v1` dataset per frame, listed in a `radia.field-lines-video.v1`
manifest (fps, frames relative to the manifest, optional time_s, camera, text strips
{name, body, x, y, size, start, end, rgba}).  camera is one fixed view {location_m, target_m,
up, lens_mm} or a path: a list of such views each with "frame" (0 first, last frame last,
increasing).  Between keyframes (smoothstep) target and lens move linearly and the camera
orbits the target (direction slerped, distance geometric).  Hold a view by repeating it on
two keyframes.  Keep moves slow when a body could look as if it turned.
- A dataset holds exactly one of points/B_T or points/E_V_per_m (the tracer writes
  B_T; rename it for an E field).  bodies/<name> may carry attrs rgb and alpha;
  surfaces/<name>/{vertices_m, triangles, values} (values per vertex, finite,
  >= 0, attrs unit and quantity) draw a scalar map such as |J|.
- Colour scales are fixed for the whole clip: lines log (default 3 decades below
  the clip maximum) or linear; each surface linear from 0 to its clip maximum.
- Frames are rendered by Cycles WITHOUT text; the text strips live in
  <stem>_edit.blend (Video Sequencer), from which the MP4 is encoded.
- Check: sampled frames (first, middle, last by default) are saved as
  check_NNNN.blend and reopened; the edit and the MP4 are reopened for strips,
  text and frame count.  Up to 6 Blender workers, at most 8 threads each.
- Producer demos (data only): docs/blender_video/bar_magnets_clip.py (closed-form
  blocks), rotating_magnet_copper_clip.py (A-phi FEM eddy current, closed-form
  cube + Biot-Savart, |J| map), microwave_E_lines_clip.py (HCurl, four ports).
- On Windows never build a frame pattern as Path(dir) / "{:04d}.png": "{:" reads
  as a drive and the folder is dropped.  Pass the folder and add the name.
- A port power balance sums the Poynting flux over every port (outgoing waves
  leave through the unfed ports too); only then does inflow equal the loss.

## Time-harmonic E-field lines (lessons from a 2.45 GHz microwave-oven video)
Model: NGSolve HCurl order 2, complex, PEC walls, static condensation, one
direct factorisation reused for every right-hand side.  Lines show
Re(E e^{jwt}) at one phase per frame; |E| colour is relative, not V/m.
- Fix the checks before running: empty-box eigenfrequencies (closed form),
  power balance per solve (input = dielectric loss to ~1e-9), order p vs p+1,
  tracer step h vs h/4, mesh <= 100 000 tetrahedra.
- Order 2 at 20 mm air / 4.5 mm water was NOT converged (loss 1-15 %, probe E
  ~20 % vs order 3, which costs ~10x).  Label such a video qualitative.
- Tracing: lines that cross lossy water or the feed diverge (141 mm between
  h and h/4).  Stop lines at the plate and water surfaces and draw them in
  the air only; then h vs h/4 agreed within ~1 mm.  The phase where E is
  near its zero crossing is the hardest (a few lines > 1 mm).
- Animation: advance the time phase slowly (2*pi/120 per frame, 3 deg) and
  measure flicker as the frame-mean brightness jump and its spectrum; the
  remaining slow swell is the physical phase cycle.
- A rotating source (stirrer antenna) costs one solve per angle (360 solves
  of 10-20 s after one ~6 min factorisation at 8 threads); tracing ~2 h
  single-thread; Cycles rendering of 360 frames ~1 h at 32 threads.  The
  render is the larger cost, so keep solutions until the picture is final.
- Port feeding instead: WR-340 TE10 ports with
  n x curl E - j beta E_t = -2 j beta E_inc give exact power identities
  (inflow = loss ~1e-10, S21 of a straight guide 0.9999996).  Four unit
  solves superpose to any phase drive (k*90 deg lag turns the pattern).
- Presentation: a fixed camera; an orbiting camera made viewers think the
  base turned.  Draw the source as it is modelled (impressed current along
  the post and arm) and label what is not modelled (the feed waveguide);
  never label a point as "where the current is applied" unless it is.

## Moving-magnet B lines over a conductor (lessons from the rotating-magnet demo video)
Case: docs/maglev/demos/rotating_magnet_eddy.py, T = 2 s, 360 solver steps (one per frame).
B = B_magnet (closed form) + B_eddy (Biot-Savart of the FEM J); lines with radia.field_lines.
- Decide Rm first.  At Rm 0.016 B_eddy is ~0.1 % of B on the lines: the lines
  are the magnet's own field and the conductor shows only through its J map.
  Making the plate visibly push flux needs Rm >> 1 AND a model with air (the
  demo FEM solves the plate only).  Say which one the picture is.
- Seed equal flux on the magnet's body mid-plane (normal = magnetisation);
  seeds then move with the magnet and lines stay coherent frame to frame.
- radia.Field on a point list cost ~1 ms per point, too slow inside a tracer.
  The uniformly magnetised cube has a closed form (surface charges on the two
  pole faces); check it against radia.Field (agreed to 1e-11 at 3000 points,
  including 0.1 % off the faces) before use.  Tracing: ~55 s per step.
- Biot-Savart of FEM J: one lumped point per element is within ~1 % of an
  order-4 rule at air points, but near-singular at points inside the
  conductor (single points up to ~6 %).  Report the air value separately.
- Interface vertices on a magnet surface carry the near-side (inside) B; a
  diagnostic that re-evaluates B there must use the same side.
- Eddy current display: a continuous colour map of abs J (fine grid of FEM
  values, e.g. 121 x 121) reads better than arrows, which looked like dots.
  Fixed linear scale for the clip; dim it so it does not drown the lines.
- Step 0 is the initial state (no eddy current yet): its dark plate flashes
  at the start; leave it out of the video.
- Blender resolves relative output paths against its own working directory
  (it wrote to C:\\test); pass absolute paths to render scripts.

## Analytic mapping check
For a field-mapping test independent of the FEM, export a dataset whose J is
known in closed form (for example a rigidly rotating uniform field) and
confirm the readback values equal the closed form at the stored points.
"""
