"""Optional headless Blender worker for ``blender_field_animation`` and ``blender_field_lines``.

Runs ONLY inside headless Blender, started by the radia-mcp server as
``blender --background --factory-startup --python field_animation_worker.py
-- <mode> <request.json>``.  It is not
part of the radia-mcp wheel and imports nothing from radia or radia_mcp.

Modes
  write    build the scene from a solver payload, save the .blend, render
           preview frames and an MP4 (Cycles; spec "device" CPU, CUDA or OPTIX).
  inspect  reopen a saved .blend in a fresh process and report what it holds:
           scene summary, timing, magnet pose and the stored J per sample.
  write_lines    draw traced field lines as tubes, one ring per traced point.
  inspect_lines  reopen that .blend and report rings, links, colours and B.
  render_video   text-free frames of a field-line clip, one camera view per frame.
  build_edit     Video Sequencer edit of those frames with text strips; MP4.
  inspect_edit   reopen the edit and the MP4; report strips, text, counts.

Fidelity rules: every animated quantity comes from the payload.  Magnet pose
and the J glyphs change only at solver steps (CONSTANT keyframes, no
interpolation).  The camera is static.  The J glyph objects are drawn a small
display offset above the plate top; their stored attributes keep the solved
sample point and signed J vector.
"""
from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import bpy  # noqa: I001  (bpy must load before bmesh)
import bmesh
import numpy as np
from mathutils import Matrix, Vector

# Perceptually ordered colour stops (viridis subset) for |J| in [0, J_max].
# The colormap table arrives in the request (``colormap_rgb``: 256 RGB rows from
# radia_mcp/blender/colormaps.json); the worker carries no palette of its own.
_COLORMAP_NAMES = ("viridis", "turbo", "inferno")
_LUT = {}  # colormap name -> 256 RGB rows, set from the request
_VALID_STYLES = ("standard", "studio")
_VALID_CAMERAS = ("isometric", "top", "front", "side")


def _cycles_device(sc, spec):
    """Select the Cycles device named by spec["device"]; raise if that GPU type has no device."""
    dev = spec.get("device", "CPU")
    if dev == "CPU":
        sc.cycles.device = "CPU"
        return []
    prefs = bpy.context.preferences.addons["cycles"].preferences
    prefs.compute_device_type = dev
    prefs.get_devices()
    used = []
    for d in prefs.devices:
        d.use = d.type == dev
        if d.use:
            used.append(d.name)
    if not used:
        raise RuntimeError(f"Cycles finds no {dev} device on this machine")
    sc.cycles.device = "GPU"
    # The default OpenImageDenoise runs on the CPU even for a GPU render (14 s of a 15 s 1080p frame on an
    # 8-core desktop); on the GPU it takes about 0.3 s and the frame differs by at most 2/255.
    sc.cycles.denoising_use_gpu = True
    print("radia cycles device", dev, used, flush=True)
    return used


def _validate_spec_options(spec):
    style = spec.get("style", "standard")
    if style not in _VALID_STYLES:
        raise ValueError(f"Unknown style {style!r}; expected one of {_VALID_STYLES}")
    camera = spec.get("camera", "isometric")
    if camera not in _VALID_CAMERAS:
        raise ValueError(f"Unknown camera {camera!r}; expected one of {_VALID_CAMERAS}")
    colormap = spec.get("colormap", "viridis")
    if colormap not in _COLORMAP_NAMES:
        raise ValueError(f"Unknown colormap {colormap!r}; expected one of {_COLORMAP_NAMES}")
    return style, camera, colormap


def _cmap(t, cmap_name="viridis"):
    if cmap_name not in _LUT:
        raise RuntimeError(f"no colormap table loaded for {cmap_name!r}")
    t = min(max(t, 0.0), 1.0)
    return tuple(_LUT[cmap_name][min(int(t * 256), 255)])


def _set_luts(tables):
    """Load the request's colormap tables (name -> 256 RGB rows); nothing else is drawn."""
    _LUT.clear()
    for name, rgb in tables.items():
        if not (isinstance(rgb, list) and len(rgb) == 256 and all(len(c) == 3 for c in rgb)):
            raise ValueError("request colormap_rgb must be 256 RGB rows")
        _LUT[name] = [tuple(float(x) for x in c) for c in rgb]


def _material(name, color, alpha=1.0, emission=0.0, metallic=0.0, rough=0.5, attr=None):
    m = bpy.data.materials.new(name)
    m.use_nodes = True
    nt = m.node_tree
    bsdf = nt.nodes["Principled BSDF"]
    bsdf.inputs["Base Color"].default_value = (*color, 1.0)
    bsdf.inputs["Metallic"].default_value = metallic
    bsdf.inputs["Roughness"].default_value = rough
    bsdf.inputs["Alpha"].default_value = alpha
    if attr:
        node = nt.nodes.new("ShaderNodeAttribute")
        node.attribute_name = attr
        nt.links.new(node.outputs["Color"], bsdf.inputs["Base Color"])
        nt.links.new(node.outputs["Color"], bsdf.inputs["Emission Color"])
    if emission:
        bsdf.inputs["Emission Strength"].default_value = emission
        if not attr:
            bsdf.inputs["Emission Color"].default_value = (*color, 1.0)
    return m


def _box(name, lo, hi, mat):
    me = bpy.data.meshes.new(name)
    bm = bmesh.new()
    bmesh.ops.create_cube(bm, size=1.0)
    for v in bm.verts:
        v.co = Vector([lo[i] + (v.co[i] + 0.5) * (hi[i] - lo[i]) for i in range(3)])
    bm.to_mesh(me)
    bm.free()
    ob = bpy.data.objects.new(name, me)
    ob.data.materials.append(mat)
    bpy.context.scene.collection.objects.link(ob)
    return ob


def _text(name, body, loc, size, mat, rot=(math.radians(90), 0, 0)):
    cu = bpy.data.curves.new(name, "FONT")
    cu.body = body
    cu.size = size
    ob = bpy.data.objects.new(name, cu)
    ob.location = loc
    ob.rotation_euler = rot
    ob.data.materials.append(mat)
    bpy.context.scene.collection.objects.link(ob)
    return ob


def _look_at(direction, up=(0.0, 1.0, 0.0)):
    """Rotation whose -Z looks along direction with +Y as close to up as possible."""
    z = -Vector(direction).normalized()
    x = Vector(up).cross(z).normalized()
    y = z.cross(x)
    return Matrix((x, y, z)).transposed().to_euler()


def _show_only_at(ob, frame, first, last):
    """Visible exactly on one frame, CONSTANT keys so nothing is interpolated."""
    for f, hide in ((first, True), (frame, False), (frame + 1, True)):
        if f < first or f > last + 1:
            continue
        ob.hide_render = hide
        ob.hide_viewport = hide
        ob.keyframe_insert("hide_render", frame=f)
        ob.keyframe_insert("hide_viewport", frame=f)
    if frame == first:
        ob.hide_render = ob.hide_viewport = False
        ob.keyframe_insert("hide_render", frame=first)
        ob.keyframe_insert("hide_viewport", frame=first)


def _constant(ob):
    ad = ob.animation_data
    if ad and ad.action:
        for layer in getattr(ad.action, "layers", []):
            for strip in layer.strips:
                for bag in strip.channelbags:
                    for fc in bag.fcurves:
                        for k in fc.keyframe_points:
                            k.interpolation = "CONSTANT"
        for fc in getattr(ad.action, "fcurves", []):
            for k in fc.keyframe_points:
                k.interpolation = "CONSTANT"


def _arrows(name, ids, pts, vecs, jmax, length, width, y_disp, cmap_name="viridis"):
    """Flat arrows in the display plane y = y_disp, coloured by |field|.

    Each arrow is 7 vertices (base-left .. tip .. base-right) carrying the
    sample id, so the rendered geometry itself can be checked after reopening.
    """
    me = bpy.data.meshes.new(name)
    verts, faces, cols, gid = [], [], [], []
    for sid, p, v in zip(ids, pts, vecs):
        mag = float(np.linalg.norm(v))
        if mag <= 0.0:
            continue
        d = np.array([v[0], 0.0, v[2]])
        dn = np.linalg.norm(d)
        if dn <= 0.0:
            continue
        d /= dn
        n = np.array([-d[2], 0.0, d[0]])
        L = length * min(mag / jmax, 1.0)
        base = np.array([p[0], y_disp, p[2]]) - 0.5 * L * d
        tip = base + L * d
        neck = base + 0.65 * L * d
        w = width * (0.35 + 0.65 * min(mag / jmax, 1.0))
        q = [base + 0.3 * w * n, neck + 0.3 * w * n, neck + w * n, tip,
             neck - w * n, neck - 0.3 * w * n, base - 0.3 * w * n]
        i0 = len(verts)
        verts.extend(tuple(x) for x in q)
        faces.extend([(i0, i0 + 1, i0 + 5, i0 + 6), (i0 + 2, i0 + 3, i0 + 4)])
        c = _cmap(mag / jmax, cmap_name)
        cols.extend([c] * 7)
        gid.extend([int(sid)] * 7)
    me.from_pydata(verts, [], faces)
    attr = me.color_attributes.new("glyph_color", "FLOAT_COLOR", "POINT")
    for i, c in enumerate(cols):
        attr.data[i].color = (*c, 1.0)
    me.attributes.new("glyph_sample_id", "INT", "POINT").data.foreach_set("value", gid)
    ob = bpy.data.objects.new(name, me)
    bpy.context.scene.collection.objects.link(ob)
    return ob


def _data_points(name, ids, pts, vecs, key):
    """Non-rendered carrier of the solved samples (id, point, signed field)."""
    me = bpy.data.meshes.new(name)
    me.from_pydata([tuple(p) for p in pts], [], [])
    a_id = me.attributes.new("sample_id", "INT", "POINT")
    a_j = me.attributes.new(key, "FLOAT_VECTOR", "POINT")
    a_id.data.foreach_set("value", [int(i) for i in ids])
    a_j.data.foreach_set("vector", np.asarray(vecs, dtype=np.float64).ravel().tolist())
    ob = bpy.data.objects.new(name, me)
    ob.hide_render = True
    bpy.context.scene.collection.objects.link(ob)
    return ob


def _apply_studio_look(sc, lo, hi, span):
    """Add studio floor, soft fill light, and subtle glare without altering solver data."""
    floor_mat = _material("Studio_Floor", (0.025, 0.028, 0.036), metallic=0.05, rough=0.75)
    cx, cz = 0.5 * (lo[0] + hi[0]), 0.5 * (lo[2] + hi[2])
    fy = lo[1] - 0.002 * span
    _box("Studio_Floor", (cx - 2.5 * span, fy - 0.005 * span, cz - 2.5 * span),
         (cx + 2.5 * span, fy, cz + 2.5 * span), floor_mat)

    fill_data = bpy.data.lights.new("Fill", "AREA")
    fill_data.energy = 80.0 * (span ** 2)
    fill_data.size = 1.6 * span
    fill = bpy.data.objects.new("Fill", fill_data)
    fill.location = (cx - 1.2 * span, hi[1] + 1.1 * span, cz + 0.8 * span)
    fill.rotation_euler = _look_at((cx - fill.location[0], hi[1] - fill.location[1], cz - fill.location[2]))
    sc.collection.objects.link(fill)

    if hasattr(sc, "compositing_node_group"):
        ng = bpy.data.node_groups.new("StudioCompositor", "CompositorNodeTree")
        sc.compositing_node_group = ng
        rl = ng.nodes.new("CompositorNodeRLayers")
        glare = ng.nodes.new("CompositorNodeGlare")
        glare.inputs["Type"].default_value = "Fog Glow"
        glare.inputs["Quality"].default_value = "Medium"
        glare.inputs["Threshold"].default_value = 1.2
        glare.inputs["Strength"].default_value = 0.3
        glare.inputs["Size"].default_value = 0.5
        out = ng.nodes.new("NodeGroupOutput")
        ng.interface.new_socket(name="Image", in_out="OUTPUT", socket_type="NodeSocketColor")
        ng.links.new(rl.outputs["Image"], glare.inputs["Image"])
        ng.links.new(glare.outputs["Image"], out.inputs["Image"])
    else:
        sc.use_nodes = True
        tree = sc.node_tree
        rl = tree.nodes.get("Render Layers")
        comp = tree.nodes.get("Composite")
        if rl and comp:
            glare = tree.nodes.new("CompositorNodeGlare")
            glare.glare_type = "FOG_GLOW"
            glare.quality = "MEDIUM"
            glare.threshold = 1.2
            glare.mix = -0.7
            glare.size = 6
            tree.links.new(rl.outputs["Image"], glare.inputs["Image"])
            tree.links.new(glare.outputs["Image"], comp.inputs["Image"])


def write(req):
    pay = json.load(open(req["payload_path"], encoding="utf-8"))
    spec = req["spec"]
    style, camera_preset, cmap_name = _validate_spec_options(spec)
    _set_luts({cmap_name: req.get("colormap_rgb")})
    bpy.ops.wm.read_factory_settings(use_empty=True)
    sc = bpy.context.scene
    n = len(pay["time_s"])
    first = 1
    sc.frame_start, sc.frame_end = first, first + n - 1
    sc.render.fps = int(spec["fps"])
    sc.unit_settings.system = "METRIC"
    sc.unit_settings.length_unit = "MILLIMETERS"
    fld = pay["field"]
    sym, key, unit = fld["symbol"], fld["key"], fld["unit"]
    reg = pay["region"]
    lo, hi = reg["box_min_m"], reg["box_max_m"]
    span = max(hi[i] - lo[i] for i in range(3))
    jmax = float(pay["scale_max"])
    y_disp = hi[1] + 0.02 * span * 0.1

    world = bpy.data.worlds.new("World")
    sc.world = world
    world.use_nodes = True
    world.node_tree.nodes["Background"].inputs["Color"].default_value = (0.012, 0.015, 0.022, 1)
    world.node_tree.nodes["Background"].inputs["Strength"].default_value = 0.6

    if reg["name"] == "Conductor":
        body_mat = _material("Conductor", (0.80, 0.42, 0.25), metallic=0.9, rough=0.28)
    else:
        body_mat = _material(reg["name"], (0.55, 0.57, 0.60), metallic=0.8, rough=0.35)
    if reg["shape"] == "sphere":
        # 32 x 16 UV sphere: equator ring and poles hit the bounding box exactly.
        me = bpy.data.meshes.new(reg["name"])
        bm = bmesh.new()
        bmesh.ops.create_uvsphere(bm, u_segments=32, v_segments=16, radius=0.5)
        bm.to_mesh(me); bm.free()
        body = bpy.data.objects.new(reg["name"], me)
        bpy.context.scene.collection.objects.link(body)
        body.location = [(lo[i] + hi[i]) / 2 for i in range(3)]
        body.scale = [hi[i] - lo[i] for i in range(3)]
        body.data.materials.append(body_mat)
        body.display_type = "WIRE"
        body.visible_camera = False
    else:
        _box(reg["name"], lo, hi, body_mat)
    if pay["magnet"] is not None:
        north = _material("Magnet_N", (0.85, 0.08, 0.12), metallic=0.3, rough=0.18)
        south = _material("Magnet_S", (0.08, 0.22, 0.85), metallic=0.3, rough=0.18)
        s = pay["magnet"]["size_m"]
        mag = bpy.data.objects.new("Magnet", None)
        sc.collection.objects.link(mag)
        mdir = np.asarray(pay["magnet"]["magnetization_A_per_m"], float)
        ax = int(np.argmax(np.abs(mdir)))
        sign = 1.0 if mdir[ax] >= 0 else -1.0
        for half, mat in (("N", north), ("S", south)):
            hlo = [-0.5 * s[i] for i in range(3)]
            hhi = [0.5 * s[i] for i in range(3)]
            if (half == "N") == (sign > 0):
                hlo[ax] = 0.0
            else:
                hhi[ax] = 0.0
            part = _box(f"Magnet_{half}", hlo, hhi, mat)
            part.parent = mag
        mag.rotation_mode = "QUATERNION"
        for k in range(n):
            R = Matrix([list(r) for r in pay["magnet"]["rotation"][k]])
            mag.location = Vector(pay["magnet"]["center_m"][k])
            mag.keyframe_insert("location", frame=first + k)
            mag.rotation_quaternion = R.to_quaternion()
            mag.keyframe_insert("rotation_quaternion", frame=first + k)
        _constant(mag)

    glyph_mat = _material("Glyph", (1, 1, 1), emission=3.0, rough=0.6, attr="glyph_color")
    text_mat = _material("Label", (0.92, 0.93, 0.95), emission=2.0)
    ids = pay["samples"]["id"]
    pts = pay["samples"]["point_m"]

    # Static camera; HUD texts and the legend are children of the camera, so
    # they stay fixed on screen and never imply physical motion.
    cam = bpy.data.objects.new("Camera", bpy.data.cameras.new("Camera"))
    sc.collection.objects.link(cam)
    sc.camera = cam
    c = Vector(((lo[0] + hi[0]) / 2, hi[1], (lo[2] + hi[2]) / 2))
    cam_offsets = {
        "isometric": Vector((0.0, 0.95 * span, 1.55 * span)),
        "top": Vector((0.0, 1.75 * span, 0.05 * span)),
        "front": Vector((0.0, 0.25 * span, 1.75 * span)),
        "side": Vector((1.75 * span, 0.45 * span, 0.0)),
    }
    cam.location = c + cam_offsets[camera_preset]
    cam.rotation_euler = _look_at(c - cam.location)
    cam.data.lens = 40
    cam.data.clip_start = span * 1e-3
    depth = 0.5 * span
    hw = depth * cam.data.sensor_width / (2 * cam.data.lens)
    aspect = spec["resolution"][1] / spec["resolution"][0]

    def hud(ob, x, y):
        ob.parent = cam
        ob.location = (x * hw, y * hw * aspect, -depth)
        ob.rotation_euler = (0.0, 0.0, 0.0)
        return ob

    for k in range(n):
        J = pay["vectors"][k]
        g = _arrows(f"{sym}_glyph_{k:04d}", ids, pts, J, jmax, float(spec["arrow_length_m"]),
                    float(spec["arrow_width_m"]), y_disp, cmap_name=cmap_name)
        g.data.materials.append(glyph_mat)
        dpt = _data_points(f"{sym}_data_{k:04d}", ids, pts, J, key)
        lab = hud(_text(f"Time_{k:04d}", f"t = {pay['time_s'][k]:.3f} s   (solver step {k} of {n - 1})",
                        (0, 0, 0), 0.045 * hw, text_mat), -0.95, -0.92)
        for ob in (g, dpt, lab):
            _show_only_at(ob, first + k, first, first + n - 1)
            _constant(ob)
        dpt.hide_render = True

    hud(_text("Title", spec["title"], (0, 0, 0), 0.055 * hw, text_mat), -0.95, 0.86)
    tt = pay["time_s"]
    phys = tt[-1] - tt[0] + (tt[1] - tt[0])
    rate = phys / (n / sc.render.fps)
    sc["playback_physical_s_per_video_s"] = rate
    what = f"Magnet pose and {sym} from the same solver steps" if pay["magnet"] else f"Solved {sym} per step"
    hud(_text("Subtitle", f"{what}; camera static; no interpolation; "
              f"playback {rate:.3g} s physical per 1 s video",
              (0, 0, 0), 0.032 * hw, text_mat), -0.95, 0.76)
    # Fixed legend: vertical colour bar + bounds in SI, on screen.
    for i in range(32):
        t0, t1 = i / 32, (i + 1) / 32
        seg = _box(f"Legend_{i:02d}", (0.0, 0.0, 0.0), (0.025 * hw, (t1 - t0) * 0.9 * hw * aspect, 1e-6 * hw),
                   _material(f"Legend_{i:02d}", _cmap(0.5 * (t0 + t1), cmap_name), emission=1.0))
        hud(seg, 0.78, -0.45 + 0.9 * t0)
    hud(_text("Legend_min", "0", (0, 0, 0), 0.032 * hw, text_mat), 0.82, -0.46)
    hud(_text("Legend_max", f"{jmax:.3g}", (0, 0, 0), 0.032 * hw, text_mat), 0.82, 0.42)
    hud(_text("Legend_unit", f"|{sym}| ({unit.replace('^2', '²')})", (0, 0, 0), 0.032 * hw, text_mat), 0.74, 0.52)

    sun = bpy.data.objects.new("Key", bpy.data.lights.new("Key", "SUN"))
    sun.data.energy = 3.0
    sun.data.angle = math.radians(8)
    sun.rotation_euler = _look_at((0.4, -1.0, -0.6))
    sc.collection.objects.link(sun)
    rim = bpy.data.objects.new("Rim", bpy.data.lights.new("Rim", "SUN"))
    rim.data.energy = 1.2
    rim.rotation_euler = _look_at((-0.5, -0.6, 0.9))
    sc.collection.objects.link(rim)
    sc.view_settings.view_transform = "AgX"


    if style == "studio":
        _apply_studio_look(sc, lo, hi, span)

    sc["radia_style"] = style
    sc["radia_camera"] = camera_preset
    sc["radia_colormap"] = cmap_name
    sc["radia_schema"] = pay["schema"]
    sc["radia_source"] = json.dumps(pay["provenance"])
    sc["physical_time_s"] = pay["time_s"]
    sc["frame_map"] = "frame = frame_start + solver step index; values held constant between steps"
    sc["field_key"] = key
    sc["field_symbol"] = sym
    sc["field_unit"] = unit
    sc["field_scale"] = [0.0, jmax]
    sc["camera_motion"] = "static"
    sc["arrow_length_m"] = float(spec["arrow_length_m"])
    sc["glyph_display_offset_m"] = y_disp - pay["samples"]["point_m"][0][1]

    r = sc.render
    r.engine = "CYCLES"
    _cycles_device(sc, spec)
    sc.cycles.samples = int(spec["samples"])
    sc.cycles.seed = 0
    r.threads_mode = "FIXED"
    r.threads = int(spec["threads"])
    r.resolution_x, r.resolution_y = spec["resolution"]
    r.film_transparent = False
    bpy.ops.wm.save_as_mainfile(filepath=req["blend_path"])
    previews = []
    for k in spec["preview_steps"]:
        sc.frame_set(first + k)
        if hasattr(r.image_settings, "media_type"):
            r.image_settings.media_type = "IMAGE"
        r.image_settings.file_format = "PNG"
        r.filepath = req["preview_pattern"].format(step=k)
        bpy.ops.render.render(write_still=True)
        previews.append(r.filepath)
    if req.get("video_path"):
        if hasattr(r.image_settings, "media_type"):  # Blender >= 5: video is a media type
            r.image_settings.media_type = "VIDEO"
        r.image_settings.file_format = "FFMPEG"
        r.ffmpeg.format = "MPEG4"
        r.ffmpeg.codec = "H264"
        r.ffmpeg.constant_rate_factor = "HIGH"
        r.filepath = req["video_path"]
        bpy.ops.render.render(animation=True)
    return {"blend_path": req["blend_path"], "previews": previews,
            "video_path": req.get("video_path"), "frames": n, "blender": bpy.app.version_string}


def _fcurves(action):
    """F-curves of an action on Blender 4.4+ slotted actions and older layouts."""
    for layer in getattr(action, "layers", []):
        for strip in layer.strips:
            for bag in strip.channelbags:
                yield from bag.fcurves
    yield from getattr(action, "fcurves", [])


def _interpolations():
    """Every keyframe interpolation used in the file (fidelity: CONSTANT only)."""
    seen = set()
    for action in bpy.data.actions:
        for fc in _fcurves(action):
            seen.update(k.interpolation for k in fc.keyframe_points)
    return seen


def _world_bbox(ob):
    pts = [ob.matrix_world @ Vector(c) for c in ob.bound_box]
    return [[min(p[i] for p in pts) for i in range(3)], [max(p[i] for p in pts) for i in range(3)]]


def _glyph_readback(ob):
    """Evaluated (as rendered) glyph geometry: per arrow id, base, tip, colour."""
    dg = bpy.context.evaluated_depsgraph_get()
    ev = ob.evaluated_get(dg)
    me = ev.to_mesh()
    mw = ev.matrix_world
    nv = len(me.vertices)
    if nv % 7:
        raise RuntimeError(f"{ob.name}: {nv} vertices is not a whole number of arrows")
    gid = [0] * nv
    me.attributes["glyph_sample_id"].data.foreach_get("value", gid)
    col = [0.0] * (4 * nv)
    me.color_attributes["glyph_color"].data.foreach_get("color", col)
    co = [mw @ v.co for v in me.vertices]
    arrows = []
    for a in range(nv // 7):
        i = 7 * a
        base = (co[i] + co[i + 6]) / 2
        arrows.append({"id": gid[i], "base": list(base), "tip": list(co[i + 3]),
                       "color": col[4 * i:4 * i + 3]})
    ev.to_mesh_clear()
    return arrows


def inspect(req):
    bpy.ops.wm.open_mainfile(filepath=req["blend_path"])
    sc = bpy.context.scene
    sym, key = sc["field_symbol"], sc["field_key"]
    out = {"blender": bpy.app.version_string, "frame_start": sc.frame_start,
           "frame_end": sc.frame_end, "fps": sc.render.fps,
           "schema": sc.get("radia_schema"), "camera_motion": sc.get("camera_motion"),
           "style": sc.get("radia_style"), "camera": sc.get("radia_camera"),
           "colormap": sc.get("radia_colormap"),
           "field_key": sc.get("field_key"), "field_unit": sc.get("field_unit"),
           "field_scale": list(sc.get("field_scale", [])),
           "magnet_present": "Magnet" in bpy.data.objects,
           "physical_time_s": list(sc.get("physical_time_s", [])),
           "camera_animated": bool(sc.camera and sc.camera.animation_data),
           "objects": sorted(o.name for o in bpy.data.objects
                             if not o.name.startswith((f"{sym}_glyph_", f"{sym}_data_", "Time_", "Legend_"))),
           "n_glyph_objects": sum(o.name.startswith(f"{sym}_glyph_") for o in bpy.data.objects),
           "render": {"engine": sc.render.engine, "device": sc.cycles.device,
                      "resolution": [sc.render.resolution_x, sc.render.resolution_y],
                      "samples": sc.cycles.samples, "view_transform": sc.view_settings.view_transform},
           "length_unit": sc.unit_settings.length_unit,
           "bbox_m": {o.name: _world_bbox(o) for o in bpy.data.objects
                      if o.type == "MESH" and o.name in ("Conductor", "Body", "Magnet_N", "Magnet_S")},
           "interpolations": sorted(_interpolations()),
           "arrow_length_m": sc.get("arrow_length_m"),
           "glyph_display_offset_m": sc.get("glyph_display_offset_m"),
           "steps": {}}
    for k in req["steps"]:
        sc.frame_set(sc.frame_start + k)
        visible = sorted(o.name for o in bpy.data.objects
                         if o.name.startswith((f"{sym}_glyph_", "Time_")) and not o.hide_render)
        d = bpy.data.objects[f"{sym}_data_{k:04d}"].data
        ids = [0] * len(d.vertices)
        d.attributes["sample_id"].data.foreach_get("value", ids)
        J = [0.0] * (3 * len(d.vertices))
        d.attributes[key].data.foreach_get("vector", J)
        out_glyph = _glyph_readback(bpy.data.objects[f"{sym}_glyph_{k:04d}"])
        out["steps"][str(k)] = {
            "glyphs": out_glyph,
            "visible": visible,
            "time_label": bpy.data.objects[f"Time_{k:04d}"].data.body,
            "sample_id": ids, "vectors": J,
        }
        if "Magnet" in bpy.data.objects:
            mw = bpy.data.objects["Magnet"].matrix_world
            out["steps"][str(k)].update(center_m=list(mw.translation),
                                        rotation=[list(mw.to_3x3()[i]) for i in range(3)])
    return out


def _tube_rings(p, closed, radius, sides):
    """(m, sides, 3) ring vertices; frames are parallel transported along the line."""
    m = len(p)
    if closed:
        d = np.roll(p, -1, axis=0) - p
        d /= np.linalg.norm(d, axis=1)[:, None]
        t = d + np.roll(d, 1, axis=0)
    else:
        d = np.diff(p, axis=0)
        d /= np.linalg.norm(d, axis=1)[:, None]
        t = np.vstack([d[:1], d[:-1] + d[1:], d[-1:]])
    norm = np.linalg.norm(t, axis=1)
    if np.any(norm < 1e-6):
        raise ValueError("a field line reverses on itself")
    t /= norm[:, None]

    def carry(u, tangent):
        u = u - tangent * (u @ tangent)
        return u / np.linalg.norm(u)

    u = np.empty_like(p)
    u[0] = carry(np.eye(3)[int(np.argmin(np.abs(t[0])))], t[0])
    for i in range(1, m):
        u[i] = carry(u[i - 1], t[i])
    w = np.cross(t, u)
    twist = np.zeros(m)
    if closed:  # spread the frame's closing angle so the last ring meets the first
        e = carry(u[-1], t[0])
        twist = -math.atan2(e @ w[0], e @ u[0]) * np.arange(m) / m
    a = 2.0 * math.pi * np.arange(sides) / sides + twist[:, None]
    return (p[:, None, :] + radius * (np.cos(a)[..., None] * u[:, None, :]
                                      + np.sin(a)[..., None] * w[:, None, :]))


def _unlit(name, attr=None, color=None, strength=1.0):
    """Material that shows a table colour as is: no lighting, sRGB table to linear by gamma 2.2."""
    m = bpy.data.materials.new(name)
    m.use_nodes = True
    nt = m.node_tree
    bsdf = nt.nodes["Principled BSDF"]
    bsdf.inputs["Base Color"].default_value = (0, 0, 0, 1)
    bsdf.inputs["Roughness"].default_value = 1.0
    bsdf.inputs["Specular IOR Level"].default_value = 0.0
    bsdf.inputs["Emission Strength"].default_value = float(strength)
    if attr is None:
        bsdf.inputs["Emission Color"].default_value = (*(c ** 2.2 for c in color), 1.0)
        return m
    node, gamma = nt.nodes.new("ShaderNodeAttribute"), nt.nodes.new("ShaderNodeGamma")
    node.attribute_name = attr
    gamma.inputs["Gamma"].default_value = 2.2
    nt.links.new(node.outputs["Color"], gamma.inputs["Color"])
    nt.links.new(gamma.outputs["Color"], bsdf.inputs["Emission Color"])
    return m


def _fit_distance(points, centre, euler, tan_x, tan_y):
    """Smallest camera distance that keeps every point inside the half-angle tangents."""
    local = (points - np.array(centre)) @ np.array(euler.to_matrix())
    return float((local[:, 2] + np.maximum(np.abs(local[:, 0]) / tan_x, np.abs(local[:, 1]) / tan_y)).max())


def _line_mesh(pay, spec):
    """One mesh holding every tube, with the source point row and |B| colour per vertex."""
    xyz, b, off = np.asarray(pay["xyz"], float), np.asarray(pay["B"], float), pay["offset"]
    scale, sides = float(pay["scale_max"]), int(spec["tube_sides"])
    verts, faces, smooth = [], [], []
    for lo, hi, closed in zip(off[:-1], off[1:], pay["closed"]):
        verts.append(_tube_rings(xyz[lo:hi], closed, float(spec["tube_radius_m"]), sides).reshape(-1, 3))
        pairs = [(i, i + 1) for i in range(lo, hi - 1)] + ([(hi - 1, lo)] if closed else [])
        for i, j in pairs:
            for k in range(sides):
                n = (k + 1) % sides
                faces.append((i * sides + k, i * sides + n, j * sides + n, j * sides + k))
        smooth.extend([True] * (len(pairs) * sides))
        if not closed:
            faces.append(tuple(lo * sides + k for k in reversed(range(sides))))
            faces.append(tuple((hi - 1) * sides + k for k in range(sides)))
            smooth.extend([False, False])
    me = bpy.data.meshes.new("FieldLines")
    me.from_pydata(np.concatenate(verts).tolist(), [], faces)
    me.attributes.new("point_row", "INT", "POINT").data.foreach_set(
        "value", np.repeat(np.arange(len(xyz)), sides).tolist())
    frac = pay["color_t"] if "color_t" in pay else np.linalg.norm(b, axis=1) / scale
    rgba = np.array([(*_cmap(v, spec["colormap"]), 1.0) for v in frac])
    me.color_attributes.new("line_color", "FLOAT_COLOR", "POINT").data.foreach_set(
        "color", np.repeat(rgba, sides, axis=0).ravel().tolist())
    me.polygons.foreach_set("use_smooth", smooth)
    return me


def _add_content(sc, pay, spec):
    """Tubes, the hidden point/vector carrier, bodies and surface maps of one payload; returns all points."""
    me = _line_mesh(pay, spec)
    me.materials.append(_unlit("FieldLines", attr="line_color", strength=spec.get("line_emission", 1.0)))
    sc.collection.objects.link(bpy.data.objects.new("FieldLines", me))
    key = pay.get("field", {}).get("key", "B_T")
    carrier = bpy.data.meshes.new("FieldLineData")  # not rendered: points and the signed traced vector
    carrier.from_pydata(pay["xyz"], [], [])
    carrier.attributes.new(key, "FLOAT_VECTOR", "POINT").data.foreach_set(
        "vector", np.asarray(pay["B"], float).ravel().tolist())
    holder = bpy.data.objects.new("FieldLineData", carrier)
    holder.hide_render = True
    sc.collection.objects.link(holder)
    sc["radia_field_key"] = key
    everything = [np.asarray(pay["xyz"], float)]
    for name, body in pay["bodies"].items():
        bm = bpy.data.meshes.new(f"Body_{name}")
        bm.from_pydata(body["vertices"], [], body["triangles"])
        ob = bpy.data.objects.new(f"Body_{name}", bm)
        ob["radia_body"] = name
        look = pay.get("body_looks", {}).get(name, {})
        bm.materials.append(_material(f"Body_{name}", tuple(look.get("rgb", (0.55, 0.57, 0.60))),
                                      alpha=float(look.get("alpha", spec["body_alpha"])), metallic=0.2, rough=0.5))
        sc.collection.objects.link(ob)
        everything.append(np.asarray(body["vertices"], float))
    for name, sf in pay.get("surfaces", {}).items():
        sm = bpy.data.meshes.new(f"Surface_{name}")
        sm.from_pydata(sf["vertices"], [], sf["triangles"])
        rgba = np.array([(*_cmap(t, spec["surface_colormap"]), 1.0) for t in sf["t"]])
        sm.color_attributes.new("surface_color", "FLOAT_COLOR", "POINT").data.foreach_set("color", rgba.ravel().tolist())
        sm.materials.append(_unlit(f"Surface_{name}", attr="surface_color", strength=spec.get("surface_emission", 1.0)))
        ob = bpy.data.objects.new(f"Surface_{name}", sm)
        ob["radia_surface"] = name
        sc.collection.objects.link(ob)
        everything.append(np.asarray(sf["vertices"], float))
    return np.concatenate(everything)


def _clear_content():
    for ob in list(bpy.data.objects):
        if ob.name in ("FieldLines", "FieldLineData") or "radia_body" in ob or "radia_surface" in ob:
            data = ob.data
            bpy.data.objects.remove(ob)
            if data is not None and data.users == 0:
                bpy.data.meshes.remove(data)
    for m in list(bpy.data.materials):
        if m.users == 0:
            bpy.data.materials.remove(m)


def write_lines(req):
    pay = json.load(open(req["payload_path"], encoding="utf-8"))
    spec = req["spec"]
    _set_luts({spec["colormap"]: req.get("colormap_rgb")})
    bpy.ops.wm.read_factory_settings(use_empty=True)
    sc = bpy.context.scene
    sc.unit_settings.system = "METRIC"
    world = bpy.data.worlds.new("World")
    sc.world = world
    world.use_nodes = True
    world.node_tree.nodes["Background"].inputs["Color"].default_value = (0.012, 0.015, 0.022, 1)

    everything = _add_content(sc, pay, spec)
    lo, hi = everything.min(0), everything.max(0)
    centre = Vector((0.5 * (lo + hi)).tolist())

    z_up = spec["up_axis"] == "z"
    up = Vector((0, 0, 1)) if z_up else Vector((0, 1, 0))
    front = Vector((0, -1, 0)) if z_up else Vector((0, 0, 1))
    side = Vector((1, 0, 0))
    views = {"isometric": (side * 0.7 + front + up * 0.7, up), "front": (front, up),
             "side": (side, up), "top": (up, -front)}
    text_mat = _material("Label", (0.92, 0.93, 0.95), emission=2.0)
    aspect = spec["resolution"][1] / spec["resolution"][0]
    for view in spec["cameras"]:
        cam = bpy.data.objects.new(f"Camera_{view}", bpy.data.cameras.new(f"Camera_{view}"))
        sc.collection.objects.link(cam)
        away, cam_up = views[view]
        away = away.normalized()
        cam.data.lens, cam.data.sensor_fit = 40, "HORIZONTAL"
        tan_half = cam.data.sensor_width / (2 * cam.data.lens)
        euler = _look_at(-away, cam_up)
        # Leave room for the title (top) and the legend (right).
        dist = _fit_distance(everything, centre, euler, 0.70 * tan_half, 0.80 * tan_half * aspect)
        cam.location = centre + away * dist
        cam.rotation_euler = euler
        cam.data.clip_start, cam.data.clip_end = 1e-3 * dist, 10 * dist
        depth = 0.05 * dist
        hw = depth * tan_half

        def hud(ob, x, y):
            ob.parent = cam
            ob.location = (x * hw, y * hw * aspect, -depth)
            ob.rotation_euler = (0.0, 0.0, 0.0)
            ob["radia_view"] = view

        hud(_text("Title", spec["title"], (0, 0, 0), 0.055 * hw, text_mat), -0.95, 0.86)
        for i in range(32):
            hud(_box("Legend", (0, 0, 0), (0.025 * hw, 0.9 * hw * aspect / 32, 1e-6 * hw),
                     _unlit("Legend", color=_cmap((i + 0.5) / 32, spec["colormap"]))),
                0.80, -0.45 + 0.9 * i / 32)
        for text, y in (("0", -0.46), (f"{float(pay['scale_max']):.3g}", 0.42), ("|B| (T)", 0.52)):
            hud(_text("Legend", text, (0, 0, 0), 0.032 * hw, text_mat), 0.84, y)
    sun = bpy.data.objects.new("Key", bpy.data.lights.new("Key", "SUN"))
    sun.data.energy = 3.0
    sun.rotation_euler = _look_at(-(side * 0.5 + front * 0.6 + up))
    sc.collection.objects.link(sun)

    sc.view_settings.view_transform = "Standard"  # colours carry |B|: no filmic tone curve
    sc["radia_schema"], sc["radia_source"] = pay["schema"], json.dumps(pay["provenance"])
    sc["radia_colormap"], sc["scale_max_T"] = spec["colormap"], float(pay["scale_max"])
    sc["line_offset"], sc["line_closed"] = pay["offset"], [int(v) for v in pay["closed"]]
    sc["line_seed_index"] = pay["seed_index"]
    r = sc.render
    r.engine = "CYCLES"
    _cycles_device(sc, spec)
    sc.cycles.samples, sc.cycles.seed = int(spec["samples"]), 0
    r.threads_mode, r.threads = "FIXED", int(spec["threads"])
    r.resolution_x, r.resolution_y = spec["resolution"]
    if hasattr(r.image_settings, "media_type"):
        r.image_settings.media_type = "IMAGE"
    r.image_settings.file_format = "PNG"

    def select(view):
        sc.camera = bpy.data.objects[f"Camera_{view}"]
        for ob in sc.objects:
            if "radia_view" in ob:
                ob.hide_render = ob.hide_viewport = ob["radia_view"] != view

    select(spec["cameras"][0])
    bpy.ops.wm.save_as_mainfile(filepath=req["blend_path"])
    previews = []
    for view in spec["cameras"] if spec["render"] else []:
        select(view)
        r.filepath = req["preview_pattern"].format(camera=view)
        bpy.ops.render.render(write_still=True)
        previews.append(r.filepath)
    return {"blend_path": req["blend_path"], "previews": previews, "blender": bpy.app.version_string}


def inspect_lines(req):
    bpy.ops.wm.open_mainfile(filepath=req["blend_path"])
    sc = bpy.context.scene
    ob = bpy.data.objects["FieldLines"]
    ev = ob.evaluated_get(bpy.context.evaluated_depsgraph_get())
    me = ev.to_mesh()  # geometry as rendered: modifiers and transforms applied
    mw = np.array(ev.matrix_world)
    nv = len(me.vertices)
    co, col = np.empty(3 * nv, np.float32), np.empty(4 * nv, np.float32)
    row = np.empty(nv, np.int32)
    me.vertices.foreach_get("co", co)
    me.attributes["point_row"].data.foreach_get("value", row)
    me.color_attributes["line_color"].data.foreach_get("color", col)
    co = co.reshape(-1, 3).astype(float) @ mw[:3, :3].T + mw[:3, 3]
    col = col.reshape(-1, 4)[:, :3].astype(float)
    rows, inv = np.unique(row, return_inverse=True)
    count = np.bincount(inv)
    centre = np.column_stack([np.bincount(inv, co[:, i]) for i in range(3)]) / count[:, None]
    dist = np.linalg.norm(co - centre[inv], axis=1)
    rmin, rmax = np.full(len(rows), np.inf), np.zeros(len(rows))
    np.minimum.at(rmin, inv, dist)
    np.maximum.at(rmax, inv, dist)
    cmin, cmax = np.full((len(rows), 3), np.inf), np.full((len(rows), 3), -np.inf)
    np.minimum.at(cmin, inv, col)
    np.maximum.at(cmax, inv, col)
    links = {}
    for poly in me.polygons:
        key = tuple(sorted({int(row[v]) for v in poly.vertices}))
        if len(key) == 2:
            links[key] = links.get(key, 0) + 1
        elif len(key) > 2:
            raise RuntimeError(f"face joins {len(key)} rings")
    ev.to_mesh_clear()
    data = bpy.data.objects["FieldLineData"].data
    b = np.empty(3 * len(data.vertices), np.float32)
    data.attributes[sc.get("radia_field_key", "B_T")].data.foreach_get("vector", b)

    def look(o):
        bsdf = o.data.materials[0].node_tree.nodes["Principled BSDF"]
        return {"rgb": list(bsdf.inputs["Base Color"].default_value)[:3],
                "alpha": float(bsdf.inputs["Alpha"].default_value)}

    bodies = {o["radia_body"]: {
        "vertices": [list(o.matrix_world @ v.co) for v in o.data.vertices],
        "triangles": [list(p.vertices) for p in o.data.polygons], **look(o)}
        for o in bpy.data.objects if "radia_body" in o}
    surfaces = {}
    for o in bpy.data.objects:
        if "radia_surface" in o:
            c = np.empty(4 * len(o.data.vertices), np.float32)
            o.data.color_attributes["surface_color"].data.foreach_get("color", c)
            surfaces[o["radia_surface"]] = {
                "vertices": [list(o.matrix_world @ v.co) for v in o.data.vertices],
                "triangles": [list(p.vertices) for p in o.data.polygons],
                "color": c.reshape(-1, 4)[:, :3].astype(float).tolist()}
    source = [n.attribute_name for m in ob.data.materials for n in m.node_tree.nodes
              if n.type == "ATTRIBUTE" and any(
                  k.to_node.type == "GAMMA" and any(e.to_socket.name == "Emission Color"
                                                    for e in k.to_node.outputs["Color"].links)
                  for k in n.outputs["Color"].links)]
    return {"blender": bpy.app.version_string, "schema": sc.get("radia_schema"),
            "colormap": sc.get("radia_colormap"), "view_transform": sc.view_settings.view_transform,
            "scale_max": sc.get("scale_max_T"),
            "offset": list(sc["line_offset"]), "closed": [bool(v) for v in sc["line_closed"]],
            "hidden": [o.name for o in bpy.data.objects
                       if o.hide_render and (o.name == "FieldLines" or "radia_body" in o)],
            "color_attribute": source[0] if len(source) == 1 else source,
            "ring_row": rows.tolist(), "ring_centre": centre.tolist(),
            "ring_rmin": rmin.tolist(), "ring_rmax": rmax.tolist(),
            "ring_color": np.stack([cmin, cmax], axis=1).tolist(),
            "links": [[*k, c] for k, c in sorted(links.items())],
            "B": b.astype(float).tolist(), "bodies": bodies, "surfaces": surfaces,
            "field_key": sc.get("radia_field_key", "B_T"),
            "text_objects": [o.name for o in bpy.data.objects if o.type == "FONT" and not o.hide_render],
            "camera": None if sc.camera is None else
            {"location_m": list(sc.camera.matrix_world.translation),
             "forward": list(sc.camera.matrix_world.to_3x3() @ Vector((0, 0, -1))), "lens_mm": sc.camera.data.lens}}


def render_video(req):
    """Text-free frames of a field-line clip, each with its own camera view; sampled frames also saved as .blend."""
    spec = req["spec"]
    _set_luts(req["colormaps"])
    bpy.ops.wm.read_factory_settings(use_empty=True)
    sc = bpy.context.scene
    sc.unit_settings.system = "METRIC"
    world = bpy.data.worlds.new("World")
    sc.world = world
    world.use_nodes = True
    world.node_tree.nodes["Background"].inputs["Color"].default_value = (*spec["background_rgb"], 1)
    cam = bpy.data.objects.new("Camera", bpy.data.cameras.new("Camera"))
    sc.collection.objects.link(cam)
    sc.camera = cam
    cam.data.sensor_fit = "HORIZONTAL"
    sun = bpy.data.objects.new("Key", bpy.data.lights.new("Key", "SUN"))
    sun.data.energy = float(spec["sun_energy"])
    sc.collection.objects.link(sun)

    def view(c):  # the camera of one frame; the key light follows it
        loc, target, up = Vector(c["location_m"]), Vector(c["target_m"]), Vector(c["up"])
        cam.location, cam.rotation_euler = loc, _look_at(target - loc, up)
        cam.data.lens = float(c["lens_mm"])
        dist = (target - loc).length
        cam.data.clip_start, cam.data.clip_end = 1e-3 * dist, 100 * dist
        sun.rotation_euler = _look_at((target - loc).normalized() - up.normalized(), up)
    sc.view_settings.view_transform = "Standard"  # colours carry the field: no filmic tone curve
    r = sc.render
    r.engine = "CYCLES"
    _cycles_device(sc, spec)
    sc.cycles.samples, sc.cycles.seed = int(spec["samples"]), 0
    r.threads_mode, r.threads = "FIXED", int(spec["threads"])
    r.resolution_x, r.resolution_y = spec["resolution"]
    r.resolution_percentage = 100
    if hasattr(r.image_settings, "media_type"):
        r.image_settings.media_type = "IMAGE"
    r.image_settings.file_format = "PNG"
    sc["radia_schema"], sc["radia_colormap"] = req["schema"], spec["colormap"]
    sc["scale_max_T"] = float(req["scale_max"])
    done = []
    for k, path, c in req["frames"]:
        view(c)
        _clear_content()
        pay = json.load(open(path, encoding="utf-8"))
        _add_content(sc, pay, spec)
        sc["radia_source"] = json.dumps(pay["provenance"])
        sc["line_offset"], sc["line_closed"] = pay["offset"], [int(v) for v in pay["closed"]]
        sc["line_seed_index"] = pay["seed_index"]
        if str(k) in req["check_blends"]:
            bpy.ops.wm.save_as_mainfile(filepath=req["check_blends"][str(k)], copy=True)
        r.filepath = str(Path(req["frames_dir"]) / f"{k:04d}.png")
        bpy.ops.render.render(write_still=True)
        done.append(r.filepath)
    return {"frames": done, "blender": bpy.app.version_string}


def build_edit(req):
    """Video Sequencer edit: the rendered frames plus text strips; saves the .blend, then encodes the MP4."""
    bpy.ops.wm.read_factory_settings(use_empty=True)
    sc = bpy.context.scene
    files = req["frame_files"]
    n = len(files)
    r = sc.render
    r.fps, r.fps_base = int(req["fps"]), 1.0
    r.resolution_x, r.resolution_y = req["resolution"]
    r.resolution_percentage = 100
    sc.frame_start, sc.frame_end = 1, n
    sc.view_settings.view_transform = "Standard"
    ed = sc.sequence_editor_create()
    st = ed.strips.new_image("Frames", files[0], 1, 1)
    for f in files[1:]:
        st.elements.append(Path(f).name)
    st.frame_final_duration = n
    font = bpy.data.fonts.load(req["font_path"]) if req.get("font_path") else None
    h = req["resolution"][1]
    for i, t in enumerate(req["text"]):
        end = n - 1 if t["end"] < 0 else t["end"]
        ts = ed.strips.new_effect(t["name"], "TEXT", 2 + i, t["start"] + 1, length=end - t["start"] + 1)
        ts.text = t["body"]
        ts.font_size = float(t["size"]) * h
        ts.location = (float(t["x"]), float(t["y"]))
        ts.anchor_x, ts.anchor_y = "LEFT", "BOTTOM"
        ts.color = tuple(t["rgba"])
        if font is not None:
            ts.font = font
    if hasattr(r.image_settings, "media_type"):
        r.image_settings.media_type = "VIDEO"
    r.image_settings.file_format = "FFMPEG"
    r.ffmpeg.format, r.ffmpeg.codec, r.ffmpeg.constant_rate_factor = "MPEG4", "H264", "HIGH"
    r.threads_mode, r.threads = "FIXED", int(req["threads"])
    r.filepath = req["mp4_path"]
    bpy.ops.wm.save_as_mainfile(filepath=req["edit_path"])
    bpy.ops.render.render(animation=True)
    return {"edit_path": req["edit_path"], "mp4_path": req["mp4_path"], "blender": bpy.app.version_string}


def inspect_edit(req):
    """Reopen the edit .blend and the MP4 and report strips, text and frame counts."""
    bpy.ops.wm.open_mainfile(filepath=req["edit_path"])
    sc = bpy.context.scene
    strips = list(sc.sequence_editor.strips_all)
    images = [s for s in strips if s.type == "IMAGE"]
    texts = [{"name": s.name, "body": s.text, "start": s.frame_final_start - 1, "end": s.frame_final_end - 2,
              "x": float(s.location[0]), "y": float(s.location[1]),
              "size": float(s.font_size) / sc.render.resolution_y, "rgba": list(s.color)}
             for s in strips if s.type == "TEXT"]
    clip = bpy.data.movieclips.load(req["mp4_path"])
    return {"fps": sc.render.fps / sc.render.fps_base, "frame_start": sc.frame_start, "frame_end": sc.frame_end,
            "images": [[e.filename for e in s.elements] for s in images], "texts": texts,
            "mp4_frames": int(clip.frame_duration), "blender": bpy.app.version_string}


def main():
    mode, path = sys.argv[sys.argv.index("--") + 1:]
    req = json.load(open(path, encoding="utf-8"))
    res = {"write": write, "inspect": inspect,
           "write_lines": write_lines, "inspect_lines": inspect_lines, "render_video": render_video,
           "build_edit": build_edit, "inspect_edit": inspect_edit}[mode](req)
    with open(req["result_path"], "w", encoding="utf-8") as f:
        json.dump(res, f)


if __name__ == "__main__":
    main()
