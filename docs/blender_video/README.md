# Field-line clips for Blender

Producers for `radia-mcp`'s `blender_field_lines_video`.  Each script computes a field, traces its lines with
`radia.field_lines.trace_field_lines`, writes one `radia.field-lines.v1` HDF5 dataset per frame and a
`clip.json` manifest (`radia.field-lines-video.v1`).  Rendering, the text strips and the MP4 belong to the
tool, which also reopens sampled frames, the edit `.blend` and the MP4 and compares them with the data.

Frames never contain text.  Titles are Video Sequencer text strips in `<stem>_edit.blend`, so the wording can
change and the MP4 can be re-encoded without rendering the frames again.

| Script | Field | Checks in the script |
|---|---|---|
| `bar_magnets_clip.py` | B of two uniformly magnetised blocks (closed form), the right one turning once | none beyond the tracer; the closed form equals `radia.Field` to 4e-15 (checked when the demo was written) |
| `rotating_magnet_copper_clip.py` | B of a cube magnet moving over copper plus Biot-Savart of the A-phi FEM eddy current of `docs/maglev/demos/rotating_magnet_eddy.py`; \|J\| on the plate mid-plane as a surface map | closed-form cube vs `radia.Field` at start-up; linear residual <= 1e-6 every step |
| `microwave_E_lines_clip.py` | Re(E e^{j phase}) in a 2.45 GHz cavity with four waveguide ports, field turned by the port phases | linear residual <= 1e-6 and port inflow = water loss within 1e-6 for each unit solve |
| `clip_data.py` | helpers: body colours, surface maps, E datasets, manifest | |

Reduced runs (a few frames, coarse mesh, few seeds) check that the datasets and manifest are written:

```
python bar_magnets_clip.py OUT --frames 3 --seeds 2
python rotating_magnet_copper_clip.py OUT --frames 3 --maxh 0.001 --seeds 2 --grid 21
python microwave_E_lines_clip.py OUT --frames 3 --maxh 0.05 --order 1 --seeds 2 2 2
```

then call `blender_field_lines_video(OUT/clip.json, OUT/video)`.  Full clips use the defaults and
`--workers` (at most 6 processes, one thread each).

Known limits: the microwave field is not mesh-converged in the water (order 2 at 20 mm), so lines stop at the
water and plate and the clip is an illustration; colours are |B| or |E| on a fixed scale for the clip, not a
validation.  The copper clip lumps the eddy current to one point per element, so B_eddy is not accurate
inside the plate.
