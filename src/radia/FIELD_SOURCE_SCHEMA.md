# Classic field source schema version 1

Use `radia.ExportFieldSources(obj)` to capture the current state of a classic
source. `snapshot.Evaluate("BH", points)` accepts positions in metres and
returns B in tesla and H in amperes per metre. It follows the classic Field
shape conventions, including component selectors such as `"BzHx"`.

`snapshot.Buffers` returns a dictionary of read-only contiguous NumPy arrays
that carry their own backing storage. Every row and index is zero-based.
Capture again after solving, changing a current, editing a compound, or
changing a transform.

| Buffer | Type and row layout |
| --- | --- |
| `nodes` | int64: kind, source row, parent node (-1 at root), first transform row, transform count |
| `transforms` | float64: forward 3×3 matrix, inverse 3×3 matrix, translation (m), field sign, determinant |
| `multiplicities` | int64: one value per transform row |
| `hexahedra` | float64: centre (m), M (A/m), six face charges (A/m), six quadrilateral vertex lists (m) |
| `filaments` | float64: start and end (m), current (A), length (m), native frame in transform row format |
| `current_blocks` | float64: centre and dimensions (m), J (A/m²) |
| `arcs` | float64: centre (m), two radii (m), two angles (rad), height (m), azimuthal J (A/m²) |
| `arc_accuracy` | float64: relative tolerance, absolute scale, thin-section ratio |
| `instance_nodes` | int64: leaf node index per composed instance |
| `instance_transforms` | float64: composed transform rows |
| `length_repair` | float64: absolute (m), relative, zero (m), enabled (0 or 1) |

Matrices are row-major. Node kinds are group (0), hexahedron (1), filament
(2), current block (3), and arc (4). Children appear in original accumulator
order. The exact evaluator replays the per-node transforms and preserves the
accumulation order of the classic evaluator. A multiplicity of one applies the
transform once. A greater multiplicity includes the identity and successive
powers. The composed instance rows are provided for consumers that can accept
the rounding of precomposed transforms. Composed rows exclude the native
filament frame, which belongs to the filament row.

The arc accuracy constants that govern B/H are fixed by schema version 1
and defined in the SDK's `rad_arc_section.h`. Legacy sector-count settings
apply to arc potentials. The B/H evaluator does not use them.

Supported leaves are magnetized hexahedra and boxes, constant-J rectangular
blocks, full and partial circular arcs, and straight current filaments.
Polylines and racetracks are exported as compounds of these leaves.
Unsupported leaves raise a `ValueError` with a path formed from child
ordinals, for example `root/0/1`.
