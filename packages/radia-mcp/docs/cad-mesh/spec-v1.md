# CAD mesh format 1.0.0

A folder contains a UTF-8 `model.json`, an optional `mesh.npz`, and the STEP files listed in `shapes`. The format identifier is `cad-mesh/1.0.0`. JSON numbers must be finite. Duplicate JSON keys are invalid. Mesh and shape hashes use SHA-256 over the file bytes.

| Root key | Type and meaning |
| --- | --- |
| `format` | String format identifier |
| `recipe` | Object or null. `plan` is a build plan object and `values` optionally supplies variable overrides. Lengths in the plan are in mm. |
| `mesh` | Object or null. `sha256` is a hexadecimal digest, `unit` a length unit, and `dimension` the integer 2 or 3. |
| `shapes` | Array of objects with `file` (local filename), `unit` (length unit), `sha256` (hexadecimal digest), and `kind` (file suffix in lowercase, when present). |
| `regions`, `faces`, `edges`, `nodes`, `interfaces` | Objects mapping names to records. |
| `mesh_request` | Object or null. `size_m` is a positive length in m, `regions` and `faces` map existing names to positive lengths in m, and `order` is an optional element-order integer (1 or 2). |
| `periodic` | Array of mappings from one named face to another. |
| `coils` | Object mapping names to winding records. |

Length units are `m`, `cm`, `mm`, `um` and `inch`.

## Mesh tables

`points` has shape N × 3 with finite floating-point coordinates in the declared unit. Each element array is named by its shape and node count and holds zero-based integer point indices. Each row has one associated integer identifier in the `_region`, `_face` or `_edge` array. Regions use positive identifiers. In 2-D, area elements are regions and line elements are edges.

| Element | First and second order | Midside edges in node order |
| --- | --- | --- |
| Line | line2, line3 | 01 |
| Triangle | tri3, tri6 | 01 02 12 |
| Quadrilateral | quad4, quad8 | 01 12 03 23 |
| Tetrahedron | tet4, tet10 | 01 02 12 03 13 23 |
| Pyramid | pyramid5, pyramid13 | 01 12 03 23 04 14 24 34 |
| Prism | prism6, prism15 | 01 02 12 03 14 34 25 35 45 |
| Hexahedron | hex8, hex20 | 01 12 03 23 04 15 45 26 56 37 47 67 |

Corner indices precede midside indices. A quadrilateral goes around the perimeter. The pyramid has base 0–3 and apex 4. The prism pairs 0–2 with 3–5 and the hexahedron pairs 0–3 with 4–7. Volume orientation must give positive volume. Each `interface6`, `interface12`, `interface8` or `interface16` row holds a tri3, tri6, quad4 or quad8 side followed by its coincident opposite side in matching node order. Optional `_interface` tables associate rows with interface names. `periodic_pairs` is an N × 2 array of point indices and `periodic_entry` associates each row with a zero-based index into `periodic`.

## Winding geometry

`start_mm` is a three-coordinate point in mm. Each `path` entry is either a straight segment with `to_mm` or an arc with `center_mm` and signed `angle_deg` about the unit vector `up`. A circular loop is one full arc of 360 degrees in either direction. A path must close in one plane, with matching tangents at joins. The rectangular section has positive `width_mm` across the path and positive `height_mm` along `up`. `turns` is positive and dimensionless. Positive `current_A` flows along the path and is measured in amperes per turn. `region` optionally identifies the single region occupied by the coil. `origin` describes how the coil name was assigned.

## Limits

Bulges between coil samples can escape detection. Overlapping near sides can pass mesh checks; STEP checks refuse them. Corners hidden in extremely small bevels can pass. Layers thinner than 1e-5 of the model size can require a smaller tolerance in metres. Recipe checks can miss overlaps narrower than 0.002 mm. With meshed air, a face can require a region selector. The end of a row removed cannot be told from the row moved. A simultaneous mirror and shape change can prevent name transfer.

Second-order overturning can be reported when the element still has positive total volume. ModelIR mesh transfer refuses second-order and interface elements. ModelIR owns materials, boundary conditions, sources and studies and refers to CAD mesh names. Coil source transfer compares turns and current at relative tolerance 1e-12. Zero is a stated value and null is absent. Omit the existing record when no winding was stated.

The Cubit journal resets the open model. The caller owns that session. Import and journal tests exercise a stand-in for the Cubit interface.


## Name records and selectors

Names are nonempty printable strings without leading or trailing spaces. Quotes,
backslashes, braces, number signs, and semicolons are forbidden. Shape filenames
are single path components and cannot contain Windows-reserved characters or
use reserved device names, trailing dots or spaces, or the two format filenames.

A name record's `origin` is `person`, `recipe`, or `auto`. Its `mesh` is an
array of integer identifiers in the corresponding mesh table, or null when there
is no mesh. Nodes refer to point indices. `cad_volume_m3` and `mesh_volume_m3`
belong to regions only and are positive numbers in cubic metres or null.

A region may use `point`, a three-coordinate location in recipe millimetres
whose components are numbers or recipe expressions, or `point_m`, three
numbers in metres. With a `feature` ID and a zero-based integer `copy`, the
recipe point follows that feature's pattern transform. The two keys go together
and need `point`.

A region or face can have a `find` object; null is the same as leaving it out. `by` chooses `shape`, `recipe`,
or `outer`. A shape selector uses the filename in `shape` and a nonempty
array of integer zero-based `bodies` or `faces` indices. A face selector can restrict the
selection with the string `region`. Recipe selectors can use `outer: true`,
`plane` (Top, Front, or Right) with an optional millimetre `offset` number or
expression, or a `feature` ID and `side` (start, end, or side). Optional
`shape`, `edge`, and `copy` are zero-based integer indices. Boolean `all`
allows matching faces across bodies. The 2-D form names regions, edges, and
nodes by number and has no face selectors, named periodic faces, or volumes.

All keys of the chosen selector are required except those marked optional, and
only they are allowed. Every other key, and every
value of another type, makes the document invalid.

| Selector | Keys besides `by` | Face may add `region` |
| --- | --- | --- |
| region, `by: shape` | `shape`, `bodies` | |
| face, `by: shape` | `shape`, `faces` | yes |
| face, `by: outer` | | yes |
| face, `by: recipe`, outer surface | `outer` (true) | yes |
| face, `by: recipe`, plane | `plane`, optional `offset` | yes |
| face, `by: recipe`, feature | `feature`, `side`, optional `shape`, `edge`, `copy`, `all` | yes |

Each periodic record names distinct existing faces in `from` and `to`.
Use either `shift_m` (three numbers in metres) or `axis` (three numbers
specifying a direction) and `angle_deg` (signed degrees), optionally with
`axis_point_m` (three numbers in metres).

## JSON field sets

Unknown fields in these records are refused. Recipe plan and variable objects
follow the build plan grammar. Named tables use the names as object keys.
The selector table above gives the fields of `find`.

| Record | Fields |
| --- | --- |
| `root` | `format`, `recipe`, `mesh`, `mesh_request`, `regions`, `faces`, `edges`, `nodes`, `interfaces`, `coils`, `shapes`, `periodic` |
| `recipe` | `plan`, `values` |
| `mesh` | `dimension`, `sha256`, `unit` |
| `shape` | `file`, `kind`, `sha256`, `unit` |
| `regions` | `cad_volume_m3`, `copy`, `feature`, `find`, `mesh`, `mesh_volume_m3`, `origin`, `point`, `point_m` |
| `faces` | `find`, `mesh`, `origin` |
| `edges` | `mesh`, `origin` |
| `nodes` | `mesh`, `origin` |
| `interfaces` | `mesh`, `origin` |
| `mesh_request` | `faces`, `order`, `regions`, `size_m` |
| `periodic` | `angle_deg`, `axis`, `axis_point_m`, `from`, `shift_m`, `to` |
| `coil` | `origin`, `turns`, `current_A`, `up`, `width_mm`, `height_mm`, `start_mm`, `path`, `region` |
| `segment` | `to_mm` |
| `arc` | `center_mm`, `angle_deg` |
