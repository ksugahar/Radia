# ModelIR

See the [ModelIR v1 specification](modelir/spec-v1.md) for the versioned wire format.

ModelIR describes a simulation model and its mesh bindings in OpenUSD.
The Python dataclasses also support exchanging model metadata as dictionaries.

Install `radia-mcp[modelir]` for USD stage I/O. Set stage metres-per-unit to
1 and use the units documented on each schema attribute. For example,
B–H curves use A/m for field strength and T for flux density.

## Model and mesh

- `ModelNameAPI` — Model identity.
- `ModelSpaceAPI` — Dimensionality and model frame.
- `CoordinateSystemAPI` — Local coordinate axes.
- `FrameMotionAPI` — Moving frame and reference motion.
- `GeometryBindingAPI` — Geometry and mesh entity links.
- `GeometryAssetAPI` — External geometry references and provenance.
- `RegionAPI` — Physical subdomains and assignments.
- `SupportDescriptorAPI` — Geometric selection descriptors.
- `EdgeMeshSizeAPI` — Edge-local mesh sizing.
- `HigherOrderConnectivityAPI` — Higher-order mesh connectivity.

## Quantities and materials

- `PhysicalQuantityAPI` — Physical quantity identifiers and units.
- `MaterialAPI` — General material properties.
- `MagneticMaterialAPI` — Magnetic constitutive data.
- `BHCurveAPI` — Tabulated magnetic field and flux density.
- `PermanentMagnetAPI` — Permanent magnet data.
- `DielectricAPI` — Dielectric properties.
- `ElasticMaterialAPI` — Elastic constitutive data.
- `PiezoelectricAPI` — Piezoelectric coupling.
- `AcousticFluidAPI` — Acoustic fluid properties.
- `PropertyTableAPI` — Tabulated physical dependencies.
- `LinearizedResistivityAPI` — Linearized temperature dependence of resistivity.
- `MaterialOverrideAPI` — Local material overrides.

## Excitation and analysis

- `FieldAPI` — Physical field definitions.
- `SourceAPI` — Excitation declarations.
- `DistributedSourceAPI` — Spatially distributed excitation.
- `CoilAPI` — Coil geometry and excitation.
- `WindingAPI` — Coil groupings and connections.
- `CircuitBranchAPI` — Electrical branch connections.
- `MotorAPI` — Machine topology and operating data.
- `BoundaryConditionAPI` — Boundary conditions including periodic relationships.
- `PortAPI` — Terminal and waveguide ports.
- `ContactAPI` — Contact pairs and properties.
- `CouplingAPI` — Coupled physical fields.
- `InitialConditionAPI` — Initial values.
- `TimeFunctionAPI` — Time-varying model inputs.
- `StudyAPI` — Analysis settings and steps.
- `OutputAPI` — Requested results and evaluation locations.

## Read and write a stage

Importing `usd_io` registers the schema APIs. Author and read their attributes
through OpenUSD.

```python
from pxr import Usd, UsdGeom
from radia_mcp.modelir import usd_io

stage = Usd.Stage.CreateNew("model.usda")
UsdGeom.SetStageMetersPerUnit(stage, 1.0)
boundary = stage.DefinePrim("/Boundary")
assert boundary.ApplyAPI("BoundaryConditionAPI")
boundary.GetAttribute("boundary:pressure").Set(3.0)
stage.GetRootLayer().Save()

reopened = Usd.Stage.Open("model.usda")
assert reopened.GetPrimAtPath("/Boundary").GetAttribute("boundary:pressure").Get() == 3.0
```

Use `usd_io.write_observations` and `read_observations` for observations and
`define_quadratic_mesh` and `quadratic_connectivity` for higher-order
connectivity. The `materials` module checks axes, reports completeness and
validates material inputs. Use `face_to_node.project_face_constants` to
project constant face values to nodes with geometric measure weights.

## Shared-mesh workflow

Bind one mesh to one ModelIR description and give both to each solver.
Compare results on the shared mesh using the same physical inputs and output
sampling. Check mesh convergence before using a computed value as a reference.

### Mechanical pressure

For outward unit normal n, traction is −p n in Pa. Positive pressure
compresses the body. Interpolate spatial pressure before applying the normal.

```pycon
>>> def traction(p, normal):
...     return tuple(-p * component for component in normal)
>>> traction(6 * 0.5, (0, 0, 1))
(-0.0, -0.0, -3.0)
>>> traction(-6, (0, 0, 1))
(0, 0, 6)

```

### Natural convection and acoustic data

Natural-plate flux scales as the temperature difference to the five-fourths
power above ambient. A signed continuation below ambient is a modeling
assumption.

```pycon
>>> def plate_flux(T, Ta, C, L):
...     delta = T - Ta
...     return 2.51 * C * (abs(delta) / L)**0.25 * delta
>>> [round(plate_flux(T, 2, 1, 1), 2) for T in (3, 2, 1)]
[2.51, 0.0, -2.51]

```

`sound_hard` means zero normal acceleration. An unsigned normal particle
velocity magnitude conveys neither sign nor phase.
