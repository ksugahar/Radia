# Radia Background Field Docs

This directory contains the result-bearing docs layer and notebook-coupled helper
scripts demonstrating how to use Python callback functions as background
magnetic fields in Radia simulations using `rad.BackgroundField()`.

## Overview

Radia's `BackgroundField` function allows you to define arbitrary background magnetic fields using Python callback functions. This enables:
- Integration of analytically defined fields (quadrupole, sextupole, etc.)
- Coupling with external field solvers
- Custom field distributions for specific applications

## Files

### Example Scripts

#### 1. **quadrupole_analytical.py**
   - Simple quadrupole background field example with mesh-backed linear soft iron
   - Tests B→H conversion and solver convergence with background fields
   - Verifies B/H = μ₀ at multiple far-field points

#### 2. **sphere_in_quadrupole.py**
   - Analytical solution comparison for magnetizable cube in quadrupole field
   - Uses a structured Netgen mesh with `radia.SoftIron`
   - Evaluates 11 test points at distances 20-100 mm
   - Includes error statistics grouped by distance

#### 3. **permeability_comparison.py**
   - Compares accuracy across different permeability values
   - Tests with μᵣ = 10, 100, 1000 using mesh-backed linear material
   - 11 test points per permeability value
   - Demonstrates accuracy across a wide permeability range


A callback can return a sequence or array of three finite real B components, or a dictionary containing `"B"` and optionally `"A"`. Supply A in tesla-metres if the calculation requests vector potential. Magnetic scalar potential is unavailable. Callback exceptions and invalid results stop the evaluation or solve.

## Quick Start

### Using Callback Function for Background Field

```python
import radia
import ngsolve as ng
import numpy as np
from ngsolve.meshes import MakeStructured3DMesh

# Radia always uses meters

# Define background field function
def quadrupole_field(pos):
	"""
	Quadrupole field: B = g*(y*ex + x*ey)

	Args:
		pos: [x, y, z] in meters (Radia always uses meters)

	Returns:
		[Bx, By, Bz] in Tesla
	"""
	x, y, z = pos
	g = 10.0  # Gradient in T/m
	Bx = g * y
	By = g * x
	Bz = 0.0
	return [Bx, By, Bz]

# Create background field source
background = radia.BackgroundField(quadrupole_field)

# Create mesh-backed soft iron through the current HDiv-VIM intent API
mm = 1e-3
cube_mesh = MakeStructured3DMesh(
    hexes=True, nx=2, ny=2, nz=2,
    mapping=lambda x, y, z: (10 * mm * (x - 0.5), 10 * mm * (y - 0.5), 10 * mm * (z - 0.5)),
)
cube = radia.SoftIron(cube_mesh, mu_r=1000.0)

# Combine with background field

# Solve through the NGSolve-backed HDiv-VIM route
with ng.TaskManager():
    radia.Solve(cube, sources=[background])

# Evaluate total field (object + background)
B_total = radia.Field(cube, 'b', [20*mm, 0, 0])
```

## Background Field Function Requirements

### Function Signature

```python
def my_field(pos):
	"""
	Args:
		pos: [x, y, z] in meters (Radia always uses meters)

	Returns:
		[Bx, By, Bz] in Tesla
	"""
	x, y, z = pos
	# ... compute field ...
	return [Bx, By, Bz]
```

### Important Notes

1. **Units**:
   - Input position units are always in meters (Radia always uses meters)
   - Output: **Magnetic flux density B in Tesla**
   - Internal conversion: Radia automatically converts B→H using H = B/μ₀

2. **Return Type**:
   - Must return a list or tuple of 3 numbers: `[Bx, By, Bz]`
   - Alternative: Return dict `{'B': [Bx, By, Bz], 'A': [Ax, Ay, Az]}` for both B and vector potential A

3. **Physical Quantities**:
   - **B field (Tesla)**: Magnetic flux density - what the callback returns
   - **H field (A/m)**: Magnetic field intensity - automatically computed as H = B/μ₀
   - **μ₀ = 1.25663706212×10⁻⁶ T/(A/m)**: Permeability of free space
   - Conversion factor: 1/μ₀ = 795774.715459 (A/m)/T

4. **Thread Safety**:
   - Function will be called multiple times during field computation
   - Should be stateless or thread-safe

## Common Background Field Types

All examples below use positions in meters (Radia always uses meters).

### Uniform Field

```python
def uniform_field(pos):
	return [0.0, 1.0, 0.0]  # 1 T in Y direction
```

### Gradient Field (Dipole-like)

```python
def gradient_field(pos):
	x, y, z = pos  # meters
	g = 10.0  # T/m
	# div(B) = ∂(gz)/∂x + ∂(0)/∂y + ∂(-gx)/∂z = 0 + 0 + 0 = 0
	return [g * z, 0.0, -g * x]
```

### Quadrupole Field

```python
def quadrupole_field(pos):
	x, y, z = pos  # meters
	g = 10.0  # T/m
	return [g * y, g * x, 0.0]
```

### Sextupole Field

```python
def sextupole_field(pos):
	x, y, z = pos  # meters
	k = 100.0  # T/m^2
	Bx = k * x * y
	By = k / 2.0 * (x**2 - y**2)
	return [Bx, By, 0.0]
```

## Limitations and Notes

1. **Binary Serialization**: `radia.DumpBin`/`radia.Parse` not supported for callback functions
2. **B→H Conversion**: Callback returns B (Tesla), Radia automatically converts to H = B/μ₀
   - Verified working for standalone background field sources
   - Test scripts validate this conversion
3. **Stray Fields**: A magnetized object produces stray fields that extend beyond its surface.
   When comparing with analytical background fields, test points should be placed far from
   the object to minimize the stray field contribution.

## Comparison with NGSolve Integration

| Feature | Background Field (this folder) | NGSolve Integration |
|---------|-------------------------------|---------------------|
| Direction | Python → Radia | Radia → NGSolve |
| Use Case | Add external fields to Radia | Use Radia fields in NGSolve FEM |
| Function | `radia.BackgroundField()` | `radia.FieldCoefficient()` |
| Input | Python callback | Radia object |
| Output | Radia field source | NGSolve CoefficientFunction |
| Location | `docs/background_fields/` | `validation_test/ngsolve_integration/` |

## Requirements

- Python 3.8+
- Radia and its supported NGSolve runtime
- NumPy

## References

- Result-saved notebook: `docs/background_fields/background_fields.ipynb`
- Saved demonstration results: `docs/background_fields/background_fields.ipynb`
- Radia to NGSolve examples: `validation_test/ngsolve_integration/`
