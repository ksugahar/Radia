# Kelvin Transformation Helper API: Design Plan

A staged plan for refactoring the former A-formulation Kelvin validation
notes into a
reusable helper API in `src/radia/kelvin_*.py`. The standalone scripts were
removed from `examples`; recover old scratch sources from git history only if a
forensic comparison is needed. Now that the
1-form A and 2-form B pullbacks have been derived and unit-tested
(`pullback_derivation_3D.md`, `tests/test_kelvin_source.py`), the math
foundation is solid enough to design a general-purpose API on top.

## 0. Goals

- Make the Sugahara two-sphere Kelvin pattern a **one-line geometry
  helper** instead of 50 lines of OCC + periodic-BC bookkeeping.
- Provide a **single source of truth** for the Kelvin nu modulation,
  the A_s pullback, and the L extraction.
- Allow **arbitrary external sources** (Radia ArcCurrent, BoxCurrent,
  RacetrackCoil, CoilBuilder filaments, ...) via a uniform interface.
- Make the validation harness represented by the retired
  `validate_radia_HB_kelvin.py` pattern reproducible through maintained
  `radia.kelvin_source` APIs and `validation_test/kelvin_source/`, so any
  new source type can self-check without restoring old example scripts.

## 1. Layered architecture

```
+---------------------------------------------------------------+
|  L4  validation harness                                       |
|       CompareAgainstRadiaSelfInductance(...)              |
+---------------------------------------------------------------+
|  L3  FEM drivers                                              |
|       SolveFullVectorPotentialKelvin(geo, J_source_cf, ...)              |
|       SolveReducedVectorPotentialKelvin(geo, A_s_factory, ...)           |
+---------------------------------------------------------------+
|  L2  field / material CFs (mesh-aware)                        |
|       MakeKelvinReluctivityCoefficientFunction(mesh, R_K, offset, ...)               |
|       BuildKelvinMappedVectorPotentialCoefficientFunction(mesh, A_phys_factory, ...)     |
|       make_kelvin_aware_J_source_cf(...) -- if needed         |
+---------------------------------------------------------------+
|  L1  geometry helpers (OCC + periodic BC)                     |
|       AddKelvinExteriorDomain(inner_shape, offset, R, ...) |
|       split_into_air_kelvin_materials(...)                    |
+---------------------------------------------------------------+
|  L0  math primitives  (DONE 2026-04-15)                       |
|       KelvinMapThreeDimensional, KelvinPullbackVector,                  |
|       KelvinPullbackFluxDensityPseudovector,                         |
|       BiotSavartVectorPotentialAtPoints, ...                            |
+---------------------------------------------------------------+
```

## 2. Layer-by-layer specification

### L1 -- geometry helpers (`src/radia/kelvin_geometry.py`, new)

```python
def AddKelvinExteriorDomain(
        inner_shape,            # OCC TopoDS_Shape: physical inner part
        offset,                 # (3,) Kelvin exterior sphere center
        R_K,                    # Kelvin sphere radius
        inner_kelvin_face_name="kelvin_int",
        outer_kelvin_face_name="kelvin_ext",
        kelvin_mat="kelvin",
        gnd_vertex_name="GND",
        outer_maxh_factor=2.0):
    """Glue inner_shape with an offset Kelvin sphere, identify the
    inner sphere boundary with the outer Kelvin sphere boundary via a
    periodic BC, attach a GND vertex at the Kelvin center.

    Returns the assembled OCC compound and a small dict with the named
    sub-shapes (for the caller to feed to GenerateMesh)."""
```

Encapsulates the former classic-demo boilerplate from
`Coil_3D_A_HCurl_with_Kelvin.py`. A single call replaces
~50 lines of Glue + Identify + GND-vertex logic.

### L2 -- mesh-aware coefficient functions (`src/radia/kelvin_material.py`,
              `src/radia/kelvin_source.py` extended)

```python
def MakeKelvinReluctivityCoefficientFunction(mesh, R_K, offset, nu_0, kelvin_mats=("kelvin",)):
    """Return an NGSolve CF nu(r) modulated in Kelvin material.

    Canonical Nagamine CEFC 2026 / Sugahara 2022 convention:
        nu_kelvin = (rho'/R)^2 * nu_0   (3D spherical conformal)
    Derived from pullback of 1-form basis + bilinear energy functional.
    See docs/kelvin/CONVENTION.md.
    """

def BuildKelvinMappedVectorPotentialCoefficientFunction(
        mesh, A_phys_factory, R_K, offset,
        kelvin_mats=("kelvin",)):
    """A_phys_factory(x_cf, y_cf, z_cf) -> vector CF for A in PHYSICAL
    coordinates. This helper returns a vector CF that evaluates:

      - in non-Kelvin material: A_phys_factory(x, y, z)
      - in 'kelvin' material:   A_phys_factory(kel_x, kel_y, kel_z)
                                 then 1-form pullback applied:
                                   A_comp = (R/rho')^2 * H * A_phys

    The pullback is the formula derived and unit-tested 2026-04-15
    (KelvinPullbackVector). The Householder reflection is included.

    Per-component MaterialCF switching is built-in.
    """
```

### L3 -- FEM drivers (`src/radia/kelvin_solver.py`, new)

```python
def SolveFullVectorPotentialKelvin(
        mesh, J_source_cf,
        R_K, offset, nu_0=NU_0,
        order=1, dirichlet_bbnd="GND",
        gauge_eps=1e-6,
        convention="sugahara"):
    """Full-A 3D HCurl FEM with Sugahara Kelvin convention.

    Solves curl(nu_kelvin curl A) = J in computational coords. Returns
    (gfu, fes, nu_cf) for downstream postprocessing.
    """

def SolveReducedVectorPotentialKelvin(
        mesh, A_s_cf,
        R_K, offset, nu_0=NU_0,
        order=1, dirichlet_bbnd="GND",
        gauge_eps=1e-6,
        convention="sugahara"):
    """Reduced-A 3D HCurl FEM with external A_s source.

    Source term: -int (nu_kelvin - nu_0) curl(A_s_cf) . curl(v) dV
                  over Kelvin material only (zero elsewhere).
    """
```

### L4 -- validation harness (`src/radia/kelvin_validate.py`, new)

```python
def CompareAgainstRadiaSelfInductance(
        radia_obj_handle,                 # radia.ArcCurrent / BoxCurrent / ...
        coil_label="coil",                # mesh material containing coil
        kelvin_offset=(0.15, 0, 0),
        kelvin_R=0.06,
        outer_maxh=12e-3,
        coil_maxh=3e-3,
        order=1,
        I_total=1.0,
        verbose=True):
    """Build inner sphere + Kelvin exterior, FEM solve volume-J, report

      L_FEM      (from int 0.5 nu |curl A|^2 dV)
      L_Radia    (from rad J.A volume integral via fine quadrature)
      diff       (rel error)

    Acts as the canonical end-to-end validation that the Kelvin
    convention + FEM setup reproduces a Radia analytical reference.
    """
```

## 3. Key design decisions

### 3.1 nu convention choice

Until the open question (pullback_derivation_3D.md sec 8) is resolved,
expose `convention="sugahara"` (matches working code) as default with
`"energy_invariant"` as opt-in for derivation-driven research.

### 3.2 Material naming convention

Standardize on the substrings:
- `"air"` for inner physical air
- `"coil"` for current-carrying region (volume-J source case)
- `"kelvin"` for the Kelvin exterior domain
- `"GND"` for the Dirichlet vertex at infinity image

Substring-match (case-insensitive) so `"kelvin_outer"`,
`"air_inner"`, etc. also work.

### 3.3 1-form pullback default

Always use the full Phase 2 pullback (with Householder reflection),
not the scalar approximation. Empirically the scalar form gave a
debugging detour 2026-04-15.

### 3.4 Compatibility with existing examples

The new helpers MUST preserve the capability formerly demonstrated by these
retired sources:
- archived `Coil_3D_A_HCurl_with_Kelvin.py` (full-A volume-J baseline)
- retired `validate_radia_HB_kelvin.py` pattern (reduced-A external A_s)
- archived `Coil_3D_A_HCurl_PEEC_source.py` (filament A_s when filament dev
  matures)

into <50 lines each, using the layered API.

## 4. Milestones

### M1 -- L1 + L2 helpers (~ 1 day)
- `src/radia/kelvin_geometry.py` with `AddKelvinExteriorDomain`
- `src/radia/kelvin_material.py` with `MakeKelvinReluctivityCoefficientFunction`
- Extend `src/radia/kelvin_source.py` with
  `BuildKelvinMappedVectorPotentialCoefficientFunction`
- Smoke test: rebuild the archived `Coil_3D_A_HCurl_with_Kelvin.py` baseline
  geometry via the helpers, verify mesh statistics match.

### M2 -- L3 FEM drivers (~ 1 day)
- `src/radia/kelvin_solver.py` with the two solve functions
- Refactor the archived `Coil_3D_A_HCurl_with_Kelvin.py` pattern to use the driver:
  call must reproduce L = 89.44 nH within 0.1%.
- Refactor the retired `validate_radia_HB_kelvin.py` pattern similarly,
  backed by `validation_test/kelvin_source/` rather than an example copy.

### M3 -- L4 validation harness (~ 1 day)
- `src/radia/kelvin_validate.py` with
  `CompareAgainstRadiaSelfInductance`
- Standalone smoke script that runs the comparison on
  `radia.ArcCurrent` (square section), `radia.RacetrackCoil`, and
  `radia.BoxCurrent`. Each must achieve a documented FEM/Radia
  agreement target (e.g. <2% on the medium mesh).

### M4 -- documentation + porting (~ 1-2 days)
- Add a tutorial under `docs/kelvin/` rather than reintroducing standalone
  Python under `examples/`.
- Port one IH example to use the new helpers end-to-end
- Update MCP `kelvin_knowledge.py` with the new API surface

## 5. Open questions to resolve before finalizing

1. **[RESOLVED 2026-04-16]** nu_kelvin convention: Nagamine CEFC 2026
   (with Sugahara as co-author) gives the rigorous pullback + bilinear
   energy functional derivation `nu' = (rho'/R)^2 * nu_0` and validates
   it numerically (+0.33% on a toroidal loop). See CONVENTION.md and
   pullback_derivation_3D.md §8. The API exposes only this canonical
   convention. Earlier empirical A/B result favoring `(R/rho')^2`
   (test_nu_convention.py) was due to FEM setup (GND / gauge) issues
   that merit separate debugging, not a different convention.
2. **2D axisymmetric variant**: Z-offset Kelvin (different topology)
   is a 3D spherical Kelvin viewed in the meridional plane, so the
   3D factor `(rho'/R)^2` applies. 2D cylindrical Kelvin (Nagamine
   §II.B) is non-conformal: `nu' = diag(1,1,(rho'/R)^4) nu`.
3. **Multiple Kelvin centers**: for very large coils where one
   Kelvin sphere is too small, would multiple stitched Kelvin
   spheres be useful? Out of scope for M1-M4.

## 6. Order of operations (suggested)

1. Convention question resolved (see #5.1 above). No further derivation
   required; use Nagamine CEFC 2026 canonical.
2. Implement M1 (geometry + material).
3. Implement M2 (FEM drivers), refactor the existing two scripts as
   the canonical regression tests.
4. Implement M3 (validation harness), use it in CI.
5. M4 docs + porting.

The math foundation (L0) is already in place and unit-tested.
