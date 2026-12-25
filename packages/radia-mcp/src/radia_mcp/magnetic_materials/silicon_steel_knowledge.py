"""Silicon steel grade database + handling notes.

Source: public-safe curated corpus (94 MB,
the canonical JFE/Nippon Steel handling handbook).
"""

JIS_GRADES = r"""
# Electrical steel grade naming

## JIS C 2552 and manufacturer grades

JIS C 2552 covers non-oriented steel. Grade 35A300 is 0.35 mm thick
and has maximum loss 3.00 W/kg at 1.5 T and 50 Hz (W15/50).
For the grade examples below, leading digits give thickness in 0.01 mm
and digits after the letters give maximum loss in 0.01 W/kg.

- JFE non-oriented grades include JN, JNE and JNA (W15/50).
- JFE grain-oriented grades include JG (standard), JGH (high induction),
  JGS, JGSD (domains refined by grooves) and JGSE (domain refinement
  sensitive to heat treatment).
- Nippon Steel Z is conventional grain-oriented and ZH is high permeability.
  The grain-oriented grades use loss at 1.7 T and 50 Hz (W17/50).

| Grade | Thickness (mm) | Maximum loss (W/kg) | Rating |
|-------|----------------|---------------------|--------|
| 35JN230 | 0.35 | 2.30 | W15/50 |
| 35JN270 | 0.35 | 2.70 | W15/50 |
| 35JN300 | 0.35 | 3.00 | W15/50 |
| 50JN400 | 0.50 | 4.00 | W15/50 |
| 50JN800 | 0.50 | 8.00 | W15/50 |
| 50JN1300 | 0.50 | 13.00 | W15/50 |
| 23ZH90 | 0.23 | 0.90 | W17/50 |
| 27ZH95 | 0.27 | 0.95 | W17/50 |

## Typical motor / transformer applications

| Application | Recommended grade | Reason |
|-------------|------------------|--------|
| Mass-market induction motor (400 V) | 50JN800, 50JN1300 | Cheap, low-thickness OK |
| Premium / high-efficiency motor | 35JN230, 35JN270 | Lower iron loss |
| Servo / spindle (high-freq PWM) | 35JN230 + amorphous | Multi-material |
| Distribution transformer (50 Hz) | 27ZH95, 30ZH95 (GO) | GO direction-fixed |
| High-frequency reactor (>1 kHz) | 10JNHF600 / amorphous / ferrite | Thin lam or amorphous |
| Switching power supply (>50 kHz) | Ferrite (3F3, N87), nanocrystalline | Iron unsuitable |

## Approximate material constants and loss fit coefficients

| Grade | k_h | n | k_c | k_a | mu_r_max | B_sat |
|-------|-----|---|-----|-----|----------|-------|
| 35JN230 | 0.012 | 1.7 | 4.6e-5 | 1e-4 | ~10000 | 2.05 T |
| 35JN300 | 0.018 | 1.7 | 4.6e-5 | 1.5e-4 | ~9000 | 2.05 T |
| 50JN800 | 0.035 | 1.7 | 1.3e-4 | 2.5e-4 | ~7000 | 2.05 T |
| 50JN1300 | 0.060 | 1.7 | 1.3e-4 | 4e-4 | ~5000 | 2.05 T |
| 23ZH90 (GO) | 0.005 | 1.6 | 2.0e-5 | 4e-5 | ~50000* | 2.03 T |
| 27ZH95 (GO) | 0.005 | 1.6 | 2.8e-5 | 5e-5 | ~45000* | 2.03 T |

(* GO permeability is HIGHLY anisotropic; ~50000 along rolling direction,
~3000 perpendicular.  Use `rad.LinearMaterial([mu_r_par, mu_r_perp], axis)`.)

NOTE: For PRODUCTION analysis, ALWAYS use manufacturer datasheet
constants rather than these approximate values.

## Datasheet sources

- **JFE Steel** (旧 NKK / 川崎製鉄): https://www.jfe-steel.co.jp
- **Nippon Steel** (旧 新日鉄): https://www.nipponsteel.com
- Both publish detailed PDF datasheets with B(H), P(B, f) curves

The lab's reference text `電磁鋼板の磁気特性と取扱方法.pdf` (94 MB)
covers JFE-specific grades and contains the most complete tabulation
for Japan.
"""


HANDLING_NOTES = r"""
# 電磁鋼板 取扱方法 (handling and processing) notes

Source: `public-safe curated corpus`
(JFE / 川崎製鉄 handbook).

## Critical processing effects on iron loss

| Process step | Iron loss change | Notes |
|--------------|-----------------|-------|
| Slitting / shearing | +5 to +30% | Burrs cause local short circuits |
| Stamping | +10 to +40% | Mechanical stress at die edges |
| Compressive stacking | +5 to +15% | Lamination pressure (axial) |
| Welding (lamination ends) | +3 to +10% | Local short circuit |
| Annealing (post-stamp, 800°C N₂) | -20 to -40% | Stress relief |
| Coating (insulation) | +2 to +5% | Surface oxide layer eats Mn |
| Bake-hardening (paint) | +5 to +10% | Reverses some annealing |

## Practical implications for FE analysis

If you use the DATASHEET iron loss in FE, REAL motor iron loss is
typically **30-50% higher** due to:
- Edge effect from punching (untreated)
- Mechanical clamping in motor stack
- Imperfect insulation (eddy current paths between laminations)

## Building factor (BF)

Industry standard correction:
```
P_iron_real = BF * P_iron_datasheet
BF ≈ 1.4 - 1.7  (typical 1.5 for stamped + glued NO)
BF ≈ 1.2 - 1.3  (for laser-cut GO)
```
Use BF in calc_motor_transient.py iron-loss post-process if datasheet
constants are used.

## Anisotropy notes

NO (Non-Oriented) steel: μ_r isotropic within ±5% in rolling vs
transverse direction.  OK to use `LinearMaterial(mu_r)` scalar.

GO (Grain-Oriented) steel: μ_r anisotropic by factor 10-20.  MUST use
`LinearMaterial([mu_r_par, mu_r_perp], axis=rolling_axis)`.  For motor:
GO usually only in transformer or 1D-flux applications.

## Lamination thickness vs frequency

Skin depth in iron at 50 Hz, μ_r=5000, σ=4e6:
δ = sqrt(2/(ωμσ)) ≈ 0.5 mm

At 50 Hz the skin depth is comparable to the 0.35 mm and 0.50 mm
lamination thicknesses. At 500 Hz it is about 0.16 mm, so a 0.35 mm
lamination is about twice the skin depth and eddy effects are significant.

This is why high-frequency motors use thin laminations (0.20 mm or
amorphous foil 25 μm).

## Hollaus MSFEM connection

For 3D analysis of laminated stack:
- Coarse mesh + Hollaus effective material μ_eff(ω) captures
  per-lamination eddy effect without meshing individual sheets
- See MCP: `motor_hollaus_eddy('effective_material')`
- See Radia: `calc_motor_lamination.py` (production)
"""


def get_silicon_steel_knowledge(topic: str = "grades") -> str:
    """Dispatch by topic.

    Topics:
        grades         - JIS and manufacturer grades + material constants
        handling       - Processing effects on iron loss + Building Factor
        all            - Both
    """
    topic = topic.lower().strip()
    if topic in ("grades", "jis", "database"):
        return JIS_GRADES
    if topic in ("handling", "processing", "building_factor", "anisotropy"):
        return HANDLING_NOTES
    if topic == "all":
        return JIS_GRADES + "\n\n" + HANDLING_NOTES
    return (f"Unknown topic '{topic}'. Available: grades, handling, all.")
