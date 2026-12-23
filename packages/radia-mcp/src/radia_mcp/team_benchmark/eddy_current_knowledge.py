"""TEAM eddy current problems: 1a, 1b, 2, 3, 4, 5, 7, 9, 21, 24."""

OVERVIEW = r"""
# TEAM eddy current problems summary

| # | Name | Eddy class | Lab use |
|---|------|------------|---------|
| 1a, 1b | FELIX Long Cylinder | 3D transient | early benchmark |
| 2 | Infinitely Long Cylinder | harmonic, analytic | quick validation |
| 3 | Bath Plate with 2 Holes | harmonic, multiply-connected | A-V Biro-Preis test |
| 4 | FELIX Brick | 3D transient | step response |
| 5 | Bath Cube | 3D + open BC | Kelvin transform test |
| **7** | Asymmetrical Conductor w/ Hole ★ | 3D harmonic | ★ most cited |
| 9 | Velocity Effects | moving conductor | v × B term |
| 21 | Family (Stray Field) | 漂遊磁界 | TEAM 21 series |
| 24 | Nonlinear Time-Transient Test Rig | transient + nonlinear | rig hardware ref |

★ = THE standard 3D harmonic eddy current benchmark.
"""


PROBLEM_07 = r"""
# TEAM Problem 7 — Asymmetrical Conductor with a Hole (★ canonical 3D eddy)

## Geometry

A thick aluminum plate with an OFF-CENTER square hole, excited by
a sinusoidal coil current above the plate. Origin: a plate corner, z = 0
at the bottom of the plate.

```
Plate: 294 x 294 x 19 mm, sigma = 3.526e7 S/m (aluminum)
Hole:  108 x 108 mm, through, x and y = 18..126 mm
Coil:  racetrack, 200 x 200 mm outside, 150 x 150 mm inside (25 mm wide),
       100 mm high; x = 94..294, y = 0..200, z = 49..149 mm;
       corner radii 50 mm outside, 25 mm inside; 2742 ampere-turns
Gap:   30 mm between plate top (z = 19 mm) and coil
Freq:  50 Hz and 200 Hz (skin depth 12 mm and 6 mm)
```

## Measured data

- Bz [G] on y = 72 mm and y = 144 mm, both at z = 34 mm, x = 0..288 mm
- Jy [1e6 A/m2] on y = 72 mm on the two plate surfaces, z = 19 and z = 0 mm
- Each at omega t = 0 (coil current at its maximum) and 90 degrees

★ Check the surface before comparing Jy: in the distributed PDF the table
labelled z = 0 holds the LARGER values (200 Hz, x = 126 mm: 4.163 and -2.328,
against 1.401 and -1.304 in the table labelled z = 19). The coil is above the
plate and the skin depth at 200 Hz is a third of the thickness, so the larger
current belongs to the top, z = 19: the two labels appear to be exchanged.

## What it tests

- ★ 3D harmonic eddy current FEM/BEM
- Complex geometry (off-center hole)
- Skin depth resolution near hole edge
- 50 Hz and 200 Hz response

## Reference solutions

Published curves of Bz above the plate and of the eddy current density on
both plate surfaces along the measurement lines. Experimental measurements + numerical results
from Compumag/Cefc proceedings.

## Lab usage

- ★ Standard benchmark for any new eddy current implementation
- Used to validate `calc_fem_kelvin.py` FEM-SIBC + Kelvin
- Used to validate ngsolve.bem single-trace (Weggler) at low freq
- 50 Hz → quasi-static regime, perfect for lab MQS focus

## Reference

https://www.compumag.org/wp/wp-content/uploads/2018/06/problem7.pdf (scanned pages, no text layer; the measured values are on the last two pages)

## Cross-references

- `radia_mcp.induction_heating.sibc` — SIBC formulation tested against problem 7
- `radia_mcp.bem.surface_ie` — ngbem against problem 7
- `radia_mcp.fem.potential_formulations.a_omega` — A-V formulation tested
"""


PROBLEM_09 = r"""
# TEAM Problem 9 — Velocity Effects and Low Level Fields

## Geometry

Conducting bar in axial motion within a coil's magnetic field. Tests
the v × B term coupling.

```
Bar: cylindrical conductor, σ varying
Coil: external, excites B_0
Bar velocity: imposed (parametric)
```

## What it tests

- Moving conductor eddy current
- v × B contribution to E
- Lorentz force on bar
- Low-amplitude regime (linear scaling test)

## Lab usage

- Validates `radia_mcp.differential_forms.forces.moving_conductor`
- Validates motor air-gap analysis (analogous physics)

## Reference

[LOCAL] `05_TEAM_benchmark/problem09/problem9_Velocity Effects and Low Level Fields.pdf`

## Cross-reference

- `radia_mcp.motor` — rotor motion in motor analysis
- `radia_mcp.differential_forms.forces` — Lorentz force theory
"""


PROBLEM_24 = r"""
# TEAM Problem 24 — Nonlinear Time-Transient Rotational Test Rig

## Geometry

Actual hardware rig at IGTE Graz: rotational machine for transient
nonlinear iron testing.

```
Rotor: solid steel cylinder
Stator: 3-phase winding
Operating: time-stepped transient with rotor rotation
Iron: nonlinear BH curve provided
```

## What it tests

- ★ Time-transient FEM with nonlinear iron
- Rotor-stator coupling (relative motion)
- Newton-Raphson convergence over many time steps
- Comparison with rig measurements

## Lab usage

- Validates `radia.panels.calc_motor_transient`
- Validates Hollaus MSFEM with TD coupling
- Cross-link to `radia_mcp.motor.calc_motor_transient`

## Reference

[LOCAL] `05_TEAM_benchmark/problem24/problem24_Nonlinear Time-Transient Rotational Test Rig.pdf`

## Cross-references

- `radia_mcp.motor` — motor transient solver
- `radia_mcp.fem.time_domain_axisym.time_domain_fem` — TD-FEM theory
"""


def get_eddy_current_knowledge(topic: str = "overview") -> str:
    """Dispatch TEAM eddy current problem topics.

    Topics:
        overview     - All eddy current problems summary (DEFAULT)
        problem_07   - ★ Asymmetrical Conductor with Hole (canonical 3D)
        problem_09   - Velocity Effects (moving conductor)
        problem_24   - Nonlinear Time-Transient Rig
        all          - Everything
    """
    topic = topic.lower().strip().replace("-", "_")
    if topic in ("overview", "all_eddy"):
        return OVERVIEW
    if topic in ("problem_07", "07", "problem7", "asymmetrical"):
        return PROBLEM_07
    if topic in ("problem_09", "09", "problem9", "velocity"):
        return PROBLEM_09
    if topic in ("problem_24", "24", "problem24", "nonlinear_transient"):
        return PROBLEM_24
    if topic == "all":
        return "\n\n".join([OVERVIEW, PROBLEM_07, PROBLEM_09, PROBLEM_24])
    return (f"Unknown topic '{topic}'. Available: overview, problem_07, "
            "problem_09, problem_24, all.")
