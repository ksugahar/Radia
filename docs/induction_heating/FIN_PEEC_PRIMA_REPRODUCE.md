# Reproduce fin-volume PEEC with PRIMA

The [fin beak STEP](../../tests/coil_from_cad/fixtures/fin_beak.step)
is a finned conductor validation geometry. Use a Radia CPU installation with the
native PEEC extension and STEP reader, and run the examples from the repository
root. The example excitations are illustrative. Branch currents, computed
heating and solver logs are generated locally.

## Historical six-layer reproduction

The commands below reproduce the earlier PRIMA experiment with a Radia
revision before the provisional range check. The current public entry
points reject the six-layer profile.

### Compare unreduced and reduced coil solves

```sh
python -m radia.panels.calc_inductance --coil-solver fin-volume --coil-step tests/coil_from_cad/fixtures/fin_beak.step --coil-only --frequency 222000 --current 10 --fin-n-stations 25 --fin-n-lanes 24 --fin-n-layers 6
python -m radia.panels.calc_inductance --coil-solver fin-volume --coil-step tests/coil_from_cad/fixtures/fin_beak.step --coil-only --frequency 222000 --current 10 --fin-n-stations 25 --fin-n-lanes 24 --fin-n-layers 6 --fin-prima-order 67
```

The first command solves the full PEEC system. The second explicitly selects
PRIMA on the same lattice. Check the reported branch count, energy check and
full-order KCL/KVL residuals, then compare coil resistance and inductance.
PRIMA restores the full branch currents and raises if the existing residual
gate fails. The fin sweep is limited to 12,000 branches.

## Reuse a basis for four inputs

Use one terminal-current input and three Cartesian uniform-field inputs. The
example drives the coil with 10 A peak and a uniform field of 25 A/m peak per
axis, in phase. Use a nonzero terminal current. Set the field vector to zero for a coil-only drive on the four-input basis.

```python
from ngsolve import TaskManager
from radia.fin_volume import SolveFinVolumePassiveReducedOrderInterconnectMacromodelingAlgorithmSweep

with TaskManager():
    sweep = SolveFinVolumePassiveReducedOrderInterconnectMacromodelingAlgorithmSweep(
        "tests/coil_from_cad/fixtures/fin_beak.step",
        frequencies=(111000, 166500, 222000, 333000, 444000),
        expansion_frequency=222000,
        prima_order=67,
        sigma=5.8e7,
        current_A=10.0,
        uniform_field_A_per_m=(25.0, 25.0, 25.0),
        n_stations=25,
        n_lanes=24,
        n_layers=6,
        max_branches=12000,
    )
```

The result includes assembly and basis times and one solution per frequency.
The chosen PRIMA order is specific to this example. To include workpiece
heating, supply a checked genus-zero workpiece VOL with its boundary label and
material parameters to the weak scalar P1 SIBC route. The Python entry
`radia.panels.calc_inductance.RunFinVolumePassiveReducedOrderInterconnectMacromodelingAlgorithmHeatingSweep` takes the
usual induction arguments, the frequency sequence, the expansion frequency,
the real uniform field vector and an output directory. That entry includes the
uniform field in the direct workpiece excitation as well as the coil solve.

This geometry and workflow support reproducibility and comparison of the
reduced and unreduced calculations. **Absolute workpiece heating accuracy is
unqualified.**
## Provisional usable range

The swept fin-volume STEP solver and its PRIMA sweep admit exponent 2.
Every requested frequency must satisfy both limits for its layer count.

| Layers | Smallest first radial step / skin depth | Largest interior radial step / skin depth |
| --- | ---: | ---: |
| 2 | 0.657 | 6.403 |
| 3 | 1.350 | 21.952 |

The first step is the Euclidean distance from the outer ring to the next
radial point, minimized over stations and lanes. The interior maximum
includes the final step to the centre. The checks use distances already
computed during lattice construction. The energy and residual gates still
apply after the range check.

These limits reflect a provisional 5% absolute resistance-error target
calibrated on one geometry at two frequencies. On the Windows CPU used for
calibration, the admitted two-layer profile took about 298 s for one
frequency including assembly and scoring. The admitted three-layer
profile took about 463 s for the first frequency including assembly and
scoring, and about 246 s for the second frequency reusing the assembly.
These measurements describe those runs. The two-layer profile is the
lower-cost choice when its limits admit the requested frequency.
For a dense CPU sweep, pass a sequence such as ``frequencies=(7000, 150000)``
to ``SolveFinVolume``. Each frequency must pass the range check. The call
returns one result per frequency in input order and shares CAD sampling,
lattice construction, matrix assembly, and the energy check.

### Dense CPU timings

The table gives median elapsed seconds across three fresh runs per workload
using six CPU threads. The earlier three-layer workload used two separate
scalar calls. The batch uses one call with both frequencies.

| Workload | CAD and lattice | Assembly | Energy check | Solver setup | Factor and solve | Postprocessing | Total |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 2 layers, 7 kHz, previous | 120.7 | 189.6 | 2.6 | 0.5 | 14.4 | 1.6 | 329.3 |
| 2 layers, 7 kHz, current | 117.5 | 188.1 | 2.5 | 0.5 | 14.1 | 1.6 | 324.2 |
| 3 layers, 7 and 150 kHz, previous | 238.8 | 516.7 | 14.1 | 2.2 | 89.6 | 7.0 | 867.1 |
| 3 layers, 7 and 150 kHz, current | 121.5 | 259.3 | 7.1 | 1.1 | 88.1 | 4.6 | 481.9 |

The measurements include CAD sampling and the reported loss calculation.
Resistance, inductance, and segment losses agree to a relative tolerance of
1e-9 at each admitted point.
