HEATED_STEEL_POD = r"""
## Energy-based POD for an eddy-current field coupled to a thermal circuit

A coil heats a steel billet, and temperature changes the conductivity and
permeability of the steel. Proper orthogonal decomposition (POD) reduces
the eddy-current field. The heat flow stays an ordinary thermal circuit
of rings and slices.

### Model

The billet has radius 25 mm and length 60 mm. The coil has 10 turns,
length 40 mm and a radial gap of 5 mm. The model is axisymmetric and uses the
symmetry plane, so cells cover half the billet. The billet starts at the
ambient temperature of 20 °C and loses heat by convection, 20 W/(m² K),
and radiation, emissivity 0.8. Relative permeability is 100 at low
temperature and falls to 1 at 770 °C. Conductivity, thermal conductivity
and heat capacity also follow temperature.

### Reduced field

With the vector potential a, stiffness K, mass M and coil load b, each
time step solves (K(T) + jωM(T)) a = b at the current temperature T.
K and M are sums over cells of 1/μ(T) and σ(T) times fixed cell matrices.
Project every cell matrix onto a real basis once. The reduced matrices
for a new temperature field are then weighted sums.

Take the real and imaginary parts of each snapshot and normalize each in
the energy inner product K + 2πf₀M, evaluated at the cellwise mean of the
training temperatures with f₀ = √(1 · 10) kHz. The basis consists of the
leading eigenvectors of their Gram matrix, which is an energy-weighted
singular value decomposition.

Compute the heat of every cell from the same reduced field. For 1 A rms,
R = Re(jω bᵀa) = ω² aᴴM(T)a is the total steel loss of the full billet
and also the resistance that the steel reflects into the coil. For a real
basis of full column rank this holds at every temperature field, whatever
the number of modes. The current I gives the power I²R. The coil's own
winding resistance is not part of R.

### Temperature between the two models

The thermal circuit holds zone means and face means. Ridge regression on
the training fields maps these to cell temperatures. In a separate
independent check (400 A, 10 kHz, three rings and two slices, exact
averages, full field) the maximum resistance error was 6 % with this map.
With a constant temperature in each zone it was 104 %.

The thermal resistances and the share of heat that enters at each face
are fitted to the training runs by least squares.

### Training and choice of zones

Training uses two runs at 10 kHz, 250 A for 150 s and 500 A for 22 s:
up to 16 fields from each and 16 averages of field pairs with nearly
equal mean temperature. Snapshots are solved at 1 and 10 kHz. The basis
has 30 modes.

Eight zone layouts, chosen from 96 screened on the training runs, were
scored on the two training runs and three development runs. The rule was
the fewest thermal elements with temperature and time-mean resistance
errors within 5 % on all five. Two layouts with 36 elements passed. The
one used here, four rings and two slices, had the lower worst values. The
count covers heat capacities, thermal resistances, convection and
radiation. It excludes the sources and the reduced field.

### Tests

The four schedules below were computed after the layout was fixed. The
reference solves the full field in every time step on 1,116 billet cells.

| Current (rms) and frequency | Peak surface rise | Temperature | Resistance, time mean | Resistance, maximum |
| --- | ---: | ---: | ---: | ---: |
| 300 A for 20 s, 450 A to 40 s, 10 kHz | 1048 K | 3.1 % | 3.1 % | 11.6 % |
| 450 A for 15 s, off to 40 s, 3 kHz | 610 K | 1.6 % | 0.1 % | 0.5 % |
| 350 A for 40 s, 5 kHz | 852 K | 2.7 % | 1.3 % | 11.0 % |
| 450 A for 5 s, off to 15 s, 450 A to 25 s, 10 kHz | 983 K | 3.7 % | 3.5 % | 15.3 % |

The temperature error is the largest difference of any zone, face or
billet mean over time, divided by the peak surface rise. The resistance
errors are relative to the reference at the same time, taken while
current flows. The time mean uses their absolute values.

### Remaining error

With the full field in place of the reduced one, the same circuit gives
1.6 to 3.5 % in temperature and up to 13.9 % in maximum resistance.
Substantial error therefore remains without any reduction of the field.
It appears where the steel passes 770 °C and the resistance falls quickly.
A small shift of that moment in the coarse thermal circuit would explain
it, but the timing was not measured separately.

The basis also matters. Late in the 250 A run, a circuit of 50 elements
had 18.9 % maximum resistance error with 20 modes and 7.1 % over the
whole run with 30. An independent program compared full and reduced fields
on the same exact temperatures for the 350 A case. With 30 modes the
largest differences were 7.9 % in resistance and 19 % in the heat map.

Zone placement matters as well as the count. When the current drops from
500 to 150 A, four rings and three slices gave 33.0 % maximum resistance
error with slices concentrated near the end and 14.3 % with more even
slices. The latter layout missed the 5 % temperature rule on that run
(5.25 %). Zones of 1 or 2 mm at the surface did not reduce the maximum
error in a study with 20 modes.

Longer training runs helped at high temperature. At the end of a 400 A
run the heat map error on the exact temperature field was 20 % with
training up to 90 and 15 s, and 7 % with 150 and 22 s.

### Scope

One geometry, one steel law and linear B-H behaviour at each temperature,
without saturation. In a mesh check at 400 A and 10 kHz for 30 s, about
twice the resolution in each direction changed billet, core and mean side
temperatures by at most 2.4 K and the hottest face by up to 31 K. The
four test schedules were not repeated on the finer mesh. There is no
comparison with measurements and no speed claim.

A one-dimensional NumPy layer in `radia_mcp.mor.heated_steel` shows the
same steps. Its tests check the power identity and the analytic impedance
of a uniform layer.
"""
