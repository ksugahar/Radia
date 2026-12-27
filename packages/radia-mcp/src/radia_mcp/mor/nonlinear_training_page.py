NONLINEAR_POD_TRAINING = r"""
### Cost of the snapshot families

For the 2,114-element case, six secant linear solves at each of the five
training drives took 59.66 s. Five full nonlinear solutions took 322.51 s.
All families shared a linear setup of 154.25 s. The times come from one
machine and one run. The cheaper family needs more modes: at equal ranks
from 2 to 6, the full-state basis had the lower total-field error at all
three held-out drives. At rank 1 both contain only the linear response.

Linear solves with a fixed susceptibility do not replace the secant
increments. Thirty of them took 45.46 s, but at drive 2.378 their total-field
error was 1.52%, compared with 0.176% for the secant basis.

### POD inner product

A one-dimensional nonlinear slab was reduced with six inner products using
the same 250 snapshots: Euclidean, unsaturated stiffness, a fixed tangent, the
mean tangent, conductivity mass, and stiffness plus mass. Errors were broadly
similar at most of the ranks from 1 to 15. The unsaturated stiffness is a
reasonable default there because it does not depend on the state. This is
one slab, so compare inner products again for a different problem.

The discrete dissipation inequality cannot rank the inner products. It holds
for every one of them when the stored energy is convex, the projection is
Galerkin and the previous state lies in the same trial space. A control with
concave stored energy violated it.

### Choice of training points

Four ways to choose 12 nonlinear training solutions were compared on the
1,686-element, 12,093-DOF Example 6 model. The two parameters were the drive
and the relative current of the inner coil pack. The table gives the largest
error over the same 30 held-out solutions.

| Selection | Final rank | Total field | Magnetization energy norm |
| --- | ---: | ---: | ---: |
| Latin hypercube | 13 | 0.408% | 1.767% |
| Gaussian-process variance | 13 | 0.957% | 4.716% |
| Largest residual bound | 13 | 0.122% | 1.129% |
| Residual bound with sensitivity snapshots | 37 | 0.271% | 1.462% |

The bound sweeps over the candidates cost more than the solutions they
selected: 2,956.84 s against 550.40 s without sensitivities. A Latin
hypercube is simpler and was accurate here. One model does not give a general
ranking.

### Element sampling on other meshes

The sampling fit was repeated on seven tetrahedral meshes of Example 6 from
two mesh generators, with 1,686 to 15,395 elements and ten training drives.
Each mesh had its own POD basis. Rank 4 needed 34 to 39 elements and rank 5
needed 43 to 48. The count follows the number of training rows, 40 and 50,
and hardly changes with the mesh.

Training on lifted reduced states gave a smaller worst extra magnetization
error than training on full solutions in 13 of the 14 mesh and rank cases.
The extra error was 0.10 to 0.54% with lifted states and 0.41 to 2.02% with
full solutions. The magnetization energy error against the full model
was 7.3 to 9.3%, so truncation dominated. Add modes before refining the sampling rule.

### When sampling keeps the sign of dissipation

Sampling with nonnegative weights keeps the reduced dissipation nonnegative
under these conditions:

- the projection is Galerkin, with the same basis in every element;
- each element has nonnegative dissipation and convex stored energy;
- the same weights multiply energy, dissipation, residual and tangent;
- ports and sources are not sampled;
- the time integration keeps the discrete energy inequality.

Check separately that the weighted reduced operators remain definite, since
many zero weights can make them singular. Dissipation of the right sign does
not by itself prove passivity at the ports or a solvable reduced problem.
See Farhat, Chapman and Avery, Int. J. Numer. Meth. Eng. 102 (2015),
1077-1110, https://doi.org/10.1002/nme.4820.

### Where this reduction applies

Use it for a fixed geometry: operating points, excitation sweeps and control
models. For a given mesh the charge Gram operator is linear and does not
depend on the state, so it is projected once. A geometry change requires a
new operator and projection, and old snapshots may miss new directions. On a
fixed regular lattice where an FFT applies the operator, the projection saves
less. The reduced model also inherits the quadrature error of the full model.

Records, reports and scripts:
https://github.com/ksugahar/Radia/tree/main/packages/radia-mcp/validation/energy_pod_nonlinear
"""
