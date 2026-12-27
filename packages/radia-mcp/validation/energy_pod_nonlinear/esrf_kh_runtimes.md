# ESRF Example 6 kH6 comparison

One Windows CPU case at drive 0.5 used the same fused-iron, order-one HDiv
mesh in both runtimes. The baseline generated the mesh with `maxh=0.08` m.
It has 1,733 elements and 12,378 DOFs. Both runs trained six
kH iterations on this drive and evaluated a rank-2 basis on that same drive.
The reduced errors describe this in-sample case.

Baseline source `64c5aac` used Radia 5.3.3 and upstream NGSolve 6.2.2608.
Migrated source `ffb35f1` used Radia 5.6.0 and the Netgen and NGSolve forks
at `6.2.2608.post2003`. Six NGSolve threads were configured.

Mesh SHA-256 `06e287407c900859f40862a818b9ccdf72ede04bf3ab0cb2bde3b682df76051f`.

| Quantity | Baseline | Migrated | Relative change |
| --- | ---: | ---: | ---: |
| Reference flux-density norm [T] | 3.231785583e-01 | 3.231865871e-01 | 4.012e-05 |
| Reference magnetization coefficient norm | 5.760227397e+03 | 5.760958271e+03 | 1.269e-04 |
| Reference residual | 7.255608651e-07 | 2.685239036e-10 | — |
| kH6 flux-density norm [T] | 3.231785036e-01 | 3.231865872e-01 | 4.022e-05 |
| kH6 magnetization coefficient norm | 5.760136859e+03 | 5.760958273e+03 | 1.426e-04 |
| Largest kH linear residual | 9.349570711e-10 | 9.430972766e-10 | — |
| Rank-2 total-field error | 4.525106741e-05 | 4.435269359e-05 | 1.985e-02 |
| Rank-2 reaction-field error | 4.845873349e-05 | 4.749659678e-05 | 1.985e-02 |
| Rank-2 magnetization energy error | 9.315534119e-04 | 9.342094294e-04 | 2.851e-03 |
| Rank-2 projection energy error | 9.315325314e-04 | 9.341584065e-04 | 2.819e-03 |
| Rank-2 reduced residual | 1.357183381e-10 | 1.565726283e-10 | — |

Flux-density norms cover all observation points and components. The relative
change for flux density is the norm of the vector difference divided by the
baseline vector norm. For scalar errors it is the absolute difference divided
by the baseline magnitude. Each solver retained its existing residual criterion.

## Controls

- The same mesh removes remeshing from this comparison. The two fused CAD volumes differ relatively by 1.693e-15, and applied flux vectors differ by 5.723e-15.
- Restoring explicit `order=1` and `gram_backend="hmat"` on the migrated runtime changed the constant-drive nonlinear solution by 3.774e-14 relative.
- Within either runtime, switching between the linear and nonlinear charge Gram changed its action on the saved kH6 coefficient vector by at most 1.314e-14 relative. Repeating the migrated kH and reduced calculations with its linear Gram gave a kH6 flux difference of 4.022e-05 versus the baseline. The migrated reference retained its nonlinear cache.
- The supplied B–H tables matched exactly. The sampled inverse material law differed by 5.289e-17 in relative norm. Across runtimes on the common mesh, the nonlinear Gram action differed by 6.133e-03, and a uniform-source nonlinear solve differed by 5.445e-03 in coefficient norm.

The sampled HDiv field from the same coefficient vector matched exactly, and
the mass-matrix action agreed to `2.228e-16` relative. This locates the measured
difference in the discrete HDiv charge operator across the two runtimes.
Attribution within the underlying assembly and compression code remains open.

## Charge-Gram differences by host pair

On the same saved mesh, we sampled ten constant volume-charge columns of
the raw nonlinear H-matrix Gram. Four source tetrahedra cross former
pole/root seams and six extend coverage across the iron. The zero-based
source host indices are 62, 268, 656, 1502, 35, 1387, 539, 97, 231 and 1177.
Both runs had identical charge-host ordering, geometry and monomial exponents.

Rows include volume and boundary-face charges. Self means the source volume
host. Face sharing means three common vertices, and edge or vertex sharing
means two or one. Far denotes pairs with no shared vertices. Relative
differences use the baseline class norm, and shares use the squared
difference norm summed over all ten columns.

| Host-pair class | Entries | Relative L2 difference | Largest absolute entry difference | Share of squared difference |
| --- | ---: | ---: | ---: | ---: |
| Self | 10 | 6.345e-4 | 6.285e-14 | 0.00191% |
| Face sharing | 64 | 7.605e-4 | 1.098e-11 | 78.926% |
| Edge or vertex only | 879 | 3.213e-4 | 5.347e-12 | 21.072% |
| Far | 55,977 | 7.578e-12 | 1.300e-19 | 1.196e-14% |

The largest far entry changed by 2.789e-10 relative. All sampled far entries
were below the 1e-4 flag threshold. The concentration on touching hosts is
consistent with the P1 touching-pair quadrature rework.

For the saved baseline kH6 state, the charge vectors agreed to 1.535e-17
relative. The quadratic form `q.T @ G @ q`, with `q = B @ m`, decreased
from 3,196,659.288975 to 3,196,011.019297, a relative change of -2.028e-4.
The configured HDiv quadratic form agreed with the raw charge form to roundoff
in each runtime.
