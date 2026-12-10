# Meridian ESIM and thermal comparison

On 2026-12-10 the user approved the proposed limits with 「その値で採用」.
For a refined comparison against the 3D route, heating power must agree
within 3% and probe temperature rise within 5% at matched times with
measurable heating. Each relative difference uses the 3D value as the
denominator. Temperature rise is measured from each route's initial
probe temperature.

The public Curie-cylinder geometry exercises nonlinear magnetic ESIM
and temperature feedback below the Curie transition. The two routes
share coil excitation and the ESIM table. Their BEM geometry, reaction
operators and thermal discretizations differ. The table differs from
direct cells by 2.89–3.12% at the three recorded checks. The comparison
measures agreement between routes. Curie crossing requires separate
evidence.

The incident gradient residual measures the area-weighted relative
mismatch between the reconstructed negative P1 surface gradient and
the input tangential coil field. Both paths share that reconstruction,
so the residual alone cannot explain their power difference.

Run the numerical case from the repository root with

```text
python validation_test/induction_heating/compare_meridian_nonlinear_heat.py --work scratch --maxh 0.0045 --dt 0.4 --steps 3
python validation_test/induction_heating/meridian_esim_acceptance.py scratch/comparison.json
```

The production-entry surrogate in `tests/test_ih_axisym_sibc.py` uses
a coarse cylinder and exercises nonlinear coupling and the linked-flux
response. The stored-comparison test detects power and probe-rise
mutations independently. The coarse surrogate checks execution and
coupling. The refined case supplies the acceptance evidence.
