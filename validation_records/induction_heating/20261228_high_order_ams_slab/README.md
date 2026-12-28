# High-order AMS on the linear conducting slab

`radia.ams.HighOrderAMS` solves the slab of `20261024_ams_linear_slab` at
orders 1 to 3 on two tetrahedral meshes. The space keeps the gradients in the
conductor. The user approved the unchanged acceptance criterion for this
feature on 2026-12-28. All 90 pass/fail
checks passed; 12 more values are recorded without a limit.

`tools/adopted_f1_cpu.py` runs the case, also on each release wheel.
`entry.py` repeats the acceptance arithmetic of the earlier record on the saved values. The
measured module was a local build of the recorded source, not a release wheel.

A space with `nograds=True` does not meet this criterion. The current density
in the conductor then converges at first order in the element size at every
polynomial order, with a direct solver as well.
