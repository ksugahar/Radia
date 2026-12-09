"""team28_axisym_fem.py -- repo-clean port of the lab TEAM 28 axisymmetric
full-FEM levitation-force solve (ground-truth baseline for the reduced-model
verification).

Ported from the learning material
    private provenance
(axisymmetric MIXED phi-B formulation, anisotropic-nu infinite-element
shell for the open boundary). The solve is disabled pending an axis-regular
formulation.

Historical reference recorded with the old solver (Fz1 vs dZ): at dZ=0 (disk bottom at 10.8mm)
F_z = -2.1928 N  (sign convention: NEGATIVE F_z = upward lift).  Disk
weight ~1.055 N. F_z is the legacy integral, not the physical time-average;
the corrected sweep balances physical lift and gives an equilibrium near
dZ=+0.2mm. See validation_test/maglev/team28_reference.json for comparison conditions.

Run:  python team28_axisym_fem.py

"""
from numpy import pi, linspace
from netgen.occ import MoveTo, Glue, OCCGeometry
from ngsolve import Mesh, TaskManager

# ----- TEAM 28 geometry (meters), exactly as the lab material -----
domain_a = 0.120          # outer air radius
domain_z = -0.020         # vertical centre offset of the air domain

coil_1_w, coil_1_h, coil_1_r = 0.028, 0.052, 0.041
coil_2_w, coil_2_h, coil_2_r = 0.015, 0.052, 0.041 + 0.0465

aluminium_w = 0.065       # disk radial extent (R = 65 mm)
aluminium_h = 0.003       # disk thickness 3 mm
aluminium_z = 0.0108      # disk bottom height = 10.8 mm  (the 可動 dZ=0 position)

N1, I1 = 960, 20.0        # coil 1: 960 turns, +20 A
N2, I2 = 576, 20.0        # coil 2: 576 turns, -20 A (counter-wound)
SIGMA_AL = 3.4e7          # disk conductivity [S/m]
FREQ = 50.0
mu0 = 4 * pi * 1e-7


def build_mesh(disk_bottom_m=aluminium_z):
    semicircle = []
    abc = linspace(1, 1.1, 5)
    for n in range(len(abc)):
        circle = MoveTo(0, domain_z).Circle(abc[n] * domain_a).Face()
        rect = MoveTo(-abc[n] * domain_a, -abc[n] * domain_a + domain_z) \
            .Rectangle(abc[n] * domain_a, 2 * abc[n] * domain_a).Face()
        semicircle.append(circle - rect)
        if n == 0:
            semicircle[n].bc('Air')
        elif n == len(abc) - 1:
            semicircle[n].bc(f'u{n}')
            semicircle[n].edges.name = 'outer'
        else:
            semicircle[n].bc(f'u{n}')
    coil_1 = MoveTo(coil_1_r - coil_1_w / 2, -coil_1_h) \
        .Rectangle(coil_1_w, coil_1_h).Face(); coil_1.bc('Coil_1')
    coil_2 = MoveTo(coil_2_r - coil_2_w / 2, -coil_2_h) \
        .Rectangle(coil_2_w, coil_2_h).Face(); coil_2.bc('Coil_2')
    al = MoveTo(0, disk_bottom_m).Rectangle(aluminium_w, aluminium_h).Face()
    al.bc('Al')
    shape = Glue(semicircle + [coil_1, coil_2, al])
    with TaskManager():
        return Mesh(OCCGeometry(shape, dim=2).GenerateMesh(maxh=0.005))


def solve_force():
    """Legacy TEAM 28 surface integral Re[B_r J_t] at dZ=0 (2x the physical force)."""
    return solve_force_pair()[0]


def solve_force_pair(dz_m=0.0):
    """Return (legacy integral, physical time-averaged force) at offset ``dz_m``.

    ``dz_m`` moves the disk bottom from its 10.8 mm dZ=0 position; each height
    is a fresh mesh and full solve.  The legacy lab integral is Re[B_r J_t];
    the physical time-averaged Lorentz force is -(1/2) Re[J_t conj(B_r)],
    half of it in magnitude.
    """
    raise RuntimeError(
        "axisymmetric complex solve needs an axis-regular formulation; "
        "UMFPACK is not available in any build"
    )


if __name__ == "__main__":
    solve_force()
