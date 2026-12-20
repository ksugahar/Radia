"""Axisymmetric eggshell force (force.eggshell_force_axi) validated on two
coaxial current loops against the EXACT mutual-inductance force

    F_z = I1 I2 dM/dz,

with M(z) the Maxwell mutual inductance of two coaxial loops (radii a0,
separation z) via complete elliptic integrals K, E:

    k^2 = 4 a0^2 / (4 a0^2 + z^2),
    M   = mu0 a0 [ (2/k - k) K(k) - (2/k) E(k) ].

dM/dz is taken by high-precision finite difference of the analytic M, so the
reference is exact (filamentary). The FE coils have a small cross-section to
approximate filaments. Validates the 2*pi*r-weighted meridional Maxwell stress.
"""
import math
from pathlib import Path
from tempfile import TemporaryDirectory
import os
import sys

_SRC = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "src"))
if _SRC not in sys.path:
    sys.path.insert(0, _SRC)

import scipy.special as sp
import ngsolve
from ngsolve import Mesh
from netgen.occ import OCCGeometry, MoveTo, WorkPlane, Glue, X, Y
from radia_mcp.modelir import AxisymmetricCircuitStudy, ModelIR
from radia_mcp.modelir.solve import SolveModelIRNative
from radia_mcp.modelir.usd_io import write_model
from radia_mcp.radia_ngsolve.force import eggshell_force_axi

MU0 = 4e-7 * math.pi
A0 = 1.0        # loop radius
D = 1.5         # axial separation
W = 0.08        # coil cross-section side
I1 = I2 = 1.0   # loop currents
R_OUT = 8.0


def M_coax(a0, z):
    m = 4.0 * a0 * a0 / (4.0 * a0 * a0 + z * z)   # = k^2 (scipy uses parameter m)
    k = math.sqrt(m)
    return MU0 * a0 * ((2.0 / k - k) * sp.ellipk(m) - (2.0 / k) * sp.ellipe(m))


def Fz_exact(a0, z, i1, i2):
    de = 1e-6 * z
    return i1 * i2 * (M_coax(a0, z + de) - M_coax(a0, z - de)) / (2.0 * de)


def build_mesh():
    half = MoveTo(0, -R_OUT).Rectangle(R_OUT, 2 * R_OUT).Face()
    c1 = MoveTo(A0 - W / 2, -W / 2).Rectangle(W, W).Face()
    c1.faces.name = "coil1"; c1.maxh = 0.02
    c2 = MoveTo(A0 - W / 2, D - W / 2).Rectangle(W, W).Face()
    c2.faces.name = "coil2"; c2.maxh = 0.02
    near2 = (WorkPlane().Circle(A0, D, 0.5).Face() * half) - c2
    near2.faces.name = "air"; near2.maxh = 0.04
    outer = half - c1 - c2 - near2
    outer.faces.name = "air"; outer.maxh = 0.5
    outer.edges.Min(X).name = "axis"
    outer.edges.Max(X).name = "outer"
    outer.edges.Max(Y).name = "outer"
    outer.edges.Min(Y).name = "outer"
    return Mesh(OCCGeometry(Glue([outer, near2, c1, c2]), dim=2).GenerateMesh(maxh=0.5))


def main():
    with ngsolve.TaskManager():
        mesh = build_mesh()
    area = W * W
    with TemporaryDirectory(prefix="modelir-loop-force-") as directory:
        vol = Path(directory) / "loops.vol"
        mesh.ngmesh.Save(str(vol))
        layer = vol.with_suffix(".usda")
        write_model(layer, ModelIR(
            "Coaxial loop force",
            axisymmetric_circuit=AxisymmetricCircuitStudy(
                domain={"vol_text": vol.read_text(encoding="utf-8"), "element_family": "P2",
                        "dirichlet_boundaries": ["axis", "outer"]},
                materials={name: {"permeability_h_per_m": MU0, "conductivity_s_per_m": 0}
                           for name in mesh.GetMaterials()},
                circuit={"operation": "magnetostatic",
                         "current_density_a_per_m2": {"coil1": I1 / area, "coil2": I2 / area}},
            ),
        ))
        native = SolveModelIRNative(layer)
    mesh, B = native.handles["mesh"], native.handles["B"]

    with ngsolve.TaskManager():
        Fz = eggshell_force_axi(B, mesh, center=(A0, D), r_inner=0.15, r_outer=0.35)
    Fz_ref = Fz_exact(A0, D, I1, I2)
    err = (Fz - Fz_ref) / abs(Fz_ref)
    print(f"  coaxial loops a0={A0} d={D}: F_z FEM={Fz:.6e} N  "
          f"exact(I1 I2 dM/dz)={Fz_ref:.6e} N  err={100*err:+.2f}%")
    assert abs(err) < 0.05, f"axi eggshell force off {100*err:.2f}% (>5%)"
    print(f"\n[OK] eggshell_force_axi validated vs coaxial-loop dM/dz "
          f"({100*abs(err):.2f}%).")


def test_axi_force():
    main()


if __name__ == "__main__":
    main()
