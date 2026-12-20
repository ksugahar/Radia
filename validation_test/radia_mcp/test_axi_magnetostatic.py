"""Validates the ModelIR axisymmetric Henrotte route on the uniformly
magnetized linear sphere.

Same geometry and analytical reference as
validation_test/axifem/research/verification/test_magnetized_sphere.py, but exercises the
reusable API function rather than the raw weak form:

    B_in = 2 mu0 mu_r Hc / (mu_r + 2)     [uniform axial, inside sphere]

For mu_r=2, Hc=3e5 A/m -> B_in_exact = 0.376991 T.  Expected FEM error: -0.05%.
"""
import math
import os
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

_SRC = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "src"))
if _SRC not in sys.path:
    sys.path.insert(0, _SRC)

import ngsolve
from ngsolve import Mesh, Integrate, grad
from ngsolve import x as r_cf
from netgen.occ import OCCGeometry, MoveTo, WorkPlane, Glue, X, Y
from radia_mcp.modelir import AxisymmetricCircuitStudy, ModelIR
from radia_mcp.modelir.solve import SolveModelIRNative
from radia_mcp.modelir.usd_io import write_model

MU0 = 4e-7 * math.pi
A_SPHERE = 1.0
MU_R = 2.0
HC = 3.0e5
R_FAR = 50.0
B_IN_EXACT = 2.0 * MU0 * MU_R * HC / (MU_R + 2.0)  # 0.376991 T


def build_mesh(maxh_mag=0.05, maxh_air=0.5):
    disk = WorkPlane().Circle(0, 0, A_SPHERE).Face()
    half = MoveTo(0, -R_FAR).Rectangle(R_FAR, 2 * R_FAR).Face()
    magnet = disk * half
    magnet.faces.name = "magnet"
    magnet.maxh = maxh_mag
    magnet.edges.Min(X).name = "axis"
    air = MoveTo(0, -R_FAR).Rectangle(R_FAR, 2 * R_FAR).Face() - magnet
    air.faces.name = "air"
    air.edges.Min(X).name = "axis"
    air.edges.Max(X).name = "outer"
    air.edges.Max(Y).name = "outer"
    air.edges.Min(Y).name = "outer"
    return Mesh(OCCGeometry(Glue([air, magnet]), dim=2).GenerateMesh(maxh=maxh_air))


def main():
    with ngsolve.TaskManager():
        mesh = build_mesh()
    with TemporaryDirectory(prefix="modelir-magnetized-sphere-") as directory:
        vol = Path(directory) / "sphere.vol"
        mesh.ngmesh.Save(str(vol))
        layer = vol.with_suffix(".usda")
        write_model(layer, ModelIR(
            "Magnetized sphere",
            axisymmetric_circuit=AxisymmetricCircuitStudy(
                domain={"vol_text": vol.read_text(encoding="utf-8"), "element_family": "P2",
                        "dirichlet_boundaries": ["axis", "outer"]},
                materials={name: {"permeability_h_per_m": MU0 * mu,
                                  "conductivity_s_per_m": 0}
                           for name, mu in {"air": 1.0, "magnet": MU_R}.items()},
                circuit={"operation": "magnetostatic", "permanent_magnets": {
                    "magnet": {"coercive_field_a_per_m": HC, "angle_from_radial_deg": 90.0},
                }},
            ),
        ))
        native = SolveModelIRNative(layer)
    mesh, gfu = native.handles["mesh"], native.handles["vector_potential"]

    # B_z = grad(A)[0] + A/r  (Henrotte convention: r = NGSolve x)
    B_z = grad(gfu)[0] + gfu / r_cf

    # volume-averaged B_z over the magnet (robust off-axis estimate)
    with ngsolve.TaskManager():
        vol = Integrate(r_cf, mesh, definedon=mesh.Materials("magnet"))
        bz_avg = Integrate(r_cf * B_z, mesh, definedon=mesh.Materials("magnet")) / vol
    err = (bz_avg - B_IN_EXACT) / B_IN_EXACT

    print(f"  <B_z>_magnet = {bz_avg:.6f} T  exact {B_IN_EXACT:.6f}  err {100*err:+.3f}%")
    assert abs(err) < 5e-3, f"B_z off by {100*err:.3f}% (>0.5%)"
    print(f"\n[OK] ModelIR prescribed magnetostatics validated on magnetized sphere "
          f"({100*abs(err):.3f}% error vs analytical).")


def test_axi_magnetostatic():
    main()


if __name__ == "__main__":
    main()
