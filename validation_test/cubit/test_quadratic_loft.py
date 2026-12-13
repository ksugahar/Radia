"""Licensed regression for quadratic curving at a trimmed circular loft edge."""

from ngsolve import CF, Integrate, TaskManager

from cubit_helpers import export_vol, init_cubit, load_ngsolve_mesh
from test_ho_volume_convergence import test_cases
from radia.vol_check import CheckMeshQuality


def test_quadratic_loft_uses_the_trimmed_curve_branch():
    """Guards: quadratic export stays on the loft's trimmed circular edges.

    Assumes: Cubit 2026.12 and the canonical loft convergence geometry.
    """
    cubit = init_cubit()
    commands = next(commands for name, commands, *_ in test_cases if name == "case05_loft")
    for command in commands:
        assert cubit.cmd(command), command

    cad_volume = sum(cubit.get_volume_volume(vid) for vid in cubit.get_entities("volume"))
    errors = []
    for order in (1, 2):
        vol = export_vol(cubit, "trimmed_loft", order)
        mesh = load_ngsolve_mesh(vol)
        assert mesh.GetCurveOrder() == order
        with TaskManager():
            errors.append(abs(Integrate(CF(1), mesh, order=3 * order) - cad_volume))
        quality = CheckMeshQuality(mesh, min_scaled_jacobian=1e-6, integration_order=6)
        assert quality["passed"], quality
    assert errors[1] < errors[0], errors
