"""Fail-fast guards for axifem geometry contracts.

The closed-form Q1/Q2 quad elements are valid only on axis-aligned
rectangles in the (r, z) meridian plane.  General quads must use the Q2
curved path, and degenerate P1 triangles must fail before they can produce
silent garbage matrices.
"""

import pytest

import ngsolve

from ngsolve import BilinearForm, CoefficientFunction as CF, LinearForm, TaskManager, dx, x

from _vol_mesh import structured_rect_vol_mesh


def _assemble_stiffness(mesh, order, **flags):
    import radia.axifem as axifem
    fes = axifem.H1Henrotte(mesh, order=order, **flags)
    a = BilinearForm(fes, symmetric=True)
    a += axifem.AxiHenrotteStiffnessBFI(CF(1.0))
    with TaskManager():
        a.Assemble()


def _skew_quad_mesh():
    return structured_rect_vol_mesh(
        0.8,
        1.8,
        -0.2,
        0.8,
        quads=True,
        nx=1,
        ny=1,
        mapping=lambda x, y: (0.8 + x + 0.25 * y, -0.2 + y),
        stem="axifem_skew_quad",
    )


@pytest.mark.parametrize("order", [1, 2])
def test_default_closed_form_quads_reject_skewed_geometry(order):
    with pytest.raises(Exception, match="non-axis-aligned quad"):
        _assemble_stiffness(_skew_quad_mesh(), order=order)


def test_q2_curved_quad_accepts_skewed_geometry():
    _assemble_stiffness(_skew_quad_mesh(), order=2, curvedquad=True)


def test_p1_triangle_rejects_degenerate_s_z_map():
    import radia.axifem as axifem
    with pytest.raises(Exception, match=r"degenerate \(s, z\) element map"):
        axifem.AxiHenrotteFE_P1_Triangle([1.0, 1.0, 1.0], [0.0, 1.0, 2.0])


def test_volume_linear_form_uses_axifem_apply_trans_without_base_fallback(capfd):
    import radia.axifem as axifem
    mesh = structured_rect_vol_mesh(
        0.1,
        1.1,
        -0.5,
        0.5,
        quads=False,
        nx=2,
        ny=2,
        stem="axifem_apply_trans",
    )
    fes = axifem.H1Henrotte(
        mesh,
        order=1,
        dirichlet="bottom|right|top|left",
    )
    form = LinearForm(fes)
    form += 2.0 * 3.141592653589793 * x * fes.TestFunction() * dx

    with TaskManager():
        form.Assemble()

    captured = capfd.readouterr()
    assert "base class apply trans" not in captured.out
    assert "base class apply trans" not in captured.err
    assert form.vec.Norm() > 0.0


@pytest.mark.parametrize(
    "quads, order, flags",
    [(False, 1, {}), (False, 2, {}), (True, 1, {}), (True, 2, {"curvedquad": True})],
)
def test_straight_submicron_elements_far_from_axis_pass_the_map_checks(quads, order, flags):
    """Guards: the sampled map checks scale with coordinate rounding, not only element size.

    Assumes: 0.1 um straight elements at r = 0.2 m, as adaptive refinement of a ring section
    produces; a size-only tolerance refused them as maps of degree > 2.
    """
    w = 4e-7
    mesh = structured_rect_vol_mesh(
        0.2, 0.2 + w, 0.0731, 0.0731 + w, quads=quads, nx=4, ny=4, stem="axifem_submicron"
    )
    _assemble_stiffness(mesh, order=order, **flags)


@pytest.mark.parametrize("invalid", [None, "invalid"])
def test_axifem_rejects_invalid_ngsolve_objects(invalid):
    """Guards: foreign object conversions fail before native dereferences."""
    import radia.axifem as axifem

    for constructor in (
        axifem.H1Henrotte,
        axifem.AxiHenrotteStiffnessBFI,
        axifem.AxiHenrotteSigmaMassBFI,
    ):
        with pytest.raises(TypeError, match="incompatible function arguments|must be an NGSolve"):
            constructor(invalid)


def test_axifem_factory_and_integrators_use_ngsolve_types():
    """Guards: the factory retains derived identity and converts supported flags."""
    import radia.axifem as axifem

    mesh = _skew_quad_mesh()
    fes = axifem.H1Henrotte(mesh, order=2, curvedquad=True,
                            complex=True, dirichlet="bottom")
    assert isinstance(fes, axifem.AxiHenrotteFESpace)
    assert fes.is_complex
    assert 0 < sum(fes.FreeDofs()) < fes.ndof
    solution = ngsolve.GridFunction(fes)
    assert solution.vec.is_complex
    for constructor in (axifem.AxiHenrotteStiffnessBFI, axifem.AxiHenrotteSigmaMassBFI):
        form = BilinearForm(fes)
        form += constructor(CF(1.0))
        with TaskManager():
            form.Assemble()
        assert form.mat.height == fes.ndof
