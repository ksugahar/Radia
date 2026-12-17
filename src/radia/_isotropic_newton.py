"""Closed-form Newton linearization of isotropic radial magnetic energy."""

import ngsolve as ng


def radial_hessian_form(energy, state, trial, test, regularization, *, isotropic_offset=0):
    """Contract the isotropic magnetic-material Newton tangent with trial and test.

    Differentiate the existing scalar energy spline in the regularized radius,
    including its continuation and branch selection. The positive squared-radius
    offset gives the exact energy Hessian at zero field without a singularity.
    """
    radius = ng.sqrt(ng.InnerProduct(state, state) + regularization)
    radial_derivative = energy(radius).Diff(radius)
    transverse = radial_derivative / radius
    longitudinal = radial_derivative.Diff(radius)
    return ((transverse - isotropic_offset) * ng.InnerProduct(trial, test)
            + (longitudinal - transverse)
            * ng.InnerProduct(state / radius, trial)
            * ng.InnerProduct(state / radius, test))
