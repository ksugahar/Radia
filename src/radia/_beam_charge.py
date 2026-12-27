"""Validation shared by the beam and accelerator APIs."""


def _check_curvature_sign(value):
    sign = float(value)
    if sign not in (-1.0, 1.0):
        raise ValueError("curvature_sign must be +1 or -1")
    return sign
