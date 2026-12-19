"""Independent analytic magnetization reference for a unit sphere."""

import math

H0 = 10_000.0
MS = 30_000.0
CHI = 999.0
CHI0 = 999.0
TOL = 1e-14
OBSERVATIONS = (
    (0, 0, 1.5), (0, 0, 2), (0, 0, 3),
    (1.5, 0, 0), (0, 2, 0), (1.5, 1.5, 1.5),
)


def saturation(field):
    return 2 * MS / math.pi * math.atan(math.pi * CHI0 * field / (2 * MS))


def residual(u):
    return u + saturation(H0 * u) / (3 * H0) - 1


def exact_magnetization(nonlinear):
    if not nonlinear:
        return 3 * CHI * H0 / (CHI + 3)

    lo, hi = 0.0, 1.0
    while hi - lo > TOL / 2:
        mid = (lo + hi) / 2
        if residual(mid) > 0:
            hi = mid
        else:
            lo = mid
    bisection = (lo + hi) / 2

    u = 1.0
    for _ in range(100):
        if abs(residual(u)) <= TOL / 2:
            break
        x = math.pi * CHI0 * H0 * u / (2 * MS)
        u -= residual(u) / (1 + CHI0 / (3 * (1 + x * x)))
    if abs(u - bisection) > TOL or abs(residual(u)) > TOL:
        raise ArithmeticError("Independent sphere reference roots disagree")
    return saturation(H0 * u)


if __name__ == "__main__":
    for nonlinear in (False, True):
        print(nonlinear, exact_magnetization(nonlinear))
