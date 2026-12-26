"""Check Taylor maps against Cartesian Lorentz tracking in a combined-function sector."""
import numpy as np
from numpy.polynomial import polynomial as poly
from scipy.integrate import solve_ivp

from radia.accelerator_taylor_topopt import (
    SecondOrderTaylorMapFromMultipoles,
    ThirdOrderTaylorMapFromMultipoles,
)

rigidity = 3.0
h = 0.4
length = 0.5
response = np.array([h * rigidity, 2.0, 0.0, 3.0, 0.0, 0.0, 0.0])

# Continue the prescribed midplane field by the current-free curved-frame
# equation As_xx + As_yy = h/(1+h*x) As_x for the covariant potential As.
degree = 13
potential = np.zeros((degree + 1, degree + 1))
midplane = -poly.polyint(poly.polymul([1.0, h], response[[0, 1, 3]]))
potential[:len(midplane), 0] = midplane
metric_inverse = h * (-h) ** np.arange(degree + 1)
for j in range(0, degree - 1, 2):
    dx = poly.polyder(potential[:, j])
    recurrence = poly.polymul(metric_inverse, dx)[:degree + 1]
    dxx = poly.polyder(dx)
    recurrence[:len(dxx)] -= dxx
    potential[:degree - j - 1, j + 2] = recurrence[:degree - j - 1] / (
        (j + 1) * (j + 2)
    )
as_x = poly.polyder(potential, axis=0)
as_y = poly.polyder(potential, axis=1)


def cartesian_reference(state):
    x, px, y, py, _, delta = state
    momentum = 1.0 + delta
    initial = [x, y, 0.0, px / momentum, py / momentum,
               np.sqrt(momentum**2 - px**2 - py**2) / momentum]
    angle = h * length
    tangent = np.array([-np.sin(angle), 0.0, np.cos(angle)])
    horizontal = np.array([np.cos(angle), 0.0, np.sin(angle)])
    origin = (horizontal - [1.0, 0.0, 0.0]) / h

    def rhs(_, z):
        position, direction = z[:3], z[3:]
        outward = position + [1.0 / h, -position[1], 0.0]
        radius = np.linalg.norm(outward)
        x_local, y_local = radius - 1.0 / h, position[1]
        magnetic = (
            poly.polyval2d(x_local, y_local, as_y) * outward / radius
            - poly.polyval2d(x_local, y_local, as_x) * np.array([0.0, 1.0, 0.0])
        ) / (h * radius)
        return np.r_[direction, np.cross(direction, magnetic) / (rigidity * momentum)]

    def exit_plane(_, z):
        return np.dot(z[:3] - origin, tangent)

    exit_plane.terminal = True
    exit_plane.direction = 1
    solution = solve_ivp(rhs, (0, 2 * length), initial, events=exit_plane,
                         rtol=2e-13, atol=2e-15, method="DOP853")
    position, direction = np.split(solution.y_events[0][0], 2)
    return np.array([(position - origin) @ horizontal, momentum * (direction @ horizontal),
                     position[1], momentum * direction[1]])


def evaluate(tensors, state):
    value = np.zeros(6)
    denominator = 1
    for degree, tensor in enumerate(tensors, 1):
        denominator *= degree
        for _ in range(degree):
            tensor = tensor @ state
        value += tensor / denominator
    return value[:4]


def check(builder, order):
    coefficients = response[:2 * order + 1]
    names = ("R", "T", "U")[:order]
    def build(values):
        return builder(values, [length], rigidity, maximum_step_m=.005)
    result = build(coefficients)
    tensors = [getattr(result, name) for name in names]
    direction = np.linspace(-.3, .4, len(coefficients))
    epsilon = 1e-5
    plus = build(coefficients + epsilon * direction)
    minus = build(coefficients - epsilon * direction)
    for name in names:
        tangent = np.tensordot(direction, getattr(result, name + "_jacobian"), 1)
        finite = (getattr(plus, name) - getattr(minus, name)) / (2 * epsilon)
        np.testing.assert_allclose(tangent, finite, atol=2e-8, rtol=2e-6)
    errors = []
    for scale in (1.0, .5, .25, .125):
        state = scale * np.array([.03, .02, .03, .015, 0., .01])
        truth = cartesian_reference(state)
        predicted = evaluate(tensors, state)
        errors.append(np.linalg.norm(predicted - truth))
        print(order, scale, predicted.tolist(), truth.tolist(), errors[-1], flush=True)
    slopes = np.log2(np.array(errors[:-1]) / errors[1:])
    print(order, "slopes", slopes, flush=True)
    assert abs(slopes[-1] - (order + 1)) < .3


if __name__ == "__main__":
    check(SecondOrderTaylorMapFromMultipoles, 2)
    check(ThirdOrderTaylorMapFromMultipoles, 3)
