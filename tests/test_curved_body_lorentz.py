"""Check the curved body map against Cartesian Lorentz tracking."""
from dataclasses import replace
from math import comb, factorial

import numpy as np
import pytest
from scipy.integrate import solve_ivp

from radia.accelerator_lie_topopt import FourthOrderLieMapFromMultipoles


def test_curved_body_map_cartesian_lorentz():
    radius = 2.5
    rigidity = 3.0
    length = 0.5
    # Scalar magnetic potential built from axisymmetric solid harmonics.
    # The cylindrical Laplacian maps r**m to m**2 * r**(m-2).
    normal = {0: 0.45, 2: 0.095, 4: 0.004}
    normal[0] = rigidity / radius - sum(
        value * radius**power for power, value in normal.items() if power
    )
    skew = {2: -0.016 * radius**2, 4: 0.008}
    terms = []
    for midplane, parity in ((normal, 1), (skew, 0)):
        for power, value in midplane.items():
            for k in range(power // 2 + 1):
                radial = power - 2 * k
                vertical = parity + 2 * k
                terms.append((radial, vertical, value / factorial(vertical)))
                value *= -radial**2
    coefficients = [rigidity / radius]
    for n in range(1, 5):
        coefficients.extend((
            sum(c * comb(m, n) * radius**(m - n)
                for m, c in normal.items() if m >= n),
            sum(c * m * comb(m - 1, n) * radius**(m - 1 - n)
                for m, c in skew.items() if m > n),
        ))
    body_map = FourthOrderLieMapFromMultipoles(
        coefficients, [length], rigidity, maximum_step_m=0.01
    )
    angle = length / radius
    outward = np.array([np.cos(angle), 0.0, np.sin(angle)])
    tangent = np.array([-np.sin(angle), 0.0, np.cos(angle)])
    end = radius * outward

    def track(state):
        x, px, y, py, _, delta = state
        momentum = 1 + delta
        initial = [radius + x, y, 0, px, py,
                   np.sqrt(momentum**2 - px**2 - py**2)]

        def rhs(_, point):
            X, Y, Z = point[:3]
            r = np.hypot(X, Z)
            br = sum(c * m * r**(m - 1) * Y**n for m, n, c in terms if m)
            by = sum(c * n * r**m * Y**(n - 1) for m, n, c in terms if n)
            field = [br * X / r, by, br * Z / r]
            velocity = point[3:] / momentum
            return np.r_[velocity, np.cross(velocity, field) / rigidity]

        def crossing(_, point):
            return (point[:3] - end) @ tangent

        crossing.terminal = True
        orbit = solve_ivp(rhs, (0, 2 * length), initial, events=crossing,
                          rtol=2e-13, atol=2e-15)
        path, = orbit.t_events[0]
        position, momenta = orbit.y_events[0].reshape(2, 3)
        return np.array([(position - end) @ outward, momenta @ outward,
                         position[1], momenta[1], path - length, delta])

    errors = []
    for amplitude in (1, 0.5, 0.25):
        z = amplitude * np.array([0.04, 0.023, 0.035, -0.024, 0., 0.03])
        mapped = (
            body_map.R @ z
            + np.einsum("iab,a,b->i", body_map.T, z, z) / 2
            + np.einsum("iabc,a,b,c->i", body_map.U, z, z, z) / 6
            + np.einsum("iabcd,a,b,c,d->i", body_map.V, z, z, z, z) / 24
        )
        errors.append(np.linalg.norm(mapped - track(z), ord=np.inf))
    slopes = np.log2(np.array(errors[:-1]) / errors[1:])
    np.testing.assert_allclose(slopes, 5, atol=0.35, err_msg=str(errors))

@pytest.mark.parametrize("coefficients", [
    [3.4998568262377985, 9.697576841930312, 0., 0., 0., 0., 0.],
    [-1.4287170203072757, -6.374846716312122, 0., 0., 0., 0., 0.],
    [-1.8150582147878729, -7.993035076586063, 0., 0., 0., 0., 0.],
])
def test_linear_field_has_no_spurious_high_order_terms(coefficients):
    """Guards: terms that vanish exactly for a dipole and a gradient are zero.

    On the midplane h*g'/(1+h*x) is h times the normal field, so a linear
    field has no x**2*y**2 or x**3*y**2 term. Rounded residues in their place
    made the Python and C++ constructions disagree for some fields.
    """
    import radia.beam as beam
    from radia.accelerator_lie_topopt import CanonicalBodyHamiltonianJet

    rigidity = 0.8111430402581485
    jet = CanonicalBodyHamiltonianJet(coefficients, rigidity, curvature_sign=-1.)
    native = beam.CanonicalBodyHamiltonianJet(
        coefficients, rigidity, curvature_sign=-1.)
    for name, index in (("H4", (0, 0, 2, 2)), ("H5", (0, 0, 0, 2, 2))):
        assert getattr(jet, name)[index] == 0., name
        assert np.asarray(native[name + "_per_m"])[index] == 0., name

@pytest.mark.parametrize("coefficients", [
    [1.2, 2., -0.35, 3., 0.7, -1., 2., 6., -2.],
    [1.2, 2., 0., 0., 0., 0., 0., 0., 0.],
])
def test_curved_body_hamiltonian_tangents(coefficients):
    from radia.accelerator_lie_topopt import CanonicalBodyHamiltonianJet

    coefficients = np.array(coefficients)
    step = 1e-5
    for reference in (None, -0.23, 0.0):
        def build(values):
            return CanonicalBodyHamiltonianJet(
                values, 3., reference_curvature_per_m=reference
            )

        jet = build(coefficients)
        for index, offset in enumerate(step * np.eye(coefficients.size)):
            plus, minus = build(coefficients + offset), build(coefficients - offset)
            for name in ("H2", "H3", "H4", "H5"):
                numerical = (getattr(plus, name) - getattr(minus, name)) / (2 * step)
                analytical = getattr(jet, name + "_jacobian")[index]
                np.testing.assert_allclose(
                    analytical, numerical, atol=2e-9, rtol=2e-8,
                    err_msg=f"{name}, parameter {index}, reference {reference}",
                )

@pytest.mark.parametrize("order", [3, 4])
def test_curved_body_order_disagreement_diagnostics(monkeypatch, order):
    """Guards: both map consistency failures report numerical diagnostics."""
    import radia.accelerator_lie_topopt as lie
    import radia.beam as beam

    if order == 3:
        original = beam.PropagateVariationalMap

        def perturb(*args, **kwargs):
            result = original(*args, **kwargs)
            result["R"] = np.array(result["R"], copy=True)
            result["R"][0, 0] += 1
            result["T"] = np.array(result["T"], copy=True)
            result["T"][0, 0, 0] = np.nan
            return result

        monkeypatch.setattr(beam, "PropagateVariationalMap", perturb)
        calculate = lie.ThirdOrderLieMapFromMultipoles
        coefficients = [0.0] * 7
        prefix = "forward-AD Hamiltonian propagation"
    else:
        original = lie.ThirdOrderLieMapFromMultipoles

        def perturb(*args, **kwargs):
            result = original(*args, **kwargs)
            raw_R, raw_T = result.raw_R.copy(), result.raw_T.copy()
            raw_R[0, 0] += 1
            raw_T[0, 0, 0] = np.nan
            return replace(result, raw_R=raw_R, raw_T=raw_T)

        monkeypatch.setattr(lie, "ThirdOrderLieMapFromMultipoles", perturb)
        calculate = lie.FourthOrderLieMapFromMultipoles
        coefficients = [0.0] * 9
        prefix = "fourth-order forward AD"

    with pytest.raises(RuntimeError, match=prefix) as failure:
        calculate(coefficients, [0.001], 3.0)

    fields = {}
    for section in str(failure.value).split(": ", 1)[1].split("; "):
        tensor, metrics = section.split(": ")
        fields[tensor] = dict(metric.split("=") for metric in metrics.split(", "))
    tolerance = 4.2e-12
    assert float(fields["R"]["max_abs"]) == pytest.approx(1)
    assert float(fields["R"]["tolerance"]) == pytest.approx(tolerance, abs=0)
    assert float(fields["R"]["max_ratio"]) == pytest.approx(1 / tolerance)
    assert fields["T"]["nonfinite_reference"] == "1"
    assert fields["T"]["nonfinite_actual"] == "0"
    assert float(fields["U"]["max_ratio"]) < 1


def test_hamiltonian_jet_disagreement_reports_values_and_inputs(monkeypatch):
    """Guards: a jet consistency failure names the tensor, the difference and the inputs."""
    import radia.accelerator_lie_topopt as lie
    import radia.beam as beam

    original = beam.CanonicalBodyHamiltonianJet

    def perturb(*args, **kwargs):
        native = dict(original(*args, **kwargs))
        native["H3_per_m"] = np.array(native["H3_per_m"], copy=True)
        native["H3_per_m"][0, 0, 0] += 1e-3
        return native

    monkeypatch.setattr(beam, "CanonicalBodyHamiltonianJet", perturb)
    with pytest.raises(RuntimeError, match="native C\\+\\+ jet") as caught:
        lie.CanonicalBodyHamiltonianJet(np.array([0.5, 1.0, 0.0, 2.0, 0.0, 3.0, 0.0]), 1.2)
    message = str(caught.value)
    assert "H3: max_abs=0.001" in message, message
    assert "H2: max_abs=0," in message and "multipoles=[0.5, 1.0" in message, message
    assert "rigidity=1.2" in message, message
