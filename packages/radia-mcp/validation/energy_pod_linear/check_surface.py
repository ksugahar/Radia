"""Check the surface-snapshot study code on a small cylinder with the installed NGSolve."""
import numpy as np

from pencil import condense, model, orthogonal_surface, response
from skin_band import shifted


def main():
    pencil = model("cylinder", 12, 3)
    bulk = shifted(pencil, 0, 2)
    layer = pencil.snapshots(67j, curvature=1)
    diagonal = 1 + 67j*pencil.operator
    residual = orthogonal_surface(bulk, layer, diagonal)
    np.testing.assert_allclose((bulk.T*diagonal) @ residual, 0, atol=1e-11)
    assert np.linalg.norm((bulk.T*diagonal) @ layer) > 1e-3

    s = 450j
    layer = pencil.snapshots(s, curvature=1)
    trial = np.column_stack((bulk, layer))
    matrix = (trial.T*(1+s*pencil.operator)) @ trial
    coordinates = condense(matrix, trial.T @ pencil.port, 2)
    direct, state = response(pencil, s, bulk, layer)
    condensed, reduced = response(pencil, s, bulk, layer, condensed=True)
    np.testing.assert_allclose(trial @ coordinates, state, atol=1e-12)
    np.testing.assert_allclose(reduced, state, atol=1e-12)
    np.testing.assert_allclose(condensed, direct, atol=1e-12)

    omega = 2*np.geomspace(50, 200, 12)**2
    slopes = []
    for layers in (pencil.snapshots, lambda point: None):
        values = [response(pencil, point, bulk, layers(point), layers(point) is not None)[0]
                  for point in 1j*omega]
        slopes.append(np.polyfit(np.log(omega), np.log(np.abs(values)), 1)[0])
    np.testing.assert_allclose(slopes[0], -0.5018155204094307, atol=1e-8)
    assert abs(slopes[1]) < 1e-3, slopes
    print("Tail slope with and without the surface snapshot:", *slopes)


if __name__ == "__main__":
    main()
