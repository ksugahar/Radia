"""Contracts for meridian-only excitation and the two coil cache identities."""

from types import SimpleNamespace
import os

import numpy as np
import pytest

if os.environ.get("RADIA_SOURCE_ONLY_CONTRACTS") == "1":
    pytest.skip("requires the native Radia field runtime", allow_module_level=True)

from radia import ih_meridian_coil as coil


def test_changing_meridian_or_cad_invalidates_the_corresponding_excitation(tmp_path, monkeypatch):
    step = tmp_path / "coil.step"
    step.write_bytes(b"synthetic CAD identity")
    args = SimpleNamespace(
        coil_solver="peec", backend="cpu", coil_step=str(step), frequency=7000.,
        current=100., coil_sigma=5.8e7, peec_n_peri=16, peec_proximity=True,
        peec_proximity_max_iter=20, peec_proximity_tol=1e-5, peec_proximity_relax=.5)
    packed, evaluated = [], []

    def pack(args, cad):
        packed.append(cad)
        return dict(topology_seconds=1., solve_seconds=.1, identity=np.array(len(cad)))

    def field(solution, rz, closed):
        evaluated.append(rz.copy())
        return dict(potential=solution["identity"]*rz[:, 0].astype(complex),
                    flux=np.array([], complex), azimuth_samples=16)

    monkeypatch.setattr(coil, "_pack_coil", pack)
    monkeypatch.setattr(coil, "_meridian_potential", field)
    rz = np.array([[0., 0.], [.01, 0.], [.01, .02], [0., .02]])
    directory = tmp_path / "cache"
    cold, _, audit = coil._meridian_drive(args, rz, False, directory)
    assert not audit["incident_cache_hit"] and not audit["coil_cache_hit"]
    warm, _, audit = coil._meridian_drive(args, rz, False, directory)
    assert audit["incident_cache_hit"] and np.array_equal(cold, warm)
    changed, _, audit = coil._meridian_drive(args, rz*2, False, directory)
    assert not audit["incident_cache_hit"] and audit["coil_cache_hit"]
    assert np.array_equal(changed, 2*cold)
    assert len(packed) == 1 and len(evaluated) == 2
    step.write_bytes(b"changed geometry")
    updated, _, audit = coil._meridian_drive(args, rz, False, directory)
    assert not audit["coil_cache_hit"] and not audit["incident_cache_hit"]
    assert not np.array_equal(updated, cold)
    assert len(packed) == 2 and len(evaluated) == 3


@pytest.mark.usefixtures("ngsolve_taskmanager")
def test_complex_meridian_drive_matches_azimuthal_average_of_filament_integrals():
    from radia.bem_loop_extension import VectorPotentialFromFilaments
    from radia.biot_savart import EvaluateSegmentMagneticFieldBatch

    angle = 2*np.pi*np.arange(33)/32
    path = np.column_stack((.003+.035*np.cos(angle), .035*np.sin(angle),
                            np.full_like(angle, .007)))
    segments = np.stack((path[:-1], path[1:]), axis=1)
    current = 9-4j
    rz = np.array([[.009,-.004],[.016,-.004],[.016,.01],[.009,.01]])
    result = coil._meridian_potential(
        dict(segments=segments, offsets=np.array([],int), currents=np.array([current])),
        rz, True)

    def azimuthal_points(samples):
        phi = 2*np.pi*np.arange(64)/64
        r,z = samples.T[:, :, None]
        p = np.stack([r*np.cos(phi), r*np.sin(phi), np.broadcast_to(z,(len(r),len(phi)))], axis=-1)
        return p, np.cos(phi), np.sin(phi)

    edges = np.roll(rz,-1,axis=0)-rz
    gp, gw = np.polynomial.legendre.leggauss(3)
    q = (rz[:,None,:] + (1+gp)[None,:,None]*edges[:,None,:]/2).reshape(-1,2)
    p,c,s = azimuthal_points(q)
    h = current*EvaluateSegmentMagneticFieldBatch(segments,p.reshape(-1,3)).reshape(p.shape)
    hrz = np.column_stack(((h[:,:,0]*c+h[:,:,1]*s).mean(axis=1),h[:,:,2].mean(axis=1)))
    drop = -np.einsum('ijk,ik,j->i',hrz.reshape(4,3,2),edges,gw/2)
    length = np.linalg.norm(edges,axis=1)
    drop -= drop.sum()*length/length.sum()
    np.testing.assert_allclose(np.diff(result["potential"]), drop[:-1], rtol=2e-5, atol=2e-9)

    p,c,s = azimuthal_points(rz)
    a = VectorPotentialFromFilaments(p.reshape(-1,3),[segments],[current]).reshape(p.shape)
    expected = 2*np.pi*rz[:,0]*(-a[:,:,0]*s+a[:,:,1]*c).mean(axis=1)
    np.testing.assert_allclose(result["flux"], expected, rtol=2e-5, atol=1e-12)



def test_peec_acceptance_changes_meridian_coil_cache_identity():
    """Guards: a permissive proximity result cannot satisfy strict excitation."""
    args = SimpleNamespace(
        current=1., frequency=7000., coil_sigma=5.8e7, peec_n_peri=16,
        peec_proximity=True, peec_proximity_max_iter=60, peec_proximity_tol=1e-3,
        peec_proximity_relax=.3,
    )
    strict = coil._coil_identity(args, b"synthetic coil")
    args.accept_unconverged_peec_proximity = True
    assert coil._coil_identity(args, b"synthetic coil") != strict
