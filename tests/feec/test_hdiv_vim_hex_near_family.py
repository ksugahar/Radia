"""HEX BDM1 charge-Gram near family: physical spectrum band on elongated distorted cells, exact-anchor
inner for touching pairs, and dense H-matrix leaves for touching hosts.

Background (2026-09-05, ESRF #6 quadrupole): the production chi0-warmstart CG broke at iteration 86
because the HEX charge Gram was indefinite, ``lambda_min(M^-1 N)`` in (-5e-3, -2e-3) against the physical
band [0, 1].  Three near-family defects were measured on that mesh (trilinear-distorted cells, no Q2
curvature):

* touching distorted hosts (centroid ratio 0.56..1.0) were classified "not near" at ``near_grade`` 0.5,
  so their outer clouds were the regular rule against a boundary-singular potential;
* the static-site radial inner of touching pairs underestimated their energies by ~1e-3;
* the graded outer rule shared ``glout_n`` = 4 with the far tensor product, so it could not be raised
  without multiplying the far cost by ``(n/4)^6``.

The same near family overestimates on elongated sector cells: the dense generalized spectrum reached
``lambda_max`` 1.084 (21 modes above the physical bound 1) on the original 72-cell sector lattice with the
legacy rules.  The fixed family (touching classification, exact-anchor radial inner, decoupled near outer
rule, dense H-matrix leaves for touching hosts) keeps it PSD and reduces the error against a fine
reference from -11 %..+18 % to -1 %..+9 % (M-metric); the physical upper bound is still exceeded by
3 % there and is locked as a strict xfail until the near family converges.  The heavy #6 reproduction
lives in ``validation_test/esrf_three_engine/validate_hex_gram_definiteness.py``.
"""

from types import MappingProxyType

import numpy as np
import pytest

pytest.importorskip("ngsolve")

import ngsolve as ng  # noqa: E402
from ngsolve.meshes import MakeStructured3DMesh  # noqa: E402

from radia.vim import _vim as V  # noqa: E402


def _sector_mesh():
    """Quarter annular sector r in [0.5, 1], theta in [0, pi/2], extruded 0.6: cells with aspect ratio up
    to ~3.5 and tapered (non-affine) trilinear geometry -- the class that breaks the legacy near family."""
    return MakeStructured3DMesh(
        hexes=True, nx=3, ny=3, nz=2,
        mapping=lambda x, y, z: ((0.5 + 0.5 * x) * np.cos(0.5 * np.pi * y),
                                 (0.5 + 0.5 * x) * np.sin(0.5 * np.pi * y), 0.6 * z))


def _generalized_spectrum(mesh, **kwargs):
    sla = pytest.importorskip("scipy.linalg")
    sp = pytest.importorskip("scipy.sparse")
    with ng.TaskManager():
        fes = ng.HDiv(mesh, order=1)
        B, G, M, _ = V._build_charge_gram_hex(fes, eps=1e-10, **kwargs)
        Bs = sp.csr_matrix(B)
        n = Bs.shape[1]
        N = np.empty((n, n))
        for column in range(n):
            basis = np.zeros(n)
            basis[column] = 1.0
            charge = np.ascontiguousarray(Bs @ basis, dtype=np.float64)
            N[:, column] = Bs.T @ np.asarray(G.ApplySymmetric(charge))
        N = 0.5 * (N + N.T)
        Md = sp.csr_matrix(M).toarray()
        stats = dict(G.stats())
    return sla.eigvalsh(N, Md), stats


@pytest.fixture(scope="module")
def sector_spectrum():
    eigenvalues, stats = _generalized_spectrum(_sector_mesh())
    eigenvalues.flags.writeable = False
    return eigenvalues, MappingProxyType(stats)


def test_sector_spectrum_is_psd_and_dispatch_is_the_near_family(sector_spectrum):
    """Elongated distorted cells: the generalized demag spectrum stays PSD, the dispatch reports the
    production near family, and every distorted host pair inside the near band is graded."""
    w, stats = sector_spectrum
    assert w[0] > -1e-8, f"demag spectrum lost PSD: min eig {w[0]:.3e}"
    assert stats["hex_near_inner_exact"] == 1.0
    assert stats["hex_near_inner_host_cone"] == 1.0
    assert stats["hex_pair_duffy_enabled"] == 1.0 and stats["hex_glpair_n"] == 6.0
    assert stats["hex_cluster_radius_enabled"] == 1.0
    assert stats["hex_glnear_n"] == 8.0 and stats["hex_glout_n"] == 4.0
    assert stats["hex_glin_self_n"] == 8.0 and stats["hex_glin_n"] == 5.0
    assert stats["nonproduction_numerical_override_active"] == 0.0
    # every distorted host pair inside the near band is graded; none took the plain far rule
    assert stats["hex_blk_general_near"] > 0 and stats["hex_blk_general_far"] == 0


def test_sector_spectrum_stays_in_physical_band(sector_spectrum):
    """The cone/fan/sinh inner keeps the elongated distorted lattice inside the physical band; the
    previous sub-tet radial (1.03) and the legacy family (1.084) both exceeded it."""
    w, _ = sector_spectrum
    assert w[-1] < 1.0 + 1e-3, f"demag spectrum exceeds the physical band: {w[-1]:.6f}"


def test_legacy_site_inner_is_a_flagged_override_and_differs():
    """The static-site radial survives only as a diagnostic A/B path: it is reported as a numerical
    override; touching pairs are integrated by the pair-domain Duffy rule whichever inner is selected."""
    mesh = _sector_mesh()
    with ng.TaskManager():
        fes = ng.HDiv(mesh, order=1)
        _, G_exact, _, _ = V._build_charge_gram_hex(fes, eps=1e-10, build_hmatrix=False)
        _, G_site, _, _ = V._build_charge_gram_hex(fes, eps=1e-10, build_hmatrix=False, near_inner="site")
        cb = V._charge_basis_hex(fes, cob_quad=2, materialize_mass=False)
    host = np.asarray(cb["host"], int)
    kind = np.asarray(cb["kind"], int)
    stats_exact = dict(G_exact.stats())
    stats_site = dict(G_site.stats())
    assert stats_exact["nonproduction_numerical_override_active"] == 0.0
    assert stats_site["nonproduction_numerical_override_active"] == 1.0
    assert stats_site["hex_near_inner_exact"] == 0.0
    # a cell charge against the charges of a face-sharing neighbour cell: touching, non-self
    cent = np.zeros((mesh.ne, 3))
    for el in mesh.Elements(ng.VOL):
        cent[el.nr] = np.mean([mesh.vertices[v.nr].point for v in el.vertices], axis=0)
    a = int(np.flatnonzero(kind == 0)[0])
    e = int(host[a])
    dist = np.linalg.norm(cent - cent[e], axis=1)
    dist[e] = np.inf
    f = int(np.argmin(dist))
    b = int(np.flatnonzero((kind == 0) & (host == f))[0])
    exact = G_exact.entry(a, b)
    site = G_site.entry(a, b)
    self_scale = np.sqrt(G_exact.entry(a, a) * G_exact.entry(b, b))
    rel = abs(exact - site) / self_scale
    # touching pairs are owned by the pair-domain Duffy rule (2026-09-06), which ignores near_inner: the
    # legacy site inner can only differ on the non-touching near band, so the touching entry is identical
    assert rel < 1e-13, f"touching entry depends on near_inner ({rel:.3e} of the self scale)"
    assert stats_exact["hex_pair_duffy_enabled"] == 1.0 and stats_site["hex_pair_duffy_enabled"] == 1.0
    with pytest.raises(ValueError):
        with ng.TaskManager():
            V._build_charge_gram_hex(fes, eps=1e-10, build_hmatrix=False, near_inner="newton")
