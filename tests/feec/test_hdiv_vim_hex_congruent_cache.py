"""Translation-congruent shared cache of the HEX charge-Gram near blocks.

On a swept (extruded) HEX mesh every host is repeated once per layer, so each expensive near block
(pair-domain Duffy / near-band product, ~265 ms on compute host) recurs once per layer.  GetHexBlock keys
the instance-shared cache by (host templates, quantized centre offset) instead of host ids, so the
copies are served from one evaluation.  This test locks (a) the cache engages on a NON-uniform
swept mesh (the older uniform-lattice cache cannot: the x-spacing is graded), (b) the Gram it
produces equals the uncached Gram to round-off, and (c) the environment latch turns it off.
"""

import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

from tests import radia_subprocess_env



import ngsolve as ng  # noqa: E402
from ngsolve.meshes import MakeStructured3DMesh  # noqa: E402

import radia  # noqa: E402
from radia.vim import _vim as V  # noqa: E402

REPO = Path(__file__).resolve().parents[2]


def _swept_mesh(nz=4):
    """Graded x-spacing (non-uniform, so no global lattice), uniform layers along z."""
    return MakeStructured3DMesh(
        hexes=True, nx=2, ny=1, nz=nz,
        mapping=lambda x, y, z: (x + 0.35 * x * x, 0.8 * y, 0.5 * z))


def _dense_gram(mesh):
    with ng.TaskManager():
        fes = ng.HDiv(mesh, order=1)
        B, G, M, _ = V._build_charge_gram_hex(fes, eps=1e-10, build_hmatrix=False)
        import scipy.sparse as sp
        n = sp.csr_matrix(B).shape[0]
        Gd = np.array([[G.entry(i, j) for j in range(n)] for i in range(n)])
        stats = dict(G.stats())
    return Gd, stats


def test_congruent_cache_engages_and_reproduces_the_uncached_gram(tmp_path):
    Gd, stats = _dense_gram(_swept_mesh())
    assert stats["hex_congruent_cache_enabled"] == 1.0
    assert stats["hex_congruent_ready"] == 1.0
    n_hosts = stats["hex_congruent_hosts"]
    # The repeated cross-section needs fewer templates than the full mesh.
    assert 0 < stats["hex_congruent_templates"] < 0.6 * n_hosts
    assert stats["hex_general_shared_lookups"] > 0
    assert stats["hex_general_shared_hits"] > 0.3 * stats["hex_general_shared_lookups"]
    assert stats["nondefault_performance_override_active"] == 0.0
    # Compute-once: every miss is one distinct key, so no near block was evaluated twice by racing
    # workers (the earlier "first insert wins" cache duplicated evaluations under contention).
    assert stats["hex_general_shared_misses"] == stats["hex_general_shared_entries"] > 0
    assert stats["hex_general_shared_lookups"] == stats["hex_general_shared_hits"] + stats["hex_general_shared_misses"]

    # Same Gram with the cache latched off in a fresh interpreter (the latch is read once per process).
    out = tmp_path / "uncached.npy"
    script = (
        "import sys, numpy as np, ngsolve as ng\n"
        "from ngsolve.meshes import MakeStructured3DMesh\n"
        "from radia.vim import _vim as V\n"
        "import scipy.sparse as sp\n"
        "mesh = MakeStructured3DMesh(hexes=True, nx=2, ny=1, nz=4, "
        "mapping=lambda x, y, z: (x + 0.35 * x * x, 0.8 * y, 0.5 * z))\n"
        "with ng.TaskManager():\n"
        "    fes = ng.HDiv(mesh, order=1)\n"
        "    B, G, M, _ = V._build_charge_gram_hex(fes, eps=1e-10, build_hmatrix=False)\n"
        "    n = sp.csr_matrix(B).shape[0]\n"
        "    Gd = np.array([[G.entry(i, j) for j in range(n)] for i in range(n)])\n"
        "    st = dict(G.stats())\n"
        "assert st['hex_congruent_cache_enabled'] == 0.0 and st['nondefault_performance_override_active'] == 1.0, st\n"
        f"np.save(r'{out}', Gd)\n"
    )
    env = radia_subprocess_env()
    env["RADIA_HDIV_DISABLE_CONGRUENT_CACHE"] = "1"
    subprocess.run([sys.executable, "-c", script], check=True, env=env, cwd=str(REPO))
    Gu = np.load(out)
    scale = np.abs(np.diag(Gd)).max()
    assert np.abs(Gd - Gu).max() < 1e-12 * scale, np.abs(Gd - Gu).max() / scale


def test_bdm2_mapped_hex_entries_share_one_cell_block():
    """Guards: one cached integration. Assumes: an isolated warped Q2 cell."""
    mesh = MakeStructured3DMesh(
        hexes=True, nx=1, ny=1, nz=1,
        mapping=lambda x, y, z: (x + 0.2*y*z, y, z),
    )
    mesh.Curve(2)
    with ng.TaskManager():
        _, gram, _, _ = V._build_charge_gram_hex(
            ng.HDiv(mesh, order=2), build_hmatrix=False,
            glout_n=3, glin_n=3,
        )

    before = gram.stats()
    assert before["hex_affine_cells"] == 0
    assert gram.entry(0, 0) > 0
    first = gram.stats()
    assert first["hex_blk_general_near"] == before["hex_blk_general_near"] + 1
    assert first["hex_general_shared_misses"] == before["hex_general_shared_misses"] + 1

    assert gram.entry(0, 1) == pytest.approx(gram.entry(1, 0), rel=1e-14)
    assert gram.entry(26, 26) > 0
    after = gram.stats()
    assert after["hex_blk_general_near"] == first["hex_blk_general_near"]
    assert after["hex_general_shared_misses"] == first["hex_general_shared_misses"]

def test_hacapk_build_counts_exclude_later_entry_requests():
    """Guards: counts cover HACApK fill. Assumes: a dense-leaf BDM2 build."""
    mesh = MakeStructured3DMesh(
        hexes=True, nx=1, ny=1, nz=1,
        mapping=lambda x, y, z: (x + 0.2*y*z, y, z),
    )
    mesh.Curve(2)
    with ng.TaskManager():
        _, gram, _, _ = V._build_charge_gram_hex(
            ng.HDiv(mesh, order=2), glout_n=3, glin_n=3,
        )

    stats = gram.stats()
    assert stats["build_entry_requests"] == stats["build_dense_entries"] > 0
    assert stats["build_aca_samples"] == 0
    assert stats["build_directed_galerkin_integrals"] >= 27**2
    assert stats["build_entry_requests_over_n_squared"] == pytest.approx(
        stats["build_entry_requests"] / stats["n_dof"]**2
    )
    gram.entry(0, 26)
    assert gram.stats()["build_entry_requests"] == stats["build_entry_requests"]


def test_element_clusters_cover_the_full_charge_gram():
    """Guards: grouped leaf coverage and agreement with the exported geometry plan.
    Assumes: small warped HEX mesh and a dense-favoring admissibility value.
    """
    mesh = MakeStructured3DMesh(
        hexes=True, nx=2, ny=2, nz=2,
        mapping=lambda x, y, z: (x + 0.15*y*z, y, z),
    )
    mesh.Curve(2)
    with ng.TaskManager():
        fes = ng.HDiv(mesh, order=1)
        affine_mesh = MakeStructured3DMesh(hexes=True, nx=2, ny=2, nz=2)
        _, charge_clustered, _, _ = V._build_charge_gram_hex(
            ng.HDiv(affine_mesh, order=2), glout_n=2, glin_n=2, leafsize=64, eta=2.0,
        )
        _, grouped, _, _ = V._build_charge_gram_hex(
            fes, glout_n=2, glin_n=2, glnear_n=2, glin_self_n=2,
            glpair_n=2, glpair_affine_n=2, leafsize=1, eta=1.0e-6,
        )
        stats = grouped.stats()
        assert stats["build_admissible_host_pairs"] == 0, stats
        assert stats["build_element_leaf_capacity"] == stats["n_leaves"], stats
        strip = MakeStructured3DMesh(
            hexes=True, nx=8, ny=1, nz=1,
            mapping=lambda x, y, z: (8*x + 0.15*y*z, y, z),
        )
        strip.Curve(2)
        _, compressed, _, _ = V._build_charge_gram_hex(
            ng.HDiv(strip, order=1), glout_n=2, glin_n=2, glnear_n=2, glin_self_n=2,
            glpair_n=2, glpair_affine_n=2, leafsize=1, eta=64.0,
        )
        assert compressed.stats()["build_admissible_host_pairs"] > 0
        _, grouped_bdm2, _, _ = V._build_charge_gram_hex(
            ng.HDiv(strip, order=2), glout_n=2, glin_n=2, glnear_n=2, glin_self_n=2,
            leafsize=64, eta=2.0,
        )
        assert grouped_bdm2.stats()["build_admissible_host_pairs"] > 0
        assert grouped_bdm2._effective_aca_tolerance(1e-10) == 1e-12
        assert grouped_bdm2._effective_aca_tolerance(1e-13) == 1e-13
        assert charge_clustered._effective_aca_tolerance(1e-10) == 1e-10
        vector = np.random.default_rng(451).normal(size=int(stats["n_dof"]))
        for gram, leaf_size, eta in (
            (charge_clustered, 64, 2.0),
            (grouped, 1, 1.0e-6),
            (compressed, 1, 64.0),
            (grouped_bdm2, 64, 2.0),
        ):
            permutation, plan = gram._aca_geometry(leaf_size, eta)
            resident = gram._resident_leaf_snapshot(16)
            assert np.array_equal(permutation, resident["permutation"])
            assert sorted(map(tuple, np.asarray(plan).reshape(-1, 5))) == sorted(
                (leaf["row"], leaf["column"], leaf["rows"], leaf["columns"], int(leaf["admissible"]))
                for leaf in resident["leaves"]
            )
        default_plan = compressed._aca_geometry(64, 2.0)
        explicit_plan = compressed._aca_geometry(3, 2.0)
        assert all(np.array_equal(default, explicit) for default, explicit in zip(default_plan, explicit_plan))
        row = np.array([grouped.entry(0, j) for j in range(len(vector))])
        expected = row @ vector
        actual = grouped.ApplySymmetric(vector)[0]
    assert abs(actual - expected) <= 1e-10 * np.linalg.norm(row) * np.linalg.norm(vector)

def _cell_gram(monkeypatch, *, perturb=False, direct=False, turn=None):
    mesh = MakeStructured3DMesh(
        hexes=True, nx=2, ny=1, nz=1,
        mapping=lambda x, y, z: (x, y + 0.2*x*(1-x)*z, z),
    )
    mesh.Curve(2)
    new_gram = V._new_hex_gram

    def cell_only(captured, **kwargs):
        data = dict(captured)
        cell = np.asarray(data["kind"]) == 0
        data["kind"] = np.asarray(data["kind"])[cell]
        data["host"] = np.asarray(data["host"])[cell]
        data["expo"] = np.asarray(data["expo"]).reshape(-1, 3)[cell].ravel()
        nodes = np.asarray(data["cell_nodes"]).reshape(2, 27, 3).copy()
        if perturb:
            nodes[1, 13, 0] += 1e-8
        if turn is not None:
            # Renumber the second cell: its reference axes are permuted and reversed.
            axes, flips = turn
            lattice = nodes[1].reshape(3, 3, 3, 3).transpose(*axes, 3)
            nodes[1] = np.flip(lattice, axis=flips).reshape(27, 3)
        if direct:
            # A distant, uncharged cell shifts the bounding-box center without
            # changing the nodes, local bases or quadrature of either charged cell.
            nodes = np.concatenate((nodes, nodes[:1] + np.array([4., 5., 6.])))
        data["cell_nodes"] = nodes.ravel()
        data["n_el"] = len(nodes)
        data["face_nodes"] = np.empty(0)
        data["n_bf"] = 0
        return new_gram(data, **kwargs)

    with monkeypatch.context() as scoped:
        scoped.setattr(V, "_new_hex_gram", cell_only)
        with ng.TaskManager():
            _, gram, _, _ = V._build_charge_gram_hex(
                ng.HDiv(mesh, order=2), build_hmatrix=False, glout_n=3, glin_n=3,
            )
    matrix = np.asarray([[gram.entry(i, j) for j in range(54)] for i in range(54)])
    return matrix, gram.stats()


def test_curved_mirror_pair_matches_direct_gram(monkeypatch):
    """Guards: reflection pullback and block reuse. Assumes: two mirrored Q2 cells."""
    reused, stats = _cell_gram(monkeypatch)
    direct, direct_stats = _cell_gram(monkeypatch, direct=True)
    assert stats["hex_affine_cells"] == 0
    assert stats["hex_mirror_maps"] > 0
    assert stats["hex_mirror_reused_blocks"] > 0
    assert direct_stats["hex_mirror_reused_blocks"] == 0
    assert np.linalg.norm(reused-direct) <= 1e-12*np.linalg.norm(direct)


@pytest.mark.parametrize("turn", [((1, 2, 0), ()), ((0, 2, 1), (1,))])
def test_mirror_pair_with_turned_reference_axes_matches_direct_gram(monkeypatch, turn):
    """Guards: axis order in the reflection pullback. Assumes: a cyclic turn and a swap with one reversal."""
    reused, stats = _cell_gram(monkeypatch, turn=turn)
    direct, direct_stats = _cell_gram(monkeypatch, turn=turn, direct=True)
    assert stats["hex_mirror_reused_blocks"] > 0
    assert direct_stats["hex_mirror_reused_blocks"] == 0
    difference = np.linalg.norm(reused-direct)/np.linalg.norm(direct)
    assert difference <= 1e-12, f"relative difference {difference:.3e}, expected <= 1e-12"


def test_displaced_node_breaks_mirror_pair(monkeypatch):
    """Guards: node-level tolerance. Assumes: one displaced interior Q2 node."""
    actual, stats = _cell_gram(monkeypatch, perturb=True)
    direct, direct_stats = _cell_gram(monkeypatch, perturb=True, direct=True)
    assert stats["hex_mirror_reused_blocks"] == direct_stats["hex_mirror_reused_blocks"] == 0
    assert np.linalg.norm(actual-direct) <= 1e-12*np.linalg.norm(direct)
