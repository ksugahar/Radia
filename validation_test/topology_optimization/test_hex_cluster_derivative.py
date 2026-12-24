"""Required heavier validation of native low-rank HEX derivative contractions."""
import os
import numpy as np


def test_native_hex_cluster_leaf_contraction_matches_analytic_dense_derivative():
    import ngsolve as ng
    ng.SetNumThreads(int(os.environ.get("RADIA_TEST_NGSOLVE_THREADS", "1")))
    from ngsolve.meshes import MakeStructured3DMesh
    from radia.vim._vim import _charge_basis_hex,build_charge_gram
    # The low-rank contraction is checked only if the Gram admits leaves.
    # Element-wise clustering of mapped HEX meshes admits none on a compact
    # 3x3x1 plate. A bar of six elements at leafsize 4 and eta 3 gives 14
    # low-rank leaves of rank up to 24 (measured 2026-12-24).
    mesh=MakeStructured3DMesh(hexes=True,nx=6,ny=1,nz=1,
        mapping=lambda x,y,z:(6*x+.031*y*z,y+.019*x*z,z+.027*x*y))
    fes=ng.HDiv(mesh,order=1)
    with ng.TaskManager():
        cb=_charge_basis_hex(fes,cob_quad=3)
        _,gram,_=build_charge_gram(fes,eps=1e-8,leafsize=4,eta=3.0)
    assert gram.stats()["n_lowrank"]>0
    cells=np.asarray(cb["cell_nodes"]).reshape(-1,27,3)
    faces=np.asarray(cb["face_nodes"]).reshape(-1,9,3)
    def velocity(x):
        weight=np.maximum(0.,1.-np.abs(x[...,0]-3.)/3.)
        return weight[...,None]*np.array([.021,-.017,.013])
    vc,vf=velocity(cells),velocity(faces)
    dense=np.asarray(gram.hex_charge_gram_directional_derivative(vc,vf))
    left=np.linspace(-.4,.7,dense.shape[0]);right=np.cos(np.arange(dense.shape[0]))
    observed=gram.directional_derivative_contractions("hex",vc[None],vf[None],left,right)[0]
    left_many=np.ascontiguousarray(np.stack((left,2*left-right)))
    observed_many=np.asarray(gram.directional_derivative_contractions_many(
        "hex",np.ascontiguousarray(np.stack((vc,2*vc))),
        np.ascontiguousarray(np.stack((vf,2*vf))),left_many,right))
    np.testing.assert_allclose(observed,left@dense@right,rtol=2e-6,atol=2e-9)
    np.testing.assert_allclose(observed_many,
        [[left@dense@right,2*left@dense@right],
         [(2*left-right)@dense@right,2*(2*left-right)@dense@right]],
        rtol=2e-6,atol=2e-9)

