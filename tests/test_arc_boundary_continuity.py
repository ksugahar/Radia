import numpy as np
import pytest
import radia
from scipy.special import ellipkm1, ellipe


def loop_reference(radius, z, order):
    nodes, weights=np.polynomial.legendre.leggauss(order)
    t,w=(nodes+1)/2,weights/2
    def intervals(lo, hi):
        edges=[lo]+([0.] if lo<0<hi else [])+[hi]
        for a,b in zip(edges,edges[1:]):
            start,end=(a,b) if abs(a)<abs(b) else (b,a)
            yield start+(end-start)*t**4,w*abs(end-start)*4*t**3
    result=np.zeros(3)
    for dr_nodes,wr in intervals(.035-radius,.070-radius):
        for dz_nodes,wz in intervals(z-.0525,z+.0525):
            dr,dz=dr_nodes[:,None],dz_nodes[None,:]
            beta=dr*dr+dz*dz
            alpha=(2*radius+dr)**2+dz*dz
            complement=beta/alpha
            K,E=ellipkm1(complement),ellipe(1-complement)
            pref=2e-7*1e6/np.sqrt(alpha)
            br=pref*dz/radius*(-K+(2*radius**2+2*radius*dr+beta)/beta*E)
            bz=pref*(K+(dr*(2*radius+dr)-dz*dz)/beta*E)
            quadrature=wr[:,None]*wz[None,:]
            result += [np.sum(br*quadrature),0,np.sum(bz*quadrature)]
    return result


@pytest.mark.parametrize('point', [[.035,0,0], [.07,0,0], [.035,0,.0525],
                                 [.07,0,.0525], [.05,0,.0525]])
def test_boundary_against_independent_elliptic_loop_formula(point):
    coarse=loop_reference(point[0],point[2],128)
    fine=loop_reference(point[0],point[2],256)
    np.testing.assert_allclose(coarse,fine,rtol=1e-8,atol=1e-12)
    radia.SetLengthRandomization(False)
    try:
        obj=radia.ArcCurrent([0,0,0],[.035,.07],[0,2*np.pi],.105,40,'man','z',1e6)
        np.testing.assert_allclose(radia.Field(obj,'b',point),fine,rtol=1e-8,atol=1e-12)
    finally:
        radia.SetLengthRandomization(True)


@pytest.mark.parametrize('angle', [1.7, 2*np.pi])
@pytest.mark.parametrize('point', [[.035,0,0], [.07,0,0], [.035,0,.0525],
                                 [.07,0,.0525], [.05,0,.0525]])
def test_finite_boundary_field_matches_two_sided_limit(angle, point):
    radia.SetLengthRandomization(False)
    try:
        obj=radia.ArcCurrent([0,0,0],[.035,.07],[0,angle],.105,40,'man','z',1e6)
        point=np.asarray(point,dtype=float)
        actual=np.asarray(radia.Field(obj,'b',point))
        assert actual.shape==(3,) and np.isfinite(actual).all()
        delta=np.array([1.,1.,1.])*1e-8
        near=np.array([radia.Field(obj,'b',point+s*delta) for s in [-1,1]])
        assert np.isfinite(near).all()
        np.testing.assert_allclose(actual,near.mean(axis=0),rtol=3e-5,atol=1e-9)
    finally:
        radia.SetLengthRandomization(True)


def test_exact_arc_geometry_against_elliptic_loop_field():
    """Guards: per-source arc geometry bypass with the default still perturbed.
    Assumes: Simpson et al., cylindrical loop field, integrated over the section.
    https://ntrs.nasa.gov/citations/20010038494
    """
    args = ([0, 0, 0], [.035, .070], [0, 2*np.pi], .105, 40, "man", "z", 1e6)
    default_before = radia.ArcCurrent(*args)
    exact = radia.ArcCurrent(*args, Perturb=False)
    default_after = radia.ArcCurrent(*args, Perturb=True)
    points = np.array([[.021, 0, .082], [.112, 0, .032], [.045, 0, -.090]])
    reference = np.array([loop_reference(r, z, 32) for r, _, z in points])
    scale = np.linalg.norm(reference, axis=1)
    actual = np.asarray(radia.Field(exact, "b", points))
    error = np.linalg.norm(actual - reference, axis=1) / scale
    assert np.max(error) <= 1e-13, error

    default_field = np.asarray(radia.Field(default_before, "b", points))
    np.testing.assert_array_equal(radia.Field(default_after, "b", points), default_field)
    default_error = np.linalg.norm(default_field - reference, axis=1) / scale
    assert np.max(default_error) > 1e-13, default_error

    # The vector-potential path samples discrete filaments inside the section.
    # This point lies on its outermost positive Gauss node in both coordinates.
    node = 0.8611363115940526
    radius = .5*(.070 + .035) + .5*(.070 - .035)*node
    z = .5*.105*node
    with pytest.raises((RuntimeError, ValueError)):
        radia.Field(exact, "a", [radius, 0, z])
