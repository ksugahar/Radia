// Device declarations matching the pure scalar API in rad_hdiv_vim.h.
RAD_FIELD_KERNEL RAD_FIELD_REAL TriPotential(const RAD_FIELD_REAL V[3][3], const RAD_FIELD_REAL r[3]);
RAD_FIELD_KERNEL RAD_FIELD_REAL PhiTet(const RAD_FIELD_REAL V[4][3], const RAD_FIELD_REAL P[3]);
RAD_FIELD_KERNEL void TriField(const RAD_FIELD_REAL V[3][3], const RAD_FIELD_REAL r[3], RAD_FIELD_REAL out[3]);
RAD_FIELD_KERNEL void TetField(const RAD_FIELD_REAL V[4][3], const RAD_FIELD_REAL P[3], RAD_FIELD_REAL out[3]);
RAD_FIELD_KERNEL void TriMoment1(const RAD_FIELD_REAL V[3][3], const RAD_FIELD_REAL r[3], RAD_FIELD_REAL out[3]);
RAD_FIELD_KERNEL void TriMoment2(const RAD_FIELD_REAL V[3][3], const RAD_FIELD_REAL r[3], RAD_FIELD_REAL out[3][3]);
RAD_FIELD_KERNEL void TetMoment1(const RAD_FIELD_REAL V[4][3], const RAD_FIELD_REAL r[3], RAD_FIELD_REAL out[3]);
RAD_FIELD_KERNEL void TetPotentialMomentsDirectionalUpTo1(
    const RAD_FIELD_REAL V[4][3], const RAD_FIELD_REAL dV[4][3], const RAD_FIELD_REAL r[3], const RAD_FIELD_REAL dr[3],
    RAD_FIELD_REAL value[4], RAD_FIELD_REAL direction[4]);
RAD_FIELD_KERNEL void TetPotentialMomentsUpTo1(const RAD_FIELD_REAL V[4][3], const RAD_FIELD_REAL r[3],
                              RAD_FIELD_REAL out[4]);
RAD_FIELD_KERNEL void TetPotentialMomentsUpTo3(const RAD_FIELD_REAL V[4][3], const RAD_FIELD_REAL r[3],
                              RAD_FIELD_REAL out[20]);
RAD_FIELD_KERNEL void TetPotentialMomentsUpTo6(const RAD_FIELD_REAL V[4][3], const RAD_FIELD_REAL r[3],
                              RAD_FIELD_REAL out[84]);
RAD_FIELD_KERNEL void HexPotentialMomentsUpTo3(const RAD_FIELD_REAL C[8][3], const RAD_FIELD_REAL r[3],
                              RAD_FIELD_REAL out[20]);
RAD_FIELD_KERNEL void HexPotentialMomentsUpTo6(const RAD_FIELD_REAL C[8][3], const RAD_FIELD_REAL r[3],
                              RAD_FIELD_REAL out[84]);
RAD_FIELD_KERNEL void QuadPotentialMomentsUpTo2(const RAD_FIELD_REAL V[4][3], const RAD_FIELD_REAL r[3],
                              RAD_FIELD_REAL out[10]);
RAD_FIELD_KERNEL void QuadPotentialMomentsUpTo4(const RAD_FIELD_REAL V[4][3], const RAD_FIELD_REAL r[3],
                              RAD_FIELD_REAL out[35]);
RAD_FIELD_KERNEL void TetPotentialMomentsDirectionalUpTo3(const RAD_FIELD_REAL V[4][3],const RAD_FIELD_REAL dV[4][3],
    const RAD_FIELD_REAL r[3],const RAD_FIELD_REAL dr[3],RAD_FIELD_REAL value[20],RAD_FIELD_REAL direction[20]);
RAD_FIELD_KERNEL void TetPotentialMomentsDirectionalUpTo6(const RAD_FIELD_REAL V[4][3],const RAD_FIELD_REAL dV[4][3],
    const RAD_FIELD_REAL r[3],const RAD_FIELD_REAL dr[3],RAD_FIELD_REAL value[84],RAD_FIELD_REAL direction[84]);
RAD_FIELD_KERNEL void TriPotentialMomentsUpTo4(const RAD_FIELD_REAL V[3][3], const RAD_FIELD_REAL r[3],
                              RAD_FIELD_REAL out[35]);
RAD_FIELD_KERNEL void TriPotentialMomentsUpTo2(const RAD_FIELD_REAL V[3][3], const RAD_FIELD_REAL r[3],
                              RAD_FIELD_REAL out[10]);
RAD_FIELD_KERNEL void TriPotentialMomentsDirectionalUpTo4(
    const RAD_FIELD_REAL V[3][3],const RAD_FIELD_REAL dV[3][3],const RAD_FIELD_REAL r[3],const RAD_FIELD_REAL dr[3],
    RAD_FIELD_REAL value[35],RAD_FIELD_REAL direction[35]);
RAD_FIELD_KERNEL void TriPotentialMomentsDirectionalUpTo2(
    const RAD_FIELD_REAL V[3][3],const RAD_FIELD_REAL dV[3][3],const RAD_FIELD_REAL r[3],const RAD_FIELD_REAL dr[3],
    RAD_FIELD_REAL value[10],RAD_FIELD_REAL direction[10]);
RAD_FIELD_KERNEL void TetVolFieldLinear(const RAD_FIELD_REAL V[4][3], const RAD_FIELD_REAL r[3], RAD_FIELD_REAL rho0,
                       const RAD_FIELD_REAL g[3], RAD_FIELD_REAL out[3]);
RAD_FIELD_KERNEL void TetVolFieldQuadratic(const RAD_FIELD_REAL V[4][3], const RAD_FIELD_REAL r[3], RAD_FIELD_REAL rho0,
                          const RAD_FIELD_REAL g[3], const RAD_FIELD_REAL Q[3][3], RAD_FIELD_REAL out[3]);
RAD_FIELD_KERNEL void TetVolFieldCubic(const RAD_FIELD_REAL V[4][3], const RAD_FIELD_REAL r[3],
                      const RAD_FIELD_REAL coefficient[20], RAD_FIELD_REAL out[3]);
RAD_FIELD_KERNEL void TetVolFieldCubicBasis(const RAD_FIELD_REAL V[4][3], const RAD_FIELD_REAL r[3],
                           RAD_FIELD_REAL out[20][3]);
RAD_FIELD_KERNEL void TetVolFieldBasisUpTo6(const RAD_FIELD_REAL V[4][3], const RAD_FIELD_REAL r[3],
                           RAD_FIELD_REAL out[84][3]);
RAD_FIELD_KERNEL void LinTriField(const RAD_FIELD_REAL V[3][3], const RAD_FIELD_REAL r[3], RAD_FIELD_REAL sigma0,
                 const RAD_FIELD_REAL s[3], RAD_FIELD_REAL out[3]);
RAD_FIELD_KERNEL void QuadTriField(const RAD_FIELD_REAL V[3][3], const RAD_FIELD_REAL r[3], RAD_FIELD_REAL sigma0,
                  const RAD_FIELD_REAL s[3], const RAD_FIELD_REAL S[3][3], RAD_FIELD_REAL out[3]);
RAD_FIELD_KERNEL void QuadTriFieldBasis(const RAD_FIELD_REAL V[3][3], const RAD_FIELD_REAL r[3],
                       RAD_FIELD_REAL out[10][3]);
RAD_FIELD_KERNEL bool QuadTriFieldBasisHessian(const RAD_FIELD_REAL V[3][3], const RAD_FIELD_REAL r[3],
                       RAD_FIELD_REAL out[10][3][3][3]);
RAD_FIELD_KERNEL void TriFieldBasisUpTo4(const RAD_FIELD_REAL V[3][3], const RAD_FIELD_REAL r[3],
                        RAD_FIELD_REAL out[35][3]);
RAD_FIELD_KERNEL void CubicTriField(const RAD_FIELD_REAL V[3][3], const RAD_FIELD_REAL r[3],
                   const RAD_FIELD_REAL coefficient[20], RAD_FIELD_REAL out[3]);
RAD_FIELD_KERNEL void TetVolFieldLinearDirectional(
    const RAD_FIELD_REAL V[4][3], const RAD_FIELD_REAL dV[4][3],
    const RAD_FIELD_REAL r[3], const RAD_FIELD_REAL dr[3],
    RAD_FIELD_REAL rho0, RAD_FIELD_REAL drho0, const RAD_FIELD_REAL g[3], const RAD_FIELD_REAL dg[3],
    RAD_FIELD_REAL value[3], RAD_FIELD_REAL direction[3]);
RAD_FIELD_KERNEL void QuadTriFieldDirectional(
    const RAD_FIELD_REAL V[3][3], const RAD_FIELD_REAL dV[3][3],
    const RAD_FIELD_REAL r[3], const RAD_FIELD_REAL dr[3],
    RAD_FIELD_REAL sigma0, RAD_FIELD_REAL dsigma0,
    const RAD_FIELD_REAL s[3], const RAD_FIELD_REAL ds[3],
    const RAD_FIELD_REAL S[3][3], const RAD_FIELD_REAL dS[3][3],
    RAD_FIELD_REAL value[3], RAD_FIELD_REAL direction[3]);
RAD_FIELD_KERNEL void ClosestPointTriangle(const RAD_FIELD_REAL p[3], const RAD_FIELD_REAL a[3], const RAD_FIELD_REAL b[3], const RAD_FIELD_REAL c[3],
                          RAD_FIELD_REAL out[3]);
RAD_FIELD_KERNEL void ClosestPointTet(const RAD_FIELD_REAL V[4][3], const RAD_FIELD_REAL p[3], RAD_FIELD_REAL out[3]);
RAD_FIELD_KERNEL void ClosestRefTri(const RAD_FIELD_REAL nodes[6][3], const RAD_FIELD_REAL p[3], RAD_FIELD_REAL xi0[2]);
RAD_FIELD_KERNEL RAD_FIELD_REAL CurvedTriPotential(const RAD_FIELD_REAL nodes[6][3], int e0, int e1, const RAD_FIELD_REAL p[3],
                          const RAD_FIELD_REAL* gl, const RAD_FIELD_REAL* gw, int nq,
                          bool include_measure = true);
RAD_FIELD_KERNEL void ClosestRefTet(const RAD_FIELD_REAL nodes[10][3], const RAD_FIELD_REAL p[3], RAD_FIELD_REAL xi0[3]);
RAD_FIELD_KERNEL RAD_FIELD_REAL CurvedTetPotential(const RAD_FIELD_REAL nodes[10][3], int e0, int e1, int e2, const RAD_FIELD_REAL p[3],
                          const RAD_FIELD_REAL* gl, const RAD_FIELD_REAL* gw, int nq,
                          bool include_measure = true);
RAD_FIELD_KERNEL void CurvedTriMapMeasure(const RAD_FIELD_REAL nodes[6][3], RAD_FIELD_REAL xi, RAD_FIELD_REAL eta, RAD_FIELD_REAL X[3], RAD_FIELD_REAL& dA);
RAD_FIELD_KERNEL void CurvedTetMapMeasure(const RAD_FIELD_REAL nodes[10][3], RAD_FIELD_REAL xi, RAD_FIELD_REAL eta, RAD_FIELD_REAL zeta, RAD_FIELD_REAL X[3], RAD_FIELD_REAL& dV);
