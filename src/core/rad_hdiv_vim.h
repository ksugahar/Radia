/* rad_hdiv_vim.h -- analytic charge-potential kernels for the BDM1 HDiv-VIM.
 *
 * Mesh topology, HDiv spaces, and charge maps are supplied by NGSolve.  This
 * header contains only the geometry kernels used by the production Coulomb
 * Gram and field reconstruction paths.
 */
#ifndef RAD_HDIV_VIM_H
#define RAD_HDIV_VIM_H

#include <vector>
#include <array>
#include <cmath>

#ifdef __CUDACC__
#define RADIA_MULTIPOLE_FUNCTION __host__ __device__ inline
#else
#define RADIA_MULTIPOLE_FUNCTION inline
#endif

namespace rad_hdiv {

constexpr int field_multipole_order = 8;
constexpr int field_multipole_terms =
    (field_multipole_order+1)*(field_multipole_order+2)*(field_multipole_order+3)/6;
constexpr double field_multipole_ratio = 6.0;

struct FieldMultipole {
    double center[3];
    double radius2;
    double moments[field_multipole_terms];
};

RADIA_MULTIPOLE_FUNCTION constexpr int FieldMomentIndex(int degree, int x, int y) {
    return degree*(degree+1)*(degree+2)/6 + x*(degree+1)-x*(x-1)/2+y;
}

RADIA_MULTIPOLE_FUNCTION double FieldSquaredDistance(const double* a, const double* b) {
    const double x = a[0]-b[0], y = a[1]-b[1], z = a[2]-b[2];
    return x*x+y*y+z*z;
}

RADIA_MULTIPOLE_FUNCTION void AddFieldMoment(FieldMultipole& host, const double* point,
                                            double inv_radius, double charge) {
    double powers[3][field_multipole_order+1];
    for (int axis = 0; axis < 3; ++axis) {
        powers[axis][0] = 1;
        const double x = (point[axis]-host.center[axis])*inv_radius;
        for (int degree = 1; degree <= field_multipole_order; ++degree)
            powers[axis][degree] = powers[axis][degree-1]*x;
    }
    int index = 0;
    for (int n = 0; n <= field_multipole_order; ++n)
        for (int x = 0; x <= n; ++x)
            for (int y = 0; y <= n-x; ++y)
                host.moments[index++] += charge*powers[0][x]*powers[1][y]*powers[2][n-x-y];
}

// Gradient of the truncated Laplace potential series. The scalar recurrence is
// from (1-2tA+t²B)^(-3/2); the field numerator contributes the lower-degree term.
RADIA_MULTIPOLE_FUNCTION bool FieldHostAdmissible(const FieldMultipole& host, double distance2) {
    return host.radius2 > 0 && distance2 >= field_multipole_ratio*field_multipole_ratio*host.radius2;
}

RADIA_MULTIPOLE_FUNCTION bool AddFarHostField(const FieldMultipole& host, const double* probe, double* output) {
    const double distance2 = FieldSquaredDistance(probe, host.center);
    if (!FieldHostAdmissible(host,distance2))
        return false;
    const double inv_distance = 1/std::sqrt(distance2);
    const double q2 = host.radius2/distance2;
    const double q = std::sqrt(q2);
    const double e[3] = {(probe[0]-host.center[0])*inv_distance,
                         (probe[1]-host.center[1])*inv_distance,
                         (probe[2]-host.center[2])*inv_distance};
    double c[field_multipole_terms];
    c[0] = 1;
    double total = host.moments[0];
    double correction[3] = {};
    for (int n = 1; n <= field_multipole_order; ++n) {
        const double a = (2*n+1.0)*q/n, b = (n+1.0)*q2/n;
        const int degree_start = FieldMomentIndex(n, 0, 0);
        for (int x = 0; x <= n; ++x) {
            for (int y = 0; y <= n-x; ++y) {
                const int index = degree_start+x*(n+1)-x*(x-1)/2+y;
                const int exponent[3] = {x,y,n-x-y};
                double linear = 0, quadratic = 0;
                for (int axis = 0; axis < 3; ++axis) {
                    if (exponent[axis] > 0) {
                        const double lower = c[FieldMomentIndex(n-1,x-(axis==0),y-(axis==1))];
                        linear += e[axis]*lower;
                        correction[axis] += host.moments[index]*lower;
                    }
                    if (exponent[axis] > 1)
                        quadratic += c[FieldMomentIndex(n-2,x-2*(axis==0),y-2*(axis==1))];
                }
                c[index] = a*linear-b*quadratic;
                total += host.moments[index]*c[index];
            }
        }
    }
    for (int axis = 0; axis < 3; ++axis)
        output[axis] += (e[axis]*total-q*correction[axis])/distance2;
    return true;
}

// Ten Gauss nodes integrate the degree-eight moments of a polynomial of
// degree up to six, including the degree-two Duffy Jacobian.
template<int N>
RADIA_MULTIPOLE_FUNCTION void IntegrateFarHostSimplex(FieldMultipole& host, const double (&vertices)[N][3],
                                                     const double* origin, const double* polynomial, int degree) {
    constexpr int quadrature = 10;
    const double nodes[quadrature] = {
        .013046735741414128,.06746831665550773,.16029521585048778,.2833023029353764,.4255628305091844,
        .5744371694908156,.7166976970646236,.8397047841495122,.9325316833444923,.9869532642585859};
    const double weights[quadrature] = {
        .03333567215434407,.0747256745752903,.109543181257991,.1346333596549982,.14776211235737645,
        .14776211235737645,.1346333596549982,.109543181257991,.0747256745752903,.03333567215434407};
    double edges[N-1][3];
    for (int i=0;i<N-1;++i)
        for (int k=0;k<3;++k) edges[i][k] = vertices[i+1][k]-vertices[0][k];
    const double normal[3] = {edges[0][1]*edges[1][2]-edges[0][2]*edges[1][1],
                              edges[0][2]*edges[1][0]-edges[0][0]*edges[1][2],
                              edges[0][0]*edges[1][1]-edges[0][1]*edges[1][0]};
    double jacobian;
    if constexpr (N==4) jacobian=std::fabs(normal[0]*edges[2][0]+normal[1]*edges[2][1]+normal[2]*edges[2][2]);
    else jacobian=std::sqrt(normal[0]*normal[0]+normal[1]*normal[1]+normal[2]*normal[2]);
    const double inv_radius = 1/std::sqrt(host.radius2);
    for (int i=0;i<quadrature;++i)
        for (int j=0;j<quadrature;++j)
            for (int l=0;l<(N==4?quadrature:1);++l) {
                const double u=nodes[i], v=nodes[j], w=nodes[l];
                double point[3], powers[3][7];
                for (int k=0;k<3;++k) {
                    point[k]=vertices[0][k]+u*edges[0][k]+(1-u)*v*edges[1][k];
                    if constexpr (N==4) point[k]+=(1-u)*(1-v)*w*edges[2][k];
                    powers[k][0]=1;
                    for (int a=1;a<=degree;++a) powers[k][a]=powers[k][a-1]*(point[k]-origin[k]);
                }
                double density=0;
                int index=0;
                for (int a=0;a<=degree;++a)
                    for (int x=0;x<=a;++x)
                        for (int y=0;y<=a-x;++y)
                            density+=polynomial[index++]*powers[0][x]*powers[1][y]*powers[2][a-x-y];
                double weight=weights[i]*weights[j]*jacobian*(1-u);
                if constexpr (N==4) weight*=weights[l]*(1-u)*(1-v);
                AddFieldMoment(host,point,inv_radius,weight*density);
            }
}

RADIA_MULTIPOLE_FUNCTION void FieldQuadraticPolynomial(double constant, const double* slope,
                                                       const double* hessian, double* polynomial) {
    polynomial[0]=constant;
    for (int a=0;a<3;++a)
        polynomial[FieldMomentIndex(1,a==0,a==1)]=slope[a];
    for (int a=0;a<3;++a)
        for (int b=0;b<3;++b)
            polynomial[FieldMomentIndex(2,(a==0)+(b==0),(a==1)+(b==1))]+=hessian[3*a+b];
}
#undef RADIA_MULTIPOLE_FUNCTION


// Copy the CPU-generated far-field Gauss table for device constant upload.
void CopyFieldFarGauss(double* x, double* w);

typedef std::array<double, 3> Vec3;

//-------------------------------------------------------------------------
// M2: analytic charge-Gram potentials (the accurate Wilton surface + phi_tet volume integrals,
// for the C++ scalable ChargeGram H-matrix entry; reused from the dense Python reference).
//-------------------------------------------------------------------------

/* Exact INT_T 1/|r-r'| dA' over a flat triangle (V = 3 verts, [3][3]) at obs r -- the Wilton/Graglia
 * analytic triangle potential (pure 1/r integral, NO 1/4pi).  Matches the dense Python
 * radia.vim._core.tri_potential to ~1e-12 and rad_poly_analytical's I_scalar Wilton edge formula. */
double TriPotential(const double V[3][3], const double r[3]);

/* Newtonian potential INT_tet 1/|P-r'| dV' of a uniform tetrahedron (V = 4 verts, [4][3]) at P, via the
 * divergence theorem reusing TriPotential.  Matches radia.vim._core.phi_tet. */
double PhiTet(const double V[4][3], const double P[3]);

/* Field INT_T (r-r')/|r-r'|^3 dA' of a uniform (sigma=1) flat triangle = -grad TriPotential (the Wilton
 * triangle FIELD; out[3], NO 1/4pi).  Matches radia.vim.flat_triangle_charge_field. */
void TriField(const double V[3][3], const double r[3], double out[3]);

/* Field INT_tet (P-r')/|P-r'|^3 dV' of a uniform tetrahedron = -grad PhiTet, via the divergence theorem
 * (n_face*TriPotential + d_face*TriField).  out[3], NO 1/4pi.  Matches radia.vim.tet_self_volume_field*4pi. */
void TetField(const double V[4][3], const double P[3], double out[3]);

/* ---- degree-1/2 polynomial-charge field kernels (the order<=2 fast path; NO 1/4pi) ----
 * Ports of radia.vim._field, validated entry-by-entry vs the Python (machine precision). */
void TriMoment1(const double V[3][3], const double r[3], double out[3]);          /* INT_T r'/R dS' */
void TriMoment2(const double V[3][3], const double r[3], double out[3][3]);       /* INT_T r'(x)r'/R dS' */
void TetMoment1(const double V[4][3], const double r[3], double out[3]);          /* INT_V r'/R dV' */
/* Forward directional derivative of the Newton-potential moments through
 * degree one.  value/direction use PotentialMomentIndex ordering [1,z,y,x]. */
void TetPotentialMomentsDirectionalUpTo1(
    const double V[4][3], const double dV[4][3], const double r[3], const double dr[3],
    double value[4], double direction[4]);
double TetPotentialPolynomial(const double V[4][3], const double r[3],
                              const std::vector<std::array<int,3>>& exps,
                              const std::vector<double>& coeffs);                 /* SUM c_a INT_V x^a/R dV */
/* Selected reference-coordinate moments INT_V xi^a/R dV through total degree
 * 18.  `out[k]` follows `exps[k]`.  This is the shared hot kernel used by the
 * HCurl local-polynomial HACApK host blocks, so all polynomial charges on one
 * source tetrahedron reuse one degree ladder. */
void TetReferencePotentialMoments(const double V[4][3], const double r[3],
                                  const std::vector<std::array<int,3>>& exps,
                                  double* out);
void TetReferencePotentialMomentsDirectional(
    const double V[4][3], const double dV[4][3],
    const double r[3], const double dr[3],
    const std::vector<std::array<int,3>>& exps,
    double* value, double* direction);
void TetPotentialMomentsUpTo1(const double V[4][3], const double r[3],
                              double out[4]);
void TetPotentialMomentsUpTo3(const double V[4][3], const double r[3],
                              double out[20]);                                    /* total-degree <= 3 moments */
void TetPotentialMomentsUpTo6(const double V[4][3], const double r[3],
                              double out[84]);                                    /* total-degree <= 6 moments */
void HexPotentialMomentsUpTo3(const double C[8][3], const double r[3],
                              double out[20]);                                    /* outer faces of a flat-faced hexahedron */
void HexPotentialMomentsUpTo6(const double C[8][3], const double r[3],
                              double out[84]);
void QuadPotentialMomentsUpTo2(const double V[4][3], const double r[3],
                              double out[10]);                                    /* a flat quadrilateral */
void QuadPotentialMomentsUpTo4(const double V[4][3], const double r[3],
                              double out[35]);
void TetPotentialMomentsDirectionalUpTo3(const double V[4][3],const double dV[4][3],
    const double r[3],const double dr[3],double value[20],double direction[20]);
void TetPotentialMomentsDirectionalUpTo6(const double V[4][3],const double dV[4][3],
    const double r[3],const double dr[3],double value[84],double direction[84]);
/* Reduced HCurl-VIM vector-potential Gram on affine tetrahedra.
 *
 * Each vector mode is supplied as three polynomials in the tetrahedron's
 * reference coordinates (lambda1,lambda2,lambda3).  The source integral uses
 * analytic reference-monomial Newton potentials through total degree 18;
 * only the smooth outer integral uses the caller-supplied tetrahedron rule.
 * coefficients layout: [mode][cell][monomial][component].  The returned
 * row-major matrix includes 1/(4*pi), but not permeability.
 */
std::vector<double> TetHCurlReducedGram(
    const std::vector<double>& cell_verts,
    const std::vector<std::array<int,3>>& exponents,
    const std::vector<double>& coefficients,
    int n_modes,
    const std::vector<double>& ref_points,
    const std::vector<double>& ref_weights);
void TriPotentialMomentsUpTo4(const double V[3][3], const double r[3],
                              double out[35]);                                    /* total-degree <= 4 moments */
void TriPotentialMomentsUpTo2(const double V[3][3], const double r[3],
                              double out[10]);                                    /* total-degree <= 2 moments */
void TriPotentialMomentsDirectionalUpTo4(
    const double V[3][3],const double dV[3][3],const double r[3],const double dr[3],
    double value[35],double direction[35]);
void TriPotentialMomentsDirectionalUpTo2(
    const double V[3][3],const double dV[3][3],const double r[3],const double dr[3],
    double value[10],double direction[10]);
void TetVolFieldLinear(const double V[4][3], const double r[3], double rho0,
                       const double g[3], double out[3]);                          /* linear volume charge */
void TetVolFieldQuadratic(const double V[4][3], const double r[3], double rho0,
                          const double g[3], const double Q[3][3], double out[3]); /* quadratic volume charge */
void TetVolFieldCubic(const double V[4][3], const double r[3],
                      const double coefficient[20], double out[3]);              /* total-degree <= 3 volume charge */
void TetVolFieldCubicBasis(const double V[4][3], const double r[3],
                           double out[20][3]);                                   /* fields of physical monomials */
void TetVolFieldBasisUpTo6(const double V[4][3], const double r[3],
                           double out[84][3]);                                   /* fields through total degree 6 */
void LinTriField(const double V[3][3], const double r[3], double sigma0,
                 const double s[3], double out[3]);                                /* linear surface charge */
void QuadTriField(const double V[3][3], const double r[3], double sigma0,
                  const double s[3], const double S[3][3], double out[3]);         /* quadratic surface charge */
void QuadTriFieldBasis(const double V[3][3], const double r[3],
                       double out[10][3]);                                        /* fields of physical monomials */
/* Receiver Hessian d2H_k/dr_j dr_l of the same monomial fields, out[i][k][j][l];
 * receivers off the source plane (false inside the near-plane limit). */
bool QuadTriFieldBasisHessian(const double V[3][3], const double r[3],
                              double out[10][3][3][3]);
void TriFieldBasisUpTo4(const double V[3][3], const double r[3],
                        double out[35][3]);                                       /* fields through total degree 4 */
void CubicTriField(const double V[3][3], const double r[3],
                   const double coefficient[20], double out[3]);                  /* total-degree <= 3 surface charge */
/* Forward geometry/coefficient derivative of the same exact affine TET/TRI
 * field kernels.  Both value and direction exclude 1/(4*pi).  These routines
 * differentiate the closed-form moment formulas; no finite-difference or
 * observation quadrature is used. */
void TetVolFieldLinearDirectional(
    const double V[4][3], const double dV[4][3],
    const double r[3], const double dr[3],
    double rho0, double drho0, const double g[3], const double dg[3],
    double value[3], double direction[3]);
void QuadTriFieldDirectional(
    const double V[3][3], const double dV[3][3],
    const double r[3], const double dr[3],
    double sigma0, double dsigma0,
    const double s[3], const double ds[3],
    const double S[3][3], const double dS[3][3],
    double value[3], double direction[3]);

/* Closest point on a flat triangle / in a tetrahedron to p -- the Duffy singularity origin x0 for the
 * order>=3 / curved singular-quadrature charge-potential path (PhiAtHO_Duffy).  out[3]. */
void ClosestPointTriangle(const double p[3], const double a[3], const double b[3], const double c[3],
                          double out[3]);
void ClosestPointTet(const double V[4][3], const double p[3], double out[3]);

/* CURVED (isoparametric P2) panel support.  ClosestRefTri: xi0 = argmin|X(xi)-p|^2 in reference coords
 * (out[2]).  CurvedTriPotential: INT_curvedtri xi^e0 eta^e1 / |p-X(xi)| dA_curved via the reference Duffy from
 * xi0, evaluating the curved P2 map X(xi) + curved area element at each point.  nodes = 6x3 P2 nodes (corners
 * 0,1,2 ; mid-edges 3=(0-1),4=(1-2),5=(2-0)); gl/gw = an nq-point Gauss-Legendre rule on [0,1]. */
void ClosestRefTri(const double nodes[6][3], const double p[3], double xi0[2]);
double CurvedTriPotential(const double nodes[6][3], int e0, int e1, const double p[3],
                          const double* gl, const double* gw, int nq,
                          bool include_measure = true);

/* CURVED (isoparametric P2) tetrahedron VOLUME-charge support.  nodes = 10x3 P2 nodes (corners 0,1,2,3 ;
 * mid-edges 4=(0-1),5=(1-2),6=(2-0),7=(0-3),8=(1-3),9=(2-3)).  CurvedTetPotential: INT_curvedtet
 * xi^e0 eta^e1 zeta^e2 / |p-X(xi)| dV_curved via the reference Duffy from xi0=ClosestRefTet. */
void ClosestRefTet(const double nodes[10][3], const double p[3], double xi0[3]);
double CurvedTetPotential(const double nodes[10][3], int e0, int e1, int e2, const double p[3],
                          const double* gl, const double* gw, int nq,
                          bool include_measure = true);

/* OUTER-quadrature helpers for the curved charge Gram: curved physical point X(xi) + curved MEASURE (area
 * element dA = |Xu x Xv| for a P2 face, volume element dV = |det dX/dxi| for a P2 tet) at a reference point. */
void CurvedTriMapMeasure(const double nodes[6][3], double xi, double eta, double X[3], double& dA);
void CurvedTetMapMeasure(const double nodes[10][3], double xi, double eta, double zeta, double X[3], double& dV);

/* Affine constant-volume-charge self energy and analytic directional shape
 * derivatives for one TET/HEX/WEDGE cell.  The scalar is
 *   (4*pi)^-1 INT_D INT_D |x-y|^-1 dx dy.
 * `cell_type` is 0=TET (4 nodes), 1=HEX (8 nodes), 2=WEDGE (6 nodes), with
 * the usual corner ordering. `node_velocities` is row-major [mode][node][3].
 * The implementation uses the existing exact PhiTet singular inner kernel
 * and the Hadamard boundary derivative; no finite difference and no FE basis
 * reconstruction occurs here.  Return layout is [value,dvalue_0,...]. */
std::vector<double> AffineCellSelfEnergyShapeDerivative(
    int cell_type, const std::vector<double>& nodes,
    const std::vector<double>& node_velocities, int n_modes);

} // namespace rad_hdiv
#endif
