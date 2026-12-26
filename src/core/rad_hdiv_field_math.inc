/* Shared mathematical routes from rad_hdiv_vim.cpp.
 * CPU: exported native functions; CUDA: device functions in a separate namespace.
 * Do not include scheduling/FE objects in the device build. */
// Device callers may include this file again in a separate namespace for FP32.
// The default expands back to the original double types and literal tokens.
#if defined(RAD_FIELD_DEVICE_KERNELS) && defined(RAD_FIELD_DEVICE_FP32)
#define RAD_FIELD_REAL float
#define RAD_FIELD_CONSTANT(value) value##f
#define RAD_FIELD_RANGE(double_value, float_value) float_value
#else
#define RAD_FIELD_REAL double
#define RAD_FIELD_CONSTANT(value) value
#define RAD_FIELD_RANGE(double_value, float_value) double_value
#endif

namespace RAD_FIELD_NAMESPACE {

RAD_FIELD_KERNEL inline bool FieldIsFinite(RAD_FIELD_REAL value) {
#ifdef RAD_FIELD_DEVICE_KERNELS
    return isfinite(value);
#else
    return std::isfinite(value);
#endif
}

// CPU keeps degree-18 potential support. CUDA field scratch is sized to six,
// the highest retained RadFld volume degree; recurrence bounds are unchanged.
template<class T> RAD_FIELD_KERNEL inline T FieldMin(T a,T b) { return b<a?b:a; }
template<class T> RAD_FIELD_KERNEL inline T FieldMax(T a,T b) { return a<b?b:a; }
template<class Iterator,class T> RAD_FIELD_KERNEL inline void FieldFill(Iterator a,Iterator b,const T& value) { while(a!=b) *a++=value; }
template<class T,std::size_t N> RAD_FIELD_KERNEL inline T* FieldBegin(T (&a)[N]) { return a; }
template<class T,std::size_t N> RAD_FIELD_KERNEL inline T* FieldEnd(T (&a)[N]) { return a+N; }
#ifdef RAD_FIELD_DEVICE_KERNELS
#include "rad_hdiv_field_kernel_api.inc"
#endif


#ifndef RAD_FIELD_DEVICE_KERNELS
std::vector<RAD_FIELD_REAL> AffineCellSelfEnergyShapeDerivative(
    int cell_type, const std::vector<RAD_FIELD_REAL>& nodes,
    const std::vector<RAD_FIELD_REAL>& node_velocities, int n_modes)
{
    const int nn = cell_type == 0 ? 4 : (cell_type == 1 ? 8 : (cell_type == 2 ? 6 : 0));
    if (!nn) throw std::invalid_argument("cell_type must be 0 (TET), 1 (HEX), or 2 (WEDGE)");
    if ((int)nodes.size() != 3*nn)
        throw std::invalid_argument("nodes has the wrong size for cell_type");
    if (n_modes < 0 || (int)node_velocities.size() != n_modes*3*nn)
        throw std::invalid_argument("node_velocities must have shape (n_modes,nodes,3)");
    for (RAD_FIELD_REAL x : nodes) if (!std::isfinite(x))
        throw std::invalid_argument("nodes must be finite");
    for (RAD_FIELD_REAL x : node_velocities) if (!std::isfinite(x))
        throw std::invalid_argument("node_velocities must be finite");

    std::vector<std::array<int,4>> tets;
    if (cell_type == 0) tets = {{0,1,2,3}};
    else if (cell_type == 1) tets = {
        {0,1,2,6},{0,2,3,6},{0,3,7,6},{0,7,4,6},{0,4,5,6},{0,5,1,6}};
    else tets = {{0,1,2,3},{1,2,4,3},{2,4,5,3}};

    auto tet_vertices = [&](const std::array<int,4>& ti, RAD_FIELD_REAL V[4][3]) {
        for (int i=0;i<4;++i) for (int k=0;k<3;++k) V[i][k]=nodes[3*ti[i]+k];
    };
    auto det6 = [](const RAD_FIELD_REAL V[4][3]) {
        const RAD_FIELD_REAL ax=V[1][0]-V[0][0], ay=V[1][1]-V[0][1], az=V[1][2]-V[0][2];
        const RAD_FIELD_REAL bx=V[2][0]-V[0][0], by=V[2][1]-V[0][1], bz=V[2][2]-V[0][2];
        const RAD_FIELD_REAL cx=V[3][0]-V[0][0], cy=V[3][1]-V[0][1], cz=V[3][2]-V[0][2];
        return ax*(by*cz-bz*cy)-ay*(bx*cz-bz*cx)+az*(bx*cy-by*cx);
    };
    for (const auto& ti:tets) { RAD_FIELD_REAL V[4][3]; tet_vertices(ti,V); if (std::fabs(det6(V)) < RAD_FIELD_CONSTANT(1e-18))
        throw std::invalid_argument("degenerate affine cell decomposition"); }

    // Same 4^3 smooth outer rule used by the production affine TET ChargeGram.
    const RAD_FIELD_REAL gx[4]={RAD_FIELD_CONSTANT(0.06943184420297371),RAD_FIELD_CONSTANT(0.33000947820757187),RAD_FIELD_CONSTANT(0.66999052179242813),RAD_FIELD_CONSTANT(0.93056815579702629)};
    const RAD_FIELD_REAL gw[4]={RAD_FIELD_CONSTANT(0.17392742256872693),RAD_FIELD_CONSTANT(0.32607257743127307),RAD_FIELD_CONSTANT(0.32607257743127307),RAD_FIELD_CONSTANT(0.17392742256872693)};
    constexpr RAD_FIELD_REAL inv4pi=RAD_FIELD_CONSTANT(0.07957747154594766788);
    RAD_FIELD_REAL energy=RAD_FIELD_CONSTANT(0.0);
    for (const auto& tt:tets) {
        RAD_FIELD_REAL VT[4][3]; tet_vertices(tt,VT); const RAD_FIELD_REAL jac=std::fabs(det6(VT));
        for(int ia=0;ia<4;++ia) for(int ib=0;ib<4;++ib) for(int ic=0;ic<4;++ic) {
            const RAD_FIELD_REAL a=gx[ia], b=gx[ib], c=gx[ic];
            const RAD_FIELD_REAL l1=a, l2=b*(1-a), l3=c*(1-a)*(1-b);
            RAD_FIELD_REAL p[3]; for(int k=0;k<3;++k) p[k]=VT[0][k]+l1*(VT[1][k]-VT[0][k])+l2*(VT[2][k]-VT[0][k])+l3*(VT[3][k]-VT[0][k]);
            RAD_FIELD_REAL phi=RAD_FIELD_CONSTANT(0.0); for(const auto& ts:tets) { RAD_FIELD_REAL VS[4][3]; tet_vertices(ts,VS); phi+=PhiTet(VS,p); }
            energy += gw[ia]*gw[ib]*gw[ic]*(1-a)*(1-a)*(1-b)*jac*phi;
        }
    }

    // Extract boundary triangles: a sorted face occurring once is on dD.
    struct Face { std::array<int,3> oriented; int count=0; };
    std::map<std::array<int,3>,Face> faces;
    const int lf[4][3]={{1,2,3},{0,3,2},{0,1,3},{0,2,1}};
    for(const auto& t:tets) for(const auto& f:lf) {
        std::array<int,3> o={t[f[0]],t[f[1]],t[f[2]]}, key=o;
        std::sort(key.begin(),key.end()); auto& rec=faces[key]; if(rec.count++==0) rec.oriented=o;
    }
    RAD_FIELD_REAL center[3]={0,0,0}; for(int i=0;i<nn;++i) for(int k=0;k<3;++k) center[k]+=nodes[3*i+k]/nn;
    std::vector<RAD_FIELD_REAL> out((size_t)n_modes+1,RAD_FIELD_CONSTANT(0.0)); out[0]=energy*inv4pi;
    std::vector<RAD_FIELD_REAL> mean_velocity((size_t)n_modes*3,RAD_FIELD_CONSTANT(0.0));
    for(int m=0;m<n_modes;++m) for(int i=0;i<nn;++i) for(int k=0;k<3;++k)
        mean_velocity[3*m+k]+=node_velocities[(m*nn+i)*3+k]/nn;
    const RAD_FIELD_REAL dun[7][4]={{RAD_FIELD_CONSTANT(1.)/3,RAD_FIELD_CONSTANT(1.)/3,RAD_FIELD_CONSTANT(1.)/3,RAD_FIELD_CONSTANT(.225)},{RAD_FIELD_CONSTANT(.0597158717),RAD_FIELD_CONSTANT(.4701420641),RAD_FIELD_CONSTANT(.4701420641),RAD_FIELD_CONSTANT(.1323941527)},{RAD_FIELD_CONSTANT(.4701420641),RAD_FIELD_CONSTANT(.0597158717),RAD_FIELD_CONSTANT(.4701420641),RAD_FIELD_CONSTANT(.1323941527)},{RAD_FIELD_CONSTANT(.4701420641),RAD_FIELD_CONSTANT(.4701420641),RAD_FIELD_CONSTANT(.0597158717),RAD_FIELD_CONSTANT(.1323941527)},{RAD_FIELD_CONSTANT(.7974269853),RAD_FIELD_CONSTANT(.1012865073),RAD_FIELD_CONSTANT(.1012865073),RAD_FIELD_CONSTANT(.1259391805)},{RAD_FIELD_CONSTANT(.1012865073),RAD_FIELD_CONSTANT(.7974269853),RAD_FIELD_CONSTANT(.1012865073),RAD_FIELD_CONSTANT(.1259391805)},{RAD_FIELD_CONSTANT(.1012865073),RAD_FIELD_CONSTANT(.1012865073),RAD_FIELD_CONSTANT(.7974269853),RAD_FIELD_CONSTANT(.1259391805)}};
    for(const auto& kv:faces) if(kv.second.count==1) {
        auto f=kv.second.oriented; RAD_FIELD_REAL A[3],B[3],C[3]; for(int k=0;k<3;++k){A[k]=nodes[3*f[0]+k];B[k]=nodes[3*f[1]+k];C[k]=nodes[3*f[2]+k];}
        RAD_FIELD_REAL e1[3]={B[0]-A[0],B[1]-A[1],B[2]-A[2]},e2[3]={C[0]-A[0],C[1]-A[1],C[2]-A[2]};
        RAD_FIELD_REAL av[3]={RAD_FIELD_CONSTANT(.5)*(e1[1]*e2[2]-e1[2]*e2[1]),RAD_FIELD_CONSTANT(.5)*(e1[2]*e2[0]-e1[0]*e2[2]),RAD_FIELD_CONSTANT(.5)*(e1[0]*e2[1]-e1[1]*e2[0])};
        RAD_FIELD_REAL fc[3]={(A[0]+B[0]+C[0])/3,(A[1]+B[1]+C[1])/3,(A[2]+B[2]+C[2])/3};
        if(av[0]*(fc[0]-center[0])+av[1]*(fc[1]-center[1])+av[2]*(fc[2]-center[2])<0) for(RAD_FIELD_REAL& z:av) z=-z;
        for(const auto& q:dun) {
            RAD_FIELD_REAL p[3]; for(int k=0;k<3;++k)p[k]=q[0]*A[k]+q[1]*B[k]+q[2]*C[k];
            RAD_FIELD_REAL phi=0; for(const auto& ts:tets){RAD_FIELD_REAL V[4][3];tet_vertices(ts,V);phi+=PhiTet(V,p);}
            for(int m=0;m<n_modes;++m){RAD_FIELD_REAL vn=0;for(int k=0;k<3;++k){RAD_FIELD_REAL v=q[0]*node_velocities[(m*nn+f[0])*3+k]+q[1]*node_velocities[(m*nn+f[1])*3+k]+q[2]*node_velocities[(m*nn+f[2])*3+k]-mean_velocity[3*m+k];vn+=v*av[k];}out[m+1]+=2*inv4pi*q[3]*vn*phi;}
        }
    }
    for(int m=0;m<n_modes;++m) {
        bool translation=true;
        for(int i=1;i<nn&&translation;++i) for(int k=0;k<3;++k)
            if(node_velocities[(m*nn+i)*3+k]!=node_velocities[(m*nn)*3+k]) { translation=false; break; }
        if(translation) out[m+1]=RAD_FIELD_CONSTANT(0.0);
    }
    return out;
}
#endif


static const RAD_FIELD_REAL PI = RAD_FIELD_CONSTANT(3.14159265358979323846);
static const RAD_FIELD_REAL INV_FOUR_PI = RAD_FIELD_CONSTANT(1.0) / (RAD_FIELD_CONSTANT(4.0) * PI);

// ---- analytic charge-Gram potentials (M2: the Wilton surface + phi_tet volume integrals) ----
// Small raw-double3 vector helpers (local; the file's Vec3 is std::array<double,3>).
RAD_FIELD_KERNEL static inline RAD_FIELD_REAL v3dot(const RAD_FIELD_REAL a[3], const RAD_FIELD_REAL b[3]) { return a[0]*b[0]+a[1]*b[1]+a[2]*b[2]; }
RAD_FIELD_KERNEL static inline void   v3cross(const RAD_FIELD_REAL a[3], const RAD_FIELD_REAL b[3], RAD_FIELD_REAL o[3])
{ o[0]=a[1]*b[2]-a[2]*b[1]; o[1]=a[2]*b[0]-a[0]*b[2]; o[2]=a[0]*b[1]-a[1]*b[0]; }
RAD_FIELD_KERNEL static inline RAD_FIELD_REAL v3nrm(const RAD_FIELD_REAL a[3]) { return std::sqrt(v3dot(a,a)); }

// Cross the unnormalized tangent before dividing by its length.
RAD_FIELD_KERNEL static void EdgePerpendicular(const RAD_FIELD_REAL offset[3], const RAD_FIELD_REAL tangent[3],
                              RAD_FIELD_REAL length, RAD_FIELD_REAL along, const RAD_FIELD_REAL other[3],
                              RAD_FIELD_REAL perpendicular[3])
{
    const RAD_FIELD_REAL* near_offset=along>length/RAD_FIELD_CONSTANT(2.0) ? other : offset;
    v3cross(near_offset,tangent,perpendicular);
    for (int k=0;k<3;++k) perpendicular[k]/=length;
}

RAD_FIELD_KERNEL static RAD_FIELD_REAL EdgeDistanceSquared(
    const RAD_FIELD_REAL offset[3], const RAD_FIELD_REAL tangent[3], RAD_FIELD_REAL length,
    RAD_FIELD_REAL along, const RAD_FIELD_REAL other[3])
{
    RAD_FIELD_REAL perpendicular[3];
    EdgePerpendicular(offset,tangent,length,along,other,perpendicular);
    return v3dot(perpendicular,perpendicular);
}

// Evaluate the endpoint projection relative to that endpoint. L-l0 loses
// the signed endpoint separation when the target is close to B.
RAD_FIELD_KERNEL static RAD_FIELD_REAL EdgeEndCoordinate(
    const RAD_FIELD_REAL b[3], const RAD_FIELD_REAL r[3], const RAD_FIELD_REAL unit[3],
    RAD_FIELD_REAL length, RAD_FIELD_REAL along)
{
    (void)length;
    (void)along;
    const RAD_FIELD_REAL offset[3]={b[0]-r[0],b[1]-r[1],b[2]-r[2]};
    return v3dot(offset,unit);
}

// Integral of 1/R along the segment. Rationalize R-|s| for endpoints
// straddling the edge foot, where Rm+Rp-length can round to zero.
RAD_FIELD_KERNEL static RAD_FIELD_REAL EdgeInverseRadiusIntegral(RAD_FIELD_REAL sm, RAD_FIELD_REAL sp, RAD_FIELD_REAL length,
                                        RAD_FIELD_REAL radius2, RAD_FIELD_REAL rm, RAD_FIELD_REAL rp)
{
    const RAD_FIELD_REAL am=std::fabs(sm), ap=std::fabs(sp);
    const RAD_FIELD_REAL excess_m=rm>RAD_FIELD_CONSTANT(0.0) ? radius2/(rm+am) : RAD_FIELD_CONSTANT(0.0);
    const RAD_FIELD_REAL excess_p=rp>RAD_FIELD_CONSTANT(0.0) ? radius2/(rp+ap) : RAD_FIELD_CONSTANT(0.0);
    const RAD_FIELD_REAL deficit=RAD_FIELD_CONSTANT(2.0)*FieldMax(RAD_FIELD_CONSTANT(0.0),FieldMax(sm,-sp))+excess_m+excess_p;
    return deficit>RAD_FIELD_RANGE(1e-300, 1e-37f) ? std::log1p(RAD_FIELD_CONSTANT(2.0)*length/deficit) : RAD_FIELD_CONSTANT(0.0);
}


// ---- well-separated targets: source quadrature instead of the closed forms ----
// The closed-form polynomial field kernels below recur in the target frame
// (upward edge recurrence in d^2, in-plane recurrence in h^2, binomial
// re-expansion about the edge foot point).  Each step cancels terms that grow
// like (distance/size)^2, so a degree-six HEX BDM2 source loses all digits
// thirty cell sizes away.  There the integrand is smooth, and a collapsed
// Gauss-Legendre rule sized by the Bernstein-ellipse rate of the nearest
// kernel singularity is accurate to rounding.
namespace {

constexpr int FAR_MAX_NODES = 24;
// Targets closer than this multiple of the source circumradius keep the
// closed forms, which are accurate to about 1e-11 there.
constexpr RAD_FIELD_REAL FAR_RATIO = RAD_FIELD_CONSTANT(2.0);
// A linear charge cancels less: up to here its closed form is accurate to about 1e-11 too, in a tenth of the time of the rule.
constexpr RAD_FIELD_REAL LINEAR_FAR_RATIO = RAD_FIELD_RANGE(6.0, 2.0f);
// Half of ln(1e14): ellipse^(-2n) <= 1e-14.  A 1e-16 target measured the
// same field error, which the charge-neutral cancellation bounds instead.
constexpr RAD_FIELD_REAL FAR_DIGITS = RAD_FIELD_CONSTANT(16.1);

struct GaussLegendreTable {
    RAD_FIELD_REAL x[FAR_MAX_NODES + 1][FAR_MAX_NODES];
    RAD_FIELD_REAL w[FAR_MAX_NODES + 1][FAR_MAX_NODES];
#ifndef RAD_FIELD_DEVICE_KERNELS
    GaussLegendreTable() {
        for (int n = 1; n <= FAR_MAX_NODES; ++n) {
            for (int i = 0; i < n; ++i) {
                RAD_FIELD_REAL t = std::cos(PI*(i + RAD_FIELD_CONSTANT(0.75))/(n + RAD_FIELD_CONSTANT(0.5)));
                RAD_FIELD_REAL derivative = RAD_FIELD_CONSTANT(1.0);
                for (int iteration = 0; iteration < 100; ++iteration) {
                    RAD_FIELD_REAL p0 = RAD_FIELD_CONSTANT(1.0), p1 = t;
                    for (int k = 2; k <= n; ++k) {
                        const RAD_FIELD_REAL p2 = ((RAD_FIELD_CONSTANT(2.0)*k - RAD_FIELD_CONSTANT(1.0))*t*p1 - (k - RAD_FIELD_CONSTANT(1.0))*p0)/k;
                        p0 = p1; p1 = p2;
                    }
                    derivative = n*(t*p1 - p0)/(t*t - RAD_FIELD_CONSTANT(1.0));
                    const RAD_FIELD_REAL step = p1/derivative;
                    t -= step;
                    if (std::fabs(step) < RAD_FIELD_CONSTANT(1e-16)) break;
                }
                // Map [-1,1] to [0,1]: halve the weight.
                x[n][i] = RAD_FIELD_CONSTANT(0.5)*(RAD_FIELD_CONSTANT(1.0) - t);
                w[n][i] = RAD_FIELD_CONSTANT(1.0)/((RAD_FIELD_CONSTANT(1.0) - t*t)*derivative*derivative);
            }
        }
    }
#endif

};

#ifdef RAD_FIELD_DEVICE_KERNELS
__device__ __constant__ GaussLegendreTable DeviceFarGauss;
RAD_FIELD_KERNEL const GaussLegendreTable& FarGauss() { return DeviceFarGauss; }
#else
const GaussLegendreTable& FarGauss()
{
    static const GaussLegendreTable table;
    return table;
}
#endif


// Ratio of target distance to source circumradius, both from the centroid.
RAD_FIELD_KERNEL RAD_FIELD_REAL FarRatio(const RAD_FIELD_REAL (*V)[3], int N, const RAD_FIELD_REAL r[3])
{
    RAD_FIELD_REAL center[3] = {RAD_FIELD_CONSTANT(0.0), RAD_FIELD_CONSTANT(0.0), RAD_FIELD_CONSTANT(0.0)};
    for (int i = 0; i < N; ++i)
        for (int k = 0; k < 3; ++k) center[k] += V[i][k]/N;
    RAD_FIELD_REAL radius2 = RAD_FIELD_CONSTANT(0.0);
    for (int i = 0; i < N; ++i) {
        RAD_FIELD_REAL d2 = RAD_FIELD_CONSTANT(0.0);
        for (int k = 0; k < 3; ++k) d2 += (V[i][k] - center[k])*(V[i][k] - center[k]);
        radius2 = FieldMax(radius2, d2);
    }
    RAD_FIELD_REAL distance2 = RAD_FIELD_CONSTANT(0.0);
    for (int k = 0; k < 3; ++k) distance2 += (r[k] - center[k])*(r[k] - center[k]);
    if (!(radius2 > RAD_FIELD_CONSTANT(0.0))) return RAD_FIELD_CONSTANT(0.0);
    return std::sqrt(distance2/radius2);
}

// Gauss points per collapsed direction for a total-degree `degree` density,
// or 0 to keep the closed form.  The integrand is analytic inside the
// Bernstein ellipse through the kernel singularity, so the error falls like
// ellipse^(-2n); the extra points integrate the density and collapse factors.
RAD_FIELD_KERNEL int FarNodes(RAD_FIELD_REAL ratio, int degree)
{
    if (!(ratio >= FAR_RATIO)) return 0;
    const RAD_FIELD_REAL ellipse = ratio + std::sqrt(ratio*ratio - RAD_FIELD_CONSTANT(1.0));
    const int kernel = static_cast<int>(std::ceil(FAR_DIGITS/std::log(ellipse)));
    // A Gauss rule of n points integrates degree 2n-1 exactly.  The density
    // times the collapse factors has degree `degree + 2` in the first
    // collapsed direction, so only the remaining 2n - degree - 2 orders of the
    // kernel's Taylor series converge; they must also beat the cancellation
    // between monomial fields that sum to a charge-neutral element.
    const int n = kernel + (degree + 3)/2;
    return FieldMin(n, FAR_MAX_NODES);
}

// Monomials x^alpha through `degree` in PotentialMomentIndex order.
RAD_FIELD_KERNEL int FarMonomials(const RAD_FIELD_REAL x[3], int degree, RAD_FIELD_REAL* monomial)
{
    RAD_FIELD_REAL px[7], py[7], pz[7];
    px[0] = py[0] = pz[0] = RAD_FIELD_CONSTANT(1.0);
    for (int p = 1; p <= degree; ++p) {
        px[p] = px[p-1]*x[0]; py[p] = py[p-1]*x[1]; pz[p] = pz[p-1]*x[2];
    }
    int index = 0;
    for (int total = 0; total <= degree; ++total)
        for (int ax = 0; ax <= total; ++ax)
            for (int ay = 0; ay <= total-ax; ++ay)
                monomial[index++] = px[ax]*py[ay]*pz[total-ax-ay];
    return index;
}

// Field of every physical monomial through `degree` (PotentialMomentIndex
// order) from a flat tetrahedron: out[i] += INT_T x^alpha_i (r-x)/|r-x|^3.
RAD_FIELD_KERNEL void TetFarMonomialFields(const RAD_FIELD_REAL V[4][3], const RAD_FIELD_REAL r[3], int degree,
                          int n, RAD_FIELD_REAL (*out)[3])
{
    const auto& gauss = FarGauss();
    const RAD_FIELD_REAL e1[3] = {V[1][0]-V[0][0], V[1][1]-V[0][1], V[1][2]-V[0][2]};
    const RAD_FIELD_REAL e2[3] = {V[2][0]-V[0][0], V[2][1]-V[0][1], V[2][2]-V[0][2]};
    const RAD_FIELD_REAL e3[3] = {V[3][0]-V[0][0], V[3][1]-V[0][1], V[3][2]-V[0][2]};
    RAD_FIELD_REAL c23[3]; v3cross(e2, e3, c23);
    const RAD_FIELD_REAL jacobian = std::fabs(v3dot(e1, c23));
    RAD_FIELD_REAL monomial[84];
    for (int iu = 0; iu < n; ++iu)
        for (int iv = 0; iv < n; ++iv)
            for (int iw = 0; iw < n; ++iw) {
                const RAD_FIELD_REAL u = gauss.x[n][iu], v = gauss.x[n][iv], w = gauss.x[n][iw];
                const RAD_FIELD_REAL l1 = u, l2 = (RAD_FIELD_CONSTANT(1.0)-u)*v, l3 = (RAD_FIELD_CONSTANT(1.0)-u)*(RAD_FIELD_CONSTANT(1.0)-v)*w;
                RAD_FIELD_REAL x[3];
                for (int k = 0; k < 3; ++k)
                    x[k] = V[0][k] + l1*e1[k] + l2*e2[k] + l3*e3[k];
                const RAD_FIELD_REAL d[3] = {r[0]-x[0], r[1]-x[1], r[2]-x[2]};
                const RAD_FIELD_REAL d2 = v3dot(d, d);
                const RAD_FIELD_REAL weight = gauss.w[n][iu]*gauss.w[n][iv]*gauss.w[n][iw]
                    *jacobian*(RAD_FIELD_CONSTANT(1.0)-u)*(RAD_FIELD_CONSTANT(1.0)-u)*(RAD_FIELD_CONSTANT(1.0)-v)/(d2*std::sqrt(d2));
                const int count = FarMonomials(x, degree, monomial);
                for (int i = 0; i < count; ++i) {
                    const RAD_FIELD_REAL scale = weight*monomial[i];
                    for (int k = 0; k < 3; ++k) out[i][k] += scale*d[k];
                }
            }
}

// Triangle analogue: out[i] += INT_T x^alpha_i (r-x)/|r-x|^3 dS.
RAD_FIELD_KERNEL void TriFarMonomialFields(const RAD_FIELD_REAL V[3][3], const RAD_FIELD_REAL r[3], int degree,
                          int n, RAD_FIELD_REAL (*out)[3])
{
    const auto& gauss = FarGauss();
    const RAD_FIELD_REAL e1[3] = {V[1][0]-V[0][0], V[1][1]-V[0][1], V[1][2]-V[0][2]};
    const RAD_FIELD_REAL e2[3] = {V[2][0]-V[0][0], V[2][1]-V[0][1], V[2][2]-V[0][2]};
    RAD_FIELD_REAL normal[3]; v3cross(e1, e2, normal);
    const RAD_FIELD_REAL jacobian = v3nrm(normal);
    RAD_FIELD_REAL monomial[84];
    for (int iu = 0; iu < n; ++iu)
        for (int iv = 0; iv < n; ++iv) {
            const RAD_FIELD_REAL u = gauss.x[n][iu], v = gauss.x[n][iv];
            const RAD_FIELD_REAL l1 = u, l2 = (RAD_FIELD_CONSTANT(1.0)-u)*v;
            RAD_FIELD_REAL x[3];
            for (int k = 0; k < 3; ++k) x[k] = V[0][k] + l1*e1[k] + l2*e2[k];
            const RAD_FIELD_REAL d[3] = {r[0]-x[0], r[1]-x[1], r[2]-x[2]};
            const RAD_FIELD_REAL d2 = v3dot(d, d);
            const RAD_FIELD_REAL weight = gauss.w[n][iu]*gauss.w[n][iv]
                *jacobian*(RAD_FIELD_CONSTANT(1.0)-u)/(d2*std::sqrt(d2));
            const int count = FarMonomials(x, degree, monomial);
            for (int i = 0; i < count; ++i) {
                const RAD_FIELD_REAL scale = weight*monomial[i];
                for (int k = 0; k < 3; ++k) out[i][k] += scale*d[k];
            }
        }
}

} // namespace

// Exact INT_T 1/|r-r'| dA' over a flat triangle (V0,V1,V2) at obs r -- the Wilton/Graglia analytic
// triangle potential (Wilton-Rao-Glisson, IEEE TAP 32(3):276, 1984).  Pure 1/r integral (NO 1/4pi).
// Port of examples reference radia.vim._core.tri_potential (scalar form); same edge formula as
// rad_poly_analytical.cpp::RadScalarPotentialFromTriangleFaceGlobal's I_scalar.
RAD_FIELD_KERNEL static RAD_FIELD_REAL polygon_potential(const RAD_FIELD_REAL (*V)[3], int corners, const RAD_FIELD_REAL r[3])
{
    RAD_FIELD_REAL e1[3], e2[3], n[3];
    for (int k=0;k<3;k++){ e1[k]=V[1][k]-V[0][k]; e2[k]=V[2][k]-V[0][k]; }
    v3cross(e1,e2,n); RAD_FIELD_REAL nl=v3nrm(n); if (nl<RAD_FIELD_RANGE(1e-300, 1e-37f)) return RAD_FIELD_CONSTANT(0.0);
    for (int k=0;k<3;k++) n[k]/=nl;
    RAD_FIELD_REAL rmv0[3]; for (int k=0;k<3;k++) rmv0[k]=r[k]-V[0][k];
    RAD_FIELD_REAL d = v3dot(rmv0,n);                                   // signed height above the plane
    RAD_FIELD_REAL p[3]; for (int k=0;k<3;k++) p[k]=r[k]-d*n[k];         // projection onto the plane
    RAD_FIELD_REAL ad = std::fabs(d);
    RAD_FIELD_REAL I = RAD_FIELD_CONSTANT(0.0);
    for (int i=0;i<corners;i++){
        const RAD_FIELD_REAL* a = V[i];
        const RAD_FIELD_REAL* b = V[(i+1)%corners];
        RAD_FIELD_REAL lh[3]; for (int k=0;k<3;k++) lh[k]=b[k]-a[k];
        RAD_FIELD_REAL ll=v3nrm(lh); if (ll<RAD_FIELD_RANGE(1e-300, 1e-37f)) continue; for (int k=0;k<3;k++) lh[k]/=ll;
        RAD_FIELD_REAL uh[3]; v3cross(lh,n,uh);                         // in-plane unit normal to the edge
        RAD_FIELD_REAL ap[3]; for (int k=0;k<3;k++) ap[k]=a[k]-p[k];
        RAD_FIELD_REAL bp[3]; for (int k=0;k<3;k++) bp[k]=b[k]-p[k];
        RAD_FIELD_REAL sm = v3dot(ap,lh), sp = v3dot(bp,lh);
        RAD_FIELD_REAL ra[3], rb[3]; for (int k=0;k<3;k++){ ra[k]=r[k]-a[k]; rb[k]=r[k]-b[k]; }
        RAD_FIELD_REAL Rm = v3nrm(ra), Rp = v3nrm(rb);
        // Here the subtraction amplifies rounding by at most 32. Near an
        // edge use the perpendicular-frame form before the log loses digits.
        const RAD_FIELD_REAL dm=Rm+sm, dp=Rp+sp;
        if (dm>Rm/RAD_FIELD_CONSTANT(32.0) && dp>Rp/RAD_FIELD_CONSTANT(32.0)) {
            const RAD_FIELD_REAL P0=v3dot(ap,uh);
            const RAD_FIELD_REAL R0sq=P0*P0+d*d;
            const RAD_FIELD_REAL beta=std::atan2(P0*sp,R0sq+ad*Rp)-std::atan2(P0*sm,R0sq+ad*Rm);
            I+=P0*std::log(dp/dm)-ad*beta;
            continue;
        }
        RAD_FIELD_REAL tangent[3], perpendicular[3];
        for (int k=0;k<3;++k) tangent[k]=b[k]-a[k];
        EdgePerpendicular(ra,tangent,ll,-sm,rb,perpendicular);
        const RAD_FIELD_REAL P0=-v3dot(perpendicular,n);
        const RAD_FIELD_REAL f=EdgeInverseRadiusIntegral(sm,sp,ll,v3dot(perpendicular,perpendicular),Rm,Rp);
        RAD_FIELD_REAL R0sq = P0*P0 + d*d;
        RAD_FIELD_REAL beta = std::atan2(P0*sp, R0sq+ad*Rp) - std::atan2(P0*sm, R0sq+ad*Rm);
        I += P0*f - ad*beta;
    }
    return I;
}

RAD_FIELD_KERNEL RAD_FIELD_REAL TriPotential(const RAD_FIELD_REAL V[3][3], const RAD_FIELD_REAL r[3])
{
    return polygon_potential(V, 3, r);
}

// Exact field INT_T (r-r')/|r-r'|^3 dA' of a UNIFORM (sigma=1) flat triangle = -grad_r TriPotential
// (the Wilton/Graglia triangle FIELD; vector form reusing the SAME per-edge quantities as TriPotential).
// NO 1/4pi.  Validated entry-by-entry vs radia.vim.flat_triangle_charge_field (machine precision).
RAD_FIELD_KERNEL void TriField(const RAD_FIELD_REAL V[3][3], const RAD_FIELD_REAL r[3], RAD_FIELD_REAL out[3])
{
    out[0]=out[1]=out[2]=RAD_FIELD_CONSTANT(0.0);
    RAD_FIELD_REAL e1[3], e2[3], n[3];
    for (int k=0;k<3;k++){ e1[k]=V[1][k]-V[0][k]; e2[k]=V[2][k]-V[0][k]; }
    v3cross(e1,e2,n); RAD_FIELD_REAL nl=v3nrm(n); if (nl<RAD_FIELD_RANGE(1e-300, 1e-37f)) return;
    for (int k=0;k<3;k++) n[k]/=nl;
    RAD_FIELD_REAL rmv0[3]; for (int k=0;k<3;k++) rmv0[k]=r[k]-V[0][k];
    RAD_FIELD_REAL d = v3dot(rmv0,n);                                   // signed height
    RAD_FIELD_REAL p[3]; for (int k=0;k<3;k++) p[k]=r[k]-d*n[k];        // projection
    RAD_FIELD_REAL ad = std::fabs(d);
    RAD_FIELD_REAL omega = RAD_FIELD_CONSTANT(0.0);
    for (int i=0;i<3;i++){
        const RAD_FIELD_REAL* a = V[i];
        const RAD_FIELD_REAL* b = V[(i+1)%3];
        RAD_FIELD_REAL lh[3]; for (int k=0;k<3;k++) lh[k]=b[k]-a[k];
        RAD_FIELD_REAL ll=v3nrm(lh); if (ll<RAD_FIELD_RANGE(1e-300, 1e-37f)) continue; for (int k=0;k<3;k++) lh[k]/=ll;
        RAD_FIELD_REAL uh[3]; v3cross(lh,n,uh);                         // in-plane unit normal to the edge
        RAD_FIELD_REAL ap[3]; for (int k=0;k<3;k++) ap[k]=a[k]-p[k];
        RAD_FIELD_REAL bp[3]; for (int k=0;k<3;k++) bp[k]=b[k]-p[k];
        RAD_FIELD_REAL sm = v3dot(ap,lh), sp = v3dot(bp,lh);
        RAD_FIELD_REAL ra[3], rb[3]; for (int k=0;k<3;k++){ ra[k]=r[k]-a[k]; rb[k]=r[k]-b[k]; }
        RAD_FIELD_REAL Rm = v3nrm(ra), Rp = v3nrm(rb);
        RAD_FIELD_REAL tangent[3], perpendicular[3];
        for (int k=0;k<3;++k) tangent[k]=b[k]-a[k];
        EdgePerpendicular(ra,tangent,ll,-sm,rb,perpendicular);
        const RAD_FIELD_REAL P0=-v3dot(perpendicular,n);
        const RAD_FIELD_REAL f=EdgeInverseRadiusIntegral(sm,sp,ll,v3dot(perpendicular,perpendicular),Rm,Rp);
        RAD_FIELD_REAL R0sq = P0*P0 + d*d;
        RAD_FIELD_REAL beta = std::atan2(P0*sp, R0sq+ad*Rp) - std::atan2(P0*sm, R0sq+ad*Rm);
        for (int k=0;k<3;k++) out[k] += f*uh[k];               // tangential (per-edge log term)
        omega += beta;
    }
    RAD_FIELD_REAL sgn = (d>0)?RAD_FIELD_CONSTANT(1.0):((d<0)?-RAD_FIELD_CONSTANT(1.0):RAD_FIELD_CONSTANT(0.0));
    for (int k=0;k<3;k++) out[k] += sgn*omega*n[k];            // normal (solid-angle term)
}

// Newtonian potential INT_tet 1/|P-r'| dV' of a uniform tetrahedron (4 verts) at P, via the divergence
// theorem (nabla'^2 R = 2/R): INT_V 1/R dV = (1/2) sum_{4 faces} d_face * INT_face 1/R dA', reusing
// TriPotential.  Port of radia.vim._core.phi_tet.
RAD_FIELD_KERNEL RAD_FIELD_REAL PhiTet(const RAD_FIELD_REAL V[4][3], const RAD_FIELD_REAL P[3])
{
    RAD_FIELD_REAL cen[3]={0,0,0};
    for (int i=0;i<4;i++) for (int k=0;k<3;k++) cen[k]+=V[i][k]*RAD_FIELD_CONSTANT(0.25);
    const int FACES[4][3] = {{1,2,3},{0,2,3},{0,1,3},{0,1,2}};
    RAD_FIELD_REAL tot=RAD_FIELD_CONSTANT(0.0);
    for (int fi=0;fi<4;fi++){
        RAD_FIELD_REAL Fv[3][3];
        for (int j=0;j<3;j++) for (int k=0;k<3;k++) Fv[j][k]=V[FACES[fi][j]][k];
        RAD_FIELD_REAL e1[3], e2[3], nrm[3];
        for (int k=0;k<3;k++){ e1[k]=Fv[1][k]-Fv[0][k]; e2[k]=Fv[2][k]-Fv[0][k]; }
        v3cross(e1,e2,nrm); RAD_FIELD_REAL nl=v3nrm(nrm); if (nl<RAD_FIELD_RANGE(1e-300, 1e-37f)) continue;
        for (int k=0;k<3;k++) nrm[k]/=nl;
        RAD_FIELD_REAL fc[3]={0,0,0}; for (int j=0;j<3;j++) for (int k=0;k<3;k++) fc[k]+=Fv[j][k]/RAD_FIELD_CONSTANT(3.0);
        RAD_FIELD_REAL ov[3]; for (int k=0;k<3;k++) ov[k]=fc[k]-cen[k];
        if (v3dot(ov,nrm)<0) for (int k=0;k<3;k++) nrm[k]=-nrm[k];   // outward
        RAD_FIELD_REAL fv0mP[3]; for (int k=0;k<3;k++) fv0mP[k]=Fv[0][k]-P[k];
        RAD_FIELD_REAL dd = v3dot(fv0mP,nrm);
        tot += dd * TriPotential(Fv, P);
    }
    return RAD_FIELD_CONSTANT(0.5)*tot;
}

// Field INT_tet (P-r')/|P-r'|^3 dV' of a uniform tetrahedron = -grad_P PhiTet, via the divergence
// theorem: = 0.5 sum_faces [ n_face * TriPotential_face + d_face * TriField_face ].  Exact near AND far
// (no quadrature).  Validated vs radia.vim.tet_self_volume_field (the spherical ray-trace) * 4pi.
RAD_FIELD_KERNEL void TetField(const RAD_FIELD_REAL V[4][3], const RAD_FIELD_REAL P[3], RAD_FIELD_REAL out[3])
{
    out[0]=out[1]=out[2]=RAD_FIELD_CONSTANT(0.0);
    RAD_FIELD_REAL cen[3]={0,0,0};
    for (int i=0;i<4;i++) for (int k=0;k<3;k++) cen[k]+=V[i][k]*RAD_FIELD_CONSTANT(0.25);
    const int FACES[4][3] = {{1,2,3},{0,2,3},{0,1,3},{0,1,2}};
    for (int fi=0;fi<4;fi++){
        RAD_FIELD_REAL Fv[3][3];
        for (int j=0;j<3;j++) for (int k=0;k<3;k++) Fv[j][k]=V[FACES[fi][j]][k];
        RAD_FIELD_REAL e1[3], e2[3], nrm[3];
        for (int k=0;k<3;k++){ e1[k]=Fv[1][k]-Fv[0][k]; e2[k]=Fv[2][k]-Fv[0][k]; }
        v3cross(e1,e2,nrm); RAD_FIELD_REAL nl=v3nrm(nrm); if (nl<RAD_FIELD_RANGE(1e-300, 1e-37f)) continue;
        for (int k=0;k<3;k++) nrm[k]/=nl;
        RAD_FIELD_REAL fc[3]={0,0,0}; for (int j=0;j<3;j++) for (int k=0;k<3;k++) fc[k]+=Fv[j][k]/RAD_FIELD_CONSTANT(3.0);
        RAD_FIELD_REAL ov[3]; for (int k=0;k<3;k++) ov[k]=fc[k]-cen[k];
        if (v3dot(ov,nrm)<0) for (int k=0;k<3;k++) nrm[k]=-nrm[k];   // outward
        RAD_FIELD_REAL fv0mP[3]; for (int k=0;k<3;k++) fv0mP[k]=Fv[0][k]-P[k];
        RAD_FIELD_REAL dd = v3dot(fv0mP,nrm);
        RAD_FIELD_REAL tp = TriPotential(Fv, P);
        RAD_FIELD_REAL tf[3]; TriField(Fv, P, tf);
        for (int k=0;k<3;k++) out[k] += nrm[k]*tp + dd*tf[k];
    }
    for (int k=0;k<3;k++) out[k] *= RAD_FIELD_CONSTANT(0.5);
}

// ===== degree-1/2 polynomial-charge field kernels (the order<=2 fast path) =====
// Port of radia.vim._field {triangle_potential_moment / _moment2, tet_newtonian_moment,
// tet_volume_field_linear / _quadratic, linear_ / quadratic_triangle_charge_field}.  NO 1/4pi.
// Validated entry-by-entry vs the Python references (machine precision).

// in-plane OUTWARD edge normal m of edge (A,B) on a triangle with unit normal n and centroid cen
RAD_FIELD_KERNEL static inline void edge_outnormal(const RAD_FIELD_REAL A[3], const RAD_FIELD_REAL B[3], const RAD_FIELD_REAL n[3],
                                  const RAD_FIELD_REAL cen[3], RAD_FIELD_REAL m[3])
{
    RAD_FIELD_REAL t[3]; for (int k=0;k<3;k++) t[k]=B[k]-A[k];
    RAD_FIELD_REAL L=v3nrm(t); for (int k=0;k<3;k++) t[k]/=L;
    v3cross(t,n,m);
    RAD_FIELD_REAL mid[3]; for (int k=0;k<3;k++) mid[k]=RAD_FIELD_CONSTANT(0.5)*(A[k]+B[k])-cen[k];
    if (v3dot(m,mid)<0) for (int k=0;k<3;k++) m[k]=-m[k];
}

// INT_{edge A->B} R dl  (= INT sqrt(u^2+d2) du), and (optionally) INT_{edge} R*(r'-r_p) dl into Rxi.
RAD_FIELD_KERNEL static RAD_FIELD_REAL edge_R_dl(const RAD_FIELD_REAL A[3], const RAD_FIELD_REAL B[3], const RAD_FIELD_REAL r[3])
{
    RAD_FIELD_REAL t[3]; for (int k=0;k<3;k++) t[k]=B[k]-A[k];
    RAD_FIELD_REAL L=v3nrm(t); if (L<RAD_FIELD_RANGE(1e-300, 1e-37f)) return RAD_FIELD_CONSTANT(0.0);
    RAD_FIELD_REAL th[3]; for (int k=0;k<3;k++) th[k]=t[k]/L;
    RAD_FIELD_REAL w[3]; for (int k=0;k<3;k++) w[k]=r[k]-A[k];
    RAD_FIELD_REAL l0=v3dot(w,th); const RAD_FIELD_REAL from_b[3]={r[0]-B[0],r[1]-B[1],r[2]-B[2]};
    const RAD_FIELD_REAL d2=EdgeDistanceSquared(w,t,L,l0,from_b);
    RAD_FIELD_REAL u1=-l0, u2=EdgeEndCoordinate(B,r,th,L,l0);
    RAD_FIELD_REAL s1 = (d2<RAD_FIELD_RANGE(1e-300, 1e-37f))? RAD_FIELD_CONSTANT(0.5)*u1*std::fabs(u1) : RAD_FIELD_CONSTANT(0.5)*(u1*std::sqrt(u1*u1+d2)+d2*std::asinh(u1/std::sqrt(d2)));
    RAD_FIELD_REAL s2 = (d2<RAD_FIELD_RANGE(1e-300, 1e-37f))? RAD_FIELD_CONSTANT(0.5)*u2*std::fabs(u2) : RAD_FIELD_CONSTANT(0.5)*(u2*std::sqrt(u2*u2+d2)+d2*std::asinh(u2/std::sqrt(d2)));
    return s2 - s1;
}

// INT_{edge A->B} R*(r'-r_p) dl = (A-r_p) INT R dl + that INT R l dl  (closed form).
RAD_FIELD_KERNEL static void edge_R_xi_dl(const RAD_FIELD_REAL A[3], const RAD_FIELD_REAL B[3], const RAD_FIELD_REAL r[3],
                         const RAD_FIELD_REAL r_p[3], RAD_FIELD_REAL out[3])
{
    out[0]=out[1]=out[2]=RAD_FIELD_CONSTANT(0.0);
    RAD_FIELD_REAL t[3]; for (int k=0;k<3;k++) t[k]=B[k]-A[k];
    RAD_FIELD_REAL L=v3nrm(t); if (L<RAD_FIELD_RANGE(1e-300, 1e-37f)) return;
    RAD_FIELD_REAL th[3]; for (int k=0;k<3;k++) th[k]=t[k]/L;
    RAD_FIELD_REAL w[3]; for (int k=0;k<3;k++) w[k]=r[k]-A[k];
    RAD_FIELD_REAL l0=v3dot(w,th); const RAD_FIELD_REAL from_b[3]={r[0]-B[0],r[1]-B[1],r[2]-B[2]};
    const RAD_FIELD_REAL d2=EdgeDistanceSquared(w,t,L,l0,from_b);
    RAD_FIELD_REAL u1=-l0, u2=EdgeEndCoordinate(B,r,th,L,l0);
    RAD_FIELD_REAL Fsq1=(d2<RAD_FIELD_RANGE(1e-300, 1e-37f))?RAD_FIELD_CONSTANT(0.5)*u1*std::fabs(u1):RAD_FIELD_CONSTANT(0.5)*(u1*std::sqrt(u1*u1+d2)+d2*std::asinh(u1/std::sqrt(d2)));
    RAD_FIELD_REAL Fsq2=(d2<RAD_FIELD_RANGE(1e-300, 1e-37f))?RAD_FIELD_CONSTANT(0.5)*u2*std::fabs(u2):RAD_FIELD_CONSTANT(0.5)*(u2*std::sqrt(u2*u2+d2)+d2*std::asinh(u2/std::sqrt(d2)));
    RAD_FIELD_REAL gR=Fsq2-Fsq1;                                       // INT R dl
    RAD_FIELD_REAL IRl=((u2*u2+d2)*std::sqrt(u2*u2+d2)-(u1*u1+d2)*std::sqrt(u1*u1+d2))/RAD_FIELD_CONSTANT(3.0) + l0*gR;  // INT R l dl
    for (int k=0;k<3;k++) out[k]=(A[k]-r_p[k])*gR + th[k]*IRl;
}

// INT_{edge A->B} (r-r')/R dl  (= G_e for the linear surface field), closed form.
RAD_FIELD_KERNEL static void edge_field_dl(const RAD_FIELD_REAL A[3], const RAD_FIELD_REAL B[3], const RAD_FIELD_REAL r[3], RAD_FIELD_REAL out[3])
{
    out[0]=out[1]=out[2]=RAD_FIELD_CONSTANT(0.0);
    RAD_FIELD_REAL t[3]; for (int k=0;k<3;k++) t[k]=B[k]-A[k];
    RAD_FIELD_REAL L=v3nrm(t); if (L<RAD_FIELD_RANGE(1e-300, 1e-37f)) return;
    RAD_FIELD_REAL th[3]; for (int k=0;k<3;k++) th[k]=t[k]/L;
    RAD_FIELD_REAL w[3]; for (int k=0;k<3;k++) w[k]=r[k]-A[k];
    RAD_FIELD_REAL l0=v3dot(w,th); const RAD_FIELD_REAL from_b[3]={r[0]-B[0],r[1]-B[1],r[2]-B[2]};
    const RAD_FIELD_REAL d2=EdgeDistanceSquared(w,t,L,l0,from_b); RAD_FIELD_REAL d=std::sqrt(d2);
    RAD_FIELD_REAL u1=-l0, u2=EdgeEndCoordinate(B,r,th,L,l0);
    RAD_FIELD_REAL as1,as2;
    if (d<RAD_FIELD_RANGE(1e-300, 1e-37f)){ as1=(std::fabs(u1)>0)?(u1>0?1:-1)*std::log(2*std::fabs(u1)):RAD_FIELD_CONSTANT(0.0);
                   as2=(std::fabs(u2)>0)?(u2>0?1:-1)*std::log(2*std::fabs(u2)):RAD_FIELD_CONSTANT(0.0); }
    else { as1=std::asinh(u1/d); as2=std::asinh(u2/d); }
    RAD_FIELD_REAL int_1R=as2-as1;                                     // INT 1/R dl
    RAD_FIELD_REAL int_lR=(std::sqrt(u2*u2+d2)-std::sqrt(u1*u1+d2)) + l0*(as2-as1);   // INT l/R dl
    for (int k=0;k<3;k++) out[k]=(r[k]-A[k])*int_1R - th[k]*int_lR;
}

// M1 = INT_T r'/R dS'  (first moment, 3-vector) via the surface divergence theorem.
RAD_FIELD_KERNEL void TriMoment1(const RAD_FIELD_REAL V[3][3], const RAD_FIELD_REAL r[3], RAD_FIELD_REAL out[3])
{
    out[0]=out[1]=out[2]=RAD_FIELD_CONSTANT(0.0);
    RAD_FIELD_REAL e1[3],e2[3],n[3];
    for (int k=0;k<3;k++){ e1[k]=V[1][k]-V[0][k]; e2[k]=V[2][k]-V[0][k]; }
    v3cross(e1,e2,n); RAD_FIELD_REAL nl=v3nrm(n);
    // Degenerate (zero-area) face: TriPotential/TriField already return the
    // zero limit here, so match them instead of dividing by zero and pushing
    // NaN into every moment that consumes this face.
    if (nl<RAD_FIELD_RANGE(1e-300, 1e-37f)) return;
    for (int k=0;k<3;k++) n[k]/=nl;
    RAD_FIELD_REAL h=0; { RAD_FIELD_REAL d[3]; for(int k=0;k<3;k++) d[k]=r[k]-V[0][k]; h=v3dot(d,n); }
    RAD_FIELD_REAL r_p[3]; for (int k=0;k<3;k++) r_p[k]=r[k]-h*n[k];
    RAD_FIELD_REAL cen[3]={0,0,0}; for (int j=0;j<3;j++) for(int k=0;k<3;k++) cen[k]+=V[j][k]/RAD_FIELD_CONSTANT(3.0);
    RAD_FIELD_REAL I0=TriPotential(V,r);
    out[0]=out[1]=out[2]=RAD_FIELD_CONSTANT(0.0);
    for (int i=0;i<3;i++){
        const RAD_FIELD_REAL* A=V[i]; const RAD_FIELD_REAL* B=V[(i+1)%3];
        RAD_FIELD_REAL m[3]; edge_outnormal(A,B,n,cen,m);
        RAD_FIELD_REAL gR=edge_R_dl(A,B,r);
        for (int k=0;k<3;k++) out[k]+=m[k]*gR;
    }
    for (int k=0;k<3;k++) out[k]+=r_p[k]*I0;
}

// M2 = INT_T r'(x)r'/R dS' (symmetric 3x3, row-major out[3][3]) via the Hessian-of-R^3 identity.
RAD_FIELD_KERNEL void TriMoment2(const RAD_FIELD_REAL V[3][3], const RAD_FIELD_REAL r[3], RAD_FIELD_REAL out[3][3])
{
    for (int a=0;a<3;a++) for (int b=0;b<3;b++) out[a][b]=RAD_FIELD_CONSTANT(0.0);
    RAD_FIELD_REAL e1[3],e2[3],n[3];
    for (int k=0;k<3;k++){ e1[k]=V[1][k]-V[0][k]; e2[k]=V[2][k]-V[0][k]; }
    v3cross(e1,e2,n); RAD_FIELD_REAL nl=v3nrm(n);
    // Degenerate (zero-area) face: TriPotential/TriField already return the
    // zero limit here, so match them instead of dividing by zero and pushing
    // NaN into every moment that consumes this face.
    if (nl<RAD_FIELD_RANGE(1e-300, 1e-37f)) return;
    for (int k=0;k<3;k++) n[k]/=nl;
    RAD_FIELD_REAL h=0; { RAD_FIELD_REAL d[3]; for(int k=0;k<3;k++) d[k]=r[k]-V[0][k]; h=v3dot(d,n); }
    RAD_FIELD_REAL r_p[3]; for (int k=0;k<3;k++) r_p[k]=r[k]-h*n[k];
    RAD_FIELD_REAL cen[3]={0,0,0}; for (int j=0;j<3;j++) for(int k=0;k<3;k++) cen[k]+=V[j][k]/RAD_FIELD_CONSTANT(3.0);
    RAD_FIELD_REAL I0=TriPotential(V,r);
    RAD_FIELD_REAL Mxi1[3]={0,0,0}, ohm[3][3]={{0,0,0},{0,0,0},{0,0,0}}, sum_m_dot=RAD_FIELD_CONSTANT(0.0);
    for (int i=0;i<3;i++){
        const RAD_FIELD_REAL* A=V[i]; const RAD_FIELD_REAL* B=V[(i+1)%3];
        RAD_FIELD_REAL m[3]; edge_outnormal(A,B,n,cen,m);
        RAD_FIELD_REAL ARxi[3]; edge_R_xi_dl(A,B,r,r_p,ARxi);
        RAD_FIELD_REAL gR=edge_R_dl(A,B,r);
        for (int k=0;k<3;k++) Mxi1[k]+=m[k]*gR;
        for (int a=0;a<3;a++) for (int b=0;b<3;b++) ohm[a][b]+=ARxi[a]*m[b];
        sum_m_dot += v3dot(m,ARxi);
    }
    RAD_FIELD_REAL intR=(sum_m_dot + h*h*I0)/RAD_FIELD_CONSTANT(3.0);                       // INT_T R dS'
    for (int a=0;a<3;a++) for (int b=0;b<3;b++){
        RAD_FIELD_REAL Pproj = (a==b?RAD_FIELD_CONSTANT(1.0):RAD_FIELD_CONSTANT(0.0)) - n[a]*n[b];
        RAD_FIELD_REAL Mxi2 = ohm[a][b] - Pproj*intR;
        out[a][b] = r_p[a]*r_p[b]*I0 + r_p[a]*Mxi1[b] + Mxi1[a]*r_p[b] + Mxi2;
    }
}

// V1 = INT_V r'/R dV' over a tet (3-vector) = (1/3)[r PhiTet - SUM_f h_f M1_f].
RAD_FIELD_KERNEL void TetMoment1(const RAD_FIELD_REAL V[4][3], const RAD_FIELD_REAL r[3], RAD_FIELD_REAL out[3])
{
    RAD_FIELD_REAL cen[3]={0,0,0}; for (int i=0;i<4;i++) for(int k=0;k<3;k++) cen[k]+=V[i][k]*RAD_FIELD_CONSTANT(0.25);
    const int FACES[4][3]={{1,2,3},{0,2,3},{0,1,3},{0,1,2}};
    RAD_FIELD_REAL Phi=PhiTet(V,r);
    for (int k=0;k<3;k++) out[k]=r[k]*Phi;
    for (int fi=0;fi<4;fi++){
        RAD_FIELD_REAL Fv[3][3]; for (int j=0;j<3;j++) for(int k=0;k<3;k++) Fv[j][k]=V[FACES[fi][j]][k];
        RAD_FIELD_REAL e1[3],e2[3],nrm[3];
        for (int k=0;k<3;k++){ e1[k]=Fv[1][k]-Fv[0][k]; e2[k]=Fv[2][k]-Fv[0][k]; }
        v3cross(e1,e2,nrm); RAD_FIELD_REAL nl=v3nrm(nrm); if (nl<RAD_FIELD_RANGE(1e-300, 1e-37f)) continue; for (int k=0;k<3;k++) nrm[k]/=nl;
        RAD_FIELD_REAL fc[3]={0,0,0}; for (int j=0;j<3;j++) for(int k=0;k<3;k++) fc[k]+=Fv[j][k]/RAD_FIELD_CONSTANT(3.0);
        RAD_FIELD_REAL ov[3]; for (int k=0;k<3;k++) ov[k]=fc[k]-cen[k];
        if (v3dot(ov,nrm)<0) for (int k=0;k<3;k++) nrm[k]=-nrm[k];
        RAD_FIELD_REAL hf; { RAD_FIELD_REAL d[3]; for(int k=0;k<3;k++) d[k]=r[k]-Fv[0][k]; hf=v3dot(d,nrm); }
        RAD_FIELD_REAL M1[3]; TriMoment1(Fv,r,M1);
        for (int k=0;k<3;k++) out[k]-=hf*M1[k];
    }
    for (int k=0;k<3;k++) out[k]/=RAD_FIELD_CONSTANT(3.0);
}

namespace {

// Forward directional scalar used by the affine-face analytic moment path.
// Branches are selected by value; away from degenerate triangles this gives the
// exact directional derivative of the same closed-form expression as double.
struct ValueDirectional {
    RAD_FIELD_REAL value = RAD_FIELD_CONSTANT(0.0);
    RAD_FIELD_REAL direction = RAD_FIELD_CONSTANT(0.0);
    RAD_FIELD_KERNEL ValueDirectional() = default;
    RAD_FIELD_KERNEL ValueDirectional(RAD_FIELD_REAL v, RAD_FIELD_REAL d=RAD_FIELD_CONSTANT(0.0)) : value(v), direction(d) {}
};
RAD_FIELD_KERNEL static inline ValueDirectional operator+(ValueDirectional a,ValueDirectional b){return {a.value+b.value,a.direction+b.direction};}
RAD_FIELD_KERNEL static inline ValueDirectional operator-(ValueDirectional a,ValueDirectional b){return {a.value-b.value,a.direction-b.direction};}
RAD_FIELD_KERNEL static inline ValueDirectional operator-(ValueDirectional a){return {-a.value,-a.direction};}
RAD_FIELD_KERNEL static inline ValueDirectional operator*(ValueDirectional a,ValueDirectional b){return {a.value*b.value,a.direction*b.value+a.value*b.direction};}
RAD_FIELD_KERNEL static inline ValueDirectional operator/(ValueDirectional a,ValueDirectional b){return {a.value/b.value,(a.direction*b.value-a.value*b.direction)/(b.value*b.value)};}
RAD_FIELD_KERNEL static inline ValueDirectional vd_sqrt(ValueDirectional a){
    if(a.value<=RAD_FIELD_RANGE(1e-300, 1e-37f))return {std::sqrt(FieldMax(RAD_FIELD_CONSTANT(0.0),a.value)),RAD_FIELD_CONSTANT(0.0)};
    const RAD_FIELD_REAL s=std::sqrt(a.value);return {s,a.direction/(RAD_FIELD_CONSTANT(2.0)*s)};
}
RAD_FIELD_KERNEL static inline ValueDirectional vd_asinh(ValueDirectional a){return {std::asinh(a.value),a.direction/std::sqrt(RAD_FIELD_CONSTANT(1.0)+a.value*a.value)};}
RAD_FIELD_KERNEL static inline ValueDirectional vd_abs(ValueDirectional a){return {std::fabs(a.value),(a.value<RAD_FIELD_CONSTANT(0.0)?-RAD_FIELD_CONSTANT(1.0):RAD_FIELD_CONSTANT(1.0))*a.direction};}
RAD_FIELD_KERNEL static inline ValueDirectional vd_log(ValueDirectional a){return {std::log(a.value),a.direction/a.value};}
RAD_FIELD_KERNEL static inline ValueDirectional vd_atan2(ValueDirectional y, ValueDirectional x){
    const RAD_FIELD_REAL den=x.value*x.value+y.value*y.value;
    if(den<=RAD_FIELD_RANGE(1e-300, 1e-37f))return {std::atan2(y.value,x.value),RAD_FIELD_CONSTANT(0.0)};
    return {std::atan2(y.value,x.value),(x.value*y.direction-y.value*x.direction)/den};
}
#if defined(RAD_FIELD_DEVICE_KERNELS) && defined(RAD_FIELD_DEVICE_FP32)
RAD_FIELD_KERNEL static inline ValueDirectional vd_pow(ValueDirectional a,int n)
{
    if(n==0) return {1.0f,0.0f};
    const float p=powf(a.value,float(n));
    return {p,n*powf(a.value,float(n-1))*a.direction};
}
#else
RAD_FIELD_KERNEL static inline ValueDirectional vd_pow(ValueDirectional a,int n){if(n==0)return {RAD_FIELD_CONSTANT(1.0),RAD_FIELD_CONSTANT(0.0)};const RAD_FIELD_REAL p=std::pow(a.value,n);return {p,n*std::pow(a.value,n-1)*a.direction};}
#endif

RAD_FIELD_KERNEL static inline ValueDirectional vd_dot(const ValueDirectional a[3],const ValueDirectional b[3])
{ return a[0]*b[0]+a[1]*b[1]+a[2]*b[2]; }
RAD_FIELD_KERNEL static inline void vd_cross(const ValueDirectional a[3],const ValueDirectional b[3],ValueDirectional o[3])
{ o[0]=a[1]*b[2]-a[2]*b[1];o[1]=a[2]*b[0]-a[0]*b[2];o[2]=a[0]*b[1]-a[1]*b[0]; }
RAD_FIELD_KERNEL static inline ValueDirectional vd_norm(const ValueDirectional a[3]) { return vd_sqrt(vd_dot(a,a)); }

RAD_FIELD_KERNEL static ValueDirectional TriPotentialDirectionalValue(
    const ValueDirectional V[3][3],const ValueDirectional r[3])
{
    ValueDirectional e1[3],e2[3],n[3];
    for(int k=0;k<3;++k){e1[k]=V[1][k]-V[0][k];e2[k]=V[2][k]-V[0][k];}
    vd_cross(e1,e2,n);const ValueDirectional nl=vd_norm(n);if(nl.value<RAD_FIELD_RANGE(1e-300, 1e-37f))return {};
    for(auto& x:n)x=x/nl;
    ValueDirectional rmv0[3];for(int k=0;k<3;++k)rmv0[k]=r[k]-V[0][k];
    const ValueDirectional d=vd_dot(rmv0,n);
    ValueDirectional p[3];for(int k=0;k<3;++k)p[k]=r[k]-d*n[k];
    const ValueDirectional ad=vd_abs(d);ValueDirectional I;
    for(int i=0;i<3;++i){
        const ValueDirectional* a=V[i];const ValueDirectional* b=V[(i+1)%3];
        ValueDirectional lh[3];for(int k=0;k<3;++k)lh[k]=b[k]-a[k];
        const ValueDirectional ll=vd_norm(lh);if(ll.value<RAD_FIELD_RANGE(1e-300, 1e-37f))continue;for(auto& x:lh)x=x/ll;
        ValueDirectional uh[3];vd_cross(lh,n,uh);
        ValueDirectional ap[3],bp[3],ra[3],rb[3];
        for(int k=0;k<3;++k){ap[k]=a[k]-p[k];bp[k]=b[k]-p[k];ra[k]=r[k]-a[k];rb[k]=r[k]-b[k];}
        const ValueDirectional P0=vd_dot(ap,uh),sm=vd_dot(ap,lh),sp=vd_dot(bp,lh);
        const ValueDirectional Rm=vd_norm(ra),Rp=vd_norm(rb),R0sq=P0*P0+d*d;
        const ValueDirectional dm=Rm+sm,dp=Rp+sp;
        const ValueDirectional f=(dp.value>RAD_FIELD_RANGE(1e-300, 1e-37f)&&dm.value>RAD_FIELD_RANGE(1e-300, 1e-37f))?vd_log(dp/dm):ValueDirectional{};
        const ValueDirectional beta=vd_atan2(P0*sp,R0sq+ad*Rp)-vd_atan2(P0*sm,R0sq+ad*Rm);
        I=I+P0*f-ad*beta;
    }
    return I;
}

constexpr int POLY_MAX_DEG = RAD_FIELD_POLY_CAP;
constexpr int POLY_MAX_MOMENTS =
    (POLY_MAX_DEG + 1)*(POLY_MAX_DEG + 2)*(POLY_MAX_DEG + 3)/6;
// Directional (value + derivative) moment scratch is sized by a compile-time
// capacity CAP >= the requested degree (exact up to degree 4; RAD_FIELD_POLY_CAP >= 4).  ValueDirectional zero-initialises,
// so a POLY_MAX_DEG-sized scratch zeroes and copies ~190 KB per low-degree
// call; a small capacity performs the same arithmetic on fewer entries.
static_assert(POLY_MAX_DEG >= 4, "directional moment dispatch needs capacity 4");

RAD_FIELD_KERNEL static inline RAD_FIELD_REAL small_comb(int n, int k)
{
    if (k < 0 || k > n) return RAD_FIELD_CONSTANT(0.0);
    if (k == 0 || k == n) return RAD_FIELD_CONSTANT(1.0);
    RAD_FIELD_REAL r = RAD_FIELD_CONSTANT(1.0);
    for (int i = 1; i <= k; ++i) r = r * (n - k + i) / i;
    return r;
}

struct TriPolyEdge {
    RAD_FIELD_REAL xiA[2];
    RAD_FIELD_REAL t2[2];
    RAD_FIELD_REAL m2[2];
    RAD_FIELD_REAL L;
    RAD_FIELD_REAL l0;
    RAD_FIELD_REAL end;
    RAD_FIELD_REAL d2;
};

struct TriPolySetup {
    RAD_FIELD_REAL n[3];
    RAD_FIELD_REAL h;
    RAD_FIELD_REAL rp[3];
    RAD_FIELD_REAL e1[3];
    RAD_FIELD_REAL e2[3];
    TriPolyEdge edges[4];
};

struct TriPolyEdgeDirectional { ValueDirectional xiA[2],t2[2],m2[2],L,l0,d2; };
struct TriPolySetupDirectional {
    ValueDirectional n[3],h,rp[3],e1[3],e2[3];
    TriPolyEdgeDirectional edges[3];
};

RAD_FIELD_KERNEL static bool tri_poly_setup_directional(const ValueDirectional P[3][3],
                                       const ValueDirectional r[3],TriPolySetupDirectional& g)
{
    ValueDirectional a1[3],a2[3];
    for(int k=0;k<3;++k){a1[k]=P[1][k]-P[0][k];a2[k]=P[2][k]-P[0][k];}
    vd_cross(a1,a2,g.n);const ValueDirectional nl=vd_norm(g.n);if(nl.value<RAD_FIELD_RANGE(1e-300, 1e-37f))return false;
    for(auto& x:g.n)x=x/nl;
    ValueDirectional rv[3];for(int k=0;k<3;++k)rv[k]=r[k]-P[0][k];
    g.h=vd_dot(rv,g.n);for(int k=0;k<3;++k)g.rp[k]=r[k]-g.h*g.n[k];
    const ValueDirectional e1n=vd_norm(a1);if(e1n.value<RAD_FIELD_RANGE(1e-300, 1e-37f))return false;
    for(int k=0;k<3;++k)g.e1[k]=a1[k]/e1n;vd_cross(g.n,g.e1,g.e2);
    ValueDirectional cen[3];for(int i=0;i<3;++i)for(int k=0;k<3;++k)cen[k]=cen[k]+P[i][k]/RAD_FIELD_CONSTANT(3.0);
    for(int i=0;i<3;++i){
        const ValueDirectional* A=P[i];const ValueDirectional* B=P[(i+1)%3];auto& e=g.edges[i];
        ValueDirectional t[3];for(int k=0;k<3;++k)t[k]=B[k]-A[k];e.L=vd_norm(t);if(e.L.value<RAD_FIELD_RANGE(1e-300, 1e-37f))return false;
        ValueDirectional th[3];for(int k=0;k<3;++k)th[k]=t[k]/e.L;
        ValueDirectional m[3];vd_cross(th,g.n,m);
        ValueDirectional mid[3];for(int k=0;k<3;++k)mid[k]=(A[k]+B[k])/RAD_FIELD_CONSTANT(2.0)-cen[k];
        if(vd_dot(m,mid).value<RAD_FIELD_CONSTANT(0.0))for(auto& x:m)x=-x;
        e.m2[0]=vd_dot(m,g.e1);e.m2[1]=vd_dot(m,g.e2);
        ValueDirectional Amrp[3];for(int k=0;k<3;++k)Amrp[k]=A[k]-g.rp[k];
        e.xiA[0]=vd_dot(Amrp,g.e1);e.xiA[1]=vd_dot(Amrp,g.e2);
        e.t2[0]=vd_dot(th,g.e1);e.t2[1]=vd_dot(th,g.e2);
        ValueDirectional w[3];for(int k=0;k<3;++k)w[k]=r[k]-A[k];
        e.l0=vd_dot(w,th);e.d2=vd_dot(w,w)-e.l0*e.l0;
        if(e.d2.value<RAD_FIELD_CONSTANT(0.0))e.d2={RAD_FIELD_CONSTANT(0.0),RAD_FIELD_CONSTANT(0.0)};
    }
    return true;
}

RAD_FIELD_KERNEL static ValueDirectional edge_R_for_poly_directional(const TriPolyEdgeDirectional& e)
{
    const ValueDirectional u1=-e.l0,u2=e.L-e.l0,d2=e.d2;
    auto F=[&](ValueDirectional u){
        if(d2.value<RAD_FIELD_RANGE(1e-300, 1e-37f))return RAD_FIELD_CONSTANT(0.5)*u*vd_abs(u);
        const ValueDirectional d=vd_sqrt(d2);
        return RAD_FIELD_CONSTANT(0.5)*(u*vd_sqrt(u*u+d2)+d2*vd_asinh(u/d));
    };
    return F(u2)-F(u1);
}

template<int CAP=POLY_MAX_DEG>
RAD_FIELD_KERNEL static void edge_l_moments_poly_directional(const TriPolyEdgeDirectional& e,int nmax,
                                             ValueDirectional Jl[CAP+3])
{
    nmax=FieldMin(nmax,CAP+2);const auto d2=e.d2,d=vd_sqrt(d2),u1=-e.l0,u2=e.L-e.l0;
    ValueDirectional W[CAP+3]{};
    auto asinh_safe=[&](ValueDirectional u){
        if(d.value>RAD_FIELD_RANGE(1e-300, 1e-37f))return vd_asinh(u/d);
        if(std::fabs(u.value)==RAD_FIELD_CONSTANT(0.0))return ValueDirectional{};
        return (u.value>RAD_FIELD_CONSTANT(0.0)?RAD_FIELD_CONSTANT(1.0):-RAD_FIELD_CONSTANT(1.0))*vd_log(RAD_FIELD_CONSTANT(2.0)*vd_abs(u));
    };
    W[0]=asinh_safe(u2)-asinh_safe(u1);
    if(nmax>=1)W[1]=vd_sqrt(u2*u2+d2)-vd_sqrt(u1*u1+d2);
    for(int n=2;n<=nmax;++n){
        const auto term=(vd_pow(u2,n-1)*vd_sqrt(u2*u2+d2)-vd_pow(u1,n-1)*vd_sqrt(u1*u1+d2))/RAD_FIELD_REAL(n);
        W[n]=term-((n-RAD_FIELD_CONSTANT(1.0))/n)*d2*W[n-2];
    }
    for(int n=0;n<=nmax;++n){ValueDirectional s;for(int i=0;i<=n;++i)s=s+small_comb(n,i)*vd_pow(e.l0,n-i)*W[i];Jl[n]=s;}
}

template<int CAP=POLY_MAX_DEG>
RAD_FIELD_KERNEL static ValueDirectional edge_inplane_monomial_poly_directional(
    const TriPolyEdgeDirectional& e,int a,int b,const ValueDirectional Jl[CAP+3])
{
    ValueDirectional poly[CAP+3]{},tmp[CAP+3]{};int deg=0;poly[0]={RAD_FIELD_CONSTANT(1.0),RAD_FIELD_CONSTANT(0.0)};
    auto mul=[&](ValueDirectional c0,ValueDirectional c1){FieldFill(FieldBegin(tmp),FieldEnd(tmp),ValueDirectional{});
        for(int i=0;i<=deg;++i){tmp[i]=tmp[i]+poly[i]*c0;tmp[i+1]=tmp[i+1]+poly[i]*c1;}++deg;for(int i=0;i<=deg;++i)poly[i]=tmp[i];};
    for(int i=0;i<a;++i)mul(e.xiA[0],e.t2[0]);for(int i=0;i<b;++i)mul(e.xiA[1],e.t2[1]);
    ValueDirectional s;for(int i=0;i<=deg;++i)s=s+poly[i]*Jl[i];return s;
}

RAD_FIELD_KERNEL static bool polygon_poly_setup(const RAD_FIELD_REAL (*P)[3], int corners, const RAD_FIELD_REAL r[3], TriPolySetup& g)
{
    RAD_FIELD_REAL a1[3], a2[3];
    for (int k = 0; k < 3; ++k) { a1[k] = P[1][k] - P[0][k]; a2[k] = P[2][k] - P[0][k]; }
    v3cross(a1, a2, g.n);
    RAD_FIELD_REAL nl = v3nrm(g.n);
    if (nl < RAD_FIELD_RANGE(1e-300, 1e-37f)) return false;
    for (int k = 0; k < 3; ++k) g.n[k] /= nl;
    RAD_FIELD_REAL rv[3]; for (int k = 0; k < 3; ++k) rv[k] = r[k] - P[0][k];
    g.h = v3dot(rv, g.n);
    for (int k = 0; k < 3; ++k) g.rp[k] = r[k] - g.h * g.n[k];
    RAD_FIELD_REAL e1n = v3nrm(a1);
    if (e1n < RAD_FIELD_RANGE(1e-300, 1e-37f)) return false;
    for (int k = 0; k < 3; ++k) g.e1[k] = a1[k] / e1n;
    v3cross(g.n, g.e1, g.e2);
    RAD_FIELD_REAL cen[3] = {0, 0, 0};
    for (int i = 0; i < corners; ++i) for (int k = 0; k < 3; ++k) cen[k] += P[i][k] / corners;
    for (int i = 0; i < corners; ++i) {
        const RAD_FIELD_REAL* A = P[i];
        const RAD_FIELD_REAL* B = P[(i + 1) % corners];
        TriPolyEdge& e = g.edges[i];
        RAD_FIELD_REAL t[3]; for (int k = 0; k < 3; ++k) t[k] = B[k] - A[k];
        e.L = v3nrm(t);
        if (e.L < RAD_FIELD_RANGE(1e-300, 1e-37f)) return false;
        RAD_FIELD_REAL th[3]; for (int k = 0; k < 3; ++k) th[k] = t[k] / e.L;
        RAD_FIELD_REAL m[3]; v3cross(th, g.n, m);
        RAD_FIELD_REAL mid[3]; for (int k = 0; k < 3; ++k) mid[k] = RAD_FIELD_CONSTANT(0.5) * (A[k] + B[k]) - cen[k];
        if (v3dot(m, mid) < RAD_FIELD_CONSTANT(0.0)) for (int k = 0; k < 3; ++k) m[k] = -m[k];
        e.m2[0] = v3dot(m, g.e1);
        e.m2[1] = v3dot(m, g.e2);
        RAD_FIELD_REAL Amrp[3]; for (int k = 0; k < 3; ++k) Amrp[k] = A[k] - g.rp[k];
        e.xiA[0] = v3dot(Amrp, g.e1);
        e.xiA[1] = v3dot(Amrp, g.e2);
        e.t2[0] = v3dot(th, g.e1);
        e.t2[1] = v3dot(th, g.e2);
        RAD_FIELD_REAL w[3]; for (int k = 0; k < 3; ++k) w[k] = r[k] - A[k];
        e.l0 = v3dot(w, th);
        e.end = EdgeEndCoordinate(B,r,th,e.L,e.l0);
        const RAD_FIELD_REAL from_b[3]={r[0]-B[0],r[1]-B[1],r[2]-B[2]};
        e.d2 = EdgeDistanceSquared(w,t,e.L,e.l0,from_b);
    }
    return true;
}

RAD_FIELD_KERNEL static RAD_FIELD_REAL edge_R_for_poly(const TriPolyEdge& e)
{
    const RAD_FIELD_REAL u1 = -e.l0, u2 = e.end, d2 = e.d2;
    auto F = [d2](RAD_FIELD_REAL u) {
        if (d2 < RAD_FIELD_RANGE(1e-300, 1e-37f)) return RAD_FIELD_CONSTANT(0.5) * u * std::fabs(u);
        const RAD_FIELD_REAL d = std::sqrt(d2);
        return RAD_FIELD_CONSTANT(0.5) * (u * std::sqrt(u * u + d2) + d2 * std::asinh(u / d));
    };
    return F(u2) - F(u1);
}

RAD_FIELD_KERNEL static void edge_l_moments_poly(const TriPolyEdge& e, int nmax, RAD_FIELD_REAL Jl[POLY_MAX_DEG + 3])
{
    nmax = FieldMin(nmax, POLY_MAX_DEG + 2);
    const RAD_FIELD_REAL d2 = e.d2;
    const RAD_FIELD_REAL d = std::sqrt(d2);
    const RAD_FIELD_REAL u1 = -e.l0, u2 = e.end;
    RAD_FIELD_REAL W[POLY_MAX_DEG + 3] = {};
    auto asinh_safe = [d](RAD_FIELD_REAL u) {
        if (d > RAD_FIELD_RANGE(1e-300, 1e-37f)) return std::asinh(u / d);
        if (std::fabs(u) == RAD_FIELD_CONSTANT(0.0)) return RAD_FIELD_CONSTANT(0.0);
        return (u > RAD_FIELD_CONSTANT(0.0) ? RAD_FIELD_CONSTANT(1.0) : -RAD_FIELD_CONSTANT(1.0)) * std::log(RAD_FIELD_CONSTANT(2.0) * std::fabs(u));
    };
    W[0] = asinh_safe(u2) - asinh_safe(u1);
    const RAD_FIELD_REAL R2 = std::sqrt(u2 * u2 + d2), R1 = std::sqrt(u1 * u1 + d2);
    if (nmax >= 1) W[1] = R2 - R1;
    RAD_FIELD_REAL power2 = R2, power1 = R1;
    for (int n = 2; n <= nmax; ++n) {
        power2 *= u2;
        power1 *= u1;
        W[n] = (power2 - power1) / n - ((n - RAD_FIELD_CONSTANT(1.0)) * d2 / n) * W[n - 2];
    }
    // Jl[n] = sum_i C(n,i) l0^(n-i) W[i]: one row of Pascal's triangle per n, l0 by Horner.
    RAD_FIELD_REAL row[POLY_MAX_DEG + 4] = {};
    row[0] = RAD_FIELD_CONSTANT(1.0);
    for (int n = 0; n <= nmax; ++n) {
        RAD_FIELD_REAL s = row[0] * W[0];
        for (int i = 1; i <= n; ++i) s = s * e.l0 + row[i] * W[i];
        Jl[n] = s;
        for (int i = n + 1; i >= 1; --i) row[i] += row[i - 1];
    }
}

// table[p][q] = INT_edge xi^p eta^q / R dl for p + q <= top, one polynomial product per entry.
RAD_FIELD_KERNEL static void edge_monomial_table(const TriPolyEdge& e, int top, const RAD_FIELD_REAL Jl[POLY_MAX_DEG + 3],
                                                 RAD_FIELD_REAL table[POLY_MAX_DEG + 2][POLY_MAX_DEG + 2])
{
    RAD_FIELD_REAL first[POLY_MAX_DEG + 3] = {};
    first[0] = RAD_FIELD_CONSTANT(1.0);
    for (int p = 0; p <= top; ++p) {
        RAD_FIELD_REAL poly[POLY_MAX_DEG + 3];
        for (int i = 0; i <= p; ++i) poly[i] = first[i];
        int deg = p;
        for (int q = 0; q <= top - p; ++q) {
            RAD_FIELD_REAL s = RAD_FIELD_CONSTANT(0.0);
            for (int i = 0; i <= deg; ++i) s += poly[i] * Jl[i];
            table[p][q] = s;
            if (q == top - p) break;
            poly[deg + 1] = poly[deg] * e.t2[1];
            for (int i = deg; i >= 1; --i) poly[i] = poly[i] * e.xiA[1] + poly[i - 1] * e.t2[1];
            poly[0] *= e.xiA[1];
            ++deg;
        }
        if (p == top) break;
        first[p + 1] = first[p] * e.t2[0];
        for (int i = p; i >= 1; --i) first[i] = first[i] * e.xiA[0] + first[i - 1] * e.t2[0];
        first[0] *= e.xiA[0];
    }
}

// A flat polygon of three or four corners; false for a degenerate one, with A zero.
RAD_FIELD_KERNEL static bool polygon_inplane_A_moments(const RAD_FIELD_REAL (*P)[3], int corners, const RAD_FIELD_REAL r[3], int degree,
                                       RAD_FIELD_REAL A[POLY_MAX_DEG + 1][POLY_MAX_DEG + 1],
                                       TriPolySetup& g)
{
    degree = FieldMin(degree, POLY_MAX_DEG);
    for (int i = 0; i <= degree; ++i)
        for (int j = 0; j <= degree - i; ++j) A[i][j] = RAD_FIELD_CONSTANT(0.0);
    if (!polygon_poly_setup(P, corners, r, g)) return false;
    A[0][0] = polygon_potential(P, corners, r);
    if (degree >= 1) {
        RAD_FIELD_REAL A1[2] = {RAD_FIELD_CONSTANT(0.0), RAD_FIELD_CONSTANT(0.0)};
        for (int i = 0; i < corners; ++i) {
            const RAD_FIELD_REAL er = edge_R_for_poly(g.edges[i]);
            A1[0] += g.edges[i].m2[0] * er;
            A1[1] += g.edges[i].m2[1] * er;
        }
        A[1][0] = A1[0];
        A[0][1] = A1[1];
    }
    if (degree < 2) return true;
    RAD_FIELD_REAL table[4][POLY_MAX_DEG + 2][POLY_MAX_DEG + 2];
    for (int i = 0; i < corners; ++i) {
        RAD_FIELD_REAL Jl[POLY_MAX_DEG + 3];
        edge_l_moments_poly(g.edges[i], degree + 1, Jl);
        edge_monomial_table(g.edges[i], degree + 1, Jl, table[i]);
    }
    auto Eedge = [&](int j, int p, int q) {
        RAD_FIELD_REAL s = RAD_FIELD_CONSTANT(0.0);
        for (int i = 0; i < corners; ++i)
            s += g.edges[i].m2[j] * table[i][p][q];
        return s;
    };
    auto Eneg1 = [&](int a, int b) {
        return Eedge(0, a + 1, b) + Eedge(1, a, b + 1);
    };
    for (int k = 2; k <= degree; ++k) {
        for (int a = k; a >= 0; --a) {
            const int b = k - a;
            RAD_FIELD_REAL h2B;
            if (a >= 1) h2B = g.h * g.h * ((a - 1) * (a >= 2 ? A[a - 2][b] : RAD_FIELD_CONSTANT(0.0)) - Eedge(0, a - 1, b));
            else        h2B = g.h * g.h * ((b - 1) * (b >= 2 ? A[a][b - 2] : RAD_FIELD_CONSTANT(0.0)) - Eedge(1, a, b - 1));
            A[a][b] = (Eneg1(a, b) - h2B) / (k + RAD_FIELD_CONSTANT(1.0));
        }
    }
    return true;
}

template<int CAP=POLY_MAX_DEG>
RAD_FIELD_KERNEL static void triangle_inplane_A_moments_directional(
    const ValueDirectional P[3][3],const ValueDirectional r[3],int degree,
    ValueDirectional A[CAP+1][CAP+1],TriPolySetupDirectional& g)
{
    for(int i=0;i<=CAP;++i)for(int j=0;j<=CAP;++j)A[i][j]={};
    degree=FieldMin(degree,CAP);if(!tri_poly_setup_directional(P,r,g))return;
    ValueDirectional Jl[3][CAP+3]{};for(int i=0;i<3;++i)edge_l_moments_poly_directional<CAP>(g.edges[i],degree+2,Jl[i]);
    A[0][0]=TriPotentialDirectionalValue(P,r);
    if(degree>=1){ValueDirectional A1[2]{};for(int i=0;i<3;++i){const auto er=edge_R_for_poly_directional(g.edges[i]);A1[0]=A1[0]+g.edges[i].m2[0]*er;A1[1]=A1[1]+g.edges[i].m2[1]*er;}A[1][0]=A1[0];A[0][1]=A1[1];}
    auto Eedge=[&](int j,int p,int q){ValueDirectional s;for(int i=0;i<3;++i)s=s+g.edges[i].m2[j]*edge_inplane_monomial_poly_directional<CAP>(g.edges[i],p,q,Jl[i]);return s;};
    auto Eneg1=[&](int a,int b){return Eedge(0,a+1,b)+Eedge(1,a,b+1);};
    for(int k=2;k<=degree;++k)for(int a=k;a>=0;--a){const int b=k-a;ValueDirectional h2B;
        if(a>=1)h2B=g.h*g.h*((a-RAD_FIELD_CONSTANT(1.0))*(a>=2?A[a-2][b]:ValueDirectional{})-Eedge(0,a-1,b));
        else h2B=g.h*g.h*((b-RAD_FIELD_CONSTANT(1.0))*(b>=2?A[a][b-2]:ValueDirectional{})-Eedge(1,a,b-1));
        A[a][b]=(Eneg1(a,b)-h2B)/(k+RAD_FIELD_CONSTANT(1.0));
    }
}

template<int CAP=POLY_MAX_DEG>
RAD_FIELD_KERNEL static void poly2_mul_linear_directional(
    ValueDirectional poly[CAP+1][CAP+1],int& deg,
    ValueDirectional c0,ValueDirectional c1,ValueDirectional c2)
{
    ValueDirectional tmp[CAP+1][CAP+1]{};
    for(int a=0;a<=deg;++a)for(int b=0;b<=deg-a;++b){const auto v=poly[a][b];tmp[a][b]=tmp[a][b]+v*c0;tmp[a+1][b]=tmp[a+1][b]+v*c1;tmp[a][b+1]=tmp[a][b+1]+v*c2;}
    ++deg;for(int a=0;a<=deg;++a)for(int b=0;b<=deg-a;++b)poly[a][b]=tmp[a][b];
}

template<int CAP>
RAD_FIELD_KERNEL static void SurfacePotentialMomentsUpToDirectionalCap(
    const RAD_FIELD_REAL P[3][3],const RAD_FIELD_REAL dP[3][3],const RAD_FIELD_REAL r[3],const RAD_FIELD_REAL dr[3],int degree,RAD_FIELD_REAL* value,RAD_FIELD_REAL* direction)
{
    ValueDirectional Pd[3][3],rd[3];for(int i=0;i<3;++i)for(int k=0;k<3;++k)Pd[i][k]={P[i][k],dP[i][k]};for(int k=0;k<3;++k)rd[k]={r[k],dr[k]};
    ValueDirectional A[CAP+1][CAP+1];TriPolySetupDirectional g;
    triangle_inplane_A_moments_directional<CAP>(Pd,rd,degree,A,g);int idx=0;
    for(int total=0;total<=degree;++total)for(int ax=0;ax<=total;++ax)for(int ay=0;ay<=total-ax;++ay){
        const int alpha[3]={ax,ay,total-ax-ay};ValueDirectional poly[CAP+1][CAP+1]{};int pd=0;poly[0][0]={RAD_FIELD_CONSTANT(1.0),RAD_FIELD_CONSTANT(0.0)};
        for(int coord=0;coord<3;++coord)for(int q=0;q<alpha[coord];++q)poly2_mul_linear_directional<CAP>(poly,pd,g.rp[coord],g.e1[coord],g.e2[coord]);
        ValueDirectional s;for(int a=0;a<=pd;++a)for(int b=0;b<=pd-a;++b)s=s+poly[a][b]*A[a][b];value[idx]=s.value;direction[idx]=s.direction;++idx;
    }
}

RAD_FIELD_KERNEL static void SurfacePotentialMomentsUpToDirectional(
    const RAD_FIELD_REAL P[3][3],const RAD_FIELD_REAL dP[3][3],const RAD_FIELD_REAL r[3],const RAD_FIELD_REAL dr[3],int degree,RAD_FIELD_REAL* value,RAD_FIELD_REAL* direction)
{
    switch(degree){
    case 0:case 1:SurfacePotentialMomentsUpToDirectionalCap<1>(P,dP,r,dr,degree,value,direction);return;
    case 2:SurfacePotentialMomentsUpToDirectionalCap<2>(P,dP,r,dr,degree,value,direction);return;
    case 3:SurfacePotentialMomentsUpToDirectionalCap<3>(P,dP,r,dr,degree,value,direction);return;
    case 4:SurfacePotentialMomentsUpToDirectionalCap<4>(P,dP,r,dr,degree,value,direction);return;
    default:SurfacePotentialMomentsUpToDirectionalCap<POLY_MAX_DEG>(P,dP,r,dr,degree,value,direction);
    }
}

RAD_FIELD_KERNEL static int PotentialMomentIndex(int ax,int ay,int az);

template<int CAP>
RAD_FIELD_KERNEL static void TetPotentialMomentsUpToDirectionalCap(
    const RAD_FIELD_REAL V[4][3],const RAD_FIELD_REAL dV[4][3],const RAD_FIELD_REAL r[3],const RAD_FIELD_REAL dr[3],
    int degree,RAD_FIELD_REAL* value,RAD_FIELD_REAL* direction)
{
    // Inline expression: a constexpr host function is not callable from device code.
    constexpr int MOMENTS=(CAP + 1)*(CAP + 2)*(CAP + 3)/6;
    const int FACES[4][3]={{1,2,3},{0,2,3},{0,1,3},{0,1,2}};
    ValueDirectional Vd[4][3],rd[3],cen[3];
    for(int i=0;i<4;++i)for(int k=0;k<3;++k){Vd[i][k]={V[i][k],dV[i][k]};cen[k]=cen[k]+Vd[i][k]/RAD_FIELD_CONSTANT(4.0);}
    for(int k=0;k<3;++k)rd[k]={r[k],dr[k]};
    ValueDirectional fm[4][MOMENTS]{},h[4]{},phi;
    for(int fi=0;fi<4;++fi){RAD_FIELD_REAL F[3][3],dF[3][3],fv[MOMENTS]{},fd[MOMENTS]{};ValueDirectional Fd[3][3];
        for(int j=0;j<3;++j)for(int k=0;k<3;++k){const int vi=FACES[fi][j];F[j][k]=V[vi][k];dF[j][k]=dV[vi][k];Fd[j][k]=Vd[vi][k];}
        SurfacePotentialMomentsUpToDirectionalCap<CAP>(F,dF,r,dr,degree,fv,fd);const int count=(degree+1)*(degree+2)*(degree+3)/6;for(int q=0;q<count;++q)fm[fi][q]={fv[q],fd[q]};
        ValueDirectional e1[3],e2[3],n[3],fc[3],outward[3],rmf[3];for(int k=0;k<3;++k){e1[k]=Fd[1][k]-Fd[0][k];e2[k]=Fd[2][k]-Fd[0][k];fc[k]=(Fd[0][k]+Fd[1][k]+Fd[2][k])/RAD_FIELD_CONSTANT(3.0);outward[k]=fc[k]-cen[k];rmf[k]=rd[k]-Fd[0][k];}
        vd_cross(e1,e2,n);const auto nl=vd_norm(n);if(nl.value<RAD_FIELD_RANGE(1e-300, 1e-37f))continue;for(auto& x:n)x=x/nl;if(vd_dot(outward,n).value<0)for(auto& x:n)x=-x;
        h[fi]=vd_dot(rmf,n);phi=phi+RAD_FIELD_CONSTANT(0.5)*(-h[fi])*fm[fi][0];
    }
    ValueDirectional out[MOMENTS]{};out[0]=phi;
    for(int total=1;total<=degree;++total)for(int ax=0;ax<=total;++ax)for(int ay=0;ay<=total-ax;++ay){const int az=total-ax-ay,idx=PotentialMomentIndex(ax,ay,az);ValueDirectional s;
        for(int fi=0;fi<4;++fi)s=s-h[fi]*fm[fi][idx];const int alpha[3]={ax,ay,az};for(int k=0;k<3;++k)if(alpha[k]>0){int lo[3]={ax,ay,az};--lo[k];s=s+rd[k]*RAD_FIELD_REAL(alpha[k])*out[PotentialMomentIndex(lo[0],lo[1],lo[2])];}out[idx]=s/(total+RAD_FIELD_CONSTANT(2.0));}
    const int count=(degree+1)*(degree+2)*(degree+3)/6;for(int i=0;i<count;++i){value[i]=out[i].value;direction[i]=out[i].direction;}
}

RAD_FIELD_KERNEL static void TetPotentialMomentsUpToDirectional(
    const RAD_FIELD_REAL V[4][3],const RAD_FIELD_REAL dV[4][3],const RAD_FIELD_REAL r[3],const RAD_FIELD_REAL dr[3],
    int degree,RAD_FIELD_REAL* value,RAD_FIELD_REAL* direction)
{
    switch(degree){
    case 0:case 1:TetPotentialMomentsUpToDirectionalCap<1>(V,dV,r,dr,degree,value,direction);return;
    case 2:TetPotentialMomentsUpToDirectionalCap<2>(V,dV,r,dr,degree,value,direction);return;
    case 3:TetPotentialMomentsUpToDirectionalCap<3>(V,dV,r,dr,degree,value,direction);return;
    case 4:TetPotentialMomentsUpToDirectionalCap<4>(V,dV,r,dr,degree,value,direction);return;
    default:TetPotentialMomentsUpToDirectionalCap<POLY_MAX_DEG>(V,dV,r,dr,degree,value,direction);
    }
}

// Zero only the a+b <= degree triangle of a dense (POLY_MAX_DEG+1)^2 scratch
// block.  The whole block is 2.9 kB, but these scratches sit in the innermost
// loop of the H-matrix charge-Gram fill and the production charge orders touch
// only the first few rows (degree 2 uses 6 of 361 entries), so zeroing the
// full block costs far more than the arithmetic it protects.
RAD_FIELD_KERNEL static inline void poly2_zero_triangle(
    RAD_FIELD_REAL poly[POLY_MAX_DEG + 1][POLY_MAX_DEG + 1], int degree)
{
    for (int a = 0; a <= degree; ++a)
        FieldFill(poly[a], poly[a] + (degree - a + 1), RAD_FIELD_CONSTANT(0.0));
}

RAD_FIELD_KERNEL static void poly2_mul_linear(RAD_FIELD_REAL poly[POLY_MAX_DEG + 1][POLY_MAX_DEG + 1], int& deg,
                             RAD_FIELD_REAL c0, RAD_FIELD_REAL c1, RAD_FIELD_REAL c2)
{
    RAD_FIELD_REAL tmp[POLY_MAX_DEG + 1][POLY_MAX_DEG + 1];
    // The accumulation below touches a+b <= deg+1 and uses +=, so exactly that
    // triangle must start at zero.
    poly2_zero_triangle(tmp, deg + 1);
    for (int a = 0; a <= deg; ++a) {
        for (int b = 0; b <= deg - a; ++b) {
            const RAD_FIELD_REAL v = poly[a][b];
            tmp[a][b] += v * c0;
            tmp[a + 1][b] += v * c1;
            tmp[a][b + 1] += v * c2;
        }
    }
    ++deg;
    for (int a = 0; a <= deg; ++a)
        for (int b = 0; b <= deg - a; ++b) poly[a][b] = tmp[a][b];
}

RAD_FIELD_KERNEL static RAD_FIELD_REAL SurfacePotentialMonomial(const RAD_FIELD_REAL P[3][3], const RAD_FIELD_REAL r[3],
                                       const int alpha[3], int degree)
{
    RAD_FIELD_REAL A[POLY_MAX_DEG + 1][POLY_MAX_DEG + 1];
    TriPolySetup g;
    if (!polygon_inplane_A_moments(P, 3, r, degree, A, g)) return RAD_FIELD_CONSTANT(0.0);
    RAD_FIELD_REAL poly[POLY_MAX_DEG + 1][POLY_MAX_DEG + 1];
    poly2_zero_triangle(poly, alpha[0] + alpha[1] + alpha[2]);
    int deg = 0;
    poly[0][0] = RAD_FIELD_CONSTANT(1.0);
    for (int coord = 0; coord < 3; ++coord)
        for (int p = 0; p < alpha[coord]; ++p)
            poly2_mul_linear(poly, deg, g.rp[coord], g.e1[coord], g.e2[coord]);
    RAD_FIELD_REAL s = RAD_FIELD_CONSTANT(0.0);
    for (int a = 0; a <= deg; ++a)
        for (int b = 0; b <= deg - a; ++b) s += poly[a][b] * A[a][b];
    return s;
}

RAD_FIELD_KERNEL static int PotentialMomentIndex(int ax, int ay, int az)
{
    const int degree = ax + ay + az;
    int idx = 0;
    for (int d = 0; d < degree; ++d) idx += (d + 1)*(d + 2)/2;
    for (int x = 0; x < ax; ++x) idx += degree - x + 1;
    return idx + ay;
}

// out[alpha] += factor * INT_face x^alpha / R dA, one polynomial product per moment.
RAD_FIELD_KERNEL static void add_surface_moments(const TriPolySetup& g,
                                                 const RAD_FIELD_REAL A[POLY_MAX_DEG + 1][POLY_MAX_DEG + 1],
                                                 int degree, RAD_FIELD_REAL factor, RAD_FIELD_REAL* out)
{
    RAD_FIELD_REAL px[POLY_MAX_DEG + 1][POLY_MAX_DEG + 1], pxy[POLY_MAX_DEG + 1][POLY_MAX_DEG + 1],
        poly[POLY_MAX_DEG + 1][POLY_MAX_DEG + 1];
    px[0][0] = RAD_FIELD_CONSTANT(1.0);
    int dx = 0;
    for (int ax = 0; ax <= degree; ++ax) {
        int dxy = dx;
        for (int a = 0; a <= dx; ++a)
            for (int b = 0; b <= dx - a; ++b) pxy[a][b] = px[a][b];
        for (int ay = 0; ay <= degree - ax; ++ay) {
            int d = dxy;
            for (int a = 0; a <= dxy; ++a)
                for (int b = 0; b <= dxy - a; ++b) poly[a][b] = pxy[a][b];
            for (int az = 0; az <= degree - ax - ay; ++az) {
                RAD_FIELD_REAL s = RAD_FIELD_CONSTANT(0.0);
                for (int a = 0; a <= d; ++a)
                    for (int b = 0; b <= d - a; ++b) s += poly[a][b]*A[a][b];
                out[PotentialMomentIndex(ax, ay, az)] += factor*s;
                if (az < degree - ax - ay) poly2_mul_linear(poly, d, g.rp[2], g.e1[2], g.e2[2]);
            }
            if (ay < degree - ax) poly2_mul_linear(pxy, dxy, g.rp[1], g.e1[1], g.e2[1]);
        }
        if (ax < degree) poly2_mul_linear(px, dx, g.rp[0], g.e1[0], g.e2[0]);
    }
}

RAD_FIELD_KERNEL static void PolygonPotentialMomentsUpTo(const RAD_FIELD_REAL (*P)[3], int corners, const RAD_FIELD_REAL r[3],
                                        int degree, RAD_FIELD_REAL* out)
{
    FieldFill(out, out + (degree + 1)*(degree + 2)*(degree + 3)/6, RAD_FIELD_CONSTANT(0.0));
    RAD_FIELD_REAL A[POLY_MAX_DEG + 1][POLY_MAX_DEG + 1];
    TriPolySetup g;
    if (polygon_inplane_A_moments(P, corners, r, degree, A, g)) add_surface_moments(g, A, degree, RAD_FIELD_CONSTANT(1.0), out);
}

RAD_FIELD_KERNEL static void SurfacePotentialMomentsUpTo(const RAD_FIELD_REAL P[3][3], const RAD_FIELD_REAL r[3],
                                        int degree, RAD_FIELD_REAL* out)
{
    PolygonPotentialMomentsUpTo(P, 3, r, degree, out);
}

RAD_FIELD_KERNEL static void TetPotentialMomentsUpTo(const RAD_FIELD_REAL V[4][3], const RAD_FIELD_REAL r[3],
                                    int degree, RAD_FIELD_REAL* out)
{
    const int FACES[4][3] = {{1,2,3},{0,2,3},{0,1,3},{0,1,2}};
    // A degenerate face keeps h[fi] = 0 but its row is still read below, so the
    // used prefix must start zeroed -- only the used prefix, not all 1330
    // entries (degree 2 needs 10).
    const int n_moments = (degree + 1)*(degree + 2)*(degree + 3)/6;
    RAD_FIELD_REAL face_moments[4][POLY_MAX_MOMENTS];
    for (int fi = 0; fi < 4; ++fi)
        FieldFill(face_moments[fi], face_moments[fi] + n_moments, RAD_FIELD_CONSTANT(0.0));
    RAD_FIELD_REAL h[4] = {};
    RAD_FIELD_REAL cen[3] = {0,0,0};
    for (int i = 0; i < 4; ++i)
        for (int k = 0; k < 3; ++k) cen[k] += RAD_FIELD_CONSTANT(0.25)*V[i][k];
    for (int fi = 0; fi < 4; ++fi) {
        RAD_FIELD_REAL Fv[3][3];
        for (int j = 0; j < 3; ++j)
            for (int k = 0; k < 3; ++k) Fv[j][k] = V[FACES[fi][j]][k];
        RAD_FIELD_REAL e1[3], e2[3], nrm[3];
        for (int k = 0; k < 3; ++k) { e1[k] = Fv[1][k]-Fv[0][k]; e2[k] = Fv[2][k]-Fv[0][k]; }
        v3cross(e1, e2, nrm);
        const RAD_FIELD_REAL nl = v3nrm(nrm);
        if (nl < RAD_FIELD_RANGE(1e-300, 1e-37f)) continue;
        for (int k = 0; k < 3; ++k) nrm[k] /= nl;
        RAD_FIELD_REAL fc[3] = {0,0,0};
        for (int j = 0; j < 3; ++j)
            for (int k = 0; k < 3; ++k) fc[k] += Fv[j][k]/RAD_FIELD_CONSTANT(3.0);
        RAD_FIELD_REAL outward[3];
        for (int k = 0; k < 3; ++k) outward[k] = fc[k]-cen[k];
        if (v3dot(outward, nrm) < RAD_FIELD_CONSTANT(0.0))
            for (int k = 0; k < 3; ++k) nrm[k] = -nrm[k];
        RAD_FIELD_REAL rmf[3];
        for (int k = 0; k < 3; ++k) rmf[k] = r[k]-Fv[0][k];
        h[fi] = v3dot(rmf, nrm);
        SurfacePotentialMomentsUpTo(Fv, r, degree, face_moments[fi]);
    }
    for (int total = 0; total <= degree; ++total)
        for (int ax = 0; ax <= total; ++ax)
            for (int ay = 0; ay <= total - ax; ++ay) {
                const int az = total - ax - ay;
                const int idx = PotentialMomentIndex(ax, ay, az);
                RAD_FIELD_REAL s = RAD_FIELD_CONSTANT(0.0);
                for (int fi = 0; fi < 4; ++fi) s -= h[fi]*face_moments[fi][idx];
                const int alpha[3] = {ax, ay, az};
                for (int k = 0; k < 3; ++k)
                    if (alpha[k] > 0) {
                        int lower[3] = {ax, ay, az};
                        --lower[k];
                        s += r[k]*alpha[k]*out[PotentialMomentIndex(lower[0], lower[1], lower[2])];
                    }
                out[idx] = s/(total + RAD_FIELD_CONSTANT(2.0));
            }
}

// The same moments of a hexahedron with flat faces: the divergence theorem needs its outer faces only, and the faces
// a decomposition into tetrahedra would add inside cancel. Corners 0,1,2,3 are one face in order, 4,5,6,7 the opposite.
RAD_FIELD_KERNEL static void HexPotentialMomentsUpTo(const RAD_FIELD_REAL C[8][3], const RAD_FIELD_REAL r[3], int degree, RAD_FIELD_REAL* out)
{
    const int FACES[6][4] = {{0,1,2,3},{4,5,6,7},{0,1,5,4},{1,2,6,5},{2,3,7,6},{3,0,4,7}};
    RAD_FIELD_REAL cen[3] = {RAD_FIELD_CONSTANT(0.0), RAD_FIELD_CONSTANT(0.0), RAD_FIELD_CONSTANT(0.0)};
    for (int i = 0; i < 8; ++i)
        for (int k = 0; k < 3; ++k) cen[k] += RAD_FIELD_CONSTANT(0.125)*C[i][k];
    FieldFill(out, out + (degree + 1)*(degree + 2)*(degree + 3)/6, RAD_FIELD_CONSTANT(0.0));
    for (int fi = 0; fi < 6; ++fi) {
        RAD_FIELD_REAL Fv[4][3];
        RAD_FIELD_REAL outward[3] = {RAD_FIELD_CONSTANT(0.0), RAD_FIELD_CONSTANT(0.0), RAD_FIELD_CONSTANT(0.0)};
        for (int j = 0; j < 4; ++j)
            for (int k = 0; k < 3; ++k) { Fv[j][k] = C[FACES[fi][j]][k]; outward[k] += RAD_FIELD_CONSTANT(0.25)*Fv[j][k]; }
        for (int k = 0; k < 3; ++k) outward[k] -= cen[k];
        RAD_FIELD_REAL A[POLY_MAX_DEG + 1][POLY_MAX_DEG + 1];
        TriPolySetup g;
        if (!polygon_inplane_A_moments(Fv, 4, r, degree, A, g)) continue;
        RAD_FIELD_REAL rmf[3];
        for (int k = 0; k < 3; ++k) rmf[k] = r[k]-Fv[0][k];
        const RAD_FIELD_REAL side = v3dot(outward, g.n) < RAD_FIELD_CONSTANT(0.0) ? -RAD_FIELD_CONSTANT(1.0) : RAD_FIELD_CONSTANT(1.0);
        add_surface_moments(g, A, degree, -side*v3dot(rmf, g.n), out);
    }
    for (int total = 0; total <= degree; ++total)
        for (int ax = 0; ax <= total; ++ax)
            for (int ay = 0; ay <= total - ax; ++ay) {
                const int az = total - ax - ay;
                const int idx = PotentialMomentIndex(ax, ay, az);
                RAD_FIELD_REAL s = out[idx];
                const int alpha[3] = {ax, ay, az};
                for (int k = 0; k < 3; ++k)
                    if (alpha[k] > 0) {
                        int lower[3] = {ax, ay, az};
                        --lower[k];
                        s += r[k]*alpha[k]*out[PotentialMomentIndex(lower[0], lower[1], lower[2])];
                    }
                out[idx] = s/(total + RAD_FIELD_CONSTANT(2.0));
            }
}

RAD_FIELD_KERNEL static bool TetReferenceInverse(const RAD_FIELD_REAL V[4][3], RAD_FIELD_REAL invJ[3][3], RAD_FIELD_REAL& detJ)
{
    const RAD_FIELD_REAL J[3][3] = {
        {V[1][0]-V[0][0], V[2][0]-V[0][0], V[3][0]-V[0][0]},
        {V[1][1]-V[0][1], V[2][1]-V[0][1], V[3][1]-V[0][1]},
        {V[1][2]-V[0][2], V[2][2]-V[0][2], V[3][2]-V[0][2]}
    };
    detJ = J[0][0]*(J[1][1]*J[2][2]-J[1][2]*J[2][1])
         - J[0][1]*(J[1][0]*J[2][2]-J[1][2]*J[2][0])
         + J[0][2]*(J[1][0]*J[2][1]-J[1][1]*J[2][0]);
    if (std::fabs(detJ) < RAD_FIELD_RANGE(1e-300, 1e-37f)) return false;
    const RAD_FIELD_REAL id = RAD_FIELD_CONSTANT(1.0)/detJ;
    invJ[0][0] =  (J[1][1]*J[2][2]-J[1][2]*J[2][1])*id;
    invJ[0][1] = -(J[0][1]*J[2][2]-J[0][2]*J[2][1])*id;
    invJ[0][2] =  (J[0][1]*J[1][2]-J[0][2]*J[1][1])*id;
    invJ[1][0] = -(J[1][0]*J[2][2]-J[1][2]*J[2][0])*id;
    invJ[1][1] =  (J[0][0]*J[2][2]-J[0][2]*J[2][0])*id;
    invJ[1][2] = -(J[0][0]*J[1][2]-J[0][2]*J[1][0])*id;
    invJ[2][0] =  (J[1][0]*J[2][1]-J[1][1]*J[2][0])*id;
    invJ[2][1] = -(J[0][0]*J[2][1]-J[0][1]*J[2][0])*id;
    invJ[2][2] =  (J[0][0]*J[1][1]-J[0][1]*J[1][0])*id;
    return true;
}

RAD_FIELD_KERNEL static void SurfaceReferencePotentialMomentsUpTo(
    const RAD_FIELD_REAL P[3][3], const RAD_FIELD_REAL r[3], int degree,
    const RAD_FIELD_REAL v0[3], const RAD_FIELD_REAL invJ[3][3], RAD_FIELD_REAL* out)
{
    RAD_FIELD_REAL A[POLY_MAX_DEG + 1][POLY_MAX_DEG + 1];
    TriPolySetup g;
    if (!polygon_inplane_A_moments(P, 3, r, degree, A, g)) {
        FieldFill(out, out + (degree + 1)*(degree + 2)*(degree + 3)/6, RAD_FIELD_CONSTANT(0.0));
        return;
    }
    RAD_FIELD_REAL rpmv0[3];
    for (int k = 0; k < 3; ++k) rpmv0[k] = g.rp[k] - v0[k];
    int idx = 0;
    for (int total = 0; total <= degree; ++total)
        for (int ax = 0; ax <= total; ++ax)
            for (int ay = 0; ay <= total - ax; ++ay) {
                const int alpha[3] = {ax, ay, total - ax - ay};
                RAD_FIELD_REAL poly[POLY_MAX_DEG + 1][POLY_MAX_DEG + 1];
                poly2_zero_triangle(poly, total);
                int poly_degree = 0;
                poly[0][0] = RAD_FIELD_CONSTANT(1.0);
                for (int coord = 0; coord < 3; ++coord) {
                    const RAD_FIELD_REAL c0 = invJ[coord][0]*rpmv0[0]
                                    + invJ[coord][1]*rpmv0[1]
                                    + invJ[coord][2]*rpmv0[2];
                    const RAD_FIELD_REAL c1 = invJ[coord][0]*g.e1[0]
                                    + invJ[coord][1]*g.e1[1]
                                    + invJ[coord][2]*g.e1[2];
                    const RAD_FIELD_REAL c2 = invJ[coord][0]*g.e2[0]
                                    + invJ[coord][1]*g.e2[1]
                                    + invJ[coord][2]*g.e2[2];
                    for (int p = 0; p < alpha[coord]; ++p)
                        poly2_mul_linear(poly, poly_degree, c0, c1, c2);
                }
                RAD_FIELD_REAL value = RAD_FIELD_CONSTANT(0.0);
                for (int a = 0; a <= poly_degree; ++a)
                    for (int b = 0; b <= poly_degree - a; ++b)
                        value += poly[a][b]*A[a][b];
                out[idx++] = value;
            }
}

/* Stable analogue of TetPotentialMomentsUpTo in the source tetrahedron's
 * reference coordinates.  Keeping lambda in its natural O(1) frame avoids
 * the severe cancellation caused by expanding fifth-order lambda monomials
 * into global x/y/z powers on millimetre-scale cells. */
RAD_FIELD_KERNEL static void TetReferencePotentialMomentsUpTo(
    const RAD_FIELD_REAL V[4][3], const RAD_FIELD_REAL r[3], int degree, RAD_FIELD_REAL* out)
{
    const int FACES[4][3] = {{1,2,3},{0,2,3},{0,1,3},{0,1,2}};
    RAD_FIELD_REAL invJ[3][3], detJ = RAD_FIELD_CONSTANT(0.0);
    if (!TetReferenceInverse(V, invJ, detJ)) {
        const int count = (degree + 1)*(degree + 2)*(degree + 3)/6;
        FieldFill(out, out + count, RAD_FIELD_CONSTANT(0.0));
        return;
    }
    RAD_FIELD_REAL xi_r[3] = {};
    for (int i = 0; i < 3; ++i)
        for (int k = 0; k < 3; ++k)
            xi_r[i] += invJ[i][k]*(r[k]-V[0][k]);

    // Same degenerate-face contract as TetPotentialMomentsUpTo: zero the used
    // prefix of every row, not the full 1330-entry block.
    const int n_moments = (degree + 1)*(degree + 2)*(degree + 3)/6;
    RAD_FIELD_REAL face_moments[4][POLY_MAX_MOMENTS];
    for (int fi = 0; fi < 4; ++fi)
        FieldFill(face_moments[fi], face_moments[fi] + n_moments, RAD_FIELD_CONSTANT(0.0));
    RAD_FIELD_REAL h[4] = {};
    RAD_FIELD_REAL cen[3] = {0,0,0};
    for (int i = 0; i < 4; ++i)
        for (int k = 0; k < 3; ++k) cen[k] += RAD_FIELD_CONSTANT(0.25)*V[i][k];
    for (int fi = 0; fi < 4; ++fi) {
        RAD_FIELD_REAL Fv[3][3];
        for (int j = 0; j < 3; ++j)
            for (int k = 0; k < 3; ++k) Fv[j][k] = V[FACES[fi][j]][k];
        RAD_FIELD_REAL e1[3], e2[3], nrm[3];
        for (int k = 0; k < 3; ++k) {
            e1[k] = Fv[1][k]-Fv[0][k];
            e2[k] = Fv[2][k]-Fv[0][k];
        }
        v3cross(e1, e2, nrm);
        const RAD_FIELD_REAL nl = v3nrm(nrm);
        if (nl < RAD_FIELD_RANGE(1e-300, 1e-37f)) continue;
        for (int k = 0; k < 3; ++k) nrm[k] /= nl;
        RAD_FIELD_REAL fc[3] = {0,0,0};
        for (int j = 0; j < 3; ++j)
            for (int k = 0; k < 3; ++k) fc[k] += Fv[j][k]/RAD_FIELD_CONSTANT(3.0);
        RAD_FIELD_REAL outward[3];
        for (int k = 0; k < 3; ++k) outward[k] = fc[k]-cen[k];
        if (v3dot(outward, nrm) < RAD_FIELD_CONSTANT(0.0))
            for (int k = 0; k < 3; ++k) nrm[k] = -nrm[k];
        RAD_FIELD_REAL rmf[3];
        for (int k = 0; k < 3; ++k) rmf[k] = r[k]-Fv[0][k];
        h[fi] = v3dot(rmf, nrm);
        SurfaceReferencePotentialMomentsUpTo(
            Fv, r, degree, V[0], invJ, face_moments[fi]);
    }

    out[0] = PhiTet(V, r);
    for (int total = 1; total <= degree; ++total)
        for (int ax = 0; ax <= total; ++ax)
            for (int ay = 0; ay <= total - ax; ++ay) {
                const int az = total - ax - ay;
                const int idx = PotentialMomentIndex(ax, ay, az);
                RAD_FIELD_REAL value = RAD_FIELD_CONSTANT(0.0);
                for (int fi = 0; fi < 4; ++fi)
                    value -= h[fi]*face_moments[fi][idx];
                const int alpha[3] = {ax, ay, az};
                for (int k = 0; k < 3; ++k) {
                    if (alpha[k] <= 0) continue;
                    int lower[3] = {ax, ay, az};
                    --lower[k];
                    value += xi_r[k]*alpha[k]
                           * out[PotentialMomentIndex(lower[0], lower[1], lower[2])];
                }
                out[idx] = value/(total + RAD_FIELD_CONSTANT(2.0));
            }
}

// `val` is read only where `seen` is true, and `seen` is set only after the
// matching `val` is written, so `val` needs no initialization at all.  Zeroing
// the full pair cost ~62 kB of memset per TetPotentialPolynomial call, and only
// the [0..degree]^3 corner of `seen` is ever addressed.
#ifndef RAD_FIELD_DEVICE_KERNELS
struct TetMomentMemo {
    bool seen[POLY_MAX_DEG + 1][POLY_MAX_DEG + 1][POLY_MAX_DEG + 1];
    RAD_FIELD_REAL val[POLY_MAX_DEG + 1][POLY_MAX_DEG + 1][POLY_MAX_DEG + 1];

    explicit TetMomentMemo(int degree)
    {
        const int span = FieldMin(FieldMax(degree, 0), POLY_MAX_DEG) + 1;
        for (int i = 0; i < span; ++i)
            for (int j = 0; j < span; ++j)
                FieldFill(seen[i][j], seen[i][j] + span, false);
    }
};

RAD_FIELD_KERNEL static RAD_FIELD_REAL TetPotentialMomentRec(const RAD_FIELD_REAL V[4][3], const RAD_FIELD_REAL r[3], const int alpha[3],
                                    int degree, TetMomentMemo& memo)
{
    const int d = alpha[0] + alpha[1] + alpha[2];
    if (d == 0) return PhiTet(V, r);
    bool& seen = memo.seen[alpha[0]][alpha[1]][alpha[2]];
    RAD_FIELD_REAL& cached = memo.val[alpha[0]][alpha[1]][alpha[2]];
    if (seen) return cached;
    RAD_FIELD_REAL cen[3] = {0, 0, 0};
    for (int i = 0; i < 4; ++i) for (int k = 0; k < 3; ++k) cen[k] += V[i][k] * RAD_FIELD_CONSTANT(0.25);
    const int FACES[4][3] = {{1,2,3},{0,2,3},{0,1,3},{0,1,2}};
    RAD_FIELD_REAL s = RAD_FIELD_CONSTANT(0.0);
    for (int fi = 0; fi < 4; ++fi) {
        RAD_FIELD_REAL Fv[3][3];
        for (int j = 0; j < 3; ++j) for (int k = 0; k < 3; ++k) Fv[j][k] = V[FACES[fi][j]][k];
        RAD_FIELD_REAL e1[3], e2[3], nrm[3];
        for (int k = 0; k < 3; ++k) { e1[k] = Fv[1][k] - Fv[0][k]; e2[k] = Fv[2][k] - Fv[0][k]; }
        v3cross(e1, e2, nrm);
        RAD_FIELD_REAL nl = v3nrm(nrm);
        if (nl < RAD_FIELD_RANGE(1e-300, 1e-37f)) continue;
        for (int k = 0; k < 3; ++k) nrm[k] /= nl;
        RAD_FIELD_REAL fc[3] = {0,0,0};
        for (int j = 0; j < 3; ++j) for (int k = 0; k < 3; ++k) fc[k] += Fv[j][k] / RAD_FIELD_CONSTANT(3.0);
        RAD_FIELD_REAL ov[3]; for (int k = 0; k < 3; ++k) ov[k] = fc[k] - cen[k];
        if (v3dot(ov, nrm) < RAD_FIELD_CONSTANT(0.0)) for (int k = 0; k < 3; ++k) nrm[k] = -nrm[k];
        RAD_FIELD_REAL rmf[3]; for (int k = 0; k < 3; ++k) rmf[k] = r[k] - Fv[0][k];
        const RAD_FIELD_REAL h = v3dot(rmf, nrm);
        s -= h * SurfacePotentialMonomial(Fv, r, alpha, degree);
    }
    for (int i = 0; i < 3; ++i) {
        if (alpha[i] <= 0) continue;
        int am[3] = {alpha[0], alpha[1], alpha[2]};
        am[i] -= 1;
        s += r[i] * alpha[i] * TetPotentialMomentRec(V, r, am, degree, memo);
    }
    cached = s / (d + RAD_FIELD_CONSTANT(2.0));
    seen = true;
    return cached;
}
#endif


} // namespace

#ifndef RAD_FIELD_DEVICE_KERNELS
RAD_FIELD_KERNEL RAD_FIELD_REAL TetPotentialPolynomial(const RAD_FIELD_REAL V[4][3], const RAD_FIELD_REAL r[3],
                              const std::vector<std::array<int,3>>& exps,
                              const std::vector<RAD_FIELD_REAL>& coeffs)
{
    const size_t n = FieldMin(exps.size(), coeffs.size());
    int degree = 0;
    for (size_t i = 0; i < n; ++i)
        degree = FieldMax(degree, exps[i][0] + exps[i][1] + exps[i][2]);
    if (degree > POLY_MAX_DEG)
        throw std::runtime_error("TetPotentialPolynomial: degree exceeds POLY_MAX_DEG");
    TetMomentMemo memo(degree);
    RAD_FIELD_REAL s = RAD_FIELD_CONSTANT(0.0);
    for (size_t i = 0; i < n; ++i) {
        int a[3] = {exps[i][0], exps[i][1], exps[i][2]};
        if (a[0] < 0 || a[1] < 0 || a[2] < 0 || a[0] + a[1] + a[2] > POLY_MAX_DEG)
            throw std::runtime_error("TetPotentialPolynomial: invalid exponent");
        s += coeffs[i] * TetPotentialMomentRec(V, r, a, degree, memo);
    }
    return s;
}
#endif


#ifndef RAD_FIELD_DEVICE_KERNELS
RAD_FIELD_KERNEL void TetReferencePotentialMoments(const RAD_FIELD_REAL V[4][3], const RAD_FIELD_REAL r[3],
                                  const std::vector<std::array<int,3>>& exps,
                                  RAD_FIELD_REAL* out)
{
    if (!out) throw std::invalid_argument("TetReferencePotentialMoments: out is null");
    int degree = 0;
    for (const auto& e : exps) {
        if (e[0] < 0 || e[1] < 0 || e[2] < 0)
            throw std::invalid_argument("TetReferencePotentialMoments: negative exponent");
        degree = FieldMax(degree, e[0] + e[1] + e[2]);
    }
    if (degree > POLY_MAX_DEG)
        throw std::invalid_argument("TetReferencePotentialMoments: degree exceeds 18");
    // The callee writes (or zeroes) exactly this prefix on both of its paths.
    const int n_moments = (degree + 1)*(degree + 2)*(degree + 3)/6;
    RAD_FIELD_REAL moments[POLY_MAX_MOMENTS];
    FieldFill(moments, moments + n_moments, RAD_FIELD_CONSTANT(0.0));
    TetReferencePotentialMomentsUpTo(V, r, degree, moments);
    for (size_t i = 0; i < exps.size(); ++i) {
        const auto& e = exps[i];
        out[i] = moments[PotentialMomentIndex(e[0], e[1], e[2])];
    }
}
#endif


RAD_FIELD_KERNEL void TetPotentialMomentsUpTo1(const RAD_FIELD_REAL V[4][3], const RAD_FIELD_REAL r[3], RAD_FIELD_REAL out[4])
{
    TetPotentialMomentsUpTo(V, r, 1, out);
}

RAD_FIELD_KERNEL void TetPotentialMomentsUpTo3(const RAD_FIELD_REAL V[4][3], const RAD_FIELD_REAL r[3], RAD_FIELD_REAL out[20])
{
    TetPotentialMomentsUpTo(V, r, 3, out);
}

RAD_FIELD_KERNEL void TetPotentialMomentsUpTo6(const RAD_FIELD_REAL V[4][3], const RAD_FIELD_REAL r[3], RAD_FIELD_REAL out[84])
{
    TetPotentialMomentsUpTo(V, r, 6, out);
}

RAD_FIELD_KERNEL void HexPotentialMomentsUpTo3(const RAD_FIELD_REAL C[8][3], const RAD_FIELD_REAL r[3], RAD_FIELD_REAL out[20])
{
    HexPotentialMomentsUpTo(C, r, 3, out);
}

RAD_FIELD_KERNEL void HexPotentialMomentsUpTo6(const RAD_FIELD_REAL C[8][3], const RAD_FIELD_REAL r[3], RAD_FIELD_REAL out[84])
{
    HexPotentialMomentsUpTo(C, r, 6, out);
}

RAD_FIELD_KERNEL void QuadPotentialMomentsUpTo2(const RAD_FIELD_REAL V[4][3], const RAD_FIELD_REAL r[3], RAD_FIELD_REAL out[10])
{
    PolygonPotentialMomentsUpTo(V, 4, r, 2, out);
}

RAD_FIELD_KERNEL void QuadPotentialMomentsUpTo4(const RAD_FIELD_REAL V[4][3], const RAD_FIELD_REAL r[3], RAD_FIELD_REAL out[35])
{
    PolygonPotentialMomentsUpTo(V, 4, r, 4, out);
}

#ifndef RAD_FIELD_DEVICE_KERNELS
RAD_FIELD_KERNEL void TetReferencePotentialMomentsDirectional(
    const RAD_FIELD_REAL V[4][3], const RAD_FIELD_REAL dV[4][3],
    const RAD_FIELD_REAL r[3], const RAD_FIELD_REAL dr[3],
    const std::vector<std::array<int,3>>& exps,
    RAD_FIELD_REAL* value, RAD_FIELD_REAL* direction)
{
    if (!value || !direction)
        throw std::invalid_argument("TetReferencePotentialMomentsDirectional: null output");
    int degree = 0;
    for (const auto& e : exps) {
        if (e[0] < 0 || e[1] < 0 || e[2] < 0)
            throw std::invalid_argument("TetReferencePotentialMomentsDirectional: negative exponent");
        degree = FieldMax(degree, e[0] + e[1] + e[2]);
    }
    if (degree > POLY_MAX_DEG)
        throw std::invalid_argument("TetReferencePotentialMomentsDirectional: degree exceeds 18");

    ValueDirectional J[3][3];
    for (int row=0; row<3; ++row) for (int col=0; col<3; ++col)
        J[row][col] = {V[col+1][row]-V[0][row],
                       dV[col+1][row]-dV[0][row]};
    const ValueDirectional det =
        J[0][0]*(J[1][1]*J[2][2]-J[1][2]*J[2][1])
      - J[0][1]*(J[1][0]*J[2][2]-J[1][2]*J[2][0])
      + J[0][2]*(J[1][0]*J[2][1]-J[1][1]*J[2][0]);
    if (std::fabs(det.value) < RAD_FIELD_RANGE(1e-300, 1e-37f)) {
        FieldFill(value, value+exps.size(), RAD_FIELD_CONSTANT(0.0));
        FieldFill(direction, direction+exps.size(), RAD_FIELD_CONSTANT(0.0));
        return;
    }
    ValueDirectional inv[3][3];
    inv[0][0]=(J[1][1]*J[2][2]-J[1][2]*J[2][1])/det;
    inv[0][1]=-(J[0][1]*J[2][2]-J[0][2]*J[2][1])/det;
    inv[0][2]=(J[0][1]*J[1][2]-J[0][2]*J[1][1])/det;
    inv[1][0]=-(J[1][0]*J[2][2]-J[1][2]*J[2][0])/det;
    inv[1][1]=(J[0][0]*J[2][2]-J[0][2]*J[2][0])/det;
    inv[1][2]=-(J[0][0]*J[1][2]-J[0][2]*J[1][0])/det;
    inv[2][0]=(J[1][0]*J[2][1]-J[1][1]*J[2][0])/det;
    inv[2][1]=-(J[0][0]*J[2][1]-J[0][1]*J[2][0])/det;
    inv[2][2]=(J[0][0]*J[1][1]-J[0][1]*J[1][0])/det;

    ValueDirectional rd[3], v0[3], xiR[3];
    for (int k=0;k<3;++k) { rd[k]={r[k],dr[k]}; v0[k]={V[0][k],dV[0][k]}; }
    for (int i=0;i<3;++i) for (int k=0;k<3;++k) xiR[i]=xiR[i]+inv[i][k]*(rd[k]-v0[k]);

    const int FACES[4][3]={{1,2,3},{0,2,3},{0,1,3},{0,1,2}};
    ValueDirectional face[4][POLY_MAX_MOMENTS]{}, h[4]{}, cen[3]{}, phi;
    for(int i=0;i<4;++i)for(int k=0;k<3;++k)cen[k]=cen[k]+ValueDirectional(V[i][k],dV[i][k])/RAD_FIELD_CONSTANT(4.0);
    for(int fi=0;fi<4;++fi){
        ValueDirectional P[3][3],e1[3],e2[3],n[3],fc[3],rmf[3];
        for(int a=0;a<3;++a)for(int k=0;k<3;++k){int vi=FACES[fi][a];P[a][k]={V[vi][k],dV[vi][k]};fc[k]=fc[k]+P[a][k]/RAD_FIELD_CONSTANT(3.0);}
        for(int k=0;k<3;++k){e1[k]=P[1][k]-P[0][k];e2[k]=P[2][k]-P[0][k];rmf[k]=rd[k]-P[0][k];}
        vd_cross(e1,e2,n);auto nl=vd_norm(n);if(nl.value<RAD_FIELD_RANGE(1e-300, 1e-37f))continue;for(auto&x:n)x=x/nl;
        ValueDirectional outward[3];for(int k=0;k<3;++k)outward[k]=fc[k]-cen[k];if(vd_dot(outward,n).value<0)for(auto&x:n)x=-x;
        h[fi]=vd_dot(rmf,n);
        ValueDirectional A[POLY_MAX_DEG+1][POLY_MAX_DEG+1];TriPolySetupDirectional g;
        triangle_inplane_A_moments_directional(P,rd,degree,A,g);
        ValueDirectional rpmv0[3];for(int k=0;k<3;++k)rpmv0[k]=g.rp[k]-v0[k];
        int idx=0;
        for(int total=0;total<=degree;++total)for(int ax=0;ax<=total;++ax)for(int ay=0;ay<=total-ax;++ay){
            const int alpha[3]={ax,ay,total-ax-ay};ValueDirectional poly[POLY_MAX_DEG+1][POLY_MAX_DEG+1]{};int pd=0;poly[0][0]={1,0};
            for(int coord=0;coord<3;++coord){ValueDirectional c0,c1,c2;for(int k=0;k<3;++k){c0=c0+inv[coord][k]*rpmv0[k];c1=c1+inv[coord][k]*g.e1[k];c2=c2+inv[coord][k]*g.e2[k];}for(int q=0;q<alpha[coord];++q)poly2_mul_linear_directional(poly,pd,c0,c1,c2);}
            ValueDirectional s;for(int a=0;a<=pd;++a)for(int b=0;b<=pd-a;++b)s=s+poly[a][b]*A[a][b];face[fi][idx++]=s;
        }
        phi=phi+RAD_FIELD_CONSTANT(0.5)*(-h[fi])*face[fi][0];
    }
    ValueDirectional out[POLY_MAX_MOMENTS]{};out[0]=phi;
    for(int total=1;total<=degree;++total)for(int ax=0;ax<=total;++ax)for(int ay=0;ay<=total-ax;++ay){int az=total-ax-ay,idx=PotentialMomentIndex(ax,ay,az);ValueDirectional s;for(int fi=0;fi<4;++fi)s=s-h[fi]*face[fi][idx];const int alpha[3]={ax,ay,az};for(int k=0;k<3;++k)if(alpha[k]){int lo[3]={ax,ay,az};--lo[k];s=s+xiR[k]*RAD_FIELD_REAL(alpha[k])*out[PotentialMomentIndex(lo[0],lo[1],lo[2])];}out[idx]=s/(total+RAD_FIELD_CONSTANT(2.0));}
    for(size_t i=0;i<exps.size();++i){const auto&e=exps[i];const auto&x=out[PotentialMomentIndex(e[0],e[1],e[2])];value[i]=x.value;direction[i]=x.direction;}
}
#endif

RAD_FIELD_KERNEL void TetPotentialMomentsDirectionalUpTo3(const RAD_FIELD_REAL V[4][3],const RAD_FIELD_REAL dV[4][3],
    const RAD_FIELD_REAL r[3],const RAD_FIELD_REAL dr[3],RAD_FIELD_REAL value[20],RAD_FIELD_REAL direction[20])
{ TetPotentialMomentsUpToDirectional(V,dV,r,dr,3,value,direction); }
RAD_FIELD_KERNEL void TetPotentialMomentsDirectionalUpTo6(const RAD_FIELD_REAL V[4][3],const RAD_FIELD_REAL dV[4][3],
    const RAD_FIELD_REAL r[3],const RAD_FIELD_REAL dr[3],RAD_FIELD_REAL value[84],RAD_FIELD_REAL direction[84])
{ TetPotentialMomentsUpToDirectional(V,dV,r,dr,6,value,direction); }

#ifndef RAD_FIELD_DEVICE_KERNELS
std::vector<RAD_FIELD_REAL> TetHCurlReducedGram(
    const std::vector<RAD_FIELD_REAL>& cell_verts,
    const std::vector<std::array<int,3>>& exponents,
    const std::vector<RAD_FIELD_REAL>& coefficients,
    int n_modes,
    const std::vector<RAD_FIELD_REAL>& ref_points,
    const std::vector<RAD_FIELD_REAL>& ref_weights)
{
    if (cell_verts.empty() || cell_verts.size() % 12 != 0)
        throw std::invalid_argument("TetHCurlReducedGram: cell_verts must have shape (n_cell,4,3)");
    if (n_modes <= 0)
        throw std::invalid_argument("TetHCurlReducedGram: n_modes must be positive");
    if (exponents.empty())
        throw std::invalid_argument("TetHCurlReducedGram: exponents must not be empty");
    if (ref_points.empty() || ref_points.size() % 3 != 0
        || ref_weights.size() != ref_points.size()/3)
        throw std::invalid_argument("TetHCurlReducedGram: invalid outer tetrahedron rule");
    const int n_cells = static_cast<int>(cell_verts.size()/12);
    const int n_mono = static_cast<int>(exponents.size());
    const size_t expected = static_cast<size_t>(n_modes)*n_cells*n_mono*3;
    if (coefficients.size() != expected)
        throw std::invalid_argument(
            "TetHCurlReducedGram: coefficients must have shape (n_mode,n_cell,n_mono,3)");
    int degree = 0;
    std::vector<int> moment_index(static_cast<size_t>(n_mono));
    for (int m = 0; m < n_mono; ++m) {
        const auto& e = exponents[static_cast<size_t>(m)];
        if (e[0] < 0 || e[1] < 0 || e[2] < 0)
            throw std::invalid_argument("TetHCurlReducedGram: exponents must be non-negative");
        const int d = e[0] + e[1] + e[2];
        if (d > POLY_MAX_DEG)
            throw std::invalid_argument("TetHCurlReducedGram: polynomial degree exceeds 18");
        degree = FieldMax(degree, d);
        moment_index[static_cast<size_t>(m)] = PotentialMomentIndex(e[0], e[1], e[2]);
    }
    for (RAD_FIELD_REAL value : cell_verts)
        if (!std::isfinite(value))
            throw std::invalid_argument("TetHCurlReducedGram: cell_verts contains non-finite values");
    for (RAD_FIELD_REAL value : coefficients)
        if (!std::isfinite(value))
            throw std::invalid_argument("TetHCurlReducedGram: coefficients contains non-finite values");
    for (RAD_FIELD_REAL value : ref_points)
        if (!std::isfinite(value))
            throw std::invalid_argument("TetHCurlReducedGram: ref_points contains non-finite values");
    for (RAD_FIELD_REAL value : ref_weights)
        if (!std::isfinite(value) || value <= RAD_FIELD_CONSTANT(0.0))
            throw std::invalid_argument("TetHCurlReducedGram: ref_weights must be finite and positive");

    auto coeff_at = [&](int mode, int cell, int mono, int component) -> RAD_FIELD_REAL {
        const size_t index = (((static_cast<size_t>(mode)*n_cells + cell)*n_mono + mono)*3
                              + component);
        return coefficients[index];
    };
    auto vertex_at = [&](int cell, int vertex, int component) -> RAD_FIELD_REAL {
        return cell_verts[(static_cast<size_t>(cell)*4 + vertex)*3 + component];
    };

    std::vector<RAD_FIELD_REAL> cell_blocks(
        static_cast<size_t>(n_cells)*n_modes*n_modes, RAD_FIELD_CONSTANT(0.0));
#ifdef RADIA_FIELD_SERIAL_ONLY
    for(size_t target_index=0;target_index<static_cast<size_t>(n_cells);++target_index) {
#else
    ngcore::ParallelFor(ngcore::IntRange(n_cells), [&](size_t target_index) {
#endif
        const int target = static_cast<int>(target_index);
        RAD_FIELD_REAL Vt[4][3];
        for (int a = 0; a < 4; ++a)
            for (int k = 0; k < 3; ++k) Vt[a][k] = vertex_at(target, a, k);
        RAD_FIELD_REAL invJ[3][3], detJ = RAD_FIELD_CONSTANT(0.0);
        if (!TetReferenceInverse(Vt, invJ, detJ))
            throw std::runtime_error("TetHCurlReducedGram: degenerate target tetrahedron");
        const RAD_FIELD_REAL abs_detJ = std::fabs(detJ);
        std::vector<RAD_FIELD_REAL> target_values(static_cast<size_t>(n_modes)*3);
        std::vector<RAD_FIELD_REAL> source_potential(static_cast<size_t>(n_modes)*3);
        std::vector<RAD_FIELD_REAL> monomial_values(static_cast<size_t>(n_mono));
        // Only the degree-dependent prefix is written and read; the full
        // 1330-entry block is re-zeroed once per (quadrature point, source).
        const int n_moments = (degree + 1)*(degree + 2)*(degree + 3)/6;
        RAD_FIELD_REAL moments[POLY_MAX_MOMENTS];

        for (size_t q = 0; q < ref_weights.size(); ++q) {
            const RAD_FIELD_REAL xi[3] = {
                ref_points[3*q], ref_points[3*q + 1], ref_points[3*q + 2]
            };
            RAD_FIELD_REAL point[3];
            for (int k = 0; k < 3; ++k) {
                point[k] = Vt[0][k]
                         + (Vt[1][k]-Vt[0][k])*xi[0]
                         + (Vt[2][k]-Vt[0][k])*xi[1]
                         + (Vt[3][k]-Vt[0][k])*xi[2];
            }
            for (int m = 0; m < n_mono; ++m) {
                const auto& e = exponents[static_cast<size_t>(m)];
                monomial_values[static_cast<size_t>(m)] =
                    std::pow(xi[0], e[0])*std::pow(xi[1], e[1])*std::pow(xi[2], e[2]);
            }
            FieldFill(target_values.begin(), target_values.end(), RAD_FIELD_CONSTANT(0.0));
            for (int mode = 0; mode < n_modes; ++mode)
                for (int m = 0; m < n_mono; ++m)
                    for (int k = 0; k < 3; ++k)
                        target_values[static_cast<size_t>(mode)*3 + k] +=
                            coeff_at(mode, target, m, k)*monomial_values[static_cast<size_t>(m)];

            FieldFill(source_potential.begin(), source_potential.end(), RAD_FIELD_CONSTANT(0.0));
            for (int source = 0; source < n_cells; ++source) {
                RAD_FIELD_REAL Vs[4][3];
                for (int a = 0; a < 4; ++a)
                    for (int k = 0; k < 3; ++k) Vs[a][k] = vertex_at(source, a, k);
                FieldFill(moments, moments + n_moments, RAD_FIELD_CONSTANT(0.0));
                TetReferencePotentialMomentsUpTo(Vs, point, degree, moments);
                for (int mode = 0; mode < n_modes; ++mode)
                    for (int m = 0; m < n_mono; ++m) {
                        const RAD_FIELD_REAL potential = moments[moment_index[static_cast<size_t>(m)]];
                        for (int k = 0; k < 3; ++k)
                            source_potential[static_cast<size_t>(mode)*3 + k] +=
                                coeff_at(mode, source, m, k)*potential;
                    }
            }

            const RAD_FIELD_REAL weight = ref_weights[q]*abs_detJ;
            RAD_FIELD_REAL* block = cell_blocks.data()
                          + static_cast<size_t>(target)*n_modes*n_modes;
            for (int i = 0; i < n_modes; ++i)
                for (int j = 0; j < n_modes; ++j) {
                    RAD_FIELD_REAL dot = RAD_FIELD_CONSTANT(0.0);
                    for (int k = 0; k < 3; ++k)
                        dot += target_values[static_cast<size_t>(i)*3 + k]
                             * source_potential[static_cast<size_t>(j)*3 + k];
                    block[static_cast<size_t>(i)*n_modes + j] += weight*dot;
                }
        }
#ifdef RADIA_FIELD_SERIAL_ONLY
    }
#else
    });
#endif

    std::vector<RAD_FIELD_REAL> result(static_cast<size_t>(n_modes)*n_modes, RAD_FIELD_CONSTANT(0.0));
    for (int target = 0; target < n_cells; ++target) {
        const RAD_FIELD_REAL* block = cell_blocks.data()
                            + static_cast<size_t>(target)*n_modes*n_modes;
        for (int i = 0; i < n_modes; ++i)
            for (int j = 0; j < n_modes; ++j)
                result[static_cast<size_t>(i)*n_modes + j] +=
                    block[static_cast<size_t>(i)*n_modes + j];
    }
    for (int i = 0; i < n_modes; ++i)
        for (int j = i; j < n_modes; ++j) {
            const RAD_FIELD_REAL value = RAD_FIELD_CONSTANT(0.5)*INV_FOUR_PI*(
                result[static_cast<size_t>(i)*n_modes + j]
              + result[static_cast<size_t>(j)*n_modes + i]);
            result[static_cast<size_t>(i)*n_modes + j] = value;
            result[static_cast<size_t>(j)*n_modes + i] = value;
        }
    return result;
}
#endif


RAD_FIELD_KERNEL void TriPotentialMomentsUpTo4(const RAD_FIELD_REAL V[3][3], const RAD_FIELD_REAL r[3], RAD_FIELD_REAL out[35])
{
    SurfacePotentialMomentsUpTo(V, r, 4, out);
}

RAD_FIELD_KERNEL void TriPotentialMomentsUpTo2(const RAD_FIELD_REAL V[3][3], const RAD_FIELD_REAL r[3], RAD_FIELD_REAL out[10])
{
    SurfacePotentialMomentsUpTo(V, r, 2, out);
}

RAD_FIELD_KERNEL void TriPotentialMomentsDirectionalUpTo4(
    const RAD_FIELD_REAL V[3][3],const RAD_FIELD_REAL dV[3][3],const RAD_FIELD_REAL r[3],const RAD_FIELD_REAL dr[3],
    RAD_FIELD_REAL value[35],RAD_FIELD_REAL direction[35])
{
    SurfacePotentialMomentsUpToDirectional(V,dV,r,dr,4,value,direction);
}

RAD_FIELD_KERNEL void TriPotentialMomentsDirectionalUpTo2(
    const RAD_FIELD_REAL V[3][3],const RAD_FIELD_REAL dV[3][3],const RAD_FIELD_REAL r[3],const RAD_FIELD_REAL dr[3],
    RAD_FIELD_REAL value[10],RAD_FIELD_REAL direction[10])
{
    SurfacePotentialMomentsUpToDirectional(V,dV,r,dr,2,value,direction);
}

RAD_FIELD_KERNEL void TetPotentialMomentsDirectionalUpTo1(
    const RAD_FIELD_REAL V[4][3],const RAD_FIELD_REAL dV[4][3],const RAD_FIELD_REAL r[3],const RAD_FIELD_REAL dr[3],
    RAD_FIELD_REAL value[4],RAD_FIELD_REAL direction[4])
{
    // Keep degree one on the same positive-Newtonian-potential recurrence used
    // by all higher orders.  The retired special case returned -PhiTet and
    // assumed an x,y,z storage order where PotentialMomentIndex is z,y,x;
    // callers then needed a second sign reversal.  One physical convention is
    // now shared by the Gram derivative and field derivative paths.
    TetPotentialMomentsUpToDirectional(V,dV,r,dr,1,value,direction);
}

// INT_V (rho0 + g.r')(r-r')/R^3 dV' (linear volume charge) = SUM_f n_f[rho0 I0_f + g.M1_f] - g PhiTet.
RAD_FIELD_KERNEL void TetVolFieldLinear(const RAD_FIELD_REAL V[4][3], const RAD_FIELD_REAL r[3], RAD_FIELD_REAL rho0, const RAD_FIELD_REAL g[3], RAD_FIELD_REAL out[3])
{
    out[0]=out[1]=out[2]=RAD_FIELD_CONSTANT(0.0);
    RAD_FIELD_REAL cen[3]={0,0,0}; for (int i=0;i<4;i++) for(int k=0;k<3;k++) cen[k]+=V[i][k]*RAD_FIELD_CONSTANT(0.25);
    const int FACES[4][3]={{1,2,3},{0,2,3},{0,1,3},{0,1,2}};
    for (int fi=0;fi<4;fi++){
        RAD_FIELD_REAL Fv[3][3]; for (int j=0;j<3;j++) for(int k=0;k<3;k++) Fv[j][k]=V[FACES[fi][j]][k];
        RAD_FIELD_REAL e1[3],e2[3],nrm[3];
        for (int k=0;k<3;k++){ e1[k]=Fv[1][k]-Fv[0][k]; e2[k]=Fv[2][k]-Fv[0][k]; }
        v3cross(e1,e2,nrm); RAD_FIELD_REAL nl=v3nrm(nrm); if (nl<RAD_FIELD_RANGE(1e-300, 1e-37f)) continue; for (int k=0;k<3;k++) nrm[k]/=nl;
        RAD_FIELD_REAL fc[3]={0,0,0}; for (int j=0;j<3;j++) for(int k=0;k<3;k++) fc[k]+=Fv[j][k]/RAD_FIELD_CONSTANT(3.0);
        RAD_FIELD_REAL ov[3]; for (int k=0;k<3;k++) ov[k]=fc[k]-cen[k];
        if (v3dot(ov,nrm)<0) for (int k=0;k<3;k++) nrm[k]=-nrm[k];
        RAD_FIELD_REAL I0=TriPotential(Fv,r); RAD_FIELD_REAL M1[3]; TriMoment1(Fv,r,M1);
        RAD_FIELD_REAL w=rho0*I0 + v3dot(g,M1);
        for (int k=0;k<3;k++) out[k]+=nrm[k]*w;
    }
    RAD_FIELD_REAL Phi=PhiTet(V,r);
    for (int k=0;k<3;k++) out[k]-=g[k]*Phi;
}

// INT_V (rho0 + g.r' + r'^T Q r')(r-r')/R^3 dV' (Q symmetric, row-major Q[3][3])
// = SUM_f n_f[rho0 I0_f + g.M1_f + Q:M2_f] - (g PhiTet + 2 Q.V1).
RAD_FIELD_KERNEL void TetVolFieldQuadratic(const RAD_FIELD_REAL V[4][3], const RAD_FIELD_REAL r[3], RAD_FIELD_REAL rho0,
                          const RAD_FIELD_REAL g[3], const RAD_FIELD_REAL Q[3][3], RAD_FIELD_REAL out[3])
{
    out[0]=out[1]=out[2]=RAD_FIELD_CONSTANT(0.0);
    RAD_FIELD_REAL cen[3]={0,0,0}; for (int i=0;i<4;i++) for(int k=0;k<3;k++) cen[k]+=V[i][k]*RAD_FIELD_CONSTANT(0.25);
    const int FACES[4][3]={{1,2,3},{0,2,3},{0,1,3},{0,1,2}};
    for (int fi=0;fi<4;fi++){
        RAD_FIELD_REAL Fv[3][3]; for (int j=0;j<3;j++) for(int k=0;k<3;k++) Fv[j][k]=V[FACES[fi][j]][k];
        RAD_FIELD_REAL e1[3],e2[3],nrm[3];
        for (int k=0;k<3;k++){ e1[k]=Fv[1][k]-Fv[0][k]; e2[k]=Fv[2][k]-Fv[0][k]; }
        v3cross(e1,e2,nrm); RAD_FIELD_REAL nl=v3nrm(nrm); if (nl<RAD_FIELD_RANGE(1e-300, 1e-37f)) continue; for (int k=0;k<3;k++) nrm[k]/=nl;
        RAD_FIELD_REAL fc[3]={0,0,0}; for (int j=0;j<3;j++) for(int k=0;k<3;k++) fc[k]+=Fv[j][k]/RAD_FIELD_CONSTANT(3.0);
        RAD_FIELD_REAL ov[3]; for (int k=0;k<3;k++) ov[k]=fc[k]-cen[k];
        if (v3dot(ov,nrm)<0) for (int k=0;k<3;k++) nrm[k]=-nrm[k];
        RAD_FIELD_REAL I0=TriPotential(Fv,r); RAD_FIELD_REAL M1[3]; TriMoment1(Fv,r,M1);
        RAD_FIELD_REAL M2[3][3]; TriMoment2(Fv,r,M2);
        RAD_FIELD_REAL QM2=RAD_FIELD_CONSTANT(0.0); for (int a=0;a<3;a++) for (int b=0;b<3;b++) QM2+=Q[a][b]*M2[a][b];
        RAD_FIELD_REAL w=rho0*I0 + v3dot(g,M1) + QM2;
        for (int k=0;k<3;k++) out[k]+=nrm[k]*w;
    }
    RAD_FIELD_REAL Phi=PhiTet(V,r); RAD_FIELD_REAL V1[3]; TetMoment1(V,r,V1);
    for (int k=0;k<3;k++){
        RAD_FIELD_REAL QV1=Q[k][0]*V1[0]+Q[k][1]*V1[1]+Q[k][2]*V1[2];
        out[k]-=(g[k]*Phi + RAD_FIELD_CONSTANT(2.0)*QV1);
    }
}

// General total-degree <= 3 physical polynomial density.  coefficient uses
// PotentialMomentIndex(ax,ay,az), i.e. increasing total degree and then ax,ay.
// Integration by parts gives
//   int_V rho grad'(1/R) = int_dV rho n/R - int_V grad(rho)/R.
// The existing analytic triangle/tetrahedron potential moments therefore close
// the cubic field without target or source quadrature.
RAD_FIELD_KERNEL void TetVolFieldCubic(const RAD_FIELD_REAL V[4][3], const RAD_FIELD_REAL r[3],
                      const RAD_FIELD_REAL coefficient[20], RAD_FIELD_REAL out[3])
{
    out[0]=out[1]=out[2]=RAD_FIELD_CONSTANT(0.0);
    // The charge of BDM1 and BDM2 is linear at most.
    bool linear=true;
    for(int index=4;index<20 && linear;++index) linear=coefficient[index]==RAD_FIELD_CONSTANT(0.0);   // the order is 1, z, y, x
    const int degree=linear ? 1 : 3, count=linear ? 4 : 20;
    const RAD_FIELD_REAL ratio=FarRatio(V,4,r);
    if(linear && ratio<LINEAR_FAR_RATIO){
        const RAD_FIELD_REAL slope[3]={coefficient[3],coefficient[2],coefficient[1]};
        TetVolFieldLinear(V,r,coefficient[0],slope,out);
        return;
    }
    if(const int n=FarNodes(ratio,degree)){
        RAD_FIELD_REAL basis[20][3]={};
        TetFarMonomialFields(V,r,degree,n,basis);
        for(int index=0;index<count;++index)
            for(int k=0;k<3;++k)out[k]+=coefficient[index]*basis[index][k];
        return;
    }
    RAD_FIELD_REAL cen[3]={0,0,0};
    for(int i=0;i<4;++i)for(int k=0;k<3;++k)cen[k]+=RAD_FIELD_CONSTANT(0.25)*V[i][k];
    const int FACES[4][3]={{1,2,3},{0,2,3},{0,1,3},{0,1,2}};
    for(int fi=0;fi<4;++fi){
        RAD_FIELD_REAL face[3][3];
        for(int j=0;j<3;++j)for(int k=0;k<3;++k)
            face[j][k]=V[FACES[fi][j]][k];
        RAD_FIELD_REAL e1[3],e2[3],normal[3];
        for(int k=0;k<3;++k){e1[k]=face[1][k]-face[0][k];e2[k]=face[2][k]-face[0][k];}
        v3cross(e1,e2,normal);const RAD_FIELD_REAL norm=v3nrm(normal);
        if(norm<RAD_FIELD_RANGE(1e-300, 1e-37f))continue;
        for(RAD_FIELD_REAL& value:normal)value/=norm;
        RAD_FIELD_REAL fc[3]={0,0,0};
        for(int j=0;j<3;++j)for(int k=0;k<3;++k)fc[k]+=face[j][k]/RAD_FIELD_CONSTANT(3.0);
        RAD_FIELD_REAL outward[3];for(int k=0;k<3;++k)outward[k]=fc[k]-cen[k];
        if(v3dot(outward,normal)<RAD_FIELD_CONSTANT(0.0))for(RAD_FIELD_REAL& value:normal)value=-value;
        RAD_FIELD_REAL moments[35]={};TriPotentialMomentsUpTo4(face,r,moments);
        RAD_FIELD_REAL weighted=RAD_FIELD_CONSTANT(0.0);
        for(int index=0;index<20;++index)weighted+=coefficient[index]*moments[index];
        for(int k=0;k<3;++k)out[k]+=normal[k]*weighted;
    }
    RAD_FIELD_REAL volume_moments[20]={};TetPotentialMomentsUpTo3(V,r,volume_moments);
    for(int total=1;total<=3;++total)
        for(int ax=0;ax<=total;++ax)
            for(int ay=0;ay<=total-ax;++ay){
                const int az=total-ax-ay;
                const int alpha[3]={ax,ay,az};
                const RAD_FIELD_REAL value=coefficient[PotentialMomentIndex(ax,ay,az)];
                if(value==RAD_FIELD_CONSTANT(0.0))continue;
                for(int k=0;k<3;++k)if(alpha[k]>0){
                    int lower[3]={ax,ay,az};--lower[k];
                    out[k]-=value*alpha[k]*volume_moments[
                        PotentialMomentIndex(lower[0],lower[1],lower[2])];
                }
            }
}

// All 20 physical-monomial fields in one geometry pass.  This is the batched
// form used by affine-HEX observation rows: the expensive triangle/tetrahedron
// moments depend on (V,r), not on the individual charge coefficient.  The
// ordering is PotentialMomentIndex(ax,ay,az), identical to coefficient[].
RAD_FIELD_KERNEL void TetVolFieldCubicBasis(const RAD_FIELD_REAL V[4][3], const RAD_FIELD_REAL r[3],
                           RAD_FIELD_REAL out[20][3])
{
    for(int index=0;index<20;++index)
        for(int k=0;k<3;++k)out[index][k]=RAD_FIELD_CONSTANT(0.0);
    if(const int n=FarNodes(FarRatio(V,4,r),3)){
        TetFarMonomialFields(V,r,3,n,out);
        return;
    }
    RAD_FIELD_REAL cen[3]={0,0,0};
    for(int i=0;i<4;++i)for(int k=0;k<3;++k)cen[k]+=RAD_FIELD_CONSTANT(0.25)*V[i][k];
    const int FACES[4][3]={{1,2,3},{0,2,3},{0,1,3},{0,1,2}};
    for(int fi=0;fi<4;++fi){
        RAD_FIELD_REAL face[3][3];
        for(int j=0;j<3;++j)for(int k=0;k<3;++k)
            face[j][k]=V[FACES[fi][j]][k];
        RAD_FIELD_REAL e1[3],e2[3],normal[3];
        for(int k=0;k<3;++k){e1[k]=face[1][k]-face[0][k];e2[k]=face[2][k]-face[0][k];}
        v3cross(e1,e2,normal);const RAD_FIELD_REAL norm=v3nrm(normal);
        if(norm<RAD_FIELD_RANGE(1e-300, 1e-37f))continue;
        for(RAD_FIELD_REAL& value:normal)value/=norm;
        RAD_FIELD_REAL fc[3]={0,0,0};
        for(int j=0;j<3;++j)for(int k=0;k<3;++k)fc[k]+=face[j][k]/RAD_FIELD_CONSTANT(3.0);
        RAD_FIELD_REAL outward[3];for(int k=0;k<3;++k)outward[k]=fc[k]-cen[k];
        if(v3dot(outward,normal)<RAD_FIELD_CONSTANT(0.0))for(RAD_FIELD_REAL& value:normal)value=-value;
        RAD_FIELD_REAL moments[35]={};TriPotentialMomentsUpTo4(face,r,moments);
        for(int index=0;index<20;++index)
            for(int k=0;k<3;++k)out[index][k]+=normal[k]*moments[index];
    }
    RAD_FIELD_REAL volume_moments[20]={};TetPotentialMomentsUpTo3(V,r,volume_moments);
    for(int total=1;total<=3;++total)
        for(int ax=0;ax<=total;++ax)
            for(int ay=0;ay<=total-ax;++ay){
                const int az=total-ax-ay;
                const int alpha[3]={ax,ay,az};
                const int index=PotentialMomentIndex(ax,ay,az);
                for(int k=0;k<3;++k)if(alpha[k]>0){
                    int lower[3]={ax,ay,az};--lower[k];
                    out[index][k]-=alpha[k]*volume_moments[
                        PotentialMomentIndex(lower[0],lower[1],lower[2])];
                }
            }
}

// Affine HEX BDM2 tensor Q2 charges become total-degree-six physical
// polynomials after the reference-to-physical conversion.  Reuse the same
// integration-by-parts identity as TetVolFieldCubicBasis, but retain the full
// 84-monomial ladder already provided by the Newton-potential recurrence.
RAD_FIELD_KERNEL void TetVolFieldBasisUpTo6(const RAD_FIELD_REAL V[4][3], const RAD_FIELD_REAL r[3],
                           RAD_FIELD_REAL out[84][3])
{
    for(int index=0;index<84;++index)
        for(int k=0;k<3;++k)out[index][k]=RAD_FIELD_CONSTANT(0.0);
    if(const int n=FarNodes(FarRatio(V,4,r),6)){
        TetFarMonomialFields(V,r,6,n,out);
        return;
    }
    RAD_FIELD_REAL cen[3]={0,0,0};
    for(int i=0;i<4;++i)for(int k=0;k<3;++k)cen[k]+=RAD_FIELD_CONSTANT(0.25)*V[i][k];
    const int FACES[4][3]={{1,2,3},{0,2,3},{0,1,3},{0,1,2}};
    for(int fi=0;fi<4;++fi){
        RAD_FIELD_REAL face[3][3];
        for(int j=0;j<3;++j)for(int k=0;k<3;++k)
            face[j][k]=V[FACES[fi][j]][k];
        RAD_FIELD_REAL e1[3],e2[3],normal[3];
        for(int k=0;k<3;++k){
            e1[k]=face[1][k]-face[0][k];
            e2[k]=face[2][k]-face[0][k];
        }
        v3cross(e1,e2,normal);const RAD_FIELD_REAL norm=v3nrm(normal);
        if(norm<RAD_FIELD_RANGE(1e-300, 1e-37f))continue;
        for(RAD_FIELD_REAL& value:normal)value/=norm;
        RAD_FIELD_REAL fc[3]={0,0,0};
        for(int j=0;j<3;++j)for(int k=0;k<3;++k)fc[k]+=face[j][k]/RAD_FIELD_CONSTANT(3.0);
        RAD_FIELD_REAL outward[3];for(int k=0;k<3;++k)outward[k]=fc[k]-cen[k];
        if(v3dot(outward,normal)<RAD_FIELD_CONSTANT(0.0))for(RAD_FIELD_REAL& value:normal)value=-value;
        RAD_FIELD_REAL moments[84]={};SurfacePotentialMomentsUpTo(face,r,6,moments);
        for(int index=0;index<84;++index)
            for(int k=0;k<3;++k)out[index][k]+=normal[k]*moments[index];
    }
    RAD_FIELD_REAL volume_moments[56]={};TetPotentialMomentsUpTo(V,r,5,volume_moments);
    for(int total=1;total<=6;++total)
        for(int ax=0;ax<=total;++ax)
            for(int ay=0;ay<=total-ax;++ay){
                const int az=total-ax-ay;
                const int alpha[3]={ax,ay,az};
                const int index=PotentialMomentIndex(ax,ay,az);
                for(int k=0;k<3;++k)if(alpha[k]>0){
                    int lower[3]={ax,ay,az};--lower[k];
                    out[index][k]-=alpha[k]*volume_moments[
                        PotentialMomentIndex(lower[0],lower[1],lower[2])];
                }
            }
}

// INT_T (sigma0 + s.r')(r-r')/R^3 dS' (linear surface charge)
// = (sigma0 + s.r_p) F_const - SUM_e (s.m_e) G_e - I0 s_par.
RAD_FIELD_KERNEL void LinTriField(const RAD_FIELD_REAL V[3][3], const RAD_FIELD_REAL r[3], RAD_FIELD_REAL sigma0, const RAD_FIELD_REAL s[3], RAD_FIELD_REAL out[3])
{
    out[0]=out[1]=out[2]=RAD_FIELD_CONSTANT(0.0);
    RAD_FIELD_REAL e1[3],e2[3],n[3];
    for (int k=0;k<3;k++){ e1[k]=V[1][k]-V[0][k]; e2[k]=V[2][k]-V[0][k]; }
    v3cross(e1,e2,n); RAD_FIELD_REAL nl=v3nrm(n);
    // Degenerate (zero-area) face: TriPotential/TriField already return the
    // zero limit here, so match them instead of dividing by zero and pushing
    // NaN into every moment that consumes this face.
    if (nl<RAD_FIELD_RANGE(1e-300, 1e-37f)) return;
    for (int k=0;k<3;k++) n[k]/=nl;
    RAD_FIELD_REAL h=0; { RAD_FIELD_REAL d[3]; for(int k=0;k<3;k++) d[k]=r[k]-V[0][k]; h=v3dot(d,n); }
    RAD_FIELD_REAL r_p[3]; for (int k=0;k<3;k++) r_p[k]=r[k]-h*n[k];
    RAD_FIELD_REAL cen[3]={0,0,0}; for (int j=0;j<3;j++) for(int k=0;k<3;k++) cen[k]+=V[j][k]/RAD_FIELD_CONSTANT(3.0);
    RAD_FIELD_REAL Fc[3]; TriField(V,r,Fc);
    RAD_FIELD_REAL I0=TriPotential(V,r);
    RAD_FIELD_REAL sn=v3dot(s,n); RAD_FIELD_REAL s_par[3]; for (int k=0;k<3;k++) s_par[k]=s[k]-sn*n[k];
    RAD_FIELD_REAL coef=sigma0+v3dot(s,r_p);
    for (int k=0;k<3;k++) out[k]=coef*Fc[k] - I0*s_par[k];
    for (int i=0;i<3;i++){
        const RAD_FIELD_REAL* A=V[i]; const RAD_FIELD_REAL* B=V[(i+1)%3];
        RAD_FIELD_REAL m[3]; edge_outnormal(A,B,n,cen,m);
        RAD_FIELD_REAL G[3]; edge_field_dl(A,B,r,G);
        RAD_FIELD_REAL sm=v3dot(s,m);
        for (int k=0;k<3;k++) out[k]-=sm*G[k];
    }
}

// edge 1D monomial moments Jl[0..2] = INT_edge l^n/R dl, plus in-plane edge geometry (for QuadTriField).
RAD_FIELD_KERNEL static void edge_Jmoments(const RAD_FIELD_REAL A[3], const RAD_FIELD_REAL B[3], const RAD_FIELD_REAL r[3],
                          RAD_FIELD_REAL Jl[3], RAD_FIELD_REAL& L, RAD_FIELD_REAL xiA[2], RAD_FIELD_REAL t2[2],
                          const RAD_FIELD_REAL e1[3], const RAD_FIELD_REAL e2[3], const RAD_FIELD_REAL r_p[3],
                          bool finite_part)
{
    RAD_FIELD_REAL t[3]; for (int k=0;k<3;k++) t[k]=B[k]-A[k];
    L=v3nrm(t); RAD_FIELD_REAL th[3]; for (int k=0;k<3;k++) th[k]=t[k]/L;
    RAD_FIELD_REAL w[3]; for (int k=0;k<3;k++) w[k]=r[k]-A[k];
    RAD_FIELD_REAL l0=v3dot(w,th); const RAD_FIELD_REAL from_b[3]={r[0]-B[0],r[1]-B[1],r[2]-B[2]};
    RAD_FIELD_REAL d2=finite_part ? RAD_FIELD_CONSTANT(0.0) : EdgeDistanceSquared(w,t,L,l0,from_b); RAD_FIELD_REAL d=std::sqrt(d2);
    RAD_FIELD_REAL u1=-l0, u2=finite_part ? L-l0 : EdgeEndCoordinate(B,r,th,L,l0);
    RAD_FIELD_REAL as1,as2;
    if (d<RAD_FIELD_RANGE(1e-300, 1e-37f)){ as1=(std::fabs(u1)>0)?(u1>0?1:-1)*std::log(2*std::fabs(u1)):RAD_FIELD_CONSTANT(0.0);
                   as2=(std::fabs(u2)>0)?(u2>0?1:-1)*std::log(2*std::fabs(u2)):RAD_FIELD_CONSTANT(0.0); }
    else { as1=std::asinh(u1/d); as2=std::asinh(u2/d); }
    RAD_FIELD_REAL W0=as2-as1;
    RAD_FIELD_REAL W1=std::sqrt(u2*u2+d2)-std::sqrt(u1*u1+d2);
    RAD_FIELD_REAL W2=(RAD_FIELD_CONSTANT(0.5)*(u2*std::sqrt(u2*u2+d2)-d2*as2)) - (RAD_FIELD_CONSTANT(0.5)*(u1*std::sqrt(u1*u1+d2)-d2*as1));
    Jl[0]=W0; Jl[1]=W1+l0*W0; Jl[2]=W2+2*l0*W1+l0*l0*W0;        // l = u + l0
    RAD_FIELD_REAL Av[3]; for (int k=0;k<3;k++) Av[k]=A[k]-r_p[k];
    xiA[0]=v3dot(Av,e1); xiA[1]=v3dot(Av,e2);
    t2[0]=v3dot(th,e1);  t2[1]=v3dot(th,e2);
}

RAD_FIELD_KERNEL static RAD_FIELD_REAL TrianglePlaneHeight(
    const RAD_FIELD_REAL V[3][3], const RAD_FIELD_REAL r[3], const RAD_FIELD_REAL normal[3])
{
    RAD_FIELD_REAL offset[3];
    for (int k=0;k<3;++k) offset[k]=r[k]-V[0][k];
    return v3dot(offset,normal);
}

#ifndef RAD_FIELD_DEVICE_FP32
RAD_FIELD_KERNEL unsigned TriangleBoundaryEdges(const RAD_FIELD_REAL V[3][3], const RAD_FIELD_REAL r[3], RAD_FIELD_REAL normal[3])
{
    RAD_FIELD_REAL side[3][3];
    for (int edge=0;edge<3;++edge)
        for (int k=0;k<3;++k) side[edge][k]=V[(edge+1)%3][k]-V[edge][k];
    RAD_FIELD_REAL edge02[3];
    for (int k=0;k<3;++k) edge02[k]=V[2][k]-V[0][k];
    v3cross(side[0],edge02,normal);
    const RAD_FIELD_REAL normal_length=v3nrm(normal);
    if (normal_length<RAD_FIELD_RANGE(1e-300, 1e-37f)) return 0;
    RAD_FIELD_REAL scale=RAD_FIELD_CONSTANT(0.0);
    for (const auto& edge:side) scale=FieldMax(scale,v3nrm(edge));
    constexpr RAD_FIELD_REAL relative_tolerance=0x1p-47;
    const RAD_FIELD_REAL tolerance=relative_tolerance*scale;
    for (int k=0;k<3;++k) normal[k]/=normal_length;
    if (std::fabs(TrianglePlaneHeight(V,r,normal))>tolerance) return 0;

    unsigned boundary_edges=0;
    for (int edge=0;edge<3;++edge) {
        const RAD_FIELD_REAL length_squared=v3dot(side[edge],side[edge]);
        if (length_squared==RAD_FIELD_CONSTANT(0.0)) continue;
        RAD_FIELD_REAL offset[3];
        for (int k=0;k<3;++k) offset[k]=r[k]-V[edge][k];
        const RAD_FIELD_REAL parameter=v3dot(offset,side[edge])/length_squared;
        const RAD_FIELD_REAL fraction=parameter<RAD_FIELD_CONSTANT(0.0)?RAD_FIELD_CONSTANT(0.0)
            : RAD_FIELD_CONSTANT(1.0)<parameter?RAD_FIELD_CONSTANT(1.0):parameter;
        for (int k=0;k<3;++k) offset[k]-=fraction*side[edge][k];
        if (v3nrm(offset)<=tolerance) boundary_edges|=1u<<edge;
    }
    return boundary_edges;
}
#endif

// Exact coplanar exterior limit of INT_T 1/|r-r'|^3 dS'.  The quadratic
// surface-charge field normally obtains this moment as (n.TriField)/h.  That
// quotient is 0/0 when an observation lies in the panel plane but outside the
// triangle, even though the physical field is smooth there.  In two
// dimensions, div_{r'}((r'-p)/|r'-p|^3)=-1/|r'-p|^3, so the finite limit is a
// sum of elementary edge integrals.  The unscaled moment diverges on the
// triangle, so this helper supplies only the exterior limit.
RAD_FIELD_KERNEL static bool coplanar_outside_inverse_cube_moment(
    const RAD_FIELD_REAL V[3][3], const RAD_FIELD_REAL r[3], RAD_FIELD_REAL& moment)
{
    RAD_FIELD_REAL edge01[3],edge02[3],normal[3];
    for(int k=0;k<3;++k){edge01[k]=V[1][k]-V[0][k];edge02[k]=V[2][k]-V[0][k];}
    v3cross(edge01,edge02,normal);
    const RAD_FIELD_REAL normal_length=v3nrm(normal);
    if(normal_length<RAD_FIELD_RANGE(1e-300, 1e-37f))return false;
    for(RAD_FIELD_REAL& value:normal)value/=normal_length;
    const RAD_FIELD_REAL height=TrianglePlaneHeight(V,r,normal);
    RAD_FIELD_REAL scale=RAD_FIELD_CONSTANT(0.0);
    for(int vertex=0;vertex<3;++vertex)
        for(int k=0;k<3;++k)
            scale=FieldMax(scale,std::fabs(V[vertex][k]));
    for(int k=0;k<3;++k)scale=FieldMax(scale,std::fabs(r[k]));
    for(int edge=0;edge<3;++edge){
        RAD_FIELD_REAL side[3];for(int k=0;k<3;++k)side[k]=V[(edge+1)%3][k]-V[edge][k];
        scale=FieldMax(scale,v3nrm(side));
    }
    if(scale<RAD_FIELD_RANGE(1e-300, 1e-37f))return false;
    const RAD_FIELD_REAL tolerance=RAD_FIELD_CONSTANT(32.0)*RAD_FIELD_CONSTANT(2.220446049250313080847263336181640625e-16)*scale;
    if(std::fabs(height)>tolerance)return false;
    RAD_FIELD_REAL projection[3];for(int k=0;k<3;++k)projection[k]=r[k]-height*normal[k];
    RAD_FIELD_REAL closest[3];ClosestPointTriangle(projection,V[0],V[1],V[2],closest);
    RAD_FIELD_REAL separation[3];for(int k=0;k<3;++k)separation[k]=projection[k]-closest[k];
    if(v3nrm(separation)<=tolerance)return false;

    RAD_FIELD_REAL centroid[3]={RAD_FIELD_CONSTANT(0.0),RAD_FIELD_CONSTANT(0.0),RAD_FIELD_CONSTANT(0.0)};
    for(int vertex=0;vertex<3;++vertex)for(int k=0;k<3;++k)
        centroid[k]+=V[vertex][k]/RAD_FIELD_CONSTANT(3.0);
    RAD_FIELD_REAL total=RAD_FIELD_CONSTANT(0.0);
    for(int edge=0;edge<3;++edge){
        const RAD_FIELD_REAL* A=V[edge];const RAD_FIELD_REAL* B=V[(edge+1)%3];
        RAD_FIELD_REAL tangent[3];for(int k=0;k<3;++k)tangent[k]=B[k]-A[k];
        const RAD_FIELD_REAL length=v3nrm(tangent);if(length<RAD_FIELD_RANGE(1e-300, 1e-37f))return false;
        for(RAD_FIELD_REAL& value:tangent)value/=length;
        RAD_FIELD_REAL outward[3];edge_outnormal(A,B,normal,centroid,outward);
        RAD_FIELD_REAL q[3];for(int k=0;k<3;++k)q[k]=A[k]-projection[k];
        const RAD_FIELD_REAL perpendicular=v3dot(q,outward);
        const RAD_FIELD_REAL u1=v3dot(q,tangent),u2=u1+length;
        if(std::fabs(perpendicular)<=tolerance){
            // An exterior point can lie on an edge-line extension.  Its edge
            // contribution has the finite zero limit when both endpoints are
            // on the same side; crossing the segment would be singular.
            if(u1*u2<=RAD_FIELD_CONSTANT(0.0))return false;
            continue;
        }
        const RAD_FIELD_REAL perpendicular2=perpendicular*perpendicular;
        const RAD_FIELD_REAL R1=std::hypot(perpendicular,u1);
        const RAD_FIELD_REAL R2=std::hypot(perpendicular,u2);
        const RAD_FIELD_REAL edge_integral=(u2/(perpendicular2*R2)
                                   -u1/(perpendicular2*R1));
        total-=perpendicular*edge_integral;
    }
    if(!FieldIsFinite(total)||total<=RAD_FIELD_CONSTANT(0.0))return false;
    moment=total;
    return true;
}

// INT_T (sigma0 + s.r' + r'^T S r')(r-r')/R^3 dS' (S symmetric) via the in-plane/normal split.
RAD_FIELD_KERNEL static void QuadTriFieldBasisImpl(
    const RAD_FIELD_REAL V[3][3], const RAD_FIELD_REAL r[3], unsigned boundary_edges, RAD_FIELD_REAL out[10][3]);

RAD_FIELD_KERNEL static void QuadTriFieldImpl(const RAD_FIELD_REAL V[3][3], const RAD_FIELD_REAL r[3], RAD_FIELD_REAL sigma0,
                  const RAD_FIELD_REAL s[3], const RAD_FIELD_REAL S[3][3], unsigned boundary_edges, RAD_FIELD_REAL out[3])
{
    RAD_FIELD_REAL basis[10][3];
    QuadTriFieldBasisImpl(V,r,boundary_edges,basis);
    RAD_FIELD_REAL coefficient[10]={};
    coefficient[0]=sigma0;
    for(int axis=0;axis<3;++axis)
        coefficient[PotentialMomentIndex(axis==0,axis==1,axis==2)]=s[axis];
    for(int a=0;a<3;++a)for(int b=a;b<3;++b){
        int exponent[3]={0,0,0};++exponent[a];++exponent[b];
        coefficient[PotentialMomentIndex(exponent[0],exponent[1],exponent[2])]=
            a==b?S[a][a]:S[a][b]+S[b][a];
    }
    for(int k=0;k<3;++k){
        out[k]=RAD_FIELD_CONSTANT(0.0);
        for(int index=0;index<10;++index)out[k]+=coefficient[index]*basis[index][k];
    }
}

RAD_FIELD_KERNEL void QuadTriField(
    const RAD_FIELD_REAL V[3][3], const RAD_FIELD_REAL r[3], RAD_FIELD_REAL sigma0,
    const RAD_FIELD_REAL s[3], const RAD_FIELD_REAL S[3][3], RAD_FIELD_REAL out[3])
{
    QuadTriFieldImpl(V,r,sigma0,s,S,0,out);
}

#ifndef RAD_FIELD_DEVICE_KERNELS
void QuadTriFieldOnBoundary(
    const RAD_FIELD_REAL V[3][3], const RAD_FIELD_REAL r[3], RAD_FIELD_REAL sigma0,
    const RAD_FIELD_REAL s[3], const RAD_FIELD_REAL S[3][3], unsigned boundary_edges, RAD_FIELD_REAL out[3])
{
    QuadTriFieldImpl(V,r,sigma0,s,S,boundary_edges,out);
}
#endif

// Exact field of a total-degree <= 3 physical surface polynomial. If
// U(r)=int_T sigma(r')/|r-r'| dS', then the magnetic-charge field is
// -grad_r U. The potential-moment directional recurrence already carries
// the analytic target derivative, so three unit target directions close the
// cubic field without source or observation quadrature.
RAD_FIELD_KERNEL void CubicTriField(const RAD_FIELD_REAL V[3][3], const RAD_FIELD_REAL r[3],
                   const RAD_FIELD_REAL coefficient[20], RAD_FIELD_REAL out[3])
{
    if(const int n=FarNodes(FarRatio(V,3,r),3)){
        RAD_FIELD_REAL basis[20][3]={};
        TriFarMonomialFields(V,r,3,n,basis);
        for(int k=0;k<3;++k){
            out[k]=RAD_FIELD_CONSTANT(0.0);
            for(int index=0;index<20;++index)out[k]+=coefficient[index]*basis[index][k];
        }
        return;
    }
    const RAD_FIELD_REAL zero_vertices[3][3] = {};
    for(int axis=0;axis<3;++axis){
        RAD_FIELD_REAL direction_vector[3] = {};
        direction_vector[axis] = RAD_FIELD_CONSTANT(1.0);
        RAD_FIELD_REAL moments[35] = {}, direction[35] = {};
        TriPotentialMomentsDirectionalUpTo4(
            V,zero_vertices,r,direction_vector,moments,direction);
        out[axis] = RAD_FIELD_CONSTANT(0.0);
        for(int index=0;index<20;++index)
            out[axis] -= coefficient[index]*direction[index];
    }
}

// Exact surface fields for every physical monomial through degree four.
// The target-direction derivative of the analytic Newton-potential moments
// is -H, so no observation or source quadrature is introduced here.
RAD_FIELD_KERNEL void TriFieldBasisUpTo4(const RAD_FIELD_REAL V[3][3], const RAD_FIELD_REAL r[3],
                        RAD_FIELD_REAL out[35][3])
{
    if(const int n=FarNodes(FarRatio(V,3,r),4)){
        for(int index=0;index<35;++index)
            for(int k=0;k<3;++k)out[index][k]=RAD_FIELD_CONSTANT(0.0);
        TriFarMonomialFields(V,r,4,n,out);
        return;
    }
    const RAD_FIELD_REAL zero_vertices[3][3]={};
    for(int axis=0;axis<3;++axis){
        RAD_FIELD_REAL direction_vector[3]={};direction_vector[axis]=RAD_FIELD_CONSTANT(1.0);
        RAD_FIELD_REAL moments[35]={},direction[35]={};
        TriPotentialMomentsDirectionalUpTo4(
            V,zero_vertices,r,direction_vector,moments,direction);
        for(int index=0;index<35;++index)out[index][axis]=-direction[index];
    }
}

RAD_FIELD_KERNEL static void QuadTriFieldBasisImpl(
    const RAD_FIELD_REAL V[3][3], const RAD_FIELD_REAL r[3], unsigned boundary_edges, RAD_FIELD_REAL out[10][3])
{
    for(int index=0;index<10;++index)
        for(int k=0;k<3;++k)out[index][k]=RAD_FIELD_CONSTANT(0.0);
    if(const int nodes=FarNodes(FarRatio(V,3,r),2)){
        TriFarMonomialFields(V,r,2,nodes,out);
        return;
    }
    RAD_FIELD_REAL e1u[3],e2u[3],n[3];
    for (int k=0;k<3;k++){ e1u[k]=V[1][k]-V[0][k]; e2u[k]=V[2][k]-V[0][k]; }
    v3cross(e1u,e2u,n); RAD_FIELD_REAL nl=v3nrm(n);
    RAD_FIELD_REAL e1l=v3nrm(e1u);
    // Degenerate (zero-area) face: TriPotential/TriField already return the
    // zero limit here, so match them instead of dividing by zero and pushing
    // NaN into every moment that consumes this face.
    if (nl<RAD_FIELD_RANGE(1e-300, 1e-37f) || e1l<RAD_FIELD_RANGE(1e-300, 1e-37f)) return;
    for (int k=0;k<3;k++) n[k]/=nl;
    RAD_FIELD_REAL e1[3]; for (int k=0;k<3;k++) e1[k]=e1u[k]/e1l;
    RAD_FIELD_REAL e2[3]; v3cross(n,e1,e2);
    const RAD_FIELD_REAL h=boundary_edges ? RAD_FIELD_CONSTANT(0.0) : TrianglePlaneHeight(V,r,n);
    RAD_FIELD_REAL r_p[3]; for (int k=0;k<3;k++) r_p[k]=r[k]-h*n[k];
    RAD_FIELD_REAL cen[3]={0,0,0}; for (int j=0;j<3;j++) for(int k=0;k<3;k++) cen[k]+=V[j][k]/RAD_FIELD_CONSTANT(3.0);
    RAD_FIELD_REAL I0=TriPotential(V,r);
    RAD_FIELD_REAL M1[3]; TriMoment1(V,r,M1);
    RAD_FIELD_REAL intxi1[3]={0,0,0};                                  // INT_T xi/R^3
    RAD_FIELD_REAL xixi[3][3];                                         // INT_T xi(x)xi/R^3 = P I0 - SUM (Gxi)(x)m
    for (int a=0;a<3;a++) for (int b=0;b<3;b++) xixi[a][b]=((a==b?RAD_FIELD_CONSTANT(1.0):RAD_FIELD_CONSTANT(0.0))-n[a]*n[b])*I0;
    for (int i=0;i<3;i++){
        const RAD_FIELD_REAL* A=V[i]; const RAD_FIELD_REAL* B=V[(i+1)%3];
        RAD_FIELD_REAL m[3]; edge_outnormal(A,B,n,cen,m);
        RAD_FIELD_REAL Jl[3], L, xiA[2], t2[2];
        edge_Jmoments(A,B,r,Jl,L,xiA,t2,e1,e2,r_p,(boundary_edges & (1u<<i))!=0);
        RAD_FIELD_REAL m1=v3dot(m,e1), m2=v3dot(m,e2);
        // INT_edge xi/R dl = (A-r_p) J0 + th J1 ; in (e1,e2): Gxi = xiA*J0 + t2*J1
        RAD_FIELD_REAL Gxi[2]={ xiA[0]*Jl[0]+t2[0]*Jl[1], xiA[1]*Jl[0]+t2[1]*Jl[1] };
        RAD_FIELD_REAL Gxi3[3]; for (int k=0;k<3;k++) Gxi3[k]=Gxi[0]*e1[k]+Gxi[1]*e2[k];
        for (int k=0;k<3;k++) intxi1[k]-=m[k]*Jl[0];
        for (int a=0;a<3;a++) for (int b=0;b<3;b++) xixi[a][b]-=Gxi3[a]*m[b];
        // In-plane edge terms for every physical monomial.  Along
        // r'(l)=A+l*tt they are polynomials through degree two.
        RAD_FIELD_REAL tt[3]; for (int k=0;k<3;k++) tt[k]=B[k]-A[k]; RAD_FIELD_REAL Lt=v3nrm(tt); for(int k=0;k<3;k++) tt[k]/=Lt;
        RAD_FIELD_REAL edge_basis[10]={};
        edge_basis[0]=Jl[0];
        for(int axis=0;axis<3;++axis)
            edge_basis[PotentialMomentIndex(axis==0,axis==1,axis==2)]=
                A[axis]*Jl[0]+tt[axis]*Jl[1];
        for(int a=0;a<3;++a)for(int b=a;b<3;++b){
            int exponent[3]={0,0,0};++exponent[a];++exponent[b];
            const int index=PotentialMomentIndex(exponent[0],exponent[1],exponent[2]);
            edge_basis[index]=A[a]*A[b]*Jl[0]
                +(A[a]*tt[b]+A[b]*tt[a])*Jl[1]+tt[a]*tt[b]*Jl[2];
        }
        for(int index=0;index<10;++index)
            for(int k=0;k<3;++k)out[index][k]+=m[k]*edge_basis[index];
    }
    // Tangential contribution from the derivative of the charge polynomial.
    for(int axis=0;axis<3;++axis){
        const int index=PotentialMomentIndex(axis==0,axis==1,axis==2);
        for(int k=0;k<3;++k){
            const RAD_FIELD_REAL projected=(k==axis?RAD_FIELD_CONSTANT(1.0):RAD_FIELD_CONSTANT(0.0))-n[k]*n[axis];
            out[index][k]-=projected*I0;
        }
    }
    for(int a=0;a<3;++a)for(int b=a;b<3;++b){
        int exponent[3]={0,0,0};++exponent[a];++exponent[b];
        const int index=PotentialMomentIndex(exponent[0],exponent[1],exponent[2]);
        for(int k=0;k<3;++k){
            RAD_FIELD_REAL derivative=RAD_FIELD_CONSTANT(0.0);
            if(a==b)
                derivative=RAD_FIELD_CONSTANT(2.0)*((k==a?RAD_FIELD_CONSTANT(1.0):RAD_FIELD_CONSTANT(0.0))-n[k]*n[a])*M1[a];
            else
                derivative=((k==a?RAD_FIELD_CONSTANT(1.0):RAD_FIELD_CONSTANT(0.0))-n[k]*n[a])*M1[b]
                          +((k==b?RAD_FIELD_CONSTANT(1.0):RAD_FIELD_CONSTANT(0.0))-n[k]*n[b])*M1[a];
            out[index][k]-=derivative;
        }
    }
    // Each inverse-cube moment enters the field multiplied by h. At
    // h == 0 on the triangle, the two one-sided normal terms have opposite
    // limits, so their average contributes zero. Keep the tangential field
    // and avoid forming the undefined unscaled moment at that target.
    RAD_FIELD_REAL J3_0=RAD_FIELD_CONSTANT(0.0);
    if(!coplanar_outside_inverse_cube_moment(V,r,J3_0)){
        if(h==RAD_FIELD_CONSTANT(0.0))return;
        RAD_FIELD_REAL Fc[3]; TriField(V,r,Fc);
        J3_0=v3dot(n,Fc)/h;
    }
    RAD_FIELD_REAL J3_1[3]; for (int k=0;k<3;k++) J3_1[k]=intxi1[k]+r_p[k]*J3_0;          // INT_T r'/R^3
    RAD_FIELD_REAL J3_2[3][3];                                                            // INT_T r'(x)r'/R^3
    for (int a=0;a<3;a++) for (int b=0;b<3;b++)
        J3_2[a][b]=xixi[a][b] + r_p[a]*intxi1[b] + intxi1[a]*r_p[b] + r_p[a]*r_p[b]*J3_0;
    for(int axis=0;axis<3;++axis){
        const int index=PotentialMomentIndex(axis==0,axis==1,axis==2);
        for(int k=0;k<3;++k)out[index][k]+=n[k]*h*J3_1[axis];
    }
    for(int a=0;a<3;++a)for(int b=a;b<3;++b){
        int exponent[3]={0,0,0};++exponent[a];++exponent[b];
        const int index=PotentialMomentIndex(exponent[0],exponent[1],exponent[2]);
        const RAD_FIELD_REAL j2=a==b?J3_2[a][a]
            :RAD_FIELD_CONSTANT(0.5)*(J3_2[a][b]+J3_2[b][a]);
        for(int k=0;k<3;++k)out[index][k]+=n[k]*h*j2;
    }
    for(int k=0;k<3;++k)out[0][k]+=n[k]*h*J3_0;
}

RAD_FIELD_KERNEL void QuadTriFieldBasis(const RAD_FIELD_REAL V[3][3], const RAD_FIELD_REAL r[3],
                                        RAD_FIELD_REAL out[10][3])
{
    QuadTriFieldBasisImpl(V,r,0,out);
}

// Receivers closer to the source plane than this fraction of the longest edge
// are outside the verified range of the off-plane closed form below and are
// rejected rather than approximated.
constexpr RAD_FIELD_REAL TRI_HESSIAN_PLANE_TOL=RAD_FIELD_CONSTANT(1e-4);

RAD_FIELD_KERNEL static inline RAD_FIELD_REAL hessian_asinh(RAD_FIELD_REAL x)
{
    const RAD_FIELD_REAL a=std::fabs(x);
    const RAD_FIELD_REAL v=std::log1p(a+a*a/(RAD_FIELD_CONSTANT(1.0)+std::sqrt(a*a+RAD_FIELD_CONSTANT(1.0))));
    return x<RAD_FIELD_CONSTANT(0.0)?-v:v;
}

// Primitives of u^n/R^3 (n<=2) and u^n/R^5 (n<=4), R^2 = rho^2 + u^2.
RAD_FIELD_KERNEL static void hessian_segment_primitives(RAD_FIELD_REAL u,RAD_FIELD_REAL rho,
                                                        RAD_FIELD_REAL F3[3],RAD_FIELD_REAL F5[5])
{
    const RAD_FIELD_REAL rho2=rho*rho,R=std::sqrt(rho2+u*u),R3=R*R*R;
    const RAD_FIELD_REAL a=hessian_asinh(u/rho);
    F3[0]=u/(rho2*R);F3[1]=-RAD_FIELD_CONSTANT(1.0)/R;F3[2]=a-u/R;
    F5[0]=u*(RAD_FIELD_CONSTANT(3.0)*rho2+RAD_FIELD_CONSTANT(2.0)*u*u)/(RAD_FIELD_CONSTANT(3.0)*rho2*rho2*R3);
    F5[1]=-RAD_FIELD_CONSTANT(1.0)/(RAD_FIELD_CONSTANT(3.0)*R3);
    F5[2]=u*u*u/(RAD_FIELD_CONSTANT(3.0)*rho2*R3);
    F5[3]=-RAD_FIELD_CONSTANT(1.0)/R+rho2/(RAD_FIELD_CONSTANT(3.0)*R3);
    F5[4]=a-u/R-u*u*u/(RAD_FIELD_CONSTANT(3.0)*R3);
}

// x^alpha along r'(l)=A+l*tau as coefficients of l^0..l^2 (total degree <= 2).
RAD_FIELD_KERNEL static void hessian_edge_monomial(const int alpha[3],const RAD_FIELD_REAL A[3],
                                                   const RAD_FIELD_REAL tau[3],RAD_FIELD_REAL poly[3])
{
    poly[0]=RAD_FIELD_CONSTANT(1.0);poly[1]=poly[2]=RAD_FIELD_CONSTANT(0.0);
    for(int c=0;c<3;++c)for(int e=0;e<alpha[c];++e){
        for(int p=2;p>=1;--p)poly[p]=poly[p]*A[c]+poly[p-1]*tau[c];
        poly[0]*=A[c];
    }
}

// Receiver Hessian of the monomial surface-charge fields through degree two:
// out[i][k][j][l] = d^2/(dr_j dr_l) INT_T x^alpha_i (r-x)_k/|r-x|^3 dS, without
// 1/(4 pi), in PotentialMomentIndex order, source geometry and coefficients fixed.
// Off the source plane, integration by parts on the flat triangle gives for
// in-plane directions s, t
//   d_s d_t H[sigma] = H[d_s d_t sigma] - sum_e (s.m_e) H_e[d_t sigma]
//                      - sum_e (t.m_e) d_s H_e[sigma],
// with H_e the field of a line charge on edge e and m_e its outward in-plane
// normal; the segment integrals are closed form.  The third derivative of the
// potential is symmetric and trace free, which gives the components that carry
// the plane normal.  Far receivers use the collapsed Gauss rule of
// TriFarMonomialFields on the analytic kernel derivative.  Returns false with
// zeros for a degenerate triangle or for any receiver, near or far, whose
// distance from the triangle plane is at most 1e-4 times the longest edge.
RAD_FIELD_KERNEL bool QuadTriFieldBasisHessian(const RAD_FIELD_REAL V[3][3], const RAD_FIELD_REAL r[3],
                                               RAD_FIELD_REAL out[10][3][3][3])
{
    for(int i=0;i<10;++i)for(int k=0;k<3;++k)for(int j=0;j<3;++j)for(int l=0;l<3;++l)
        out[i][k][j][l]=RAD_FIELD_CONSTANT(0.0);
    int alpha[10][3];
    {
        int index=0;
        for(int total=0;total<=2;++total)for(int ax=0;ax<=total;++ax)
            for(int ay=0;ay<=total-ax;++ay){
                alpha[index][0]=ax;alpha[index][1]=ay;alpha[index][2]=total-ax-ay;++index;
            }
    }
    RAD_FIELD_REAL e1u[3],e2u[3],n[3];
    for(int k=0;k<3;++k){e1u[k]=V[1][k]-V[0][k];e2u[k]=V[2][k]-V[0][k];}
    v3cross(e1u,e2u,n);
    const RAD_FIELD_REAL nl=v3nrm(n),e1l=v3nrm(e1u);
    if(!(nl>RAD_FIELD_RANGE(1e-300, 1e-37f))||!(e1l>RAD_FIELD_RANGE(1e-300, 1e-37f)))return false;
    for(int k=0;k<3;++k)n[k]/=nl;
    RAD_FIELD_REAL t1[3],t2[3];
    for(int k=0;k<3;++k)t1[k]=e1u[k]/e1l;
    v3cross(n,t1,t2);
    RAD_FIELD_REAL centroid[3]={RAD_FIELD_CONSTANT(0.0),RAD_FIELD_CONSTANT(0.0),RAD_FIELD_CONSTANT(0.0)};
    for(int v=0;v<3;++v)for(int k=0;k<3;++k)centroid[k]+=V[v][k]/RAD_FIELD_CONSTANT(3.0);
    RAD_FIELD_REAL tau[3][3],m[3][3],length[3],p[3][3],l0[3],K3[3][3],K5[3][5];
    RAD_FIELD_REAL longest=RAD_FIELD_CONSTANT(0.0);
    for(int e=0;e<3;++e){
        const RAD_FIELD_REAL* A=V[e];const RAD_FIELD_REAL* B=V[(e+1)%3];
        for(int k=0;k<3;++k)tau[e][k]=B[k]-A[k];
        length[e]=v3nrm(tau[e]);
        if(!(length[e]>RAD_FIELD_RANGE(1e-300, 1e-37f)))return false;
        for(int k=0;k<3;++k)tau[e][k]/=length[e];
        longest=FieldMax(longest,length[e]);
        edge_outnormal(A,B,n,centroid,m[e]);
    }
    RAD_FIELD_REAL offset[3];for(int k=0;k<3;++k)offset[k]=r[k]-V[0][k];
    const RAD_FIELD_REAL h=v3dot(offset,n);
    if(!(std::fabs(h)>TRI_HESSIAN_PLANE_TOL*longest))return false;
    if(const int nodes=FarNodes(FarRatio(V,3,r),4)){
        const auto& gauss=FarGauss();
        const RAD_FIELD_REAL e1[3]={V[1][0]-V[0][0],V[1][1]-V[0][1],V[1][2]-V[0][2]};
        const RAD_FIELD_REAL e2[3]={V[2][0]-V[0][0],V[2][1]-V[0][1],V[2][2]-V[0][2]};
        RAD_FIELD_REAL normal[3];v3cross(e1,e2,normal);
        const RAD_FIELD_REAL jacobian=v3nrm(normal);
        if(!(jacobian>RAD_FIELD_RANGE(1e-300, 1e-37f)))return false;
        RAD_FIELD_REAL monomial[10];
        for(int iu=0;iu<nodes;++iu)for(int iv=0;iv<nodes;++iv){
            const RAD_FIELD_REAL u=gauss.x[nodes][iu],v=gauss.x[nodes][iv];
            const RAD_FIELD_REAL l1=u,l2=(RAD_FIELD_CONSTANT(1.0)-u)*v;
            RAD_FIELD_REAL x[3];
            for(int k=0;k<3;++k)x[k]=V[0][k]+l1*e1[k]+l2*e2[k];
            const RAD_FIELD_REAL d[3]={r[0]-x[0],r[1]-x[1],r[2]-x[2]};
            const RAD_FIELD_REAL d2=v3dot(d,d),R=std::sqrt(d2);
            const RAD_FIELD_REAL R5=d2*d2*R,R7=R5*d2;
            const RAD_FIELD_REAL weight=gauss.w[nodes][iu]*gauss.w[nodes][iv]*jacobian*(RAD_FIELD_CONSTANT(1.0)-u);
            RAD_FIELD_REAL kernel[3][3][3];
            for(int k=0;k<3;++k)for(int j=0;j<3;++j)for(int l=0;l<3;++l)
                kernel[k][j][l]=RAD_FIELD_CONSTANT(15.0)*d[j]*d[k]*d[l]/R7
                    -RAD_FIELD_CONSTANT(3.0)*((k==l?d[j]:RAD_FIELD_CONSTANT(0.0))+(j==k?d[l]:RAD_FIELD_CONSTANT(0.0))+(j==l?d[k]:RAD_FIELD_CONSTANT(0.0)))/R5;
            FarMonomials(x,2,monomial);
            for(int i=0;i<10;++i){
                const RAD_FIELD_REAL scale=weight*monomial[i];
                for(int k=0;k<3;++k)for(int j=0;j<3;++j)for(int l=0;l<3;++l)
                    out[i][k][j][l]+=scale*kernel[k][j][l];
            }
        }
        return true;
    }
    for(int e=0;e<3;++e){
        RAD_FIELD_REAL q[3];for(int k=0;k<3;++k)q[k]=r[k]-V[e][k];
        l0[e]=v3dot(q,tau[e]);
        for(int k=0;k<3;++k)p[e][k]=q[k]-l0[e]*tau[e][k];
        const RAD_FIELD_REAL rho=v3nrm(p[e]);
        RAD_FIELD_REAL F3a[3],F5a[5],F3b[3],F5b[5];
        hessian_segment_primitives(-l0[e],rho,F3a,F5a);
        hessian_segment_primitives(length[e]-l0[e],rho,F3b,F5b);
        for(int q3=0;q3<3;++q3)K3[e][q3]=F3b[q3]-F3a[q3];
        for(int q5=0;q5<5;++q5)K5[e][q5]=F5b[q5]-F5a[q5];
    }
    RAD_FIELD_REAL field0[3];TriField(V,r,field0);
    const RAD_FIELD_REAL* frame[3]={t1,t2,n};
    for(int i=0;i<10;++i){
        const int* a_i=alpha[i];
        const int total=a_i[0]+a_i[1]+a_i[2];
        RAD_FIELD_REAL D[2][2][3];
        for(int a=0;a<2;++a)for(int b=a;b<2;++b){
            const RAD_FIELD_REAL* s=frame[a];const RAD_FIELD_REAL* t=frame[b];
            RAD_FIELD_REAL second=RAD_FIELD_CONSTANT(0.0);
            if(total==2)
                for(int c=0;c<3;++c)for(int d=0;d<3;++d)
                    second+=s[c]*t[d]*a_i[c]*(a_i[d]-(c==d?1:0));
            RAD_FIELD_REAL acc[3];
            for(int k=0;k<3;++k)acc[k]=second*field0[k];
            for(int e=0;e<3;++e){
                const RAD_FIELD_REAL* A=V[e];
                // Line field of d_t sigma (degree <= 1 along the edge).
                RAD_FIELD_REAL g[3]={RAD_FIELD_CONSTANT(0.0),RAD_FIELD_CONSTANT(0.0),RAD_FIELD_CONSTANT(0.0)};
                for(int c=0;c<3;++c)if(a_i[c]>0&&t[c]!=RAD_FIELD_CONSTANT(0.0)){
                    int lower[3]={a_i[0],a_i[1],a_i[2]};--lower[c];
                    RAD_FIELD_REAL poly[3];hessian_edge_monomial(lower,A,tau[e],poly);
                    for(int q=0;q<3;++q)g[q]+=t[c]*a_i[c]*poly[q];
                }
                const RAD_FIELD_REAL c0=g[0]+g[1]*l0[e],c1=g[1];
                const RAD_FIELD_REAL sm=v3dot(s,m[e]),tm=v3dot(t,m[e]);
                for(int k=0;k<3;++k){
                    const RAD_FIELD_REAL line=p[e][k]*(c0*K3[e][0]+c1*K3[e][1])
                                     -tau[e][k]*(c0*K3[e][1]+c1*K3[e][2]);
                    acc[k]-=sm*line;
                }
                // s-derivative of the line field of sigma (degree <= 2).
                RAD_FIELD_REAL poly[3];hessian_edge_monomial(a_i,A,tau[e],poly);
                const RAD_FIELD_REAL L0=l0[e];
                const RAD_FIELD_REAL b[3]={poly[0]+poly[1]*L0+poly[2]*L0*L0,
                                   poly[1]+RAD_FIELD_CONSTANT(2.0)*poly[2]*L0,poly[2]};
                const RAD_FIELD_REAL sp=v3dot(s,p[e]),st=v3dot(s,tau[e]);
                RAD_FIELD_REAL S3=RAD_FIELD_CONSTANT(0.0),S50=RAD_FIELD_CONSTANT(0.0),S51=RAD_FIELD_CONSTANT(0.0),S52=RAD_FIELD_CONSTANT(0.0);
                for(int q=0;q<3;++q){
                    S3+=b[q]*K3[e][q];
                    S50+=b[q]*K5[e][q];S51+=b[q]*K5[e][q+1];S52+=b[q]*K5[e][q+2];
                }
                for(int k=0;k<3;++k){
                    const RAD_FIELD_REAL jacobian=s[k]*S3-RAD_FIELD_CONSTANT(3.0)*(sp*p[e][k]*S50
                        -(sp*tau[e][k]+st*p[e][k])*S51+st*tau[e][k]*S52);
                    acc[k]-=tm*jacobian;
                }
            }
            for(int k=0;k<3;++k){D[a][b][k]=acc[k];D[b][a][k]=acc[k];}
        }
        // G[a][b][c] = d_a d_b H_c in the (t1,t2,n) frame.
        RAD_FIELD_REAL G[3][3][3];
        for(int a=0;a<2;++a)for(int b=0;b<2;++b)for(int c=0;c<3;++c)
            G[a][b][c]=v3dot(D[a][b],frame[c]);
        for(int a=0;a<2;++a){
            for(int c=0;c<2;++c)G[a][2][c]=G[2][a][c]=G[a][c][2];
            G[a][2][2]=G[2][a][2]=-(G[a][0][0]+G[a][1][1]);
        }
        for(int c=0;c<3;++c)G[2][2][c]=-(G[0][0][c]+G[1][1][c]);
        for(int k=0;k<3;++k)for(int j=0;j<3;++j)for(int l=0;l<3;++l){
            RAD_FIELD_REAL value=RAD_FIELD_CONSTANT(0.0);
            for(int a=0;a<3;++a)for(int b=0;b<3;++b)for(int c=0;c<3;++c)
                value+=G[a][b][c]*frame[a][j]*frame[b][l]*frame[c][k];
            out[i][k][j][l]=value;
        }
    }
    return true;
}

// Forward-mode copy of the exact Wilton/Graglia triangle field.  Keeping the
// same branch decisions as TriField makes the derivative the tangent of the
// production closed form, including near-plane targets.
RAD_FIELD_KERNEL static void TriFieldDirectionalValue(
    const ValueDirectional V[3][3], const ValueDirectional r[3],
    ValueDirectional out[3])
{
    ValueDirectional e1[3],e2[3],n[3];
    for(int k=0;k<3;++k){e1[k]=V[1][k]-V[0][k];e2[k]=V[2][k]-V[0][k];}
    vd_cross(e1,e2,n);const auto nl=vd_norm(n);if(nl.value<RAD_FIELD_RANGE(1e-300, 1e-37f))return;
    for(auto& x:n)x=x/nl;
    ValueDirectional rmv0[3];for(int k=0;k<3;++k)rmv0[k]=r[k]-V[0][k];
    const auto d=vd_dot(rmv0,n);
    ValueDirectional p[3];for(int k=0;k<3;++k)p[k]=r[k]-d*n[k];
    const auto ad=vd_abs(d);ValueDirectional omega;
    for(int i=0;i<3;++i){
        const auto* a=V[i];const auto* b=V[(i+1)%3];
        ValueDirectional lh[3];for(int k=0;k<3;++k)lh[k]=b[k]-a[k];
        const auto ll=vd_norm(lh);if(ll.value<RAD_FIELD_RANGE(1e-300, 1e-37f))continue;
        for(auto& x:lh)x=x/ll;
        ValueDirectional uh[3];vd_cross(lh,n,uh);
        ValueDirectional ap[3],bp[3],ra[3],rb[3];
        for(int k=0;k<3;++k){
            ap[k]=a[k]-p[k];bp[k]=b[k]-p[k];
            ra[k]=r[k]-a[k];rb[k]=r[k]-b[k];
        }
        const auto P0=vd_dot(ap,uh),sm=vd_dot(ap,lh),sp=vd_dot(bp,lh);
        const auto Rm=vd_norm(ra),Rp=vd_norm(rb),R0sq=P0*P0+d*d;
        const auto dm=Rm+sm,dp=Rp+sp;
        const auto f=(dp.value>RAD_FIELD_RANGE(1e-300, 1e-37f)&&dm.value>RAD_FIELD_RANGE(1e-300, 1e-37f))
            ?vd_log(dp/dm):ValueDirectional{};
        const auto beta=vd_atan2(P0*sp,R0sq+ad*Rp)
                       -vd_atan2(P0*sm,R0sq+ad*Rm);
        for(int k=0;k<3;++k)out[k]=out[k]+f*uh[k];
        omega=omega+beta;
    }
    const RAD_FIELD_REAL sign=d.value>RAD_FIELD_CONSTANT(0.0)?RAD_FIELD_CONSTANT(1.0):(d.value<RAD_FIELD_CONSTANT(0.0)?-RAD_FIELD_CONSTANT(1.0):RAD_FIELD_CONSTANT(0.0));
    for(int k=0;k<3;++k)out[k]=out[k]+sign*omega*n[k];
}

RAD_FIELD_KERNEL void TetVolFieldLinearDirectional(
    const RAD_FIELD_REAL V[4][3], const RAD_FIELD_REAL dV[4][3],
    const RAD_FIELD_REAL r[3], const RAD_FIELD_REAL dr[3],
    RAD_FIELD_REAL rho0, RAD_FIELD_REAL drho0, const RAD_FIELD_REAL g[3], const RAD_FIELD_REAL dg[3],
    RAD_FIELD_REAL value[3], RAD_FIELD_REAL direction[3])
{
    const int faces[4][3]={{1,2,3},{0,2,3},{0,1,3},{0,1,2}};
    ValueDirectional vertices[4][3],target[3],centroid[3],gradient[3];
    for(int i=0;i<4;++i)for(int k=0;k<3;++k){
        vertices[i][k]={V[i][k],dV[i][k]};
        centroid[k]=centroid[k]+vertices[i][k]/RAD_FIELD_CONSTANT(4.0);
    }
    for(int k=0;k<3;++k){target[k]={r[k],dr[k]};gradient[k]={g[k],dg[k]};}
    const ValueDirectional density0{rho0,drho0};
    ValueDirectional out[3];
    for(int fi=0;fi<4;++fi){
        RAD_FIELD_REAL face[3][3],dface[3][3],moments[4],dmoments[4];
        ValueDirectional face_dual[3][3],e1[3],e2[3],normal[3],center[3];
        for(int j=0;j<3;++j)for(int k=0;k<3;++k){
            const int vi=faces[fi][j];
            face[j][k]=V[vi][k];dface[j][k]=dV[vi][k];
            face_dual[j][k]=vertices[vi][k];
            center[k]=center[k]+face_dual[j][k]/RAD_FIELD_CONSTANT(3.0);
        }
        for(int k=0;k<3;++k){
            e1[k]=face_dual[1][k]-face_dual[0][k];
            e2[k]=face_dual[2][k]-face_dual[0][k];
        }
        vd_cross(e1,e2,normal);const auto length=vd_norm(normal);
        if(length.value<RAD_FIELD_RANGE(1e-300, 1e-37f))continue;
        for(auto& x:normal)x=x/length;
        ValueDirectional outward[3];
        for(int k=0;k<3;++k)outward[k]=center[k]-centroid[k];
        if(vd_dot(outward,normal).value<RAD_FIELD_CONSTANT(0.0))for(auto& x:normal)x=-x;
        SurfacePotentialMomentsUpToDirectional(
            face,dface,r,dr,1,moments,dmoments);
        ValueDirectional weighted=density0*ValueDirectional{moments[0],dmoments[0]};
        for(int k=0;k<3;++k){
            const int index=PotentialMomentIndex(k==0?1:0,k==1?1:0,k==2?1:0);
            weighted=weighted+gradient[k]*ValueDirectional{moments[index],dmoments[index]};
        }
        for(int k=0;k<3;++k)out[k]=out[k]+normal[k]*weighted;
    }
    RAD_FIELD_REAL tet_moments[4],dtet_moments[4];
    TetPotentialMomentsDirectionalUpTo1(V,dV,r,dr,tet_moments,dtet_moments);
    const ValueDirectional potential{tet_moments[0],dtet_moments[0]};
    for(int k=0;k<3;++k){
        out[k]=out[k]-gradient[k]*potential;
        value[k]=out[k].value;direction[k]=out[k].direction;
    }
}

RAD_FIELD_KERNEL void QuadTriFieldDirectional(
    const RAD_FIELD_REAL V[3][3], const RAD_FIELD_REAL dV[3][3],
    const RAD_FIELD_REAL r[3], const RAD_FIELD_REAL dr[3],
    RAD_FIELD_REAL sigma0, RAD_FIELD_REAL dsigma0,
    const RAD_FIELD_REAL s[3], const RAD_FIELD_REAL ds[3],
    const RAD_FIELD_REAL S[3][3], const RAD_FIELD_REAL dS[3][3],
    RAD_FIELD_REAL value[3], RAD_FIELD_REAL direction[3])
{
    ValueDirectional P[3][3],target[3],slope[3],hessian[3][3];
    for(int i=0;i<3;++i)for(int k=0;k<3;++k)P[i][k]={V[i][k],dV[i][k]};
    for(int k=0;k<3;++k){target[k]={r[k],dr[k]};slope[k]={s[k],ds[k]};}
    for(int i=0;i<3;++i)for(int j=0;j<3;++j)hessian[i][j]={S[i][j],dS[i][j]};
    const ValueDirectional constant{sigma0,dsigma0};
    TriPolySetupDirectional geometry;
    if(!tri_poly_setup_directional(P,target,geometry)){
        for(int k=0;k<3;++k)value[k]=direction[k]=RAD_FIELD_CONSTANT(0.0);
        return;
    }
    ValueDirectional field0[3];TriFieldDirectionalValue(P,target,field0);
    RAD_FIELD_REAL moments[4],dmoments[4];
    SurfacePotentialMomentsUpToDirectional(V,dV,r,dr,1,moments,dmoments);
    const ValueDirectional I0{moments[0],dmoments[0]};
    ValueDirectional M1[3];
    for(int k=0;k<3;++k){
        const int index=PotentialMomentIndex(k==0?1:0,k==1?1:0,k==2?1:0);
        M1[k]={moments[index],dmoments[index]};
    }
    RAD_FIELD_REAL coplanar_J30=RAD_FIELD_CONSTANT(0.0);
    const bool coplanar_outside=
        coplanar_outside_inverse_cube_moment(V,r,coplanar_J30);
    const auto J30=(coplanar_outside
        ?ValueDirectional{coplanar_J30,RAD_FIELD_CONSTANT(0.0)}
        :vd_dot(geometry.n,field0)/geometry.h);
    ValueDirectional intxi1[3],xixi[3][3],inplane[3];
    for(int a=0;a<3;++a)for(int b=0;b<3;++b)
        xixi[a][b]=((a==b?RAD_FIELD_CONSTANT(1.0):RAD_FIELD_CONSTANT(0.0))-geometry.n[a]*geometry.n[b])*I0;
    for(int edge=0;edge<3;++edge){
        const auto* A=P[edge];const auto* B=P[(edge+1)%3];
        const auto& eg=geometry.edges[edge];
        ValueDirectional tangent[3],normal[3];
        for(int k=0;k<3;++k)tangent[k]=(B[k]-A[k])/eg.L;
        for(int k=0;k<3;++k)
            normal[k]=eg.m2[0]*geometry.e1[k]+eg.m2[1]*geometry.e2[k];
        ValueDirectional Jl[POLY_MAX_DEG+3]{};
        edge_l_moments_poly_directional(eg,2,Jl);
        const ValueDirectional Gxi[2]={
            eg.xiA[0]*Jl[0]+eg.t2[0]*Jl[1],
            eg.xiA[1]*Jl[0]+eg.t2[1]*Jl[1]};
        ValueDirectional Gxi3[3];
        for(int k=0;k<3;++k)
            Gxi3[k]=Gxi[0]*geometry.e1[k]+Gxi[1]*geometry.e2[k];
        for(int k=0;k<3;++k)intxi1[k]=intxi1[k]-normal[k]*Jl[0];
        for(int a=0;a<3;++a)for(int b=0;b<3;++b)
            xixi[a][b]=xixi[a][b]-Gxi3[a]*normal[b];
        ValueDirectional sA,AStA,AStt,ttStt;
        for(int a=0;a<3;++a){
            sA=sA+slope[a]*A[a];
            for(int b=0;b<3;++b){
                AStA=AStA+A[a]*hessian[a][b]*A[b];
                AStt=AStt+A[a]*hessian[a][b]*tangent[b];
                ttStt=ttStt+tangent[a]*hessian[a][b]*tangent[b];
            }
        }
        const auto c0=constant+sA+AStA;
        auto c1=vd_dot(slope,tangent)+RAD_FIELD_CONSTANT(2.0)*AStt;
        const auto esig=c0*Jl[0]+c1*Jl[1]+ttStt*Jl[2];
        for(int k=0;k<3;++k)inplane[k]=inplane[k]+normal[k]*esig;
    }
    ValueDirectional J31[3],J32[3][3];
    for(int k=0;k<3;++k)J31[k]=intxi1[k]+geometry.rp[k]*J30;
    for(int a=0;a<3;++a)for(int b=0;b<3;++b)
        J32[a][b]=xixi[a][b]+geometry.rp[a]*intxi1[b]
                   +intxi1[a]*geometry.rp[b]+geometry.rp[a]*geometry.rp[b]*J30;
    const auto sn=vd_dot(slope,geometry.n);
    ValueDirectional projected_slope[3],SM1[3];
    for(int k=0;k<3;++k)projected_slope[k]=slope[k]-sn*geometry.n[k];
    for(int a=0;a<3;++a)for(int b=0;b<3;++b)
        SM1[a]=SM1[a]+hessian[a][b]*M1[b];
    const auto SM1n=vd_dot(SM1,geometry.n);
    for(int k=0;k<3;++k)
        inplane[k]=inplane[k]-(projected_slope[k]*I0
                              +RAD_FIELD_CONSTANT(2.0)*(SM1[k]-SM1n*geometry.n[k]));
    ValueDirectional normal_scale=constant*J30+vd_dot(slope,J31);
    for(int a=0;a<3;++a)for(int b=0;b<3;++b)
        normal_scale=normal_scale+hessian[a][b]*J32[a][b];
    if(coplanar_outside){
        // At h=0 the normal field is zero, while its directional derivative is
        // h' times the finite weighted inverse-cube moment.  The derivative of
        // that moment is multiplied by h and therefore vanishes in this limit.
        normal_scale={geometry.h.value*normal_scale.value,
                      geometry.h.direction*normal_scale.value};
    }else normal_scale=geometry.h*normal_scale;
    for(int k=0;k<3;++k){
        const auto out=inplane[k]+geometry.n[k]*normal_scale;
        value[k]=out.value;direction[k]=out.direction;
    }
}

// ---- closest-point helpers for the Duffy singularity origin (x0) ----------------------------------------
// Ericson, Real-Time Collision Detection: closest point on a triangle to p (Voronoi-region method).
RAD_FIELD_KERNEL void ClosestPointTriangle(const RAD_FIELD_REAL p[3], const RAD_FIELD_REAL a[3], const RAD_FIELD_REAL b[3], const RAD_FIELD_REAL c[3],
                          RAD_FIELD_REAL out[3])
{
    auto dot = [](const RAD_FIELD_REAL u[3], const RAD_FIELD_REAL v[3]) { return u[0]*v[0] + u[1]*v[1] + u[2]*v[2]; };
    RAD_FIELD_REAL ab[3], ac[3], ap[3];
    for (int k = 0; k < 3; ++k) { ab[k] = b[k]-a[k]; ac[k] = c[k]-a[k]; ap[k] = p[k]-a[k]; }
    const RAD_FIELD_REAL d1 = dot(ab, ap), d2 = dot(ac, ap);
    if (d1 <= 0 && d2 <= 0) { for (int k=0;k<3;++k) out[k]=a[k]; return; }
    RAD_FIELD_REAL bp[3]; for (int k=0;k<3;++k) bp[k]=p[k]-b[k];
    const RAD_FIELD_REAL d3 = dot(ab, bp), d4 = dot(ac, bp);
    if (d3 >= 0 && d4 <= d3) { for (int k=0;k<3;++k) out[k]=b[k]; return; }
    const RAD_FIELD_REAL vc = d1*d4 - d3*d2;
    if (vc <= 0 && d1 >= 0 && d3 <= 0) { const RAD_FIELD_REAL v=d1/(d1-d3); for(int k=0;k<3;++k) out[k]=a[k]+v*ab[k]; return; }
    RAD_FIELD_REAL cp[3]; for (int k=0;k<3;++k) cp[k]=p[k]-c[k];
    const RAD_FIELD_REAL d5 = dot(ab, cp), d6 = dot(ac, cp);
    if (d6 >= 0 && d5 <= d6) { for (int k=0;k<3;++k) out[k]=c[k]; return; }
    const RAD_FIELD_REAL vb = d5*d2 - d1*d6;
    if (vb <= 0 && d2 >= 0 && d6 <= 0) { const RAD_FIELD_REAL w=d2/(d2-d6); for(int k=0;k<3;++k) out[k]=a[k]+w*ac[k]; return; }
    const RAD_FIELD_REAL va = d3*d6 - d5*d4;
    if (va <= 0 && (d4-d3) >= 0 && (d5-d6) >= 0) {
        const RAD_FIELD_REAL w=(d4-d3)/((d4-d3)+(d5-d6)); for(int k=0;k<3;++k) out[k]=b[k]+w*(c[k]-b[k]); return;
    }
    const RAD_FIELD_REAL denom = RAD_FIELD_CONSTANT(1.0)/(va+vb+vc), v = vb*denom, w = vc*denom;
    for (int k=0;k<3;++k) out[k] = a[k] + ab[k]*v + ac[k]*w;
}

// Closest point of a tetrahedron to p: p itself if inside (barycentric >= 0), else the min over the 4 faces.
RAD_FIELD_KERNEL void ClosestPointTet(const RAD_FIELD_REAL V[4][3], const RAD_FIELD_REAL p[3], RAD_FIELD_REAL out[3])
{
    // barycentric via the affine inverse of [V1-V0, V2-V0, V3-V0]
    RAD_FIELD_REAL E[3][3];
    for (int k = 0; k < 3; ++k) { E[k][0]=V[1][k]-V[0][k]; E[k][1]=V[2][k]-V[0][k]; E[k][2]=V[3][k]-V[0][k]; }
    const RAD_FIELD_REAL det = E[0][0]*(E[1][1]*E[2][2]-E[1][2]*E[2][1])
                     - E[0][1]*(E[1][0]*E[2][2]-E[1][2]*E[2][0])
                     + E[0][2]*(E[1][0]*E[2][1]-E[1][1]*E[2][0]);
    if (std::fabs(det) > RAD_FIELD_RANGE(1e-300, 1e-37f)) {
        const RAD_FIELD_REAL d[3] = {p[0]-V[0][0], p[1]-V[0][1], p[2]-V[0][2]};
        const RAD_FIELD_REAL inv = RAD_FIELD_CONSTANT(1.0)/det;
        const RAD_FIELD_REAL l0 = inv*( (E[1][1]*E[2][2]-E[1][2]*E[2][1])*d[0] + (E[0][2]*E[2][1]-E[0][1]*E[2][2])*d[1] + (E[0][1]*E[1][2]-E[0][2]*E[1][1])*d[2] );
        const RAD_FIELD_REAL l1 = inv*( (E[1][2]*E[2][0]-E[1][0]*E[2][2])*d[0] + (E[0][0]*E[2][2]-E[0][2]*E[2][0])*d[1] + (E[0][2]*E[1][0]-E[0][0]*E[1][2])*d[2] );
        const RAD_FIELD_REAL l2 = inv*( (E[1][0]*E[2][1]-E[1][1]*E[2][0])*d[0] + (E[0][1]*E[2][0]-E[0][0]*E[2][1])*d[1] + (E[0][0]*E[1][1]-E[0][1]*E[1][0])*d[2] );
        if (l0 >= -RAD_FIELD_CONSTANT(1e-12) && l1 >= -RAD_FIELD_CONSTANT(1e-12) && l2 >= -RAD_FIELD_CONSTANT(1e-12) && (l0+l1+l2) <= RAD_FIELD_CONSTANT(1.0)+RAD_FIELD_CONSTANT(1e-12)) {
            out[0]=p[0]; out[1]=p[1]; out[2]=p[2]; return;
        }
    }
    const int F[4][3] = {{0,1,2},{0,1,3},{0,2,3},{1,2,3}};
    RAD_FIELD_REAL best[3]; RAD_FIELD_REAL bd = RAD_FIELD_RANGE(1e300, 1e37f);
    for (int f = 0; f < 4; ++f) {
        RAD_FIELD_REAL q[3]; ClosestPointTriangle(p, V[F[f][0]], V[F[f][1]], V[F[f][2]], q);
        const RAD_FIELD_REAL dx=p[0]-q[0], dy=p[1]-q[1], dz=p[2]-q[2]; const RAD_FIELD_REAL dd=dx*dx+dy*dy+dz*dz;
        if (dd < bd) { bd=dd; best[0]=q[0]; best[1]=q[1]; best[2]=q[2]; }
    }
    out[0]=best[0]; out[1]=best[1]; out[2]=best[2];
}

// ---- CURVED (isoparametric) panel support: P2 (6-node) triangle geometry + curved-panel Duffy ----------
RAD_FIELD_KERNEL static inline RAD_FIELD_REAL _ipow(RAD_FIELD_REAL b, int e) { RAD_FIELD_REAL r = RAD_FIELD_CONSTANT(1.0); for (int i = 0; i < e; ++i) r *= b; return r; }
// P2 triangle shape functions + derivatives on the reference triangle {L1=1-xi-eta, L2=xi, L3=eta}; node
// order: 0,1,2 corners, 3=mid(0-1), 4=mid(1-2), 5=mid(2-0).  (Matches the validated curved_duffy.py.)
RAD_FIELD_KERNEL static void P2TriShape(RAD_FIELD_REAL xi, RAD_FIELD_REAL eta, RAD_FIELD_REAL N[6], RAD_FIELD_REAL dNxi[6], RAD_FIELD_REAL dNeta[6])
{
    const RAD_FIELD_REAL L1 = RAD_FIELD_CONSTANT(1.0) - xi - eta, L2 = xi, L3 = eta;
    N[0]=L1*(2*L1-1); N[1]=L2*(2*L2-1); N[2]=L3*(2*L3-1); N[3]=4*L1*L2; N[4]=4*L2*L3; N[5]=4*L3*L1;
    dNxi[0]=1-4*L1; dNxi[1]=4*L2-1; dNxi[2]=RAD_FIELD_CONSTANT(0.0);      dNxi[3]=4*(L1-L2); dNxi[4]=4*L3;  dNxi[5]=-4*L3;
    dNeta[0]=1-4*L1; dNeta[1]=RAD_FIELD_CONSTANT(0.0);  dNeta[2]=4*L3-1;  dNeta[3]=-4*L2;    dNeta[4]=4*L2; dNeta[5]=4*(L1-L3);
}

// X(xi,eta) and the two tangents dX/dxi, dX/deta for a P2 curved triangle (nodes = 6 x 3).
template<bool WithTangents = true>
RAD_FIELD_KERNEL static void CurvedTriEval(const RAD_FIELD_REAL nodes[6][3], RAD_FIELD_REAL xi, RAD_FIELD_REAL eta,
                          RAD_FIELD_REAL X[3], RAD_FIELD_REAL Xu[3], RAD_FIELD_REAL Xv[3])
{
    RAD_FIELD_REAL N[6], dNxi[6], dNeta[6]; P2TriShape(xi, eta, N, dNxi, dNeta);
    for (int k = 0; k < 3; ++k) { X[k]=0; if constexpr (WithTangents) { Xu[k]=0; Xv[k]=0; } }
    for (int i = 0; i < 6; ++i) for (int k = 0; k < 3; ++k) {
        X[k]  += N[i]    * nodes[i][k];
        if constexpr (WithTangents) {
            Xu[k] += dNxi[i] * nodes[i][k];
            Xv[k] += dNeta[i]* nodes[i][k];
        }
    }
}

// xi0 = argmin |X(xi)-p|^2 over the reference triangle (Gauss-Newton from a coarse scan, clamped to the tri).
RAD_FIELD_KERNEL void ClosestRefTri(const RAD_FIELD_REAL nodes[6][3], const RAD_FIELD_REAL p[3], RAD_FIELD_REAL xi0[2])
{
    auto clamp = [](RAD_FIELD_REAL& a, RAD_FIELD_REAL& b) {
        if (a < 0) a = 0; if (b < 0) b = 0;
        if (a + b > RAD_FIELD_CONSTANT(1.0)) { const RAD_FIELD_REAL s = a + b; a /= s; b /= s; }
    };
    // coarse scan over a grid for a robust starting point
    RAD_FIELD_REAL bx = RAD_FIELD_CONSTANT(1.0)/3, by = RAD_FIELD_CONSTANT(1.0)/3, bd = RAD_FIELD_RANGE(1e300, 1e37f);
    for (int i = 0; i <= 6; ++i) for (int j = 0; j <= 6 - i; ++j) {
        RAD_FIELD_REAL a = i/RAD_FIELD_CONSTANT(6.0), b = j/RAD_FIELD_CONSTANT(6.0), X[3], Xu[3], Xv[3]; CurvedTriEval(nodes, a, b, X, Xu, Xv);
        const RAD_FIELD_REAL dd = (X[0]-p[0])*(X[0]-p[0])+(X[1]-p[1])*(X[1]-p[1])+(X[2]-p[2])*(X[2]-p[2]);
        if (dd < bd) { bd = dd; bx = a; by = b; }
    }
    RAD_FIELD_REAL a = bx, b = by;
    for (int it = 0; it < 30; ++it) {
        RAD_FIELD_REAL X[3], Xu[3], Xv[3]; CurvedTriEval(nodes, a, b, X, Xu, Xv);
        const RAD_FIELD_REAL g[3] = {X[0]-p[0], X[1]-p[1], X[2]-p[2]};
        // Gauss-Newton: H = J^T J (2x2), rhs = J^T g (2), J = [Xu, Xv]
        const RAD_FIELD_REAL h00 = Xu[0]*Xu[0]+Xu[1]*Xu[1]+Xu[2]*Xu[2];
        const RAD_FIELD_REAL h01 = Xu[0]*Xv[0]+Xu[1]*Xv[1]+Xu[2]*Xv[2];
        const RAD_FIELD_REAL h11 = Xv[0]*Xv[0]+Xv[1]*Xv[1]+Xv[2]*Xv[2];
        const RAD_FIELD_REAL r0 = Xu[0]*g[0]+Xu[1]*g[1]+Xu[2]*g[2];
        const RAD_FIELD_REAL r1 = Xv[0]*g[0]+Xv[1]*g[1]+Xv[2]*g[2];
        const RAD_FIELD_REAL det = h00*h11 - h01*h01;
        if (std::fabs(det) < RAD_FIELD_RANGE(1e-300, 1e-37f)) break;
        const RAD_FIELD_REAL da = -( h11*r0 - h01*r1) / det;
        const RAD_FIELD_REAL db = -(-h01*r0 + h00*r1) / det;
        RAD_FIELD_REAL na = a + da, nb = b + db; clamp(na, nb);
        if (std::fabs(na-a) + std::fabs(nb-b) < RAD_FIELD_CONSTANT(1e-13)) { a = na; b = nb; break; }
        a = na; b = nb;
    }
    xi0[0] = a; xi0[1] = b;
}

// CURVED-panel surface-charge inner potential  INT_curvedtri  xi^e0 eta^e1 / |p - X(xi,eta)|  dA_curved
// via the reference Duffy from xi0 = closest reference point (3 SIGNED 2D reference sub-triangles), evaluating
// the curved map X(xi) and curved area element J=|Xu x Xv| at each reference Duffy point.  gl/gw = an nq-point
// Gauss-Legendre rule on [0,1].  Validated vs the Python prototype (curved_duffy.py) to ~1e-5..1e-7.
template<class Exponent>
RAD_FIELD_KERNEL void CurvedTriPotentialMoments(const RAD_FIELD_REAL nodes[6][3], const RAD_FIELD_REAL p[3],
                           const RAD_FIELD_REAL* gl, const RAD_FIELD_REAL* gw, int nq, bool include_measure,
                           int count, Exponent exponent, RAD_FIELD_REAL* acc)
{
    RAD_FIELD_REAL xi0[2]; ClosestRefTri(nodes, p, xi0);
    const RAD_FIELD_REAL C[3][2] = {{0,0},{1,0},{0,1}};        // reference-triangle corners
    for (int k = 0; k < 3; ++k) {
        const RAD_FIELD_REAL* A = C[k]; const RAD_FIELD_REAL* B = C[(k+1)%3];
        const RAD_FIELD_REAL e1x = A[0]-xi0[0], e1y = A[1]-xi0[1];
        const RAD_FIELD_REAL e2x = B[0]-xi0[0], e2y = B[1]-xi0[1];
        const RAD_FIELD_REAL sgn2 = e1x*e2y - e1y*e2x;                // signed 2*area of the 2D reference sub-triangle
        for (int a = 0; a < nq; ++a) {
            const RAD_FIELD_REAL u = gl[a];
            for (int b = 0; b < nq; ++b) {
                const RAD_FIELD_REAL v = gl[b];
                const RAD_FIELD_REAL xi  = xi0[0] + u*e1x + u*v*(e2x - e1x);
                const RAD_FIELD_REAL eta = xi0[1] + u*e1y + u*v*(e2y - e1y);
                RAD_FIELD_REAL X[3], Xu[3], Xv[3]; CurvedTriEval(nodes, xi, eta, X, Xu, Xv);
                const RAD_FIELD_REAL cr[3] = {Xu[1]*Xv[2]-Xu[2]*Xv[1], Xu[2]*Xv[0]-Xu[0]*Xv[2], Xu[0]*Xv[1]-Xu[1]*Xv[0]};
                const RAD_FIELD_REAL J = std::sqrt(cr[0]*cr[0]+cr[1]*cr[1]+cr[2]*cr[2]);   // curved area element
                const RAD_FIELD_REAL dx=p[0]-X[0], dy=p[1]-X[1], dz=p[2]-X[2];
                const RAD_FIELD_REAL r = std::sqrt(dx*dx+dy*dy+dz*dz);
                if (r < RAD_FIELD_RANGE(1e-300, 1e-37f)) continue;
                const RAD_FIELD_REAL measure = include_measure ? J : RAD_FIELD_CONSTANT(1.0);
                const RAD_FIELD_REAL weight = gw[a]*gw[b]*(u*sgn2)*measure;
                for (int m = 0; m < count; ++m)
                    acc[m] += weight*_ipow(xi, exponent(m, 0))*_ipow(eta, exponent(m, 1))/r;
            }
        }
    }
}

RAD_FIELD_KERNEL RAD_FIELD_REAL CurvedTriPotential(const RAD_FIELD_REAL nodes[6][3], int e0, int e1, const RAD_FIELD_REAL p[3],
                          const RAD_FIELD_REAL* gl, const RAD_FIELD_REAL* gw, int nq, bool include_measure)
{
    const int exponents[] = {e0, e1};
    RAD_FIELD_REAL acc = RAD_FIELD_CONSTANT(0.0);
    CurvedTriPotentialMoments(nodes, p, gl, gw, nq, include_measure, 1,
        [&](int, int axis){ return exponents[axis]; }, &acc);
    return acc;
}

// ---- CURVED P2 (10-node) tetrahedron geometry + curved-panel Duffy (VOLUME charge) ---------------------
// node order: 0,1,2,3 corners ; 4=mid(0-1),5=mid(1-2),6=mid(2-0),7=mid(0-3),8=mid(1-3),9=mid(2-3).
RAD_FIELD_KERNEL static void P2TetShape(RAD_FIELD_REAL xi, RAD_FIELD_REAL eta, RAD_FIELD_REAL zeta, RAD_FIELD_REAL N[10], RAD_FIELD_REAL dN[10][3])
{
    const RAD_FIELD_REAL L1=1-xi-eta-zeta, L2=xi, L3=eta, L4=zeta;
    N[0]=L1*(2*L1-1); N[1]=L2*(2*L2-1); N[2]=L3*(2*L3-1); N[3]=L4*(2*L4-1);
    N[4]=4*L1*L2; N[5]=4*L2*L3; N[6]=4*L3*L1; N[7]=4*L1*L4; N[8]=4*L2*L4; N[9]=4*L3*L4;
    const RAD_FIELD_REAL dL1[3]={-1,-1,-1}, dL2[3]={1,0,0}, dL3[3]={0,1,0}, dL4[3]={0,0,1};
    for (int k = 0; k < 3; ++k) {
        dN[0][k]=(4*L1-1)*dL1[k]; dN[1][k]=(4*L2-1)*dL2[k]; dN[2][k]=(4*L3-1)*dL3[k]; dN[3][k]=(4*L4-1)*dL4[k];
        dN[4][k]=4*(dL1[k]*L2+L1*dL2[k]); dN[5][k]=4*(dL2[k]*L3+L2*dL3[k]); dN[6][k]=4*(dL3[k]*L1+L3*dL1[k]);
        dN[7][k]=4*(dL1[k]*L4+L1*dL4[k]); dN[8][k]=4*(dL2[k]*L4+L2*dL4[k]); dN[9][k]=4*(dL3[k]*L4+L3*dL4[k]);
    }
}

template<bool WithJacobian = true>
RAD_FIELD_KERNEL static void CurvedTetEval(const RAD_FIELD_REAL nodes[10][3], RAD_FIELD_REAL xi, RAD_FIELD_REAL eta, RAD_FIELD_REAL zeta,
                          RAD_FIELD_REAL X[3], RAD_FIELD_REAL Jac[3][3])     // Jac[k][c] = dX_k/dxi_c
{
    RAD_FIELD_REAL N[10], dN[10][3]; P2TetShape(xi, eta, zeta, N, dN);
    for (int k = 0; k < 3; ++k) { X[k]=0; if constexpr (WithJacobian) { for (int c=0;c<3;++c) Jac[k][c]=0; } }
    for (int i = 0; i < 10; ++i) for (int k = 0; k < 3; ++k) {
        X[k] += N[i]*nodes[i][k];
        if constexpr (WithJacobian) {
            for (int c = 0; c < 3; ++c) Jac[k][c] += dN[i][c]*nodes[i][k];
        }
    }
}

RAD_FIELD_KERNEL static RAD_FIELD_REAL det3(const RAD_FIELD_REAL M[3][3])
{
    return M[0][0]*(M[1][1]*M[2][2]-M[1][2]*M[2][1])
         - M[0][1]*(M[1][0]*M[2][2]-M[1][2]*M[2][0])
         + M[0][2]*(M[1][0]*M[2][1]-M[1][1]*M[2][0]);
}

// xi0 = argmin |X(xi)-p|^2 over the reference tet {xi,eta,zeta>=0, xi+eta+zeta<=1} (Gauss-Newton + clamp).
RAD_FIELD_KERNEL void ClosestRefTet(const RAD_FIELD_REAL nodes[10][3], const RAD_FIELD_REAL p[3], RAD_FIELD_REAL xi0[3])
{
    auto clamp = [](RAD_FIELD_REAL z[3]) {
        for (int k=0;k<3;++k) if (z[k] < 0) z[k] = 0;
        const RAD_FIELD_REAL s = z[0]+z[1]+z[2]; if (s > RAD_FIELD_CONSTANT(1.0)) { z[0]/=s; z[1]/=s; z[2]/=s; }
    };
    RAD_FIELD_REAL best[3] = {RAD_FIELD_CONSTANT(0.25),RAD_FIELD_CONSTANT(0.25),RAD_FIELD_CONSTANT(0.25)}, bd = RAD_FIELD_RANGE(1e300, 1e37f);
    for (int i=0;i<=4;++i) for (int j=0;j<=4-i;++j) for (int k=0;k<=4-i-j;++k) {
        RAD_FIELD_REAL z[3]={i/RAD_FIELD_CONSTANT(4.0),j/RAD_FIELD_CONSTANT(4.0),k/RAD_FIELD_CONSTANT(4.0)}, X[3], Jac[3][3]; CurvedTetEval(nodes,z[0],z[1],z[2],X,Jac);
        const RAD_FIELD_REAL dd=(X[0]-p[0])*(X[0]-p[0])+(X[1]-p[1])*(X[1]-p[1])+(X[2]-p[2])*(X[2]-p[2]);
        if (dd<bd){bd=dd;best[0]=z[0];best[1]=z[1];best[2]=z[2];}
    }
    RAD_FIELD_REAL z[3]={best[0],best[1],best[2]};
    for (int it=0; it<30; ++it) {
        RAD_FIELD_REAL X[3], Jac[3][3]; CurvedTetEval(nodes,z[0],z[1],z[2],X,Jac);
        const RAD_FIELD_REAL g[3]={X[0]-p[0],X[1]-p[1],X[2]-p[2]};
        RAD_FIELD_REAL H[3][3], rhs[3];
        for (int a=0;a<3;++a){ rhs[a]=0; for (int k=0;k<3;++k) rhs[a]+=Jac[k][a]*g[k];
            for (int b=0;b<3;++b){ H[a][b]=0; for (int k=0;k<3;++k) H[a][b]+=Jac[k][a]*Jac[k][b]; } }
        const RAD_FIELD_REAL dH = det3(H); if (std::fabs(dH) < RAD_FIELD_RANGE(1e-300, 1e-37f)) break;
        RAD_FIELD_REAL d[3];
        for (int c=0;c<3;++c){ RAD_FIELD_REAL Hc[3][3]; for(int a=0;a<3;++a)for(int b=0;b<3;++b)Hc[a][b]=(b==c)?rhs[a]:H[a][b]; d[c]=det3(Hc)/dH; }
        RAD_FIELD_REAL nz[3]={z[0]-d[0],z[1]-d[1],z[2]-d[2]}; clamp(nz);
        const RAD_FIELD_REAL mv=std::fabs(nz[0]-z[0])+std::fabs(nz[1]-z[1])+std::fabs(nz[2]-z[2]);
        z[0]=nz[0]; z[1]=nz[1]; z[2]=nz[2];
        if (mv < RAD_FIELD_CONSTANT(1e-13)) break;
    }
    xi0[0]=z[0]; xi0[1]=z[1]; xi0[2]=z[2];
}

// CURVED-panel VOLUME-charge inner potential  INT_curvedtet xi^e0 eta^e1 zeta^e2 / |p - X(xi)|  dV_curved
// via the reference Duffy from xi0 (4 SIGNED 3D reference sub-tets), evaluating X(xi) + the curved volume
// element Jv=|det dX/dxi| per point.  The REFERENCE tet is always +oriented and Jv=|det| -> NO host-sign
// correction (unlike the flat physical tet Duffy).  gl/gw = an nq-pt Gauss-Legendre rule on [0,1].
template<class Exponent>
RAD_FIELD_KERNEL void CurvedTetPotentialMoments(const RAD_FIELD_REAL nodes[10][3], const RAD_FIELD_REAL p[3],
                           const RAD_FIELD_REAL* gl, const RAD_FIELD_REAL* gw, int nq, bool include_measure,
                           int count, Exponent exponent, RAD_FIELD_REAL* acc)
{
    RAD_FIELD_REAL xi0[3]; ClosestRefTet(nodes, p, xi0);
    const RAD_FIELD_REAL C[4][3] = {{0,0,0},{1,0,0},{0,1,0},{0,0,1}};
    const int FC[4][3] = {{1,2,3},{0,3,2},{0,1,3},{2,1,0}};
    for (int f = 0; f < 4; ++f) {
        // A product Duffy rule resolves the sharp angular variation near a
        // curved boundary much better than a fixed-degree simplex cubature.
        // Average its three cyclic face orderings: the nested w rule already
        // makes the other two vertices exchange-symmetric, so this is fully
        // permutation invariant without evaluating all six permutations.
        for (int lead = 0; lead < 3; ++lead) {
            const RAD_FIELD_REAL* b1=C[FC[f][lead]];
            const RAD_FIELD_REAL* b2=C[FC[f][(lead+1)%3]];
            const RAD_FIELD_REAL* b3=C[FC[f][(lead+2)%3]];
            RAD_FIELD_REAL d1[3],d2[3],d3[3],e21[3],e32[3];
            for (int k=0;k<3;++k){ d1[k]=b1[k]-xi0[k]; d2[k]=b2[k]-xi0[k]; d3[k]=b3[k]-xi0[k];
                                   e21[k]=b2[k]-b1[k]; e32[k]=b3[k]-b2[k]; }
            const RAD_FIELD_REAL cr[3]={d2[1]*d3[2]-d2[2]*d3[1], d2[2]*d3[0]-d2[0]*d3[2],
                                d2[0]*d3[1]-d2[1]*d3[0]};
            const RAD_FIELD_REAL D=d1[0]*cr[0]+d1[1]*cr[1]+d1[2]*cr[2];
            if (std::fabs(D) < RAD_FIELD_RANGE(1e-300, 1e-37f)) continue;
            for (int a=0;a<nq;++a){ const RAD_FIELD_REAL u=gl[a];
                for (int b=0;b<nq;++b){ const RAD_FIELD_REAL v=gl[b];
                    for (int c=0;c<nq;++c){ const RAD_FIELD_REAL w=gl[c];
                        RAD_FIELD_REAL z[3]; for (int k=0;k<3;++k) z[k]=xi0[k]+u*(d1[k]+v*(e21[k]+w*e32[k]));
                        RAD_FIELD_REAL X[3], Jac[3][3]; CurvedTetEval(nodes, z[0], z[1], z[2], X, Jac);
                        const RAD_FIELD_REAL Jv = std::fabs(det3(Jac));
                        const RAD_FIELD_REAL dx=p[0]-X[0], dy=p[1]-X[1], dz=p[2]-X[2];
                        const RAD_FIELD_REAL r=std::sqrt(dx*dx+dy*dy+dz*dz);
                        if (r<RAD_FIELD_RANGE(1e-300, 1e-37f)) continue;
                        const RAD_FIELD_REAL measure = include_measure ? Jv : RAD_FIELD_CONSTANT(1.0);
                        const RAD_FIELD_REAL weight = (gw[a]*gw[b]*gw[c]/RAD_FIELD_CONSTANT(3.0))*(u*u*v*D)*measure;
                        for (int m = 0; m < count; ++m)
                            acc[m] += weight*_ipow(z[0], exponent(m, 0))*_ipow(z[1], exponent(m, 1))
                                            *_ipow(z[2], exponent(m, 2))/r;
                    }}}
        }
    }
}

RAD_FIELD_KERNEL RAD_FIELD_REAL CurvedTetPotential(const RAD_FIELD_REAL nodes[10][3], int e0, int e1, int e2, const RAD_FIELD_REAL p[3],
                          const RAD_FIELD_REAL* gl, const RAD_FIELD_REAL* gw, int nq, bool include_measure)
{
    const int exponents[] = {e0, e1, e2};
    RAD_FIELD_REAL acc = RAD_FIELD_CONSTANT(0.0);
    CurvedTetPotentialMoments(nodes, p, gl, gw, nq, include_measure, 1,
        [&](int, int axis){ return exponents[axis]; }, &acc);
    return acc;
}

// Reference-density integration needs the physical point and no map measure.
RAD_FIELD_KERNEL void CurvedTriMapPoint(const RAD_FIELD_REAL nodes[6][3], RAD_FIELD_REAL xi,
                                       RAD_FIELD_REAL eta, RAD_FIELD_REAL X[3])
{
    CurvedTriEval<false>(nodes, xi, eta, X, nullptr, nullptr);
}

RAD_FIELD_KERNEL void CurvedTetMapPoint(const RAD_FIELD_REAL nodes[10][3], RAD_FIELD_REAL xi,
                                       RAD_FIELD_REAL eta, RAD_FIELD_REAL zeta, RAD_FIELD_REAL X[3])
{
    CurvedTetEval<false>(nodes, xi, eta, zeta, X, nullptr);
}

// ---- OUTER-quadrature helpers for the curved charge Gram: curved physical point X(xi) + curved MEASURE at a
//      reference point (area element for a face, volume element for a cell).  Reuse CurvedTri/TetEval. --------
RAD_FIELD_KERNEL void CurvedTriMapMeasure(const RAD_FIELD_REAL nodes[6][3], RAD_FIELD_REAL xi, RAD_FIELD_REAL eta, RAD_FIELD_REAL X[3], RAD_FIELD_REAL& dA)
{
    RAD_FIELD_REAL Xu[3], Xv[3]; CurvedTriEval(nodes, xi, eta, X, Xu, Xv);
    const RAD_FIELD_REAL cr[3] = {Xu[1]*Xv[2]-Xu[2]*Xv[1], Xu[2]*Xv[0]-Xu[0]*Xv[2], Xu[0]*Xv[1]-Xu[1]*Xv[0]};
    dA = std::sqrt(cr[0]*cr[0]+cr[1]*cr[1]+cr[2]*cr[2]);
}

RAD_FIELD_KERNEL void CurvedTetMapMeasure(const RAD_FIELD_REAL nodes[10][3], RAD_FIELD_REAL xi, RAD_FIELD_REAL eta, RAD_FIELD_REAL zeta, RAD_FIELD_REAL X[3], RAD_FIELD_REAL& dV)
{
    RAD_FIELD_REAL Jac[3][3]; CurvedTetEval(nodes, xi, eta, zeta, X, Jac);
    dV = std::fabs(det3(Jac));
}

#ifndef RAD_FIELD_DEVICE_KERNELS
void CopyFieldFarGauss(RAD_FIELD_REAL* x,RAD_FIELD_REAL* w) {
    const auto& table=FarGauss();
    for(int n=0;n<=FAR_MAX_NODES;++n) for(int i=0;i<FAR_MAX_NODES;++i) {
        // Row zero and unused columns are not read by any kernel.
        x[n*FAR_MAX_NODES+i]=(n>0&&i<n)?table.x[n][i]:RAD_FIELD_CONSTANT(0.0);
        w[n*FAR_MAX_NODES+i]=(n>0&&i<n)?table.w[n][i]:RAD_FIELD_CONSTANT(0.0);
    }
}
#endif
} // namespace rad_hdiv

#undef RAD_FIELD_RANGE
#undef RAD_FIELD_CONSTANT
#undef RAD_FIELD_REAL
