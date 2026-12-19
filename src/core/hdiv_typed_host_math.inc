// Shared arithmetic of tetrahedral, pyramidal and triangular charge hosts, instantiated with the
// production CPU potentials in host controls and the same device potentials in CUDA.
// A host is stored as the Q2 lattice of its map from the unit cube, which is trilinear for every
// type: the cube corners collapse onto the tet (V3 nodes 0, V0 2, V1 6, V2 18), the pyramid
// (V0 0, V1 2, V2 8, V3 6, V4 18) and the triangle (V2 0, V0 2, V1 6). A charge density is a monomial
// of the NGSolve reference coordinates in the reference measure, whose Jacobian cancels the Piola one.
// The order 2 pyramid adds the rational div image x y / (1 - z), coded by a z exponent of -1.
#include "rad_hdiv_quadrature.h"

namespace radia_hdiv_typed {
template<class Density>
RADIA_TYPED_KERNEL inline void HexSourceRulePotential(
    const double* target, const double* source, const double* weights,
    int points, int charges, Density density, double* potential)
{
    for (int q = 0; q < points; ++q) {
        const double dx = target[0] - source[3*q];
        const double dy = target[1] - source[3*q + 1];
        const double dz = target[2] - source[3*q + 2];
        const double radius = std::sqrt(dx*dx + dy*dy + dz*dz);
        if (radius < 1e-300) continue;
        const double weight = weights[q]/radius;
        for (int local = 0; local < charges; ++local)
            potential[local] += weight*density(q, local);
    }
}

RADIA_TYPED_KERNEL inline int HexPolyIdx(int ax, int ay, int az)
{
    const int deg = ax + ay + az;
    int idx = 0;
    for (int k = 0; k < deg; ++k) idx += (k + 1) * (k + 2) / 2;
    for (int a = 0; a < ax; ++a) idx += deg - a + 1;
    idx += ay;
    return idx;
}

RADIA_TYPED_KERNEL inline void HexPolyMulLinear(double* poly, int& deg, const double lin[4], int ncoeff)
{
    double tmp[84] = {};
    for (int total = 0; total <= deg; ++total) {
        for (int ax = 0; ax <= total; ++ax) {
            for (int ay = 0; ay <= total - ax; ++ay) {
                const int az = total - ax - ay;
                const double c = poly[HexPolyIdx(ax, ay, az)];
                if (c == 0.0) continue;
                tmp[HexPolyIdx(ax,     ay,     az    )] += c * lin[0];
                tmp[HexPolyIdx(ax + 1, ay,     az    )] += c * lin[1];
                tmp[HexPolyIdx(ax,     ay + 1, az    )] += c * lin[2];
                tmp[HexPolyIdx(ax,     ay,     az + 1)] += c * lin[3];
            }
        }
    }
    ++deg;
    for (int i = 0; i < ncoeff; ++i) poly[i] = tmp[i];
}

RADIA_TYPED_KERNEL inline double HexDet3(const double J[3][3])
{
    return J[0][0]*(J[1][1]*J[2][2]-J[1][2]*J[2][1]) - J[0][1]*(J[1][0]*J[2][2]-J[1][2]*J[2][0])
         + J[0][2]*(J[1][0]*J[2][1]-J[1][1]*J[2][0]);
}

RADIA_TYPED_KERNEL inline bool HexAffineInverseForms(const double* nd27, double lin[3][4], double& inv_abs_det)
{
    const double* o = &nd27[0];
    const double* px = &nd27[3*2];
    const double* py = &nd27[3*6];
    const double* pz = &nd27[3*18];
    double A[3][3];
    for (int k = 0; k < 3; ++k) {
        A[k][0] = px[k] - o[k];
        A[k][1] = py[k] - o[k];
        A[k][2] = pz[k] - o[k];
    }
    const double det = HexDet3(A);
    double scale = 0.0;
    for (int j = 0; j < 3; ++j) {
        double n2 = 0.0;
        for (int k = 0; k < 3; ++k) n2 += A[k][j] * A[k][j];
        scale = rad_hdiv::ReferenceMax(scale, std::sqrt(n2));
    }
    if (std::fabs(det) < 1e-300 || scale < 1e-300) return false;
    const double tol = 1e-10 * scale + 1e-12;
    for (int iz = 0; iz < 3; ++iz)
        for (int iy = 0; iy < 3; ++iy)
            for (int ix = 0; ix < 3; ++ix) {
                const double xi = 0.5 * ix, eta = 0.5 * iy, zeta = 0.5 * iz;
                const double* p = &nd27[3*(ix + 3*iy + 9*iz)];
                double pred[3];
                for (int k = 0; k < 3; ++k) pred[k] = o[k] + xi*A[k][0] + eta*A[k][1] + zeta*A[k][2];
                const double err = std::sqrt((p[0]-pred[0])*(p[0]-pred[0]) +
                                             (p[1]-pred[1])*(p[1]-pred[1]) +
                                             (p[2]-pred[2])*(p[2]-pred[2]));
                if (err > tol) return false;
            }
    double B[3][3];
    const double id = 1.0 / det;
    B[0][0] =  (A[1][1]*A[2][2] - A[1][2]*A[2][1]) * id;
    B[0][1] = -(A[0][1]*A[2][2] - A[0][2]*A[2][1]) * id;
    B[0][2] =  (A[0][1]*A[1][2] - A[0][2]*A[1][1]) * id;
    B[1][0] = -(A[1][0]*A[2][2] - A[1][2]*A[2][0]) * id;
    B[1][1] =  (A[0][0]*A[2][2] - A[0][2]*A[2][0]) * id;
    B[1][2] = -(A[0][0]*A[1][2] - A[0][2]*A[1][0]) * id;
    B[2][0] =  (A[1][0]*A[2][1] - A[1][1]*A[2][0]) * id;
    B[2][1] = -(A[0][0]*A[2][1] - A[0][1]*A[2][0]) * id;
    B[2][2] =  (A[0][0]*A[1][1] - A[0][1]*A[1][0]) * id;
    for (int q = 0; q < 3; ++q) {
        lin[q][0] = -(B[q][0]*o[0] + B[q][1]*o[1] + B[q][2]*o[2]);
        lin[q][1] = B[q][0];
        lin[q][2] = B[q][1];
        lin[q][3] = B[q][2];
    }
    inv_abs_det = 1.0 / std::fabs(det);
    return true;
}

RADIA_TYPED_KERNEL inline bool QuadAffineInverseForms(const double* nd9, double lin[2][4], double& inv_surface_jac)
{
    const double* o = &nd9[0];
    const double* pu = &nd9[6];
    const double* pv = &nd9[18];
    double a[3], b[3];
    for (int k = 0; k < 3; ++k) { a[k] = pu[k] - o[k]; b[k] = pv[k] - o[k]; }
    const double aa = a[0]*a[0] + a[1]*a[1] + a[2]*a[2];
    const double ab = a[0]*b[0] + a[1]*b[1] + a[2]*b[2];
    const double bb = b[0]*b[0] + b[1]*b[1] + b[2]*b[2];
    const double det = aa*bb - ab*ab;
    if (det <= 1e-300) return false;
    const double scale = rad_hdiv::ReferenceMax(std::sqrt(aa), std::sqrt(bb));
    const double tol = 1e-10*scale + 1e-12;
    for (int j = 0; j < 3; ++j)
        for (int i = 0; i < 3; ++i) {
            const double u = 0.5*i, v = 0.5*j;
            const double* q = &nd9[3*(i + 3*j)];
            const double dx = q[0] - (o[0] + u*a[0] + v*b[0]);
            const double dy = q[1] - (o[1] + u*a[1] + v*b[1]);
            const double dz = q[2] - (o[2] + u*a[2] + v*b[2]);
            if (dx*dx + dy*dy + dz*dz > tol*tol) return false;
        }
    const double i00 = bb/det, i01 = -ab/det, i11 = aa/det;
    for (int k = 0; k < 3; ++k) {
        lin[0][k+1] = i00*a[k] + i01*b[k];
        lin[1][k+1] = i01*a[k] + i11*b[k];
    }
    lin[0][0] = -(lin[0][1]*o[0] + lin[0][2]*o[1] + lin[0][3]*o[2]);
    lin[1][0] = -(lin[1][1]*o[0] + lin[1][2]*o[1] + lin[1][3]*o[2]);
    inv_surface_jac = 1.0/std::sqrt(det);
    return true;
}

enum HostType {hexHost=0,quadHost=1,tetHost=2,triHost=3,pyramidHost=4};
// The math headers of the three compilers of this source declare isfinite differently; false for NaN and infinities.
RADIA_TYPED_KERNEL inline bool finiteValue(double v){return fabs(v)<=1.7976931348623157e308;}
RADIA_TYPED_KERNEL inline void HexAxisLengths(const double* nodes, int dimension,
                                             double& shortest, double& longest)
{
    const int corners[3] = {2, 6, 18};
    shortest = 1e300;
    longest = 0.;
    for (int axis = 0; axis < dimension; ++axis) {
        const double* p = nodes + 3*corners[axis];
        const double dx = p[0]-nodes[0], dy = p[1]-nodes[1], dz = p[2]-nodes[2];
        const double length = std::sqrt(dx*dx + dy*dy + dz*dz);
        if (length < shortest) shortest = length;
        if (length > longest) longest = length;
    }
}

template<class Map>
RADIA_TYPED_KERNEL inline double HexPairAnisotropy(
    const double* target, int targetDim, const double* source, int sourceDim, bool touching, Map image)
{
    double loT, hiT, loS, hiS;
    HexAxisLengths(target,targetDim,loT,hiT);
    HexAxisLengths(source,sourceDim,loS,hiS);
    double ratio = (loT > 0. && loS > 0.) ? rad_hdiv::ReferenceMax(hiT/loT,hiS/loS) : 1e300;
    if (touching) return ratio;
    const int nt = targetDim == 3 ? 27 : 9, ns = sourceDim == 3 ? 27 : 9;
    double gap2 = 1e300;
    for (int j = 0; j < ns; ++j) {
        double mapped[3];
        image(source+3*j,mapped);
        for (int i = 0; i < nt; ++i) {
            const double dx=target[3*i]-mapped[0], dy=target[3*i+1]-mapped[1], dz=target[3*i+2]-mapped[2];
            const double distance2=dx*dx+dy*dy+dz*dz;
            if(distance2<gap2)gap2=distance2;
        }
    }
    const double gap=std::sqrt(gap2), extent=rad_hdiv::ReferenceMax(hiT,hiS);
    return rad_hdiv::ReferenceMax(ratio,gap>0.?extent/gap:1e300);
}
RADIA_TYPED_KERNEL inline double HexSquaredGap(const double* point,const double* center)
{
    const double x=point[0]-center[0],y=point[1]-center[1],z=point[2]-center[2];
    return x*x+y*y+z*z;
}

RADIA_TYPED_KERNEL inline bool HexCompositeSourceIsSmooth(
    const double* point,const double* center,double radius,double farInnerFactor)
{
    return std::sqrt(HexSquaredGap(point,center))>1.5*farInnerFactor*radius;
}

RADIA_TYPED_KERNEL inline bool HexCompositeFaceUsesCone(
    const double* point,const double* closest,double radius)
{
    const double threshold=.25*radius;
    return HexSquaredGap(point,closest)<=threshold*threshold;
}
template<class HexPoint,class QuadPoint,class Monomial>
RADIA_TYPED_KERNEL inline void HexRadialPotential(
    bool cell,const double* nodes,const double* p,const double* reference,
    const double* points,const double* weights,int nq,int nS,double* inn,
    HexPoint hexPoint,QuadPoint quadPoint,Monomial monomial)
{
    if (cell) {
        // Each (fixed axis, side) is one complete square face.  The cone map
        // y = x0 + r*(face(a,b)-x0) has reference Jacobian
        // r^2 * |(face-x0).(dface/da x dface/db)|.  Its six cones tile the
        // cube for every interior x0, including limiting points on a face.
        for (int fixed_axis = 0; fixed_axis < 3; ++fixed_axis) {
            const int axis_a = (fixed_axis + 1) % 3;
            const int axis_b = (fixed_axis + 2) % 3;
            for (int side = 0; side < 2; ++side) {
                const double face_distance = std::fabs((double)side - reference[fixed_axis]);
                if (face_distance < 1e-300) continue;
                for (int ia = 0; ia < nq; ++ia) {
                    for (int ib = 0; ib < nq; ++ib) {
                        double face[3] = {0.0, 0.0, 0.0};
                        face[fixed_axis] = (double)side;
                        face[axis_a] = points[ia];
                        face[axis_b] = points[ib];
                        for (int ir = 0; ir < nq; ++ir) {
                            const double radius_parameter = points[ir];
                            double source_reference[3];
                            for (int axis = 0; axis < 3; ++axis)
                                source_reference[axis] = reference[axis]
                                    + radius_parameter*(face[axis]-reference[axis]);
                            double source[3];
                            hexPoint(nodes, source_reference, source);
                            const double dx = p[0]-source[0];
                            const double dy = p[1]-source[1];
                            const double dz = p[2]-source[2];
                            const double physical_radius = std::sqrt(dx*dx + dy*dy + dz*dz);
                            if (physical_radius < 1e-300) continue;
                            const double weight = weights[ia]*weights[ib]*weights[ir]
                                *radius_parameter*radius_parameter*face_distance
                                /physical_radius;
                            for (int local = 0; local < nS; ++local)
                                inn[local] += weight*monomial(local, source_reference);
                        }
                    }
                }
            }
        }
        return;
    }

    // The analogous square rule uses the four complete edges.  Parameterize
    // every edge in ascending free coordinate; abs(cross) makes orientation
    // immaterial while the four triangular fans exactly tile the square.
    for (int fixed_axis = 0; fixed_axis < 2; ++fixed_axis) {
        const int free_axis = 1-fixed_axis;
        for (int side = 0; side < 2; ++side) {
            for (int it = 0; it < nq; ++it) {
                double edge[2] = {0.0, 0.0};
                edge[fixed_axis] = (double)side;
                edge[free_axis] = points[it];
                const double tangent[2] = {
                    free_axis == 0 ? 1.0 : 0.0,
                    free_axis == 1 ? 1.0 : 0.0};
                const double edge_vector[2] = {
                    edge[0]-reference[0], edge[1]-reference[1]};
                const double signed_area = std::fabs(
                    edge_vector[0]*tangent[1]-edge_vector[1]*tangent[0]);
                if (signed_area < 1e-300) continue;
                for (int ir = 0; ir < nq; ++ir) {
                    const double radius_parameter = points[ir];
                    const double source_reference[2] = {
                        reference[0] + radius_parameter*edge_vector[0],
                        reference[1] + radius_parameter*edge_vector[1]};
                    double source[3];
                    quadPoint(nodes, source_reference, source);
                    const double dx = p[0]-source[0];
                    const double dy = p[1]-source[1];
                    const double dz = p[2]-source[2];
                    const double physical_radius = std::sqrt(dx*dx + dy*dy + dz*dz);
                    if (physical_radius < 1e-300) continue;
                    const double weight = weights[it]*weights[ir]
                        *radius_parameter*signed_area/physical_radius;
                    const double source_reference_3d[3] = {
                        source_reference[0], source_reference[1], 0.0};
                    for (int local = 0; local < nS; ++local)
                        inn[local] += weight*monomial(local, source_reference_3d);
                }
            }
        }
    }
}

template<class HexPoint,class QuadPoint,class HexTangent,class QuadTangent,class Monomial>
RADIA_TYPED_KERNEL inline void HexConeFanPotential(
    bool cell,const double* nodes,const double* p,const double* reference,
    const double* gla,const double* gwa,int nqa,const double* glr,const double* gwr,int nqr,
    int nS,double* inn,double* tn,double* tw,double* sn,double* sw,double* rn,double* rw,
    HexPoint hexPoint,QuadPoint quadPoint,HexTangent hexTangent,QuadTangent quadTangent,Monomial monomial)
{
    // Apex geometry: the physical apex, its distance d to the target and the reference-to-physical
    // tangent map at the apex (the per-direction scales of the substitutions).
    double apex[3];
    double J[3][3] = {{0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}};
    double T[3][2] = {{0.0, 0.0}, {0.0, 0.0}, {0.0, 0.0}};
    if (cell) {
        hexTangent(nodes, reference, apex, J);
    } else {
        const double uv[2] = {reference[0], reference[1]};
        quadTangent(nodes, uv, apex, T);
    }
    const double dpx = p[0]-apex[0], dpy = p[1]-apex[1], dpz = p[2]-apex[2];
    const double d = std::sqrt(dpx*dpx + dpy*dpy + dpz*dpz);

    auto dot3 = [](const double* a, const double* b) { return a[0]*b[0] + a[1]*b[1] + a[2]*b[2]; };
    auto norm3 = [&](const double* v) { return std::sqrt(dot3(v, v)); };

    auto one_sided = [&](double b, double* xn, double* xw) {
        return rad_hdiv::SinhOneSided(glr, gwr, nqr, b, xn, xw);
    };
    auto two_sided = [&](double t0, double b, double* xn, double* xw) {
        return rad_hdiv::SinhTwoSided(glr, gwr, nqr,
                                      gla, gwa, nqa, t0, b, xn, xw);
    };

    if (cell) {
        // Six face cones from the apex x0: y = x0 + r (F(a,b) - x0), reference Jacobian r^2 fd da db.
        // The face integral is a four-fan polar rule around the apex's physical foot c0 on the face
        // (the (a,b) integrand peaks there like fd/|J(F - x0)| once the ray integral is done), each fan
        // ray with the sinh substitution on its radius rho (width = the apex-to-foot distance combined
        // with d) and on the edge parameter t (width = the foot-to-edge distance combined with d).
        for (int fixed_axis = 0; fixed_axis < 3; ++fixed_axis) {
            const int axis_a = (fixed_axis + 1) % 3;
            const int axis_b = (fixed_axis + 2) % 3;
            for (int side = 0; side < 2; ++side) {
                const double nsgn = (double)side - reference[fixed_axis];
                const double fd = std::fabs(nsgn);
                if (fd < 1e-300) continue;
                double N3[3], A[3], B[3];
                for (int k = 0; k < 3; ++k) {
                    N3[k] = J[k][fixed_axis]*nsgn;    // apex -> face foot along the reference normal
                    A[k] = J[k][axis_a];              // physical face basis
                    B[k] = J[k][axis_b];
                }
                const double a0 = reference[axis_a], b0 = reference[axis_b];
                const double AA = dot3(A, A), AB = dot3(A, B), BB = dot3(B, B);
                const double AN = dot3(A, N3), BN = dot3(B, N3);
                const double det = AA*BB - AB*AB;
                double ca = a0, cb = b0;
                if (det > 1e-24*AA*BB) {
                    ca = rad_hdiv::ClampReference(a0 - (BB*AN - AB*BN)/det);
                    cb = rad_hdiv::ClampReference(b0 - (AA*BN - AB*AN)/det);
                }
                double G0[3];
                for (int k = 0; k < 3; ++k) G0[k] = N3[k] + (ca-a0)*A[k] + (cb-b0)*B[k];
                const double peak = std::sqrt(dot3(G0, G0) + d*d);
                for (int fixed2 = 0; fixed2 < 2; ++fixed2) {
                    for (int side2 = 0; side2 < 2; ++side2) {
                        const double c_fixed = fixed2 == 0 ? ca : cb;
                        const double c_free = fixed2 == 0 ? cb : ca;
                        const double s2 = std::fabs((double)side2 - c_fixed);
                        if (s2 < 1e-300) continue;
                        const double* Efix = fixed2 == 0 ? A : B;
                        const double* Efree = fixed2 == 0 ? B : A;
                        double Gedge[3];
                        for (int k = 0; k < 3; ++k) Gedge[k] = G0[k] + ((double)side2 - c_fixed)*Efix[k];
                        const double EE = dot3(Efree, Efree);
                        double t0 = c_free;
                        if (EE > 0.0) t0 = rad_hdiv::ClampReference(c_free - dot3(Gedge, Efree)/EE);
                        double R[3];
                        for (int k = 0; k < 3; ++k) R[k] = Gedge[k] + (t0 - c_free)*Efree[k];
                        const double bt = EE > 0.0 ? std::sqrt(dot3(R, R) + d*d)/std::sqrt(EE) : 0.0;
                        const int nt = two_sided(t0, bt, tn, tw);
                        for (int it = 0; it < nt; ++it) {
                            const double t = tn[it];
                            const double wa = fixed2 == 0 ? (double)side2 - ca : t - ca;
                            const double wb = fixed2 == 0 ? t - cb : (double)side2 - cb;
                            double JW[3];
                            for (int k = 0; k < 3; ++k) JW[k] = wa*A[k] + wb*B[k];
                            const double jw = norm3(JW);
                            const int ns = one_sided(jw > 0.0 ? peak/jw : 0.0, sn, sw);
                            for (int is = 0; is < ns; ++is) {
                                const double rho = sn[is];
                                const double wrho = tw[it]*sw[is]*rho*s2;
                                const double a = ca + rho*wa, b = cb + rho*wb;
                                double ray[3];
                                ray[fixed_axis] = nsgn;
                                ray[axis_a] = a - a0;
                                ray[axis_b] = b - b0;
                                double v[3];
                                for (int k = 0; k < 3; ++k) v[k] = N3[k] + (a-a0)*A[k] + (b-b0)*B[k];
                                const double vn = norm3(v);
                                const int nr = one_sided(vn > 0.0 && d > 0.0 ? d/vn : 0.0, rn, rw);
                                for (int ir = 0; ir < nr; ++ir) {
                                    const double r = rn[ir];
                                    double y[3];
                                    for (int axis = 0; axis < 3; ++axis) y[axis] = reference[axis] + r*ray[axis];
                                    double X[3];
                                    hexPoint(nodes, y, X);
                                    const double dx = p[0]-X[0], dy = p[1]-X[1], dz = p[2]-X[2];
                                    const double pr = std::sqrt(dx*dx + dy*dy + dz*dz);
                                    if (pr < 1e-300) continue;
                                    const double weight = wrho*rw[ir]*r*r*fd/pr;
                                    for (int local = 0; local < nS; ++local)
                                        inn[local] += weight*monomial(local, y);
                                }
                            }
                        }
                    }
                }
            }
        }
        return;
    }

    // Face host: four edge fans from the apex u0 (the singular point itself), reference Jacobian rho s2,
    // with the sinh substitution on the fan radius (width d/|J w|, the near-singular peak of a touching
    // pair) and on the edge parameter (width = the apex-to-edge distance combined with d).
    const double u0[2] = {reference[0], reference[1]};
    for (int fixed2 = 0; fixed2 < 2; ++fixed2) {
        const int free2 = 1 - fixed2;
        for (int side2 = 0; side2 < 2; ++side2) {
            const double s2 = std::fabs((double)side2 - u0[fixed2]);
            if (s2 < 1e-300) continue;
            double Efix[3], Efree[3];
            for (int k = 0; k < 3; ++k) { Efix[k] = T[k][fixed2]; Efree[k] = T[k][free2]; }
            double Gedge[3];
            for (int k = 0; k < 3; ++k) Gedge[k] = ((double)side2 - u0[fixed2])*Efix[k];
            const double EE = dot3(Efree, Efree);
            double t0 = u0[free2];
            if (EE > 0.0) t0 = rad_hdiv::ClampReference(u0[free2] - dot3(Gedge, Efree)/EE);
            double R[3];
            for (int k = 0; k < 3; ++k) R[k] = Gedge[k] + (t0 - u0[free2])*Efree[k];
            const double bt = EE > 0.0 ? std::sqrt(dot3(R, R) + d*d)/std::sqrt(EE) : 0.0;
            const int nt = two_sided(t0, bt, tn, tw);
            for (int it = 0; it < nt; ++it) {
                const double t = tn[it];
                double w2[2];
                w2[fixed2] = (double)side2 - u0[fixed2];
                w2[free2] = t - u0[free2];
                double Jw[3];
                for (int k = 0; k < 3; ++k) Jw[k] = w2[0]*T[k][0] + w2[1]*T[k][1];
                const double jw = norm3(Jw);
                const int ns = one_sided(jw > 0.0 && d > 0.0 ? d/jw : 0.0, sn, sw);
                for (int is = 0; is < ns; ++is) {
                    const double rho = sn[is];
                    const double uv[2] = {u0[0] + rho*w2[0], u0[1] + rho*w2[1]};
                    double X[3];
                    quadPoint(nodes, uv, X);
                    const double dx = p[0]-X[0], dy = p[1]-X[1], dz = p[2]-X[2];
                    const double pr = std::sqrt(dx*dx + dy*dy + dz*dz);
                    if (pr < 1e-300) continue;
                    const double weight = tw[it]*sw[is]*rho*s2/pr;
                    const double y3[3] = {uv[0], uv[1], 0.0};
                    for (int local = 0; local < nS; ++local)
                        inn[local] += weight*monomial(local, y3);
                }
            }
        }
    }
}

RADIA_TYPED_KERNEL inline double CartesianPitch(const double* nodes, int dimension,
                                              double tolerance)
{
    double pitch = 0.0;
    unsigned axes = 0;
    for (int edge = 0, stride = 2; edge < dimension; ++edge, stride *= 3) {
        int axis = -1;
        double length = 0.0;
        for (int k = 0; k < 3; ++k) {
            const double delta = fabs(nodes[3 * stride + k] - nodes[k]);
            if (delta <= tolerance) continue;
            if (axis >= 0) return 0.0;
            axis = k;
            length = delta;
        }
        if (axis < 0 || (axes & (1u << axis)) || length <= 1024.0 * tolerance)
            return 0.0;
        axes |= 1u << axis;
        if (edge == 0) pitch = length;
        else if (fabs(length - pitch) > tolerance) return 0.0;
    }
    return pitch;
}

// An adjacency can contain at most the 27 nodes of one complete Q2 cell.
template<class Image>
RADIA_TYPED_KERNEL inline int HexMatchingNodes(
    const double* target, int targetCount, const double* source, int sourceCount,
    double radiusSum, Image image, unsigned char* targetPairs = nullptr,
    unsigned char* sourcePairs = nullptr)
{
    const double tolerance = 1e-9*radiusSum + 1e-14;
    int count = 0;
    for (int j = 0; j < sourceCount; ++j) {
        double node[3];
        image(source + 3*j, node);
        for (int i = 0; i < targetCount; ++i) {
            const double dx = node[0] - target[3*i];
            const double dy = node[1] - target[3*i + 1];
            const double dz = node[2] - target[3*i + 2];
            if (dx*dx + dy*dy + dz*dz <= tolerance*tolerance) {
                if (!targetPairs) return 1;
                if (count == 27) return 28;
                targetPairs[count] = static_cast<unsigned char>(i);
                sourcePairs[count++] = static_cast<unsigned char>(j);
            }
        }
    }
    return count;
}

RADIA_TYPED_KERNEL inline bool HexTouchCandidate(double separation, double radiusSum)
{
    return !(separation > 1.05*radiusSum + 1e-12);
}

struct HexAdjacency {
    int entity_dim;
    int permT[3], flipT[3];
    int permS[3], flipS[3];
};

template<class Image>
RADIA_TYPED_KERNEL inline HexAdjacency FindHexAdjacency(
    const double* ndT, int dT, const double* ndS, int dS, double radiusSum, Image image)
{
    HexAdjacency adj{-1, {0, 1, 2}, {0, 0, 0}, {0, 1, 2}, {0, 0, 0}};
    unsigned char targetPairs[27], sourcePairs[27];
    const int count = HexMatchingNodes(ndT, dT == 3 ? 27 : 9, ndS, dS == 3 ? 27 : 9,
                                       radiusSum, image, targetPairs, sourcePairs);
    const int nT = (kindT == 0) ? 27 : 9, nS = (kindS == 0) ? 27 : 9;
    const double radius_sum = m_size[tgtG[0]] + m_size[srcG[0]];
    const double tol = 1e-9*radius_sum + 1e-14;
    std::vector<std::pair<int, int>> pairs;
    for (int j = 0; j < nS; ++j) {
        double image_node[3];
        ImageApplyVector(img, &ndS[3*j], image_node);
        for (int i = 0; i < nT; ++i) {
            const double ex = image_node[0] - ndT[3*i], ey = image_node[1] - ndT[3*i + 1],
                         ez = image_node[2] - ndT[3*i + 2];
            if (ex*ex + ey*ey + ez*ez <= tol*tol) pairs.emplace_back(i, j);
        }
    }
    if (count == 0) return adj;
    int e;
    if (count == 1) e = 0;
    else if (count == 3) e = 1;
    else if (count == 9) e = 2;
    else if (count == 27 && dT == 3 && dS == 3) e = 3;
    else {
        // A NON-CONFORMING contact (a hanging node: one host's edge midpoint on another host's corner,
        // ESRF #6 has 832 such pairs at its 2:1 transitions; or a partial face overlap).  No canonical
        // frames exist for a partial entity, so the pair is reported as entity_dim -2 and the dispatch
        // keeps it on the graded near family; the count is published in the stats.
        adj.entity_dim = -2;
        return adj;
    }
    auto ref_of = [](int dim, int node, double* z) {
        if (dim == 3) { z[0] = 0.5*(node % 3); z[1] = 0.5*((node/3) % 3); z[2] = 0.5*(node/9); }
        else          { z[0] = 0.5*(node % 3); z[1] = 0.5*(node/3);       z[2] = 0.0; }
    };
    const int perms3[6][3] = {{0,1,2},{0,2,1},{1,0,2},{1,2,0},{2,0,1},{2,1,0}};
    const int perms2[2][3] = {{0,1,2},{1,0,2}};
    auto apply = [](int dim, const int* perm, const int* flip, const double* ref, double* zeta) {
        for (int k = 0; k < dim; ++k) zeta[k] = flip[k] ? 1.0 - ref[perm[k]] : ref[perm[k]];
    };
    const int nperT = dT == 3 ? 6 : 2, nperS = dS == 3 ? 6 : 2;
    const int nflipT = 1 << dT, nflipS = 1 << dS;
    const double eps = 1e-12;
    for (int pT = 0; pT < nperT; ++pT) {
        const int* permT = dT == 3 ? perms3[pT] : perms2[pT];
        for (int fT = 0; fT < nflipT; ++fT) {
            int flipT[3] = {(fT >> 0) & 1, (fT >> 1) & 1, (fT >> 2) & 1};
            bool okT = true;
            for (int pair = 0; pair < count; ++pair) {
                double ref[3], zeta[3];
                ref_of(dT, targetPairs[pair], ref);
                apply(dT, permT, flipT, ref, zeta);
                for (int k = e; k < dT && okT; ++k) okT = fabs(zeta[k] - 1.0) < eps;
                if (!okT) break;
            }
            if (!okT) continue;
            for (int pS = 0; pS < nperS; ++pS) {
                const int* permS = dS == 3 ? perms3[pS] : perms2[pS];
                for (int fS = 0; fS < nflipS; ++fS) {
                    int flipS[3] = {(fS >> 0) & 1, (fS >> 1) & 1, (fS >> 2) & 1};
                    bool ok = true;
                    for (int pair = 0; pair < count; ++pair) {
                        double refT[3], zT[3], refS[3], zS[3];
                        ref_of(dT, targetPairs[pair], refT);  apply(dT, permT, flipT, refT, zT);
                        ref_of(dS, sourcePairs[pair], refS); apply(dS, permS, flipS, refS, zS);
                        for (int k = e; k < dS && ok; ++k) ok = fabs(zS[k]) < eps;
                        for (int k = 0; k < e && ok; ++k) ok = fabs(zT[k] - zS[k]) < eps;
                        if (!ok) break;
                    }
                    if (!ok) continue;
                    adj.entity_dim = e;
                    for (int k = 0; k < 3; ++k) {
                        adj.permT[k] = permT[k]; adj.flipT[k] = flipT[k];
                        adj.permS[k] = permS[k]; adj.flipS[k] = flipS[k];
                    }
                    return adj;
                }
            }
        }
    }
    // A coincidence count of a conforming entity whose nodes are not that entity of both hosts (a
    // hanging node on an edge midpoint or face centre, a partial edge overlap with 3 nodes): another
    // non-conforming contact, kept on the graded near family and counted like the others.
    adj.entity_dim = -2;
    return adj;
}


struct HexDuffyDomain {
    int dominant;
    double sign;
    double relativeSign[3];
    int variants;
};

RADIA_TYPED_KERNEL inline int HexDuffySignSets(int entityDimension)
{
    return 1 << (entityDimension > 1 ? entityDimension - 1 : 0);
}

RADIA_TYPED_KERNEL inline HexDuffyDomain HexDuffySubdomain(int entityDimension, int subdomain)
{
    const int nrel = entityDimension;
    const int nsignsets = HexDuffySignSets(nrel);
    const int selected = subdomain / nsignsets, signset = subdomain % nsignsets;
    HexDuffyDomain domain{nrel + (selected - 2*nrel), 1.0, {1.0, 1.0, 1.0}, 1};
    if (selected < 2*nrel) {
        domain.dominant = selected/2;
        domain.sign = selected % 2 == 0 ? 1.0 : -1.0;
    }
    int bit = 0;
    for (int c = 0; c < nrel; ++c) {
        if (c == domain.dominant) continue;
        if (bit < nrel - 1) domain.relativeSign[c] = (signset >> bit) & 1 ? -1.0 : 1.0;
        ++bit;
    }
    if (domain.dominant >= nrel && nrel > 0) domain.variants = 2;
    return domain;
}

template<class Adjacency>
RADIA_TYPED_KERNEL inline double HexDuffyPoint(
    int dT, int dS, const Adjacency& adj, const HexDuffyDomain& domain, const int* idx,
    const double* nodes, const double* weights, const double* radialNodes, const double* radialWeights,
    double* xi, double* eta)
{
    const int e = adj.entity_dim;
    const int nrel = e, ntrT = dT-e, ntrS = dS-e, kcone = nrel+ntrT+ntrS;
    double cone[6];
    const double wv = radialNodes[idx[0]];
    double weight = radialWeights[idx[0]];
    int yi = 1;
    for (int c = 0; c < kcone; ++c) {
        if (c == domain.dominant) { cone[c] = domain.sign*wv; continue; }
        const double g = nodes[idx[yi]];
        weight *= weights[idx[yi]];
        ++yi;
        if (c < nrel) { cone[c] = domain.relativeSign[c]*wv*g; }
        else          { cone[c] = wv*g; }
    }
    for (int c = 1; c < kcone; ++c) weight *= wv;          // Duffy Jacobian w^(kcone-1)
    double zetaT[3] = {0.0, 0.0, 0.0}, zetaS[3] = {0.0, 0.0, 0.0};
    for (int i = 0; i < nrel; ++i) {
        const double u = cone[i];
        const double lo = u < 0.0 ? -u : 0.0;
        const double upper = 1.0 - u;
        const double hi = upper < 1.0 ? upper : 1.0;
        const double g = nodes[idx[yi]];
        weight *= weights[idx[yi]]*(hi - lo);
        ++yi;
        const double f = lo + g*(hi - lo);
        zetaT[i] = f; zetaS[i] = f + u;
    }
    for (int j = 0; j < ntrT; ++j) zetaT[e + j] = 1.0 - cone[nrel + j];
    for (int j = 0; j < ntrS; ++j) zetaS[e + j] = cone[nrel + ntrT + j];
    for (int k = 0; k < 3; ++k) { xi[k] = 0.0; eta[k] = 0.0; }
    for (int k = 0; k < dT; ++k) xi[adj.permT[k]] = adj.flipT[k] ? 1.0 - zetaT[k] : zetaT[k];
    for (int k = 0; k < dS; ++k) eta[adj.permS[k]] = adj.flipS[k] ? 1.0 - zetaS[k] : zetaS[k];
    return weight;
}

// The caller supplies affine Cartesian candidates only for the direct HEX
// term. A tie selects the closed near band, including rounding in the stored
// coordinates, centroid subtraction, and Euclidean norm.
RADIA_TYPED_KERNEL inline bool InHexNearBand(
    double separation, double limit, const double* target, int targetDimension,
    const double* source, int sourceDimension)
{
    if (separation <= limit) return true;
    if (!target || !source || !(limit > 0.0)) return false;

    double scale = limit;
    const int lastTarget = targetDimension == 3 ? 26 : 8;
    const int lastSource = sourceDimension == 3 ? 26 : 8;
    for (int k = 0; k < 3; ++k) {
        scale = fmax(scale, fabs(target[k]));
        scale = fmax(scale, fabs(target[3 * lastTarget + k]));
        scale = fmax(scale, fabs(source[k]));
        scale = fmax(scale, fabs(source[3 * lastSource + k]));
    }
    const double uncertainty = 32.0 * 0x1.0p-52 * scale;
    if (separation - limit > uncertainty) return false;
    const double a = CartesianPitch(target, targetDimension, uncertainty);
    const double b = CartesianPitch(source, sourceDimension, uncertainty);
    return a > 0.0 && b > 0.0 && fabs(a - b) <= uncertainty;
}

// Polynomial coefficients of a typed source: a tet or pyramid charge has degree <= 1, a triangle charge <= 2.
constexpr int cellPolynomials=4,facePolynomials=10,polynomialSlots=10;
// Reference point y at cube point c; returns the Jacobian of the collapse.
RADIA_TYPED_KERNEL inline double collapse(int type,const double* c,double* y){
    if(type==tetHost){const double a=1.0-c[1],b=1.0-c[2];y[0]=c[0]*a*b;y[1]=c[1]*b;y[2]=c[2];return a*b*b;}
    if(type==pyramidHost){const double b=1.0-c[2];y[0]=c[0]*b;y[1]=c[1]*b;y[2]=c[2];return b*b;}
    if(type==triHost){const double a=1.0-c[1];y[0]=c[0]*a;y[1]=c[1];y[2]=0.0;return a;}
    y[0]=c[0];y[1]=c[1];y[2]=c[2];return 1.0;
}
RADIA_TYPED_KERNEL inline double monomial(const int* e,const double* y){
    double v=1.0;
    for(int k=0;k<2;++k)for(int i=0;i<e[k];++i)v*=y[k];
    if(e[2]<0){const double top=1.0-y[2];return top>1e-300?v/top:0.0;}
    for(int i=0;i<e[2];++i)v*=y[2];
    return v;
}
// Density of one charge per unit cube measure.
RADIA_TYPED_KERNEL inline double density(int type,const int* e,const double* c){
    double y[3];const double det=collapse(type,c,y);return det*monomial(e,y);
}
RADIA_TYPED_KERNEL inline bool isCell(int type){return type==hexHost||type==tetHost||type==pyramidHost;}
// A pair of two hosts integrates one direction: the cheapest inner source, otherwise the lower host (cells before
// faces) as the target, so that both orders of a pair take the same block.
RADIA_TYPED_KERNEL inline int sourceCost(int type){return type==triHost?0:type==tetHost?1:type==pyramidHost?2:type==quadHost?3:4;}
RADIA_TYPED_KERNEL inline bool lowerHostIsSource(int typeLower,int typeUpper){return sourceCost(typeLower)<sourceCost(typeUpper);}
RADIA_TYPED_KERNEL inline int polyIndex(int ax,int ay,int az){
    const int deg=ax+ay+az;int idx=0;
    for(int k=0;k<deg;++k)idx+=(k+1)*(k+2)/2;
    for(int a=0;a<ax;++a)idx+=deg-a+1;
    return idx+ay;
}
RADIA_TYPED_KERNEL inline void polyTimesLinear(double* poly,int& deg,const double lin[4],int ncoeff){
    double next[polynomialSlots];
    for(int i=0;i<polynomialSlots;++i)next[i]=0.0;
    for(int total=0;total<=deg;++total)for(int ax=0;ax<=total;++ax)for(int ay=0;ay<=total-ax;++ay){
        const int az=total-ax-ay;const double c=poly[polyIndex(ax,ay,az)];if(c==0.0)continue;
        next[polyIndex(ax,ay,az)]+=c*lin[0];next[polyIndex(ax+1,ay,az)]+=c*lin[1];
        next[polyIndex(ax,ay+1,az)]+=c*lin[2];next[polyIndex(ax,ay,az+1)]+=c*lin[3];
    }
    ++deg;for(int i=0;i<ncoeff;++i)poly[i]=next[i];
}
RADIA_TYPED_KERNEL inline double norm3(const double* a){return sqrt(a[0]*a[0]+a[1]*a[1]+a[2]*a[2]);}
// Whether a tet, triangle or pyramid map is affine in the reference coordinates; if so the inverse
// linear forms about the origin, a reference point inside the host and the reference-measure scale.
RADIA_TYPED_KERNEL inline bool affineForms(int type,const double* nd,double lin[3][4],double& scaleInv){
    const double* o=nd;const double* px=nd+6;const double* py=nd+18;
    if(type==triHost){
        double a[3],b[3];for(int k=0;k<3;++k){a[k]=px[k]-o[k];b[k]=py[k]-o[k];}
        const double aa=a[0]*a[0]+a[1]*a[1]+a[2]*a[2],ab=a[0]*b[0]+a[1]*b[1]+a[2]*b[2],bb=b[0]*b[0]+b[1]*b[1]+b[2]*b[2],det=aa*bb-ab*ab;
        if(!(det>1e-300))return false;
        const double i00=bb/det,i01=-ab/det,i11=aa/det;
        for(int k=0;k<3;++k){lin[0][k+1]=i00*a[k]+i01*b[k];lin[1][k+1]=i01*a[k]+i11*b[k];lin[2][k+1]=0.0;}
        for(int f=0;f<3;++f)lin[f][0]=-(lin[f][1]*o[0]+lin[f][2]*o[1]+lin[f][3]*o[2]);
        scaleInv=1.0/sqrt(det);
        return true;
    }
    const double* pz=nd+54;double A[3][3];
    for(int k=0;k<3;++k){A[k][0]=px[k]-o[k];A[k][1]=py[k]-o[k];A[k][2]=pz[k]-o[k];}
    const double det=A[0][0]*(A[1][1]*A[2][2]-A[1][2]*A[2][1])-A[0][1]*(A[1][0]*A[2][2]-A[1][2]*A[2][0])+A[0][2]*(A[1][0]*A[2][1]-A[1][1]*A[2][0]);
    if(fabs(det)<1e-300)return false;
    if(type==pyramidHost){
        const double* top=nd+24;double scale=0.0,gap=0.0;
        for(int k=0;k<3;++k){const double v=top[k]-px[k]-py[k]+o[k];gap+=v*v;}
        for(int j=0;j<3;++j){const double column[3]={A[0][j],A[1][j],A[2][j]};scale=fmax(scale,norm3(column));}
        if(sqrt(gap)>1e-10*scale+1e-12)return false;
    }
    const double id=1.0/det;double B[3][3];
    B[0][0]=(A[1][1]*A[2][2]-A[1][2]*A[2][1])*id;B[0][1]=-(A[0][1]*A[2][2]-A[0][2]*A[2][1])*id;B[0][2]=(A[0][1]*A[1][2]-A[0][2]*A[1][1])*id;
    B[1][0]=-(A[1][0]*A[2][2]-A[1][2]*A[2][0])*id;B[1][1]=(A[0][0]*A[2][2]-A[0][2]*A[2][0])*id;B[1][2]=-(A[0][0]*A[1][2]-A[0][2]*A[1][0])*id;
    B[2][0]=(A[1][0]*A[2][1]-A[1][1]*A[2][0])*id;B[2][1]=-(A[0][0]*A[2][1]-A[0][1]*A[2][0])*id;B[2][2]=(A[0][0]*A[1][1]-A[0][1]*A[1][0])*id;
    for(int q=0;q<3;++q){lin[q][0]=-(B[q][0]*o[0]+B[q][1]*o[1]+B[q][2]*o[2]);lin[q][1]=B[q][0];lin[q][2]=B[q][1];lin[q][3]=B[q][2];}
    scaleInv=1.0/fabs(det);
    return true;
}
// Physical polynomials of nS charges about center. A rational charge gets zero coefficients: its
// potential comes from the radial rule.
RADIA_TYPED_KERNEL inline bool chargePolynomials(const double lin[3][4],double scaleInv,const double* center,bool cell,const int* exponents,int nS,double* out){
    const int axes=cell?3:2,ncoeff=cell?cellPolynomials:facePolynomials;double shifted[3][4];
    for(int a=0;a<axes;++a){shifted[a][0]=lin[a][0]+lin[a][1]*center[0]+lin[a][2]*center[1]+lin[a][3]*center[2];
        for(int k=1;k<4;++k)shifted[a][k]=lin[a][k];}
    bool finite=true;
    for(int l=0;l<nS;++l){const int* e=exponents+3*l;double* dst=out+std::size_t(l)*ncoeff;
        for(int i=0;i<ncoeff;++i)dst[i]=0.0;
        if(e[2]<0)continue;
        if(e[0]+e[1]+e[2]>(cell?1:2))return false;
        double poly[polynomialSlots];for(int i=0;i<polynomialSlots;++i)poly[i]=0.0;
        poly[0]=1.0;int deg=0;
        for(int a=0;a<axes;++a)for(int r=0;r<e[a];++r)polyTimesLinear(poly,deg,shifted[a],ncoeff);
        for(int i=0;i<ncoeff;++i){dst[i]=scaleInv*poly[i];finite=finite&&finiteValue(dst[i]);}
    }
    return finite;
}
// Exact potentials of the polynomial charges of an affine tet, pyramid or triangle.
RADIA_TYPED_KERNEL inline void affinePotentials(int type,const double* nd,const double* center,const double* p,int nS,const double* coeff,double* inner){
    const double lp[3]={p[0]-center[0],p[1]-center[1],p[2]-center[2]};
    if(type==triHost){
        const int corner[3]={0,2,6};double V[3][3];
        for(int i=0;i<3;++i)for(int k=0;k<3;++k)V[i][k]=nd[3*corner[i]+k]-center[k];
        double moments[facePolynomials];RADIA_TYPED_FIELD::TriPotentialMomentsUpTo2(V,lp,moments);
        for(int l=0;l<nS;++l){const double* c=coeff+std::size_t(l)*facePolynomials;double v=0.0;
            for(int i=0;i<facePolynomials;++i)v+=c[i]*moments[i];inner[l]+=v;}
        return;
    }
    const int tets[2][4]={{0,2,8,18},{0,8,6,18}},tet[1][4]={{0,2,6,18}};const int count=type==tetHost?1:2;
    for(int sub=0;sub<count;++sub){const int* c4=type==tetHost?tet[0]:tets[sub];double V[4][3];
        for(int i=0;i<4;++i)for(int k=0;k<3;++k)V[i][k]=nd[3*c4[i]+k]-center[k];
        double moments[cellPolynomials];RADIA_TYPED_FIELD::TetPotentialMomentsUpTo1(V,lp,moments);
        for(int l=0;l<nS;++l){const double* c=coeff+std::size_t(l)*cellPolynomials;double v=0.0;
            for(int i=0;i<cellPolynomials;++i)v+=c[i]*moments[i];inner[l]+=v;}
    }
}
RADIA_TYPED_KERNEL inline void pyramidVertexMap(const double* v0,const double* v1,const double* v2,const double* v3,const double* v4,const double* y,double X[3],double J[3][3]){
    const double top=fmax(1.0-y[2],1e-300),u=y[0]/top,v=y[1]/top;
    for(int k=0;k<3;++k){const double e1=v1[k]-v0[k],e3=v3[k]-v0[k],b=v2[k]-v1[k]-v3[k]+v0[k],ez=v4[k]-v0[k];
        X[k]=v0[k]+y[0]*e1+y[1]*e3+y[2]*ez+y[0]*v*b;
        J[k][0]=e1+v*b;J[k][1]=e3+u*b;J[k][2]=ez+u*v*b;}
}
RADIA_TYPED_KERNEL inline void pyramidMap(const double* nd,const double* y,double X[3],double J[3][3]){
    pyramidVertexMap(nd,nd+6,nd+24,nd+18,nd+54,y,X,J);
}
RADIA_TYPED_KERNEL inline void clampPyramid(double* y){
    y[2]=fmin(fmax(y[2],0.0),1.0);const double top=1.0-y[2];
    y[0]=fmin(fmax(y[0],0.0),top);y[1]=fmin(fmax(y[1],0.0),top);
}
// Reference point of the pyramid nearest p: Newton on the map, staying inside the pyramid.
RADIA_TYPED_KERNEL inline void pyramidAnchor(const double* nd,const double* p,double y[3]){
    y[0]=y[1]=0.375;y[2]=0.25;
    for(int it=0;it<8;++it){
        double X[3],J[3][3];pyramidMap(nd,y,X,J);
        const double r[3]={p[0]-X[0],p[1]-X[1],p[2]-X[2]};
        const double det=J[0][0]*(J[1][1]*J[2][2]-J[1][2]*J[2][1])-J[0][1]*(J[1][0]*J[2][2]-J[1][2]*J[2][0])+J[0][2]*(J[1][0]*J[2][1]-J[1][1]*J[2][0]);
        if(!finiteValue(det)||fabs(det)<1e-300)return;
        const double id=1.0/det;
        y[0]+=id*(r[0]*(J[1][1]*J[2][2]-J[1][2]*J[2][1])-J[0][1]*(r[1]*J[2][2]-J[1][2]*r[2])+J[0][2]*(r[1]*J[2][1]-J[1][1]*r[2]));
        y[1]+=id*(J[0][0]*(r[1]*J[2][2]-J[1][2]*r[2])-r[0]*(J[1][0]*J[2][2]-J[1][2]*J[2][0])+J[0][2]*(J[1][0]*r[2]-r[1]*J[2][0]));
        y[2]+=id*(J[0][0]*(J[1][1]*r[2]-r[1]*J[2][1])-J[0][1]*(J[1][0]*r[2]-r[1]*J[2][0])+r[0]*(J[1][0]*J[2][1]-J[1][1]*J[2][0]));
        clampPyramid(y);
    }
}
// Radial cones from the anchor over the two reference sub-tets of a pyramid, for charges first..nS-1. The source, the
// exponents and the sums stay in locals, so that nothing is reloaded past a store at each of the many points of the rule.
RADIA_TYPED_KERNEL inline void pyramidRadial(const double* nd,const double* p,const double* anchor,const int* exponents,int first,int nS,const double* gx,const double* gw,int nq,double* inner){
    constexpr int pyramidCharges=5;
    if(nS>pyramidCharges){for(int l=first;l<nS;++l)inner[l]=NAN;return;}
    double v0[3],e1[3],e3[3],ez[3],bilinear[3],sum[pyramidCharges];int powers[pyramidCharges][3];
    for(int k=0;k<3;++k){v0[k]=nd[k];e1[k]=nd[6+k]-nd[k];e3[k]=nd[18+k]-nd[k];bilinear[k]=nd[24+k]-nd[6+k]-nd[18+k]+nd[k];ez[k]=nd[54+k]-nd[k];}
    for(int l=first;l<nS;++l){sum[l]=inner[l];for(int k=0;k<3;++k)powers[l][k]=exponents[3*l+k];}
    const double px=p[0],py=p[1],pz=p[2];
    const double corners[5][3]={{0,0,0},{1,0,0},{1,1,0},{0,1,0},{0,0,1}};
    const int subs[2][4]={{0,1,2,4},{0,2,3,4}},faces[4][3]={{1,2,3},{0,3,2},{0,1,3},{0,2,1}};
    for(int sub=0;sub<2;++sub){
        double V[4][3];for(int i=0;i<4;++i)for(int k=0;k<3;++k)V[i][k]=corners[subs[sub][i]][k];
        double x0[3];RADIA_TYPED_FIELD::ClosestPointTet(V,anchor,x0);
        for(int f=0;f<4;++f){
            const double* b1=V[faces[f][0]];const double* b2=V[faces[f][1]];const double* b3=V[faces[f][2]];
            double d1[3],d2[3],d3[3],e21[3],e32[3];
            for(int k=0;k<3;++k){d1[k]=b1[k]-x0[k];d2[k]=b2[k]-x0[k];d3[k]=b3[k]-x0[k];e21[k]=b2[k]-b1[k];e32[k]=b3[k]-b2[k];}
            const double D=fabs(d1[0]*(d2[1]*d3[2]-d2[2]*d3[1])-d1[1]*(d2[0]*d3[2]-d2[2]*d3[0])+d1[2]*(d2[0]*d3[1]-d2[1]*d3[0]));
            if(D<1e-300)continue;
            for(int a=0;a<nq;++a){const double u=gx[a],wa=gw[a];
                for(int b=0;b<nq;++b){const double v=gx[b],wab=wa*gw[b];
                    for(int c=0;c<nq;++c){const double w=gx[c];double y[3],X[3];
                        for(int k=0;k<3;++k)y[k]=x0[k]+u*(d1[k]+v*(e21[k]+w*e32[k]));
                        const double top=fmax(1.0-y[2],1e-300),share=y[1]/top;
                        for(int k=0;k<3;++k)X[k]=v0[k]+y[0]*e1[k]+y[1]*e3[k]+y[2]*ez[k]+y[0]*share*bilinear[k];
                        const double dr[3]={px-X[0],py-X[1],pz-X[2]};const double r=norm3(dr);if(r<1e-300)continue;
                        const double weight=wab*gw[c]*u*u*v*D/r;
                        for(int l=first;l<nS;++l)sum[l]+=weight*monomial(powers[l],y);
                    }
                }
            }
        }
    }
    for(int l=first;l<nS;++l)inner[l]=sum[l];
}
// Potential of the rational charge x y/(1-z) of an affine pyramid. Each level z is a parallelogram carrying the
// polynomial x y, whose potential is exact; the rule in z is split at the level of p, where the kernel peaks, and graded.
RADIA_TYPED_KERNEL inline double pyramidRationalPotential(const double* nd,const double* center,const double* p,const double* gx,const double* gw,int nq){
    double lin[3][4],scaleInv,e1[3],e3[3],ez[3];
    if(!affineForms(pyramidHost,nd,lin,scaleInv))return NAN;
    for(int k=0;k<3;++k){e1[k]=nd[6+k]-nd[k];e3[k]=nd[18+k]-nd[k];ez[k]=nd[54+k]-nd[k];}
    const double normal[3]={e1[1]*e3[2]-e1[2]*e3[1],e1[2]*e3[0]-e1[0]*e3[2],e1[0]*e3[1]-e1[1]*e3[0]};
    const int product[3]={1,1,0};double coeff[facePolynomials];
    if(!chargePolynomials(lin,1.0/norm3(normal),center,false,product,1,coeff))return NAN;
    const double lp[3]={p[0]-center[0],p[1]-center[1],p[2]-center[2]};
    const double level=fmin(fmax(lin[2][0]+lin[2][1]*p[0]+lin[2][2]*p[1]+lin[2][3]*p[2],0.0),1.0);
    double total=0.0;
    for(int part=0;part<2;++part){
        const double a=part?level:0.0,b=part?1.0:level;
        if(b<=a)continue;
        for(int i=0;i<nq;++i){
            double t, dt;
            rad_hdiv::GradeQuadratureNode(gx[i], 1.0, t, dt);
            const double z=a+(b-a)*t,top=1.0-z;
            if(top<=0.0)continue;
            double corners[4][3];
            for(int k=0;k<3;++k){corners[0][k]=nd[k]+z*ez[k]-center[k];corners[1][k]=corners[0][k]+top*e1[k];
                corners[2][k]=corners[1][k]+top*e3[k];corners[3][k]=corners[0][k]+top*e3[k];}
            double value=0.0;
            for(int tri=0;tri<2;++tri){
                double V[3][3],moments[facePolynomials];
                for(int k=0;k<3;++k){V[0][k]=corners[0][k];V[1][k]=corners[1+tri][k];V[2][k]=corners[2+tri][k];}
                RADIA_TYPED_FIELD::TriPotentialMomentsUpTo2(V,lp,moments);
                for(int m=0;m<facePolynomials;++m)value+=coeff[m]*moments[m];
            }
            total+=gw[i]*dt*(b-a)*value/top;
        }
    }
    return total;
}
RADIA_TYPED_KERNEL inline void hexLag3(double t,double v[3],double d[3]){
    v[0]=2.0*(t-0.5)*(t-1.0);v[1]=4.0*t*(1.0-t);v[2]=2.0*t*(t-0.5);
    d[0]=4.0*t-3.0;d[1]=4.0-8.0*t;d[2]=4.0*t-1.0;
}
RADIA_TYPED_KERNEL inline void hexMapX(const double* nd,const double* xi,double X[3]){
    double vx[3],dx[3],vy[3],dy[3],vz[3],dz[3];hexLag3(xi[0],vx,dx);hexLag3(xi[1],vy,dy);hexLag3(xi[2],vz,dz);
    X[0]=X[1]=X[2]=0.0;
    for(int iz=0;iz<3;++iz)for(int iy=0;iy<3;++iy){const double syz=vy[iy]*vz[iz];
        for(int ix=0;ix<3;++ix){const double* n=nd+3*(ix+3*iy+9*iz);const double s=vx[ix]*syz;X[0]+=s*n[0];X[1]+=s*n[1];X[2]+=s*n[2];}}
}
RADIA_TYPED_KERNEL inline void hexMapJ(const double* nd,const double* xi,double X[3],double J[3][3]){
    double vx[3],dx[3],vy[3],dy[3],vz[3],dz[3];hexLag3(xi[0],vx,dx);hexLag3(xi[1],vy,dy);hexLag3(xi[2],vz,dz);
    for(int k=0;k<3;++k){X[k]=0.0;J[k][0]=J[k][1]=J[k][2]=0.0;}
    for(int iz=0;iz<3;++iz)for(int iy=0;iy<3;++iy)for(int ix=0;ix<3;++ix){const double* n=nd+3*(ix+3*iy+9*iz);
        const double s=vx[ix]*vy[iy]*vz[iz],gx=dx[ix]*vy[iy]*vz[iz],gy=vx[ix]*dy[iy]*vz[iz],gz=vx[ix]*vy[iy]*dz[iz];
        for(int k=0;k<3;++k){X[k]+=s*n[k];J[k][0]+=gx*n[k];J[k][1]+=gy*n[k];J[k][2]+=gz*n[k];}}
}
RADIA_TYPED_KERNEL inline void quadMapX(const double* nd,const double* uv,double X[3]){
    double vu[3],du[3],vv[3],dv[3];hexLag3(uv[0],vu,du);hexLag3(uv[1],vv,dv);X[0]=X[1]=X[2]=0.0;
    for(int iv=0;iv<3;++iv)for(int iu=0;iu<3;++iu){const double* n=nd+3*(iu+3*iv);const double s=vu[iu]*vv[iv];X[0]+=s*n[0];X[1]+=s*n[1];X[2]+=s*n[2];}
}
RADIA_TYPED_KERNEL inline void quadMapT(const double* nd,const double* uv,double X[3],double T[3][2]){
    double vu[3],du[3],vv[3],dv[3];hexLag3(uv[0],vu,du);hexLag3(uv[1],vv,dv);
    for(int k=0;k<3;++k){X[k]=0.0;T[k][0]=T[k][1]=0.0;}
    for(int iv=0;iv<3;++iv)for(int iu=0;iu<3;++iu){const double* n=nd+3*(iu+3*iv);const double s=vu[iu]*vv[iv];
        for(int k=0;k<3;++k){X[k]+=s*n[k];T[k][0]+=du[iu]*vv[iv]*n[k];T[k][1]+=vu[iu]*dv[iv]*n[k];}}
}
// Tangent rule of a warped source. With F linearized at a base point to T, the potential of a charge at p is the closed
// form on the straight image T(host) plus the integral of density*(1/|p-F| - 1/|p-T|), which stays bounded at the base
// point because F - T is of second order there. A density is an exact polynomial in the reference coordinates, so the
// closed form has no fit error, and the remainder takes a plain rule on the unit cube.
// Reference point of a hex nearest p: Newton on the map, staying inside the cube.
RADIA_TYPED_KERNEL inline void hexAnchor(const double* nd,const double* p,double y[3]){
    y[0]=y[1]=y[2]=0.5;
    for(int it=0;it<8;++it){
        double X[3],J[3][3];hexMapJ(nd,y,X,J);
        const double r[3]={p[0]-X[0],p[1]-X[1],p[2]-X[2]};
        const double det=J[0][0]*(J[1][1]*J[2][2]-J[1][2]*J[2][1])-J[0][1]*(J[1][0]*J[2][2]-J[1][2]*J[2][0])+J[0][2]*(J[1][0]*J[2][1]-J[1][1]*J[2][0]);
        if(!finiteValue(det)||fabs(det)<1e-300)return;
        const double id=1.0/det;
        y[0]+=id*(r[0]*(J[1][1]*J[2][2]-J[1][2]*J[2][1])-J[0][1]*(r[1]*J[2][2]-J[1][2]*r[2])+J[0][2]*(r[1]*J[2][1]-J[1][1]*r[2]));
        y[1]+=id*(J[0][0]*(r[1]*J[2][2]-J[1][2]*r[2])-r[0]*(J[1][0]*J[2][2]-J[1][2]*J[2][0])+J[0][2]*(J[1][0]*r[2]-r[1]*J[2][0]));
        y[2]+=id*(J[0][0]*(J[1][1]*r[2]-r[1]*J[2][1])-J[0][1]*(J[1][0]*r[2]-r[1]*J[2][0])+r[0]*(J[1][0]*J[2][1]-J[1][1]*J[2][0]));
        for(int k=0;k<3;++k)y[k]=fmin(fmax(y[k],0.0),1.0);
    }
}
// Reference point of a quad nearest p: projected Gauss-Newton on the unit square.
RADIA_TYPED_KERNEL inline void quadAnchor(const double* nd,const double* p,double y[3]){
    y[0]=y[1]=0.5;y[2]=0.0;
    for(int it=0;it<8;++it){
        double X[3],T[3][2];quadMapT(nd,y,X,T);
        const double r[3]={p[0]-X[0],p[1]-X[1],p[2]-X[2]};
        const double aa=T[0][0]*T[0][0]+T[1][0]*T[1][0]+T[2][0]*T[2][0],ab=T[0][0]*T[0][1]+T[1][0]*T[1][1]+T[2][0]*T[2][1],bb=T[0][1]*T[0][1]+T[1][1]*T[1][1]+T[2][1]*T[2][1];
        const double ra=T[0][0]*r[0]+T[1][0]*r[1]+T[2][0]*r[2],rb=T[0][1]*r[0]+T[1][1]*r[1]+T[2][1]*r[2],det=aa*bb-ab*ab;
        if(!finiteValue(det)||det<1e-300)return;
        y[0]=fmin(fmax(y[0]+(bb*ra-ab*rb)/det,0.0),1.0);y[1]=fmin(fmax(y[1]+(aa*rb-ab*ra)/det,0.0),1.0);
    }
}
// One linear form on a moment functional: out[k] = l(x) x^k, for the moments of degree <= deg.
RADIA_TYPED_KERNEL inline void momentsTimesLinear(const double* in,const double l[4],int deg,double* out){
    for(int total=0;total<=deg;++total)for(int ax=0;ax<=total;++ax)for(int ay=0;ay<=total-ax;++ay){const int az=total-ax-ay;
        out[polyIndex(ax,ay,az)]=l[0]*in[polyIndex(ax,ay,az)]+l[1]*in[polyIndex(ax+1,ay,az)]+l[2]*in[polyIndex(ax,ay+1,az)]+l[3]*in[polyIndex(ax,ay,az+1)];}
}
// The first and, at order 2, second power of one form on the moments, leaving degree <= keep after the last power.
RADIA_TYPED_KERNEL inline void axisPowers(const double* in,const double l[4],int order,int keep,double* first,double* second){
    momentsTimesLinear(in,l,keep+order-1,first);
    if(order==2)momentsTimesLinear(first,l,keep,second);
}
// Potentials of the tensor monomials of exponents 0..order on a straight parallelogram (index a+3b) or parallelepiped
// (index a+3b+9c), from the physical moments: the inverse forms act on the moments, one axis at a time.
RADIA_TYPED_KERNEL inline void faceTensorPotentials(const double* M,const double forms[][4],int order,int offset,double* N){
    double y1[20],y2[10];axisPowers(M,forms[1],order,order,y1,y2);
    for(int b=0;b<=order;++b){const double* Mb=b==0?M:b==1?y1:y2;double x1[4],x2[1];axisPowers(Mb,forms[0],order,0,x1,x2);
        N[offset+3*b]=Mb[0];N[offset+1+3*b]=x1[0];if(order==2)N[offset+2+3*b]=x2[0];}
}
RADIA_TYPED_KERNEL inline void cellTensorPotentials(const double* M,const double forms[3][4],int order,double* N){
    double z1[56],z2[35];axisPowers(M,forms[2],order,2*order,z1,z2);
    for(int c=0;c<=order;++c)faceTensorPotentials(c==0?M:c==1?z1:z2,forms,order,9*c,N);
}
// Difference of the kernels at p; a rule point on p itself takes the bounded integrand as zero.
RADIA_TYPED_KERNEL inline double kernelDifference(const double* p,const double* F,const double* T,double guard){
    const double a[3]={p[0]-F[0],p[1]-F[1],p[2]-F[2]},b[3]={p[0]-T[0],p[1]-T[1],p[2]-T[2]};
    const double ra=norm3(a),rb=norm3(b);
    return ra>guard&&rb>guard?1.0/ra-1.0/rb:0.0;
}
RADIA_TYPED_KERNEL inline bool hexTangent(const double* nd,const double* base,const double* p,const int* exponents,int nS,int order,const double* gx,const double* gw,int nq,double* inner){
    double X0[3],J[3][3];hexMapJ(nd,base,X0,J);
    const double m00=J[1][1]*J[2][2]-J[1][2]*J[2][1],m01=J[1][0]*J[2][2]-J[1][2]*J[2][0],m02=J[1][0]*J[2][1]-J[1][1]*J[2][0];
    const double det=J[0][0]*m00-J[0][1]*m01+J[0][2]*m02;
    const double col[3][3]={{J[0][0],J[1][0],J[2][0]},{J[0][1],J[1][1],J[2][1]},{J[0][2],J[1][2],J[2][2]}};
    const double n0=norm3(col[0]),n1=norm3(col[1]),n2=norm3(col[2]);
    if(!finiteValue(det)||!(fabs(det)>1e-10*n0*n1*n2))return false;
    const double id=1.0/det,mid[3]={0.5-base[0],0.5-base[1],0.5-base[2]};
    double forms[3][4]={{0.5,m00*id,-(J[0][1]*J[2][2]-J[0][2]*J[2][1])*id,(J[0][1]*J[1][2]-J[0][2]*J[1][1])*id},
                        {0.5,-m01*id,(J[0][0]*J[2][2]-J[0][2]*J[2][0])*id,-(J[0][0]*J[1][2]-J[0][2]*J[1][0])*id},
                        {0.5,m02*id,-(J[0][0]*J[2][1]-J[0][1]*J[2][0])*id,(J[0][0]*J[1][1]-J[0][1]*J[1][0])*id}};
    double center[3],lp[3],C[8][3];
    for(int k=0;k<3;++k){center[k]=X0[k]+J[k][0]*mid[0]+J[k][1]*mid[1]+J[k][2]*mid[2];lp[k]=p[k]-center[k];}
    // One face in order and then the opposite one.
    const double hx[8]={-0.5,0.5,0.5,-0.5,-0.5,0.5,0.5,-0.5},hy[8]={-0.5,-0.5,0.5,0.5,-0.5,-0.5,0.5,0.5},hz[8]={-0.5,-0.5,-0.5,-0.5,0.5,0.5,0.5,0.5};
    for(int i=0;i<8;++i)for(int k=0;k<3;++k)C[i][k]=J[k][0]*hx[i]+J[k][1]*hy[i]+J[k][2]*hz[i];
    double moments[84],N[27]={0.0};
    if(order==2)RADIA_TYPED_FIELD::HexPotentialMomentsUpTo6(C,lp,moments);else RADIA_TYPED_FIELD::HexPotentialMomentsUpTo3(C,lp,moments);
    cellTensorPotentials(moments,forms,order,N);
    const double scale=1.0/fabs(det),guard=1e-6*fmax(n0,fmax(n1,n2));
    for(double& value:N)value*=scale;
    for(int iz=0;iz<nq;++iz)for(int iy=0;iy<nq;++iy)for(int ix=0;ix<nq;++ix){
        const double eta[3]={gx[ix],gx[iy],gx[iz]},d[3]={eta[0]-base[0],eta[1]-base[1],eta[2]-base[2]};
        double F[3],T[3];hexMapX(nd,eta,F);
        for(int k=0;k<3;++k)T[k]=X0[k]+J[k][0]*d[0]+J[k][1]*d[1]+J[k][2]*d[2];
        const double delta=gw[ix]*gw[iy]*gw[iz]*kernelDifference(p,F,T,guard);
        double pz=delta;
        for(int c=0;c<=order;++c,pz*=eta[2]){double py=pz;
            for(int b=0;b<=order;++b,py*=eta[1]){double px=py;
                for(int a=0;a<=order;++a,px*=eta[0])N[a+3*b+9*c]+=px;}}
    }
    for(int l=0;l<nS;++l){const int* e=exponents+3*l;if(e[0]>order||e[1]>order||e[2]>order)return false;inner[l]+=N[e[0]+3*e[1]+9*e[2]];}
    return true;
}
RADIA_TYPED_KERNEL inline bool quadTangent(const double* nd,const double* base,const double* p,const int* exponents,int nS,int order,const double* gx,const double* gw,int nq,double* inner){
    double X0[3],T0[3][2];quadMapT(nd,base,X0,T0);
    const double aa=T0[0][0]*T0[0][0]+T0[1][0]*T0[1][0]+T0[2][0]*T0[2][0],ab=T0[0][0]*T0[0][1]+T0[1][0]*T0[1][1]+T0[2][0]*T0[2][1],bb=T0[0][1]*T0[0][1]+T0[1][1]*T0[1][1]+T0[2][1]*T0[2][1];
    const double det=aa*bb-ab*ab;
    if(!finiteValue(det)||!(det>1e-20*aa*bb))return false;
    const double i00=bb/det,i01=-ab/det,i11=aa/det,mid[2]={0.5-base[0],0.5-base[1]};
    double forms[2][4]={{0.5,0.0,0.0,0.0},{0.5,0.0,0.0,0.0}},center[3],lp[3],V[4][3];
    for(int k=0;k<3;++k){forms[0][k+1]=i00*T0[k][0]+i01*T0[k][1];forms[1][k+1]=i01*T0[k][0]+i11*T0[k][1];
        center[k]=X0[k]+T0[k][0]*mid[0]+T0[k][1]*mid[1];lp[k]=p[k]-center[k];}
    const double hu[4]={-0.5,0.5,0.5,-0.5},hv[4]={-0.5,-0.5,0.5,0.5};
    for(int i=0;i<4;++i)for(int k=0;k<3;++k)V[i][k]=T0[k][0]*hu[i]+T0[k][1]*hv[i];
    double moments[35],N[9]={0.0};
    if(order==2)RADIA_TYPED_FIELD::QuadPotentialMomentsUpTo4(V,lp,moments);else RADIA_TYPED_FIELD::QuadPotentialMomentsUpTo2(V,lp,moments);
    faceTensorPotentials(moments,forms,order,0,N);
    const double scale=1.0/sqrt(det),guard=1e-6*sqrt(fmax(aa,bb));
    for(double& value:N)value*=scale;
    // On the surface the difference jumps with the direction at the base point, so it is integrated on four triangles from that
    // point: the Duffy map makes it smooth. A base point on a side leaves that triangle empty.
    const double cu[5]={0.0,1.0,1.0,0.0,0.0},cv[5]={0.0,0.0,1.0,1.0,0.0};
    for(int side=0;side<4;++side){
        const double e0[2]={cu[side]-base[0],cv[side]-base[1]},e1[2]={cu[side+1]-cu[side],cv[side+1]-cv[side]},area=e0[0]*e1[1]-e0[1]*e1[0];
        if(!(area>0.0))continue;
        for(int is=0;is<nq;++is)for(int it=0;it<nq;++it){
            const double s=gx[is],eta[2]={base[0]+s*(e0[0]+gx[it]*e1[0]),base[1]+s*(e0[1]+gx[it]*e1[1])},d[2]={eta[0]-base[0],eta[1]-base[1]};
            double F[3],T[3];quadMapX(nd,eta,F);
            for(int k=0;k<3;++k)T[k]=X0[k]+T0[k][0]*d[0]+T0[k][1]*d[1];
            double py=gw[is]*gw[it]*s*area*kernelDifference(p,F,T,guard);
            for(int b=0;b<=order;++b,py*=eta[1]){double px=py;
                for(int a=0;a<=order;++a,px*=eta[0])N[a+3*b]+=px;}
        }
    }
    for(int l=0;l<nS;++l){const int* e=exponents+3*l;if(e[0]>order||e[1]>order)return false;inner[l]+=N[e[0]+3*e[1]];}
    return true;
}
// At the reference point (x0,y0,z0), with u = x0/(1-z0) and v = y0/(1-z0), the first order Taylor polynomial of the rational
// charge x y/(1-z) is q = v x + u y - u v (1-z), and x y/(1-z) - q = (1-z)(x/(1-z) - u)(y/(1-z) - v). So the charge is a
// combination of the polynomial charges plus a difference that vanishes at the point, where a plain rule then converges.
RADIA_TYPED_KERNEL inline void rationalBase(const double* y,double& u,double& v){
    const double top=1.0-y[2];u=top>1e-300?y[0]/top:0.0;v=top>1e-300?y[1]/top:0.0;
}
RADIA_TYPED_KERNEL inline double rationalTaylorPotential(const int* exponents,int nS,const double* potentials,double u,double v){
    double sum=0.0;
    for(int l=0;l<nS;++l){const int* e=exponents+3*l;
        if(e[2]<0)continue;
        sum+=(e[0]==1?v:e[1]==1?u:e[2]==1?u*v:-u*v)*potentials[l];}
    return sum;
}
// Rational charge of a straight pyramid at p; inner holds the potentials of its polynomial charges and nothing else.
RADIA_TYPED_KERNEL inline void straightPyramidRational(const double* nd,const double* p,const int* exponents,int nS,const double* gx,const double* gw,int nq,double* inner){
    int rational=-1;for(int l=0;l<nS;++l)if(exponents[3*l+2]<0)rational=l;
    if(rational<0)return;
    double lin[3][4],scaleInv=0.0;
    if(!affineForms(pyramidHost,nd,lin,scaleInv)){inner[rational]=NAN;return;}
    double y[3],u,v;for(int a=0;a<3;++a)y[a]=lin[a][0]+lin[a][1]*p[0]+lin[a][2]*p[1]+lin[a][3]*p[2];
    clampPyramid(y);rationalBase(y,u,v);
    double sum=rationalTaylorPotential(exponents,nS,inner,u,v);
    for(int iz=0;iz<nq;++iz)for(int iy=0;iy<nq;++iy)for(int ix=0;ix<nq;++ix){
        const double c[3]={gx[ix],gx[iy],gx[iz]},top=1.0-c[2];double point[3],X[3],J[3][3];
        collapse(pyramidHost,c,point);pyramidMap(nd,point,X,J);
        const double d[3]={p[0]-X[0],p[1]-X[1],p[2]-X[2]},r=norm3(d);
        if(r>1e-300)sum+=gw[ix]*gw[iy]*gw[iz]*top*top*top*(c[0]-u)*(c[1]-v)/r;
    }
    inner[rational]=sum;
}
// The rational charge takes its Taylor polynomial on the tangent pyramid, whose base is a parallelogram.
RADIA_TYPED_KERNEL inline bool pyramidTangent(const double* nd,const double* base,const double* p,const int* exponents,int nS,const double* gx,const double* gw,int nq,double* inner){
    constexpr int pyramidCharges=5;
    if(nS>pyramidCharges)return false;
    double X0[3],J[3][3];pyramidMap(nd,base,X0,J);
    const double col[3][3]={{J[0][0],J[1][0],J[2][0]},{J[0][1],J[1][1],J[2][1]},{J[0][2],J[1][2],J[2][2]}};
    const double guard=1e-6*fmax(norm3(col[0]),fmax(norm3(col[1]),norm3(col[2])));
    // The five corners at their lattice nodes; the straight routines read no other node.
    double tangent[57],lin[3][4],scaleInv=0.0,center[3],coeff[pyramidCharges*cellPolynomials];
    const int node[5]={0,2,8,6,18};const double corner[5][3]={{0,0,0},{1,0,0},{1,1,0},{0,1,0},{0,0,1}},middle[3]={0.25,0.25,0.5};
    for(int i=0;i<5;++i)for(int k=0;k<3;++k)tangent[3*node[i]+k]=X0[k]+J[k][0]*(corner[i][0]-base[0])+J[k][1]*(corner[i][1]-base[1])+J[k][2]*(corner[i][2]-base[2]);
    for(int k=0;k<3;++k)center[k]=X0[k]+J[k][0]*(middle[0]-base[0])+J[k][1]*(middle[1]-base[1])+J[k][2]*(middle[2]-base[2]);
    if(!affineForms(pyramidHost,tangent,lin,scaleInv)||!chargePolynomials(lin,scaleInv,center,true,exponents,nS,coeff))return false;
    double potentials[pyramidCharges],u,v;
    for(int l=0;l<nS;++l)potentials[l]=0.0;
    affinePotentials(pyramidHost,tangent,center,p,nS,coeff,potentials);
    rationalBase(base,u,v);
    for(int l=0;l<nS;++l)inner[l]+=exponents[3*l+2]<0?rationalTaylorPotential(exponents,nS,potentials,u,v):potentials[l];
    for(int iz=0;iz<nq;++iz)for(int iy=0;iy<nq;++iy)for(int ix=0;ix<nq;++ix){
        const double c[3]={gx[ix],gx[iy],gx[iz]};double y[3],F[3],T[3],JF[3][3];
        const double det=collapse(pyramidHost,c,y);pyramidMap(nd,y,F,JF);
        for(int k=0;k<3;++k)T[k]=X0[k]+J[k][0]*(y[0]-base[0])+J[k][1]*(y[1]-base[1])+J[k][2]*(y[2]-base[2]);
        const double a[3]={p[0]-F[0],p[1]-F[1],p[2]-F[2]},b[3]={p[0]-T[0],p[1]-T[1],p[2]-T[2]},ra=norm3(a),rb=norm3(b);
        if(!(ra>guard&&rb>guard))continue;
        const double w=gw[ix]*gw[iy]*gw[iz]*det,polynomial=v*y[0]+u*y[1]-u*v*(1.0-y[2]);
        for(int l=0;l<nS;++l){const int* e=exponents+3*l;const double density=monomial(e,y);
            inner[l]+=w*(e[2]<0?density/ra-polynomial/rb:density*(1.0/ra-1.0/rb));}
    }
    return true;
}
// Potentials of a warped hex, quad or pyramid source at p. The base is the target's own point on a self pair, whose unit
// cube point comes in selfCube, otherwise the clamped preimage of p.
RADIA_TYPED_KERNEL inline bool warpedPotentials(int type,const double* nd,const double* p,const double* selfCube,const int* exponents,int nS,int order,const double* gx,const double* gw,int nq,double* inner){
    if(order<1||order>2)return false;
    double base[3];
    if(type==pyramidHost){
        if(selfCube)collapse(type,selfCube,base);else pyramidAnchor(nd,p,base);
        return pyramidTangent(nd,base,p,exponents,nS,gx,gw,nq,inner);
    }
    if(type==hexHost){
        if(selfCube){base[0]=selfCube[0];base[1]=selfCube[1];base[2]=selfCube[2];}else hexAnchor(nd,p,base);
        return hexTangent(nd,base,p,exponents,nS,order,gx,gw,nq,inner);
    }
    if(type==quadHost){
        if(selfCube){base[0]=selfCube[0];base[1]=selfCube[1];base[2]=0.0;}else quadAnchor(nd,p,base);
        return quadTangent(nd,base,p,exponents,nS,order,gx,gw,nq,inner);
    }
    return false;
}
} // namespace radia_hdiv_typed
