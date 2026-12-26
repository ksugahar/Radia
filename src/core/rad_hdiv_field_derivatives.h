// Taylor coefficients of the potential of the iron charges at a point in the air, written for CPU and CUDA; the CPU evaluator uses it.
// Phi(x+h) = sum_a t_a h^a with Phi = sum q/|x-s|. The derivatives of the field -grad Phi are read from t_a; the kernel is differentiated,
// not the field. Phi is harmonic, so the coefficients with z exponent 0 and 1 fix the others: degree n has 2n+1 of them.
#ifndef RAD_HDIV_FIELD_DERIVATIVES_H
#define RAD_HDIV_FIELD_DERIVATIVES_H

#include "rad_hdiv_field_tree.h"
#include "rad_hdiv_mapped_field.h"
#include <cmath>
#include <type_traits>

#ifdef __CUDACC__
#define RAD_HDIV_MAPPED_HD __host__ __device__
#else
#define RAD_HDIV_MAPPED_HD
#endif

namespace rad_hdiv {

constexpr int field_taylor_limit = 8;   // of the potential: seven derivatives of the field
// Each degree costs an expansion about one digit; an acceptance ratio wider by this share per degree keeps errors near 1e-7 or below.
constexpr double field_taylor_margin = 0.06;
RAD_HDIV_MAPPED_HD constexpr int FieldTaylorCount(int degree) { return (degree+1)*(degree+1); }
// x^x y^(n-x-z) z^z for z = 0, 1
RAD_HDIV_MAPPED_HD constexpr int FieldTaylorIndex(int n, int x, int z) { return n*n + z*(n+1) + x; }
// The integrand carries the coefficients and the unsigned sums of the degrees 1 to L.
RAD_HDIV_MAPPED_HD constexpr int FieldTaylorWidth(int degree) { return FieldTaylorCount(degree) + degree; }
RAD_HDIV_MAPPED_HD constexpr int FieldTaylorDegree(int width) { int degree = 1; while (FieldTaylorWidth(degree) < width) ++degree; return degree; }

// The integrand of the shared host rules (rad_hdiv_mapped_field.h). The points of a line are taken together: every inner loop runs over
// them, so the compiler vectorizes it. The coefficients of 1/|r+h| follow n r^2 t_a = -(2n-1) sum_i r_i t_(a-e_i) - (n-1) sum_i t_(a-2e_i).
template<int N> struct MappedLineSum {
    static constexpr int L = FieldTaylorDegree(N);
    static_assert(FieldTaylorWidth(L) == N);
    double sum[N][mappedLinePoints] = {};

    RAD_HDIV_MAPPED_HD void Add(const double (&r)[3][mappedLinePoints], const double* q, int count)
    {
        double t[(L+1)*(L+1)][mappedLinePoints], inverse2[mappedLinePoints], one[mappedLinePoints], two[mappedLinePoints], size[mappedLinePoints];
        for (int p = 0; p < count; ++p) {
            inverse2[p] = 1.0/(r[0][p]*r[0][p] + r[1][p]*r[1][p] + r[2][p]*r[2][p]);
            t[0][p] = std::sqrt(inverse2[p]);
        }
        Keep(0, t[0], q, count);
        for (int n = 1; n <= L; ++n) {
            const double a = -(2*n-1)/double(n), b = -(n-1)/double(n);
            for (int p = 0; p < count; ++p) size[p] = 0.0;
            for (int s = 0; s <= 1; ++s)
                for (int i = 0; i <= n-s; ++i) {
                    const int j = n-s-i;
                    for (int p = 0; p < count; ++p) one[p] = two[p] = 0.0;
                    if (i > 0) Multiply(one, r[0], t[FieldTaylorIndex(n-1, i-1, s)], count);
                    if (j > 0) Multiply(one, r[1], t[FieldTaylorIndex(n-1, i, s)], count);
                    if (s > 0) Multiply(one, r[2], t[FieldTaylorIndex(n-1, i, 0)], count);
                    if (i > 1) Accumulate(two, t[FieldTaylorIndex(n-2, i-2, s)], count);
                    if (j > 1) Accumulate(two, t[FieldTaylorIndex(n-2, i, s)], count);
                    double* here = t[FieldTaylorIndex(n, i, s)];
                    for (int p = 0; p < count; ++p) { here[p] = inverse2[p]*(a*one[p] + b*two[p]); size[p] += here[p]*here[p]; }
                    Keep(FieldTaylorIndex(n, i, s), here, q, count);
                }
            double* unsigned_sum = sum[(L+1)*(L+1)+n-1];
            for (int p = 0; p < count; ++p) unsigned_sum[p] += std::fabs(q[p])*std::sqrt(size[p]);
        }
    }
    RAD_HDIV_MAPPED_HD void Finish(int count, MappedSum<N>& out) const
    {
        for (int k = 0; k < N; ++k) for (int p = 0; p < count; ++p) out.value[k] += sum[k][p];
    }

private:
    RAD_HDIV_MAPPED_HD static void Multiply(double* out, const double* a, const double* b, int count) { for (int p = 0; p < count; ++p) out[p] += a[p]*b[p]; }
    RAD_HDIV_MAPPED_HD static void Accumulate(double* out, const double* a, int count) { for (int p = 0; p < count; ++p) out[p] += a[p]; }
    RAD_HDIV_MAPPED_HD void Keep(int k, const double* t, const double* q, int count) { for (int p = 0; p < count; ++p) sum[k][p] += q[p]*t[p]; }
};
template<int N> RAD_HDIV_MAPPED_HD inline double MappedTaylorError(const MappedPart<N>& part)
{
    constexpr int L = FieldTaylorDegree(N);
    double worst = 0.0;
    for (int n = 1; n <= L; ++n) {
        double change = 0.0;
        for (int k = n*n; k < (n+1)*(n+1); ++k) change += (part.fine[k]-part.coarse[k])*(part.fine[k]-part.coarse[k]);
        const double scale = part.fine[(L+1)*(L+1)+n-1];
        const double error = scale > 0.0 ? std::sqrt(change)/scale : change == 0.0 ? 0.0 : 1.0;
        if (!(error <= worst)) worst = error == error ? error : 1.0;   // not a number counts as no agreement
    }
    return worst;
}

// The distance from the target to the host. False: the target is in the iron or on its surface.
template<int D> RAD_HDIV_MAPPED_HD inline bool MappedAirDistance(const MappedHost<D>& host, const double* target, double& distance)
{
    double nearest[3], point[4], distance2 = 0.0;
    if (MappedHostHolds(host, target, nearest)) return false;
    MappedNearest(host, target, nearest);
    double plane[D*D][4];
    MappedPlane<D>(host, 2, host.dimension == 3 ? nearest[2] : 0.0, 0, 1, plane);
    MappedLinePoint(MappedRow<D>(plane, nearest[1]), nearest[0], point);
    for (int k = 0; k < 3; ++k) distance2 += (target[k]-point[k])*(target[k]-point[k]);
    distance = std::sqrt(distance2);
    return distance > 1e-9*host.radius;
}

// Adds one host. False: no air at the target, or the rules do not converge.
template<int L, int D>
RAD_HDIV_MAPPED_HD inline bool AddMappedTaylor(const MappedHost<D>& host, const MappedRules& rules, const double* target, double* t)
{
    constexpr int N = FieldTaylorWidth(L);
    double distance;
    if (!MappedAirDistance(host, target, distance)) return false;
    if (!MappedHostCharged(host)) return true;
    // In units of the distance all degrees have the same size, and one tolerance serves them.
    const double unit = 1.0/distance;
    MappedHost<D> local = host;
    for (int m = 0; m < D*D*D; ++m) for (int k = 0; k < 3; ++k) local.c[m][k] = unit*(host.c[m][k] - (m == 0 ? target[k] : 0.0));
    for (int m = 0; m < 27; ++m) for (int k = 0; k < 3; ++k) local.nodes[m][k] = unit*(host.nodes[m][k]-target[k]);
    for (int k = 0; k < 3; ++k) local.centre[k] = unit*(host.centre[k]-target[k]);
    local.radius = unit*host.radius;
    const double origin[3] = {0.0, 0.0, 0.0};
    MappedPart<N> part;
    bool good = MappedWholeLadder(local, rules, origin, part);
    for (int rung = MappedFirstRung(local, origin, false); !good && rung < mappedRungs; ++rung) {
        part = MappedPart<N>();
        IntegrateMappedHost(local, rules, rung, origin, nullptr, part);
        if (part.failed) return false;
        good = MappedConverged(part);
    }
    if (!good) return false;
    double power = unit;
    for (int n = 0; n <= L; ++n, power *= unit)
        for (int k = n*n; k < (n+1)*(n+1); ++k) t[k] += power*part.fine[k];
    return true;
}

// ---- Straight TET and TRI hosts by parts. Derivatives of 1/r with respect to the target are minus those with respect to the source, so
// they pass to the density and to the boundary: from the cell to its faces, from a face to its edges. The closed forms of the field give
// degree 1; the higher degrees need line integrals along the edges only.
//   n Phi_n(h) = (h . grad Phi)_(n-1),   grad Phi = int (grad rho)/r dV - sum over the faces of normal int rho/r dS
// and likewise in the plane of a face; the derivative along its normal follows from the Laplace equation.
// Positions are measured from the target. `Forms` supplies the closed forms of the CPU or of the device.
struct SimplexDensity { double constant = 0.0, slope[3] = {}, hessian[3][3] = {}; int degree = 0; };   // s0 + g.x + x.H x

// out_n += factor (a.h) in_(n-1)
RAD_HDIV_MAPPED_HD inline void MultiplyTaylor(int n, const double* a, double factor, const double* in, double* out)
{
    for (int e = 0; e <= 1; ++e)
        for (int i = 0; i <= n-e; ++i) {
            double sum = 0.0;
            if (i > 0 && (e == 0 || n > 1)) sum += a[0]*in[FieldTaylorIndex(n-1, i-1, e)];
            if (n-e-i > 0) sum += a[1]*in[FieldTaylorIndex(n-1, i, e)];
            if (e > 0) sum += a[2]*in[FieldTaylorIndex(n-1, i, 0)];
            out[FieldTaylorIndex(n, i, e)] += factor*sum;
        }
}
// out_(n-1) += factor (a.grad in)_(n-1)
RAD_HDIV_MAPPED_HD inline void DifferentiateTaylor(int n, const double* a, double factor, const double* in, double* out)
{
    for (int e = 0; e <= (n > 1 ? 1 : 0); ++e)
        for (int i = 0; i <= n-1-e; ++i) {
            const int j = n-1-e-i;
            const double along_z = e == 0 ? in[FieldTaylorIndex(n, i, 1)]
                : -((i+2)*(i+1)*in[FieldTaylorIndex(n, i+2, 0)] + (j+2)*(j+1)*in[FieldTaylorIndex(n, i, 0)]);
            out[FieldTaylorIndex(n-1, i, e)] += factor*(a[0]*(i+1)*in[FieldTaylorIndex(n, i+1, e)] + a[1]*(j+1)*in[FieldTaylorIndex(n, i, e)]
                                                        + a[2]*along_z);
        }
}
// Subtracts normal[c] times the edge potential of the density from t[c]. An interval is halved until its centre is at least its length away from the target.
template<int L>
RAD_HDIV_MAPPED_HD inline void SubtractEdgeTaylor(const double* a, const double* b, const SimplexDensity& density, const double (&normal)[2],
                                                  const MappedRules& rules, double (&t)[2][(L+1)*(L+1)])
{
    constexpr int N = FieldTaylorWidth(L), rule = 5, n = MappedRuleOrder(rule);
    const double *x = rules.x + MappedRuleFirst(rule), *w = rules.w + MappedRuleFirst(rule);
    double length = 0.0;
    for (int k = 0; k < 3; ++k) length += (b[k]-a[k])*(b[k]-a[k]);
    length = std::sqrt(length);
    MappedLineSum<N> lines;
    double low[64], size[64];
    int count = 1;
    low[0] = 0.0; size[0] = 1.0;
    while (count > 0) {
        const double from = low[--count], part = size[count];
        double centre2 = 0.0;
        for (int k = 0; k < 3; ++k) { const double c = a[k] + (from+0.5*part)*(b[k]-a[k]); centre2 += c*c; }
        if (centre2 < part*part*length*length && count+2 <= 64) {
            low[count] = from; size[count++] = 0.5*part;
            low[count] = from+0.5*part; size[count++] = 0.5*part;
            continue;
        }
        double r[3][mappedLinePoints], q[mappedLinePoints];
        for (int i = 0; i < n; ++i) {
            double point[3], value = density.constant;
            for (int k = 0; k < 3; ++k) { point[k] = a[k] + (from+part*x[i])*(b[k]-a[k]); r[k][i] = -point[k]; }
            for (int k = 0; k < 3; ++k) {
                value += density.slope[k]*point[k];
                for (int l = 0; l < 3; ++l) value += point[k]*density.hessian[k][l]*point[l];
            }
            q[i] = value*part*length*w[i];
        }
        lines.Add(r, q, n);
    }
    MappedSum<N> sum;
    lines.Finish(n, sum);
    for (int c = 0; c < 2; ++c) for (int k = 0; k < (L+1)*(L+1); ++k) t[c][k] -= normal[c]*sum.value[k];
}
// Degrees 1 to L of a face are written to t; degree 0 is not formed. axes: two orthonormal vectors in the plane and the normal.
template<int L, class Forms>
RAD_HDIV_MAPPED_HD inline void FaceTaylor(const double (&v)[3][3], const double (&axes)[3][3], const SimplexDensity& density,
                                          const MappedRules& rules, const Forms& forms, double (&t)[(L+1)*(L+1)])
{
    double field[3];
    for (double& value : t) value = 0.0;
    forms.Face(v, density, field);
    t[1] = -field[1]; t[2] = -field[0]; t[3] = -field[2];
    if constexpr (L > 1) {
        constexpr int size = L*L;   // degrees up to L-1
        double plane[2][size] = {};
        if (density.degree > 0)
            for (int c = 0; c < 2; ++c) {
                SimplexDensity slope;
                slope.degree = density.degree-1;
                for (int k = 0; k < 3; ++k) {
                    slope.constant += density.slope[k]*axes[c][k];
                    for (int l = 0; l < 3; ++l) slope.slope[k] += 2.0*density.hessian[k][l]*axes[c][l];
                }
                FaceTaylor<L-1>(v, axes, slope, rules, forms, plane[c]);
            }
        for (int i = 0; i < 3; ++i) {
            const double *a = v[i], *b = v[(i+1)%3], *inner = v[(i+2)%3];
            double along[2] = {}, side = 0.0;
            for (int k = 0; k < 3; ++k) for (int c = 0; c < 2; ++c) along[c] += (b[k]-a[k])*axes[c][k];
            const double length = std::sqrt(along[0]*along[0] + along[1]*along[1]);
            double normal[2] = {along[1]/length, -along[0]/length};
            for (int k = 0; k < 3; ++k) side += (inner[k]-a[k])*(normal[0]*axes[0][k] + normal[1]*axes[1][k]);
            if (side > 0.0) { normal[0] = -normal[0]; normal[1] = -normal[1]; }
            SubtractEdgeTaylor<L-1>(a, b, density, normal, rules, plane);
        }
        double across[size] = {};   // along the normal; its degree 0 is in the closed form
        for (int m = 1; m < L; ++m) {
            double slope[3][size] = {};
            for (int c = 0; c < 2; ++c) {
                DifferentiateTaylor(m, axes[2], 1.0, plane[c], slope[c]);
                DifferentiateTaylor(m, axes[c], -1.0, plane[c], slope[2]);
            }
            for (int c = 0; c < 3; ++c) MultiplyTaylor(m, axes[c], 1.0/m, slope[c], across);
            for (int c = 0; c < 2; ++c) MultiplyTaylor(m+1, axes[c], 1.0/(m+1), plane[c], t);
            MultiplyTaylor(m+1, axes[2], 1.0/(m+1), across, t);
        }
    }
}
RAD_HDIV_MAPPED_HD inline void FaceAxes(const double (&v)[3][3], double (&axes)[3][3])
{
    double e[2][3], length = 0.0;
    for (int k = 0; k < 3; ++k) { e[0][k] = v[1][k]-v[0][k]; e[1][k] = v[2][k]-v[0][k]; length += e[0][k]*e[0][k]; }
    for (int k = 0; k < 3; ++k) { axes[0][k] = e[0][k]/std::sqrt(length); }
    double n[3] = {e[0][1]*e[1][2]-e[0][2]*e[1][1], e[0][2]*e[1][0]-e[0][0]*e[1][2], e[0][0]*e[1][1]-e[0][1]*e[1][0]};
    const double area = std::sqrt(n[0]*n[0] + n[1]*n[1] + n[2]*n[2]);
    for (int k = 0; k < 3; ++k) axes[2][k] = n[k]/area;
    for (int k = 0; k < 3; ++k) axes[1][k] = axes[2][(k+1)%3]*axes[0][(k+2)%3] - axes[2][(k+2)%3]*axes[0][(k+1)%3];
}
// Adds a TRI (three vertices) or, with a linear density, a TET (four).
template<int L, class Forms>
RAD_HDIV_MAPPED_HD inline void AddTriTaylor(const double (&v)[3][3], const SimplexDensity& density, const MappedRules& rules, const Forms& forms, double* t)
{
    double axes[3][3], sum[(L+1)*(L+1)];
    FaceAxes(v, axes);
    FaceTaylor<L>(v, axes, density, rules, forms, sum);
    for (int k = 1; k < (L+1)*(L+1); ++k) t[k] += sum[k];
}
template<int L, class Forms>
RAD_HDIV_MAPPED_HD inline void AddTetTaylor(const double (&v)[4][3], const SimplexDensity& density, const MappedRules& rules, const Forms& forms, double* t)
{
    double field[3], body[(L+1)*(L+1)] = {}, unit[(L+1)*(L+1)] = {};
    const SimplexDensity one{1.0};
    forms.Cell(v, density, field);
    body[1] = -field[1]; body[2] = -field[0]; body[3] = -field[2];
    if constexpr (L > 1) {
        if (density.degree > 0) { forms.Cell(v, one, field); unit[1] = -field[1]; unit[2] = -field[0]; unit[3] = -field[2]; }
        for (int f = 0; f < 4; ++f) {
            double face[3][3], axes[3][3], sum[L*L], side = 0.0;
            for (int i = 0; i < 3; ++i) for (int k = 0; k < 3; ++k) face[i][k] = v[(f+1+i)%4][k];
            FaceAxes(face, axes);
            for (int k = 0; k < 3; ++k) side += (v[f][k]-face[0][k])*axes[2][k];
            const double outward = side > 0.0 ? -1.0 : 1.0;
            FaceTaylor<L-1>(face, axes, density, rules, forms, sum);
            for (int n = 2; n <= L; ++n) MultiplyTaylor(n, axes[2], -outward/n, sum, body);
            if (density.degree > 0) {
                FaceTaylor<L-1>(face, axes, one, rules, forms, sum);
                for (int n = 2; n <= L; ++n) MultiplyTaylor(n, axes[2], -outward/n, sum, unit);
            }
        }
        if (density.degree > 0) for (int n = 2; n <= L; ++n) MultiplyTaylor(n, density.slope, 1.0/n, unit, body);
    }
    for (int k = 1; k < (L+1)*(L+1); ++k) t[k] += body[k];
}

// field_taylor_limit instances, by the degree at run time.
template<class Call> RAD_HDIV_MAPPED_HD inline auto WithTaylorDegree(int degree, Call&& call)
{
    switch (degree) {
    case 1: return call(std::integral_constant<int, 1>());
    case 2: return call(std::integral_constant<int, 2>());
    case 3: return call(std::integral_constant<int, 3>());
    case 4: return call(std::integral_constant<int, 4>());
    case 5: return call(std::integral_constant<int, 5>());
    case 6: return call(std::integral_constant<int, 6>());
    case 7: return call(std::integral_constant<int, 7>());
    default: return call(std::integral_constant<int, field_taylor_limit>());
    }
}
template<int D> inline bool AddMappedTaylorOf(const MappedHost<D>& host, const MappedRules& rules, const double* target, int degree, double* t)
{
    return WithTaylorDegree(degree, [&](auto l) { return AddMappedTaylor<decltype(l)::value>(host, rules, target, t); });
}

// Adds an expansion: t_a = sum_c (-1)^|c| M_c/c! (a+c)!/a! t_(a+c)(1/r) over the moments M_c about the centre.
template<int L> RAD_HDIV_MAPPED_HD inline void AddFarTaylor(const FieldMultipole& host, const double* target, double* t)
{
    constexpr int P = field_multipole_order, top = P+L;
    const double distance2 = FieldSquaredDistance(target, host.center), inverse = MappedInverseRoot(distance2);
    const double ratio = std::sqrt(host.radius2)*inverse;
    const double x = (target[0]-host.center[0])*inverse, y = (target[1]-host.center[1])*inverse, z = (target[2]-host.center[2])*inverse;
    // Derivatives of 1/r at the unit vector divided by n!, for z exponents 0, 1, 2.
    double d[top+1][3][top+1];
    d[0][0][0] = 1.0;
    for (int n = 1; n <= top; ++n) {
        const double a = -(2*n-1)/(double(n)*n), b = -1/(double(n)*n);
        for (int s = 0; s <= (n < 2 ? 1 : 2); ++s)
            for (int i = 0; i <= n-s; ++i) {
                const int j = n-s-i;
                if (s == 2) { d[n][2][i] = -(d[n][0][i+2] + d[n][0][i]); continue; }
                double one = 0.0, two = 0.0;
                if (i > 0) one += i*x*d[n-1][s][i-1];
                if (j > 0) one += j*y*d[n-1][s][i];
                if (s > 0) one += z*d[n-1][0][i];
                if (i > 1) two += double(i)*(i-1)*d[n-2][s][i-2];
                if (j > 1) two += double(j)*(j-1)*d[n-2][s][i];
                d[n][s][i] = a*one + b*two;
            }
    }
    // Moments over c!, folded to z exponents 0 and 1 by the Laplace equation, with the powers of the ratio and the signs.
    double fold[P+1][P+1][P+1];   // [n][z][x]
    double power = 1.0, factorial[top+1];
    factorial[0] = 1.0;
    for (int n = 1; n <= top; ++n) factorial[n] = n*factorial[n-1];
    int index = 0;
    for (int n = 0; n <= P; ++n, power *= -ratio)
        for (int i = 0; i <= n; ++i)
            for (int j = 0; j <= n-i; ++j)
                fold[n][n-i-j][i] = power*host.moments[index++]/(factorial[i]*factorial[j]*factorial[n-i-j]);
    for (int n = 2; n <= P; ++n)
        for (int s = n; s >= 2; --s)
            for (int i = 0; i <= n-s; ++i) { fold[n][s-2][i+2] -= fold[n][s][i]; fold[n][s-2][i] -= fold[n][s][i]; }
    double scale = inverse;
    for (int m = 0; m <= L; ++m, scale *= inverse)
        for (int s = 0; s <= (m < 1 ? 0 : 1); ++s)
            for (int i = 0; i <= m-s; ++i) {
                double sum = 0.0;
                for (int n = 0; n <= P; ++n) {
                    double part = 0.0;
                    for (int e = 0; e <= (n < 1 ? 0 : 1); ++e) {
                        const double* row = d[n+m][s+e] + i;
                        for (int k = 0; k <= n-e; ++k) part += fold[n][e][k]*row[k];
                    }
                    sum += factorial[n+m]*part;
                }
                t[FieldTaylorIndex(m, i, s)] += scale*sum/(factorial[i]*factorial[m-s-i]);
            }
}

// Coefficients seen through an image T = mirror o rotation about z: Phi_T(x+h) = sign Phi(T^-1 x + T^-1 h).
template<int L> RAD_HDIV_MAPPED_HD inline void AddImageTaylor(const MappedImage& image, const double* seen, double* t)
{
    const double c = image.cosine, s = image.sine;
    for (int n = 0; n <= L; ++n)
        for (int e = 0; e <= (n < 1 ? 0 : 1); ++e) {
            const int m = n-e;
            double turned[L+1] = {};
            // u^i v^j with u = c h0 + s h1 and v = -s h0 + c h1, one factor at a time.
            for (int i = 0; i <= m; ++i) {
                double product[L+1] = {1.0};   // by the exponent of h0
                for (int f = 0; f < m; ++f) {
                    const double a = f < i ? c : -s, b = f < i ? s : c;
                    for (int k = f+1; k >= 0; --k) product[k] = b*(k <= f ? product[k] : 0.0) + a*(k > 0 ? product[k-1] : 0.0);
                }
                for (int k = 0; k <= m; ++k) turned[k] += seen[FieldTaylorIndex(n, i, e)]*product[k];
            }
            for (int k = 0; k <= m; ++k) {
                int flips = 0;
                if (image.mask&1) flips += k;
                if (image.mask&2) flips += m-k;
                if (image.mask&4) flips += e;
                t[FieldTaylorIndex(n, k, e)] += image.sign*(flips%2 ? -turned[k] : turned[k]);
            }
        }
}

} // namespace rad_hdiv

#undef RAD_HDIV_MAPPED_HD

#endif
