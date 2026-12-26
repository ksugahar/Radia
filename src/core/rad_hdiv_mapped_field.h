#pragma once
// Field and field gradient of one mapped cell or face with a polynomial reference charge, at any target.
// Shared by the CPU evaluator and the device kernel. Conventions: r = target - source, no 1/(4 pi);
//   N = 3: sum of q r/|r|^3;   N = 6: sum of q (I/|r|^3 - 3 r r^t/|r|^5), stored as xx, yy, zz, xy, xz, yz.
// Outside, the host is bisected until every box is well separated from the target. In or on a cell, six cones from the target to
// the faces cancel the singularity of the field; the gradient is the principal value plus 4 pi/3 times the density.
// Every polynomial is expanded about the target or its nearest point, so a small distance keeps its relative accuracy.
#include <cmath>
#include <limits>
#include "rad_hdiv_quadrature.h"

#ifdef __CUDACC__
#define RAD_HDIV_MAPPED_HD __host__ __device__
#else
#define RAD_HDIV_MAPPED_HD
#endif

namespace rad_hdiv {

constexpr double mappedPi = 3.14159265358979323846;
constexpr double mappedTolerance = 1e-7;
constexpr double mappedTaylorRatio = 2.0;   // of the boxes for high derivatives; 1.5 serves the field and its gradient

// ---- Gauss rules. A rung compares a coarse and a fine one, rules 2r and 2r+1; the first four are also tried in turn on a whole host.
constexpr int mappedRungs = 3, mappedRulePoints = 60;
RAD_HDIV_MAPPED_HD constexpr int MappedRuleOrder(int rule) { return rule < 4 ? 4 + 2*rule : rule == 4 ? 14 : 18; }
RAD_HDIV_MAPPED_HD constexpr int MappedRuleFirst(int rule) { return rule < 4 ? rule*(rule + 3) : rule == 4 ? 28 : 42; }
static_assert(MappedRuleFirst(5) + MappedRuleOrder(5) == mappedRulePoints && MappedRuleFirst(3) + MappedRuleOrder(3) == MappedRuleFirst(4));
constexpr int mappedLinePoints = 18;   // the longest rule
struct MappedRules { double x[mappedRulePoints], w[mappedRulePoints]; };   // orders 4, 6, 8, 10, 14, 18 on [0, 1]
inline MappedRules MakeMappedRules()
{
    MappedRules rules{};
    for (int rule = 0; rule < 2*mappedRungs; ++rule) {
        const int n = MappedRuleOrder(rule);
        for (int i = 0; i < n; ++i) {
            double t = std::cos(mappedPi*(i + 0.75)/(n + 0.5)), slope = 1.0;
            for (int turn = 0; turn < 60; ++turn) {
                double p = 1.0, before = 0.0;
                for (int j = 0; j < n; ++j) {
                    const double older = before;
                    before = p;
                    p = ((2*j + 1)*t*before - j*older)/(j + 1);
                }
                slope = n*(t*p - before)/(t*t - 1.0);
                t -= p/slope;
            }
            rules.x[MappedRuleFirst(rule) + i] = 0.5*(1.0 + t);
            rules.w[MappedRuleFirst(rule) + i] = 1.0/((1.0 - t*t)*slope*slope);
        }
    }
    return rules;
}

// ---- Host. c[i + D j + D^2 k][0..2] is the map and c[..][3] the charge density in the reference measure, for u^i v^j w^k.
// D = 3 holds HEX and QUAD charges; D = 4 every host of a mixed mesh. The map has degree 2 per axis at most.
template<int D>
struct MappedHost {
    double c[D*D*D][4], nodes[27][3], centre[3], radius;
    int dimension;
};
template<int D> RAD_HDIV_MAPPED_HD constexpr int MappedStride(int axis) { return axis == 0 ? 1 : axis == 1 ? D : D*D; }

// Vector polynomial u^i v^j w^k with i < n, j, k < 3. Its Bernstein control points on a box enclose the image of the box.
struct MappedPolynomial { double c[54][3]; int n; };
// Box [lo, lo + len] of the reference host.
struct MappedBox { double lo[3] = {0.0, 0.0, 0.0}, len[3] = {1.0, 1.0, 1.0}; };

// Coefficients of one axis about `at`.
template<int D> RAD_HDIV_MAPPED_HD inline void ShiftMappedAxis(double (&t)[D], double at)
{
    for (int i = 0; i < D-1; ++i)
        for (int j = D-2; j >= i; --j) t[j] += at*t[j+1];
}

template<int D> RAD_HDIV_MAPPED_HD inline void MappedControlAxis(double (&c)[54][3], int size, int step, double low, double length)
{
    double factor[D];   // h^i / C(D-1, i)
    factor[0] = 1.0;
    for (int i = 1; i < D; ++i) factor[i] = factor[i-1]*length*i/(D-i);
    for (int block = 0; block < size; block += D*step)
        for (int m = block; m < block+step; ++m)
            for (int k = 0; k < 3; ++k) {
                double t[D];
                for (int i = 0; i < D; ++i) t[i] = c[m+i*step][k];
                ShiftMappedAxis<D>(t, low);
                for (int i = 1; i < D; ++i) t[i] *= factor[i];
                for (int i = 1; i < D; ++i)
                    for (int j = D-1; j >= i; --j) t[j] += t[j-1];
                for (int i = 0; i < D; ++i) c[m+i*step][k] = t[i];
            }
}
RAD_HDIV_MAPPED_HD inline void MappedControlPoints(MappedPolynomial& p, const MappedBox& box)
{
    const int n = p.n, size = 9*n;
    if (n == 6) MappedControlAxis<6>(p.c, size, 1, box.lo[0], box.len[0]);
    else MappedControlAxis<3>(p.c, size, 1, box.lo[0], box.len[0]);
    MappedControlAxis<3>(p.c, size, n, box.lo[1], box.len[1]);
    MappedControlAxis<3>(p.c, size, 3*n, box.lo[2], box.len[2]);
}
RAD_HDIV_MAPPED_HD inline double MappedCentre(const MappedPolynomial& control, double centre[3])   // returns the squared radius
{
    const int size = 9*control.n, last = control.n-1;
    double radius2 = 0.0;
    for (int a = 0; a < 3; ++a) {
        centre[a] = 0.0;
        for (int corner = 0; corner < 8; ++corner)
            centre[a] += 0.125*control.c[(corner&1)*last + control.n*((corner&2) + 3*(corner&4)/2)][a];
    }
    for (int m = 0; m < size; ++m) {
        double r = 0.0;
        for (int a = 0; a < 3; ++a) r += (control.c[m][a]-centre[a])*(control.c[m][a]-centre[a]);
        radius2 = std::fmax(radius2, r);
    }
    return radius2;
}
template<int D> RAD_HDIV_MAPPED_HD inline MappedPolynomial MappedGeometry(const MappedHost<D>& host)
{
    MappedPolynomial p;
    p.n = 3;
    for (int m = 0; m < 27; ++m)
        for (int a = 0; a < 3; ++a) p.c[m][a] = host.c[m%3 + D*(m/3%3) + D*D*(m/9)][a];
    return p;
}

// Q2 lattice nodes (0, 1/2, 1 per axis, u fastest) to monomials; the density starts at zero.
template<int D> inline void SetMappedHostGeometry(MappedHost<D>& host, const double* nodes, int dimension)
{
    constexpr double lagrange[3][3] = {{1, -3, 2}, {0, 4, -4}, {0, -1, 2}};
    const int count = dimension == 3 ? 27 : 9, depth = dimension == 3 ? 3 : 1;
    host = MappedHost<D>{};
    host.dimension = dimension;
    for (int n = 0; n < count; ++n) {
        for (int a = 0; a < 3; ++a) host.nodes[n][a] = nodes[3*n+a];
        for (int k = 0; k < depth; ++k)
            for (int j = 0; j < 3; ++j)
                for (int i = 0; i < 3; ++i) {
                    const double factor = lagrange[n%3][i]*lagrange[n/3%3][j]*(dimension == 3 ? lagrange[n/9][k] : 1.0);
                    for (int a = 0; a < 3; ++a) host.c[i + D*j + D*D*k][a] += factor*nodes[3*n+a];
                }
    }
    MappedPolynomial control = MappedGeometry(host);
    MappedControlPoints(control, MappedBox{});
    host.radius = std::sqrt(MappedCentre(control, host.centre));
}
// Host shapes, numbered like radia_hdiv_typed::HostType. A simplex or pyramid is collapsed onto the cube:
//   tet x = u(1-v)(1-w), y = v(1-w), z = w, measure (1-v)(1-w)^2;   pyramid x = u(1-w), y = v(1-w), z = w, measure (1-w)^2;
//   triangle and prism x = u(1-v), y = v, z = w, measure 1-v.
enum MappedShape : int { mappedHex = 0, mappedQuad = 1, mappedTet = 2, mappedTri = 3, mappedPyramid = 4, mappedPrism = 5 };
// Adds q times the reference monomial x^i y^j z^k of the host; (1, 1, -1) is the rational pyramid charge xy/(1-z).
// False, and nothing is added, when the collapsed monomial does not fit D.
template<int D> RAD_HDIV_MAPPED_HD inline bool AddMappedHostCharge(MappedHost<D>& host, int shape, const int* exponent, double q)
{
    const bool simplex = shape == mappedTet || shape == mappedTri || shape == mappedPrism;
    const int powerV = simplex ? 1 + exponent[0] : 0, first = exponent[2] > 0 ? exponent[2] : 0;
    const int powerW = shape == mappedTet || shape == mappedPyramid ? 2 + exponent[0] + exponent[1] + (exponent[2] < 0 ? -1 : 0) : 0;
    if (exponent[0] < 0 || exponent[1] < 0 || exponent[0] >= D || exponent[1]+powerV >= D || first+powerW >= D) return false;
    double outer = q;
    for (int k = 0; k <= powerW; ++k) {
        double inner = outer;
        for (int j = 0; j <= powerV; ++j) {
            host.c[exponent[0] + D*(exponent[1]+j) + D*D*(first+k)][3] += inner;
            inner *= -double(powerV-j)/(j+1);
        }
        outer *= -double(powerW-k)/(k+1);
    }
    return true;
}
// The same for a triangle or prism whose corners were turned by `turn` before the collapse: x and y are two of the three shares
// a, b, 1-a-b of the collapsed point.
template<int D> inline bool AddTurnedHostCharge(MappedHost<D>& host, int shape, int turn, const int* exponent, double q)
{
    if (turn == 0) return AddMappedHostCharge(host, shape, exponent, q);
    const int rest = exponent[turn == 1 ? 0 : 1], other = exponent[turn == 1 ? 1 : 0];   // the powers of 1-a-b and of the other share
    double outer = q;
    for (int i = 0; i <= rest; ++i) {
        double inner = outer;
        for (int j = 0; j <= rest-i; ++j) {   // (1-a-b)^rest
            const int turned[3] = {turn == 1 ? i+other : i, turn == 1 ? j : j+other, exponent[2]};
            if (!AddMappedHostCharge(host, shape, turned, inner)) return false;
            inner *= -double(rest-i-j)/(j+1);
        }
        outer *= -double(rest-i)/(i+1);
    }
    return true;
}
template<int D> RAD_HDIV_MAPPED_HD inline bool MappedHostCharged(const MappedHost<D>& host)
{
    for (int m = 0; m < D*D*D; ++m) if (host.c[m][3] != 0.0) return true;
    return false;
}

// ---- Integrand sums.
template<int N> struct MappedSum { double value[N] = {}, scale = 0.0; };
RAD_HDIV_MAPPED_HD inline double MappedInverseRoot(double r2)
{
#ifdef __CUDA_ARCH__
    return rsqrt(r2);
#else
    return 1.0/std::sqrt(r2);
#endif
}
RAD_HDIV_MAPPED_HD inline void AddMappedPoint(double x, double y, double z, double q, MappedSum<3>& sum)
{
    const double inverse = MappedInverseRoot(x*x + y*y + z*z), inverse2 = inverse*inverse, f = q*inverse*inverse2;
    sum.value[0] += f*x; sum.value[1] += f*y; sum.value[2] += f*z;
    sum.scale += std::fabs(q)*inverse2;
}
RAD_HDIV_MAPPED_HD inline void AddMappedPoint(double x, double y, double z, double q, MappedSum<6>& sum)
{
    const double inverse = MappedInverseRoot(x*x + y*y + z*z), inverse2 = inverse*inverse, f = q*inverse*inverse2, g = 3.0*f*inverse2;
    sum.value[0] += f - g*x*x; sum.value[1] += f - g*y*y; sum.value[2] += f - g*z*z;
    sum.value[3] -= g*x*y; sum.value[4] -= g*x*z; sum.value[5] -= g*y*z;
    sum.scale += std::fabs(f);
}
template<int N> RAD_HDIV_MAPPED_HD inline double MappedSize(const double* v)
{
    double sum = 0.0;
    for (int k = 0; k < N; ++k) sum += (k < 3 ? 1.0 : 2.0)*v[k]*v[k];
    return std::sqrt(sum);
}

// Collapse one axis at t: D*D rows over the other two axes (b fast, c slow); then a row at one more coordinate is a line.
template<int D> struct MappedLine { double c[D][4]; };
template<int D> RAD_HDIV_MAPPED_HD inline void MappedPlane(const MappedHost<D>& host, int axis, double t, int b, int c, double (&plane)[D*D][4])
{
    const int sa = MappedStride<D>(axis), sb = MappedStride<D>(b), sc = MappedStride<D>(c);
    for (int j = 0; j < D; ++j)
        for (int i = 0; i < D; ++i)
            for (int k = 0; k < 4; ++k) {
                double value = 0.0;
                for (int p = D-1; p >= 0; --p) value = value*t + host.c[i*sb + j*sc + p*sa][k];
                plane[i + D*j][k] = value;
            }
}
template<int D> RAD_HDIV_MAPPED_HD inline MappedLine<D> MappedRow(const double (&plane)[D*D][4], double t)
{
    MappedLine<D> line;
    for (int i = 0; i < D; ++i)
        for (int k = 0; k < 4; ++k) {
            double value = 0.0;
            for (int p = D-1; p >= 0; --p) value = value*t + plane[i + D*p][k];
            line.c[i][k] = value;
        }
    return line;
}
template<int D> RAD_HDIV_MAPPED_HD inline void MappedLinePoint(const MappedLine<D>& line, double t, double x[4])
{
    for (int k = 0; k < 4; ++k) {
        double value = 0.0;
        for (int p = D-1; p >= 0; --p) value = value*t + line.c[p][k];
        x[k] = value;
    }
}

// Result of one host. density and solid: density and solid angle of a cell that holds the target (gradient only).
template<int N> struct MappedPart { double scale = 0.0, coarse[N] = {}, fine[N] = {}, density = 0.0, solid = 0.0; int failed = 0; };
template<int N> RAD_HDIV_MAPPED_HD inline void KeepMappedSum(MappedPart<N>& part, const MappedSum<N>& sum, bool fine)
{
    for (int k = 0; k < N; ++k) (fine ? part.fine : part.coarse)[k] += sum.value[k];
    if (fine) part.scale += sum.scale;
}

// The points of all lines of a box, for integrands other than the field and its gradient (rad_hdiv_field_derivatives.h).
template<int N> struct MappedLineSum;
// Tensor rule on one box. `lane` of `lanes` takes its share of the lines; the CPU is lane 0 of 1.
template<int N, int D>
RAD_HDIV_MAPPED_HD inline void AddMappedBox(const MappedHost<D>& host, const MappedBox& box, const MappedRules& rules, int rule,
                                            const double* target, MappedSum<N>& sum, int lane, int lanes)
{
    const int n = MappedRuleOrder(rule);
    const double *x = rules.x + MappedRuleFirst(rule), *w = rules.w + MappedRuleFirst(rule);
    const bool cell = host.dimension == 3;
    const double measure = box.len[0]*box.len[1]*(cell ? box.len[2] : 1.0);
    double plane[D*D][4];
    int last = -1;
    if constexpr (N != 3 && N != 6) {
        MappedLineSum<N> lines_sum;
        for (int index = lane; index < (cell ? n*n : n); index += lanes) {
            const int k = index/n, j = index%n;
            if (k != last) { MappedPlane<D>(host, 2, cell ? box.lo[2] + box.len[2]*x[k] : 0.0, 0, 1, plane); last = k; }
            const MappedLine<D> line = MappedRow<D>(plane, box.lo[1] + box.len[1]*x[j]);
            const double weight = measure*w[j]*(cell ? w[k] : 1.0);
            double r[3][mappedLinePoints], q[mappedLinePoints];
            for (int i = 0; i < n; ++i) {
                double point[4];
                MappedLinePoint(line, box.lo[0] + box.len[0]*x[i], point);
                for (int a = 0; a < 3; ++a) r[a][i] = target[a]-point[a];
                q[i] = point[3]*weight*w[i];
            }
            lines_sum.Add(r, q, n);
        }
        lines_sum.Finish(n, sum);
    } else {
        for (int index = lane; index < (cell ? n*n : n); index += lanes) {
            const int k = index/n, j = index%n;
            if (k != last) { MappedPlane<D>(host, 2, cell ? box.lo[2] + box.len[2]*x[k] : 0.0, 0, 1, plane); last = k; }
            const MappedLine<D> line = MappedRow<D>(plane, box.lo[1] + box.len[1]*x[j]);
            const double weight = measure*w[j]*(cell ? w[k] : 1.0);
            for (int i = 0; i < n; ++i) {
                double point[4];
                MappedLinePoint(line, box.lo[0] + box.len[0]*x[i], point);
                AddMappedPoint(target[0]-point[0], target[1]-point[1], target[2]-point[2], point[3]*weight*w[i], sum);
            }
        }
    }
}

// ---- Bisection.
constexpr int mappedBoxDepth = 96;       // pending halves; a target on the surface of the host runs out of them
constexpr int mappedBoxLimit = 40000;    // boxes of one host
RAD_HDIV_MAPPED_HD inline bool HalveMappedBox(MappedBox* pending, int& count, const MappedBox& box, int axis)
{
    if (count + 2 > mappedBoxDepth) return false;
    for (int side = 0; side < 2; ++side) {
        MappedBox half = box;
        half.len[axis] *= 0.5;
        half.lo[axis] += side*half.len[axis];
        if (half.lo[axis] + 0.5*half.len[axis] == half.lo[axis]) return false;
        pending[count++] = half;
    }
    return true;
}
// Whether the image of the box is farther from the origin than ratio times its radius; otherwise the axis, from `first` on, along
// which the image varies most. `size2` returns the squared radius.
RAD_HDIV_MAPPED_HD inline bool MappedBoxApart(const MappedPolynomial& p, const MappedBox& box, double ratio, int first, int& axis,
                                              double* size2 = nullptr)
{
    MappedPolynomial control = p;
    MappedControlPoints(control, box);
    double centre[3], most = -1.0;
    const double radius2 = MappedCentre(control, centre);
    if (size2) *size2 = radius2;
    if (centre[0]*centre[0] + centre[1]*centre[1] + centre[2]*centre[2] > ratio*ratio*radius2) return true;
    for (int a = first; a < 3; ++a) {
        const int n = a == 0 ? p.n : 3, step = a == 0 ? 1 : a == 1 ? p.n : 3*p.n;
        double variation = 0.0;
        for (int m = 0; m < 9*p.n; ++m) {
            const int base = m - m/step%n*step;
            double r = 0.0;
            for (int k = 0; k < 3; ++k) r += (control.c[m][k]-control.c[base][k])*(control.c[m][k]-control.c[base][k]);
            variation = std::fmax(variation, r);
        }
        if (variation > most*(1.0 + 1e-9)) { most = variation; axis = a; }
    }
    return false;
}

// ---- The target in the host.
template<int D> RAD_HDIV_MAPPED_HD inline MappedHost<D> MappedHostAbout(const MappedHost<D>& host, const double* at)
{
    MappedHost<D> moved = host;
    for (int a = 0; a < host.dimension; ++a) {
        const int step = MappedStride<D>(a);
        for (int m = 0; m < D*D*D; ++m) {
            if (m/step%D) continue;
            for (int k = 0; k < 4; ++k) {
                double t[D];
                for (int i = 0; i < D; ++i) t[i] = moved.c[m+i*step][k];
                ShiftMappedAxis<D>(t, at[a]);
                for (int i = 0; i < D; ++i) moved.c[m+i*step][k] = t[i];
            }
        }
    }
    return moved;
}
// A reference point near the target, by one-axis Newton steps. It only sets the origin of the polynomials.
template<int D> RAD_HDIV_MAPPED_HD inline void MappedNearest(const MappedHost<D>& host, const double* target, double* u)
{
    for (int a = 0; a < 3; ++a) u[a] = a < host.dimension ? 0.5 : 0.0;
    for (int turn = 0; turn < 12; ++turn)
        for (int a = 0; a < host.dimension; ++a) {
            const int b = (a+1)%3, c = (a+2)%3;
            double part[3][3] = {}, top = 0.0, low = 0.0;
            for (int m = 0; m < 27; ++m) {
                const int e[3] = {m%3, m/3%3, m/9};
                const double factor = (e[b] == 0 ? 1.0 : e[b] == 1 ? u[b] : u[b]*u[b])*(e[c] == 0 ? 1.0 : e[c] == 1 ? u[c] : u[c]*u[c]);
                for (int k = 0; k < 3; ++k) part[e[a]][k] += factor*host.c[e[0] + D*e[1] + D*D*e[2]][k];
            }
            for (int k = 0; k < 3; ++k) {
                const double r = part[0][k] + u[a]*(part[1][k] + u[a]*part[2][k]) - target[k], slope = part[1][k] + 2.0*u[a]*part[2][k];
                top += r*slope;
                low += slope*slope;
            }
            if (low > 0.0) u[a] = std::fmin(1.0, std::fmax(0.0, u[a] - top/low));
        }
}
// True when the cell holds the target; a target within roundoff of a face gets exactly 0 or 1 there. The distance to the face
// decides, not a tolerance in reference coordinates: the gradient jumps across a face.
template<int D> RAD_HDIV_MAPPED_HD inline bool MappedHostHolds(const MappedHost<D>& host, const double* target, double* u)
{
    if (host.dimension != 3) return false;
    double distance2 = 0.0, size = host.radius;
    for (int k = 0; k < 3; ++k) {
        distance2 += (target[k]-host.centre[k])*(target[k]-host.centre[k]);
        size = std::fmax(size, 1e-2*std::fabs(target[k]));
    }
    if (!(distance2 <= host.radius*host.radius*(1.0 + 1e-9))) return false;
    const auto map = [&](const double*, const double* xi, double* x, double jacobian[3][3]) {
        const MappedHost<D> local = MappedHostAbout(host, xi);
        for (int k = 0; k < 3; ++k) {
            x[k] = local.c[0][k];
            for (int a = 0; a < 3; ++a) jacobian[k][a] = local.c[MappedStride<D>(a)][k];
        }
    };
    if (!HexInverse(&host.nodes[0][0], target, u, map)) return false;
    double normal[3][3] = {}, det = 0.0;
    for (int turn = 0; turn < 4; ++turn) {
        double x[3], jacobian[3][3], step[3];
        map(nullptr, u, x, jacobian);
        for (int a = 0; a < 3; ++a) {
            const int b = (a+1)%3, c = (a+2)%3;
            for (int k = 0; k < 3; ++k)
                normal[a][k] = jacobian[(k+1)%3][b]*jacobian[(k+2)%3][c] - jacobian[(k+2)%3][b]*jacobian[(k+1)%3][c];
        }
        det = jacobian[0][0]*normal[0][0] + jacobian[1][0]*normal[0][1] + jacobian[2][0]*normal[0][2];
        for (int a = 0; a < 3; ++a) {
            step[a] = 0.0;
            for (int k = 0; k < 3; ++k) step[a] += normal[a][k]*(target[k]-x[k]);
            step[a] /= det;
        }
        for (int a = 0; a < 3; ++a) u[a] += step[a];
    }
    for (int a = 0; a < 3; ++a) {
        const double slack = 1e-14*size*MappedSize<3>(normal[a])/std::fabs(det);
        if (!(u[a] >= -slack && u[a] <= 1.0 + slack)) return false;
        if (std::fabs(u[a]) <= slack) u[a] = 0.0;
        else if (std::fabs(u[a]-1.0) <= slack) u[a] = 1.0;
    }
    return true;
}

// ---- Target in or on the cell: cones x = t + u y(u, v, w) from the target to the six faces.
// Field: the factor u^2 of the cone cancels the singularity. Gradient: the integrand is F/u with F = q K(y); with F0 = F(u = 0) the
// principal value over a small physical ball is the sum over the cones of the integral of (F-F0)/u + F0 log|y0|, because K has zero
// mean over the sphere. MappedTotal adds the ball itself, 4 pi/3 times the density.
template<int N, int D>
RAD_HDIV_MAPPED_HD inline void AddMappedCones(const MappedHost<D>& host, const MappedRules& rules, int rung, const double* at,
                                              MappedPart<N>& part, int lane, int lanes)
{
    MappedHost<D> local = MappedHostAbout(host, at);
    for (int k = 0; k < 3; ++k) local.c[0][k] = 0.0;
    const double density = local.c[0][3], origin[3] = {0.0, 0.0, 0.0};
    const double *X = local.c[1], *Y = local.c[D], *Z = local.c[D*D];
    const double volume = std::fabs(X[0]*(Y[1]*Z[2]-Y[2]*Z[1]) - X[1]*(Y[0]*Z[2]-Y[2]*Z[0]) + X[2]*(Y[0]*Z[1]-Y[1]*Z[0]));
    part.density = density/volume;
    for (int face = 0; face < 6; ++face) {
        const int lead = face/2, b = (lead+1)%3, c = (lead+2)%3;
        const double extent = face%2 - at[lead];
        if (extent == 0.0) continue;
        MappedPolynomial blown;   // y(u, v, w) = (x - t)/u; v and w are measured from the target
        blown.n = 6;
        for (int m = 0; m < 54; ++m) for (int k = 0; k < 3; ++k) blown.c[m][k] = 0.0;
        for (int m = 1; m < 27; ++m) {
            const int e[3] = {m%3, m/3%3, m/9}, i = e[lead], j = e[b], l = e[c];
            for (int k = 0; k < 3; ++k)
                blown.c[i+j+l-1 + 6*(j+3*l)][k] = (i == 0 ? 1.0 : i == 1 ? extent : extent*extent)*local.c[e[0] + D*e[1] + D*D*e[2]][k];
        }
        MappedBox pending[mappedBoxDepth];
        pending[0] = MappedBox();
        pending[0].lo[1] = -at[b];
        pending[0].lo[2] = -at[c];
        int count = 1, axis = 0;
        for (int visited = 0; count > 0; ++visited) {
            if (visited == mappedBoxLimit) { part.failed = 1; return; }
            const MappedBox box = pending[--count];
            MappedBox start = box;
            start.lo[0] = start.len[0] = 0.0;
            if (!MappedBoxApart(blown, box, 1.5, 0, axis) || (N == 6 && !MappedBoxApart(blown, start, 1.5, 1, axis))) {
                if (!HalveMappedBox(pending, count, box, axis)) { part.failed = 1; return; }
                continue;
            }
            for (int fine = 0; fine < 2; ++fine) {
                const int rule = 2*rung + fine, n = MappedRuleOrder(rule);
                const double *x = rules.x + MappedRuleFirst(rule), *w = rules.w + MappedRuleFirst(rule);
                const double measure = std::fabs(extent)*box.len[0]*box.len[1]*box.len[2];
                double plane[D*D][4];
                int last = -1;
                MappedSum<N> sum;
                for (int index = lane; index < n*n; index += lanes) {
                    const int k = index/n, j = index%n;
                    const double u = box.lo[0] + box.len[0]*x[k], third = box.lo[2] + box.len[2]*x[j], weight = measure*w[k]*w[j];
                    if (k != last) { MappedPlane<D>(local, lead, extent*u, b, c, plane); last = k; }
                    const MappedLine<D> line = MappedRow<D>(plane, u*third);
                    for (int i = 0; i < n; ++i) {
                        const double second = box.lo[1] + box.len[1]*x[i], f = weight*w[i];
                        double point[4];
                        MappedLinePoint(line, u*second, point);
                        if constexpr (N == 3) {
                            AddMappedPoint(origin[0]-point[0], origin[1]-point[1], origin[2]-point[2], point[3]*u*u*f, sum);
                        } else {
                            MappedSum<N> whole, limit;
                            double y[3], y2 = 0.0;
                            for (int r = 0; r < 3; ++r) {
                                y[r] = local.c[MappedStride<D>(lead)][r]*extent + local.c[MappedStride<D>(b)][r]*second
                                     + local.c[MappedStride<D>(c)][r]*third;
                                y2 += y[r]*y[r];
                            }
                            AddMappedPoint(-point[0]/u, -point[1]/u, -point[2]/u, point[3], whole);
                            AddMappedPoint(-y[0], -y[1], -y[2], density, limit);
                            const double log = 0.5*std::log(y2);
                            if (fine) part.solid += f*volume/(y2*std::sqrt(y2));
                            for (int r = 0; r < N; ++r) sum.value[r] += f*((whole.value[r]-limit.value[r])/u + limit.value[r]*log);
                            sum.scale += f*(whole.scale + limit.scale*std::fabs(log));
                        }
                    }
                }
                KeepMappedSum(part, sum, fine != 0);
            }
        }
    }
}

// ---- One host at one target.
// A far host is integrated whole at every rung.
template<int D> RAD_HDIV_MAPPED_HD inline bool MappedHostFar(const MappedHost<D>& host, const double* target)
{
    double distance2 = 0.0;
    for (int k = 0; k < 3; ++k) distance2 += (target[k]-host.centre[k])*(target[k]-host.centre[k]);
    return distance2 > 4.0*host.radius*host.radius;
}
template<int N, int D>
RAD_HDIV_MAPPED_HD inline void IntegrateMappedWhole(const MappedHost<D>& host, const MappedRules& rules, int rung, const double* target,
                                                    MappedPart<N>& part, int lane = 0, int lanes = 1)
{
    for (int fine = 0; fine < 2; ++fine) {
        MappedSum<N> sum;
        AddMappedBox(host, MappedBox{}, rules, 2*rung+fine, target, sum, lane, lanes);
        KeepMappedSum(part, sum, fine != 0);
    }
}
// `at` is the reference point of a target in the cell, or null.
template<int N, int D>
RAD_HDIV_MAPPED_HD inline void IntegrateMappedHost(const MappedHost<D>& host, const MappedRules& rules, int rung, const double* target,
                                                   const double* at, MappedPart<N>& part, int lane = 0, int lanes = 1)
{
    if constexpr (N == 3 || N == 6) if (at) { AddMappedCones(host, rules, rung, at, part, lane, lanes); return; }
    if (MappedHostFar(host, target)) { IntegrateMappedWhole(host, rules, rung, target, part, lane, lanes); return; }
    // Nearer to a face than this, the side of the target and the field at an edge are lost in the roundoff of the coordinates.
    double nearest[3], offset[3], floor = host.radius, size2 = 0.0;
    for (int k = 0; k < 3; ++k) floor = std::fmax(floor, 2e-3*std::fabs(target[k]));   // 1e-12*2e-3: 9 roundings of a coordinate
    floor *= 1e-12;
    MappedNearest(host, target, nearest);
    MappedHost<D> local = MappedHostAbout(host, nearest);
    for (int k = 0; k < 3; ++k) { offset[k] = target[k]-local.c[0][k]; local.c[0][k] = 0.0; }
    MappedPolynomial seen = MappedGeometry(local);
    for (int k = 0; k < 3; ++k) seen.c[0][k] = -offset[k];
    MappedBox pending[mappedBoxDepth];
    pending[0] = MappedBox();
    for (int k = 0; k < 3; ++k) pending[0].lo[k] = -nearest[k];
    int count = 1, axis = 0;
    for (int visited = 0; count > 0; ++visited) {
        if (visited == mappedBoxLimit) { part.failed = 1; return; }
        const MappedBox box = pending[--count];
        if (!MappedBoxApart(seen, box, N == 3 || N == 6 ? 1.5 : mappedTaylorRatio, 0, axis, &size2)) {
            if (host.dimension == 2 && size2 <= floor*floor) { part.failed = 1; return; }
            // A face has no third axis: its map does not vary along it, so it is never chosen.
            if (!HalveMappedBox(pending, count, box, axis)) { part.failed = 1; return; }
            continue;
        }
        for (int fine = 0; fine < 2; ++fine) {
            MappedSum<N> sum;
            AddMappedBox(local, box, rules, 2*rung+fine, offset, sum, lane, lanes);
            KeepMappedSum(part, sum, fine != 0);
        }
    }
}
// Any other N holds derivatives of the potential (rad_hdiv_field_derivatives.h), judged degree by degree in units of their unsigned sums.
template<int N> RAD_HDIV_MAPPED_HD inline double MappedTaylorError(const MappedPart<N>& part);
template<int N> RAD_HDIV_MAPPED_HD inline double MappedReference(const MappedPart<N>& part)
{
    if constexpr (N == 3) return part.scale;
    else if constexpr (N == 6) return MappedSize<N>(part.fine);
    else return 1.0;
}
template<int N> RAD_HDIV_MAPPED_HD inline double MappedError(const MappedPart<N>& part)
{
    if constexpr (N != 3 && N != 6) return MappedTaylorError(part);
    double change[N];
    for (int k = 0; k < N; ++k) change[k] = part.coarse[k]-part.fine[k];
    return MappedSize<N>(change);
}
// The unsigned sum keeps the field estimate meaningful when signed charges nearly cancel. The gradient is judged against its own
// value: its unsigned sum grows like 1/distance beside a face.
template<int N> RAD_HDIV_MAPPED_HD inline bool MappedConverged(const MappedPart<N>& part)
{
    return MappedError(part) <= mappedTolerance*MappedReference(part);
}

// Adds the share of another lane; all lanes take the same boxes, so density and failure agree.
template<int N> RAD_HDIV_MAPPED_HD inline void MergeMappedLanes(MappedPart<N>& part, const MappedPart<N>& other)
{
    for (int k = 0; k < N; ++k) { part.coarse[k] += other.coarse[k]; part.fine[k] += other.fine[k]; }
    part.scale += other.scale;
    part.solid += other.solid;
}

// ---- Images T = mirror(mask) o rotation(angle about z) with a sign: E_T(x) = sign T E(T^-1 x), G_T = sign T G T^t.
struct MappedImage { int mask = 0; double sign = 1.0, cosine = 1.0, sine = 0.0; };
RAD_HDIV_MAPPED_HD inline void MappedImageValue(const MappedImage& image, const double* v, double* out, MappedSum<3>*)
{
    const double x = image.cosine*v[0]-image.sine*v[1], y = image.sine*v[0]+image.cosine*v[1];
    out[0] = image.sign*(image.mask&1 ? -x : x);
    out[1] = image.sign*(image.mask&2 ? -y : y);
    out[2] = image.sign*(image.mask&4 ? -v[2] : v[2]);
}
RAD_HDIV_MAPPED_HD inline void MappedImageValue(const MappedImage& image, const double* v, double* out, MappedSum<6>*)
{
    const double c = image.cosine, s = image.sine, a = image.mask&1 ? -1.0 : 1.0, b = image.mask&2 ? -1.0 : 1.0, d = image.mask&4 ? -1.0 : 1.0;
    out[0] = image.sign*(c*c*v[0] - 2.0*c*s*v[3] + s*s*v[1]);
    out[1] = image.sign*(s*s*v[0] + 2.0*c*s*v[3] + c*c*v[1]);
    out[2] = image.sign*v[2];
    out[3] = image.sign*a*b*(c*s*(v[0]-v[1]) + (c*c-s*s)*v[3]);
    out[4] = image.sign*a*d*(c*v[4]-s*v[5]);
    out[5] = image.sign*b*d*(s*v[4]+c*v[5]);
}

// Away from its bounding sphere the whole host is tried with orders 4, 6, 8 and 10. Halving costs several boxes of the higher orders, so
// it is left to the near targets and to those whose changes do not fall fast enough to converge by order 10.
// A small change alone proves nothing: two orders can agree by accident. Every change is therefore held to the least it can be trusted for.
// A line of half length a inside the sphere of radius R sees the target at a complex parameter on or outside the ellipse with
// rho = x + sqrt(x^2 - 1), x = sqrt((d/R)^2 - 1), so two more orders divide the error of a Gauss rule by rho^4. The error of order 2 is
// taken as the size of the integral over rho^2 (the density has degree two). The rate is asymptotic and derived for straight lines: this is
// a safeguard checked by constructed densities on straight and warped hosts, not a bound.
// The error of the newest value is its change times the ratio of the last two, held to a tenth of the tolerance.
template<int N, int D>
RAD_HDIV_MAPPED_HD inline bool MappedWholeLadder(const MappedHost<D>& host, const MappedRules& rules, const double* target, MappedPart<N>& part)
{
    double distance2 = 0.0, before = 0.0, last[N] = {};
    for (int k = 0; k < 3; ++k) distance2 += (target[k]-host.centre[k])*(target[k]-host.centre[k]);
    const double radius2 = host.radius*host.radius;
    if (!(distance2 > 3.5*radius2)) return false;   // nearer targets do not converge by order 10
    const double rho = std::sqrt(distance2/radius2 - 1.0) + std::sqrt(distance2/radius2 - 2.0), slowest = 1.0/(rho*rho*rho*rho);
    for (int rule = 0; rule < 4; ++rule) {
        MappedSum<N> sum;
        AddMappedBox(host, MappedBox{}, rules, rule, target, sum, 0, 1);
        part = MappedPart<N>();
        KeepMappedSum(part, sum, true);
        for (int k = 0; k < N; ++k) { part.coarse[k] = last[k]; last[k] = part.fine[k]; }
        if (rule == 0) continue;
        if (rule == 1) before = (N == 3 ? part.scale : N == 6 ? 2.4494897427831781*part.scale : 1.0)/(rho*rho);   // sqrt(6): norm of the gradient of a point charge
        const double latest = MappedError(part), limit = 0.1*mappedTolerance*MappedReference(part);
        if (rule > 1 && !(latest < before)) return false;
        const double change = std::fmax(latest, before*slowest), ratio = rule == 1 || before == 0.0 ? slowest : change/before;
        if (change <= 10.0*limit || change*ratio <= limit) {
            for (int k = 0; k < N; ++k) part.coarse[k] = part.fine[k];
            part.coarse[0] += change*ratio <= limit ? change*ratio : change;   // the error, for MappedError
            return true;
        }
        if (rule > 1 && change*ratio*ratio*ratio > limit) return false;
        before = change;
    }
    return false;
}
// The rung that follows the ladder: a far host is not halved and has used up orders 8 and 10.
template<int D> RAD_HDIV_MAPPED_HD inline int MappedFirstRung(const MappedHost<D>& host, const double* target, bool held)
{
    return !held && MappedHostFar(host, target) ? 2 : 1;
}

// ---- Sum over hosts and images at one target, on the CPU or reduced over device threads.
template<int N>
struct MappedTotal {
    double value[N] = {}, error = 0.0, size = 0.0, scale = 0.0, solid = 0.0, low = 0.0, high = 0.0;
    int failed = 0, holds = 0;
    RAD_HDIV_MAPPED_HD void Add(const MappedPart<N>& part, const MappedImage& image, bool held)
    {
        MappedTotal one;
        MappedImageValue(image, part.fine, one.value, static_cast<MappedSum<N>*>(nullptr));
        one.error = MappedError(part);
        one.size = MappedSize<N>(part.fine);
        one.scale = part.scale;
        one.failed = part.failed;
        if (held) { one.holds = 1; one.solid = part.solid; one.low = one.high = image.sign*part.density; }
        Merge(one);
    }
    RAD_HDIV_MAPPED_HD void Merge(const MappedTotal& o)
    {
        for (int k = 0; k < N; ++k) value[k] += o.value[k];
        error += o.error; size += o.size; scale += o.scale; solid += o.solid; failed += o.failed;
        if (o.holds) {
            low = holds ? std::fmin(low, o.low) : o.low;
            high = holds ? std::fmax(high, o.high) : o.high;
            if (!ReferenceFinite(o.low) || !ReferenceFinite(o.high)) failed += 1;   // fmin and fmax drop a NaN
            holds += o.holds;
        }
    }
    // False: a host failed, a value is not finite, the estimate is too large, or (gradient) the density jumps at the target by more
    // than the tolerance allows; the mean of a smaller jump is within the tolerance of both sides.
    // Where the cells that hold the target do not fill the sphere around it, the rest is vacuum of density zero.
    RAD_HDIV_MAPPED_HD bool Finish()
    {
        const double reference = N == 3 ? scale : size;
        bool good = !failed && ReferenceFinite(reference) && ReferenceFinite(error) && error <= mappedTolerance*reference;
        if (N == 6 && holds) {
            if (!(solid >= 4.0*mappedPi*(1.0 - 1e-5))) { low = std::fmin(low, 0.0); high = std::fmax(high, 0.0); }
            else if (!(solid <= 4.0*mappedPi*(1.0 + 1e-5))) good = false;
            for (int k = 0; k < 3; ++k) value[k] += 4.0*mappedPi/3.0*0.5*(low+high);
            good = good && 4.0*mappedPi/3.0*(high-low) <= mappedTolerance*reference;
        }
        for (int k = 0; k < N; ++k) good = good && ReferenceFinite(value[k]);
        return good;
    }
};

// Calls sample(point, charge) at a rule of eight points per axis, for the multipole moments of the host. It is exact for straight edges.
// Quadratic edges reach degree 24; 14 points per axis changed nothing measurable there.
template<int D, class Sample> RAD_HDIV_MAPPED_HD inline void SampleMappedHost(const MappedHost<D>& host, const MappedRules& rules, Sample&& sample)
{
    const double *x = rules.x + MappedRuleFirst(2), *w = rules.w + MappedRuleFirst(2);
    const int n = MappedRuleOrder(2);
    const bool cell = host.dimension == 3;
    for (int k = 0; k < (cell ? n : 1); ++k) {
        double plane[D*D][4];   // the host at this height, then on this line, by Horner's rule
        for (int m = 0; m < D*D; ++m) for (int c = 0; c < 4; ++c) {
            plane[m][c] = host.c[(cell ? (D-1)*D*D : 0)+m][c];
            if (cell) for (int e = D-2; e >= 0; --e) plane[m][c] = plane[m][c]*x[k]+host.c[e*D*D+m][c];
        }
        for (int j = 0; j < n; ++j) {
            double line[D][4];
            for (int m = 0; m < D; ++m) for (int c = 0; c < 4; ++c) {
                line[m][c] = plane[(D-1)*D+m][c];
                for (int e = D-2; e >= 0; --e) line[m][c] = line[m][c]*x[j]+plane[e*D+m][c];
            }
            for (int i = 0; i < n; ++i) {
                double value[4];
                for (int c = 0; c < 4; ++c) {
                    value[c] = line[D-1][c];
                    for (int e = D-2; e >= 0; --e) value[c] = value[c]*x[i]+line[e][c];
                }
                sample(value, value[3]*w[i]*w[j]*(cell ? w[k] : 1.0));
            }
        }
    }
}

// CPU evaluation of one host with its retries. Returns whether the cell holds the target.
template<int N, int D> inline bool EvaluateMappedHost(const MappedHost<D>& host, const MappedRules& rules, const double* target, MappedPart<N>& part)
{
    double reference[3];
    const bool held = MappedHostHolds(host, target, reference);
    part = MappedPart<N>();
    if (!MappedHostCharged(host) && !(N == 6 && held)) return held;
    if (!held && MappedWholeLadder(host, rules, target, part)) return held;
    for (int rung = MappedFirstRung(host, target, held); rung < mappedRungs; ++rung) {
        part = MappedPart<N>();
        IntegrateMappedHost(host, rules, rung, target, held ? reference : nullptr, part);
        if (part.failed || MappedConverged(part)) break;
    }
    return held;
}
// A face on a mirror plane coincides with its own image. When every image has the partner T mirror(axis) of opposite sign, all its
// terms cancel in pairs, and the face carries no field; its integral would be singular at a target on the plane.
inline bool MappedFaceCancels(const double* nodes, const MappedImage* images, int count)   // images[0] is the identity
{
    double size = 0.0;   // of the face, not its distance from the origin: a face near the plane is not on it
    for (int k = 3; k < 27; ++k) size = std::fmax(size, std::fabs(nodes[k]-nodes[k%3]));
    for (int axis = 0; axis < 3; ++axis) {
        double offset = 0.0;
        for (int k = 0; k < 9; ++k) offset = std::fmax(offset, std::fabs(nodes[3*k+axis]));
        bool cancels = offset <= 4.0*std::numeric_limits<double>::epsilon()*size;
        for (int i = 0; i < count && cancels; ++i) {
            const double x[3] = {0.3, 0.5, 0.7};
            double mirrored[3] = {x[0], x[1], x[2]}, here[3];
            mirrored[axis] = -mirrored[axis];
            MappedImageValue(images[i], x, here, static_cast<MappedSum<3>*>(nullptr));
            bool found = false;
            for (int j = 0; j < count && !found; ++j) {
                double there[3], distance = 0.0;
                MappedImageValue(images[j], mirrored, there, static_cast<MappedSum<3>*>(nullptr));
                for (int k = 0; k < 3; ++k) distance += std::fabs(here[k]*images[i].sign - there[k]*images[j].sign);
                found = distance < 1e-12 && images[i].sign == -images[j].sign;
            }
            cancels = found;
        }
        if (cancels) return true;
    }
    return false;
}

} // namespace rad_hdiv

#undef RAD_HDIV_MAPPED_HD
