#ifndef RAD_CLASSIC_HEX_INCLUDED
#define RAD_CLASSIC_HEX_INCLUDED
#include <cmath>
#include <cfloat>
#include <stdexcept>
#include "rad_classic_field_kernel.h"
#include "rad_constants.h"
#define RAD_CLASSIC_HEX_BODY
#include "rad_classic_hexahedron_kernel.h"
#if defined(__CUDACC__)
#define RAD_CLASSIC_DEVICE_FLOAT
#include "rad_classic_hexahedron_kernel.h"
#undef RAD_CLASSIC_DEVICE_FLOAT
#endif
#undef RAD_CLASSIC_HEX_BODY
#elif defined(RAD_CLASSIC_HEX_BODY)
#if defined(RAD_CLASSIC_DEVICE_FLOAT)
#define RAD_CLASSIC_NAMESPACE rad_classic_field_float
#define RAD_CLASSIC_REAL float
#define RAD_CLASSIC_HEX_HD __device__
#elif defined(__CUDACC__)
#define RAD_CLASSIC_NAMESPACE rad_classic_field
#define RAD_CLASSIC_REAL double
#define RAD_CLASSIC_HEX_HD __host__ __device__
#else
#define RAD_CLASSIC_NAMESPACE rad_classic_field
#define RAD_CLASSIC_REAL double
#define RAD_CLASSIC_HEX_HD
#endif
#define RAD_CLASSIC_VALUE(value) static_cast<RAD_CLASSIC_REAL>(value)

namespace RAD_CLASSIC_NAMESPACE {

#if defined(RAD_CLASSIC_DEVICE_FLOAT)
using std::sqrt;
#endif

template<class V>
RAD_CLASSIC_HEX_HD bool TraceVertexLess(const V& a, const V& b)
{
    if(a.x != b.x) return a.x < b.x;
    if(a.y != b.y) return a.y < b.y;
    return a.z < b.z;
}

template<class Face>
RAD_CLASSIC_HEX_HD int CanonicalQuadStart(const Face& vertices)
{
    int first = 0;
    for(int i=1; i<4; ++i)
        if(TraceVertexLess(vertices[i], vertices[first])) first = i;
    return first;
}

// A warped face represents the shorter diagonal split. At a numerical
// tie the centroid fan preserves all cyclic and reversed vertex orders.
template<class Face, class Triangle>
RAD_CLASSIC_HEX_HD void ForEachQuadTriangle(const Face& v, Triangle visit)
{
    const auto a = v[2]-v[0], b = v[3]-v[1];
    const auto aa = a.x*a.x+a.y*a.y+a.z*a.z;
    const auto bb = b.x*b.x+b.y*b.y+b.z*b.z;
    const auto scale = aa > bb ? aa : bb;
    using Coordinate = decltype(v[0].x);
    const auto epsilon = Coordinate(sizeof(Coordinate) == sizeof(float) ? FLT_EPSILON : DBL_EPSILON);
    const int canonical = CanonicalQuadStart(v);
    const int step = TraceVertexLess(v[(canonical+1)%4],v[(canonical+3)%4]) ? 1 : 3;
    const auto e = v[(canonical+step)%4]-v[canonical];
    const auto f = v[(canonical+3*step)%4]-v[canonical];
    const auto diagonal = v[(canonical+2)%4]-v[canonical];
    const auto volume = diagonal.x*(e.y*f.z-e.z*f.y)
                      + diagonal.y*(e.z*f.x-e.x*f.z)
                      + diagonal.z*(e.x*f.y-e.y*f.x);
    int first = canonical;
    // Planar faces retain the same triangles as adjacent planar elements.
    // Account for roundoff in the plane test, not in the observation point.
    if(std::fabs(volume) > 32*epsilon*scale*std::sqrt(scale)) {
        first = aa < bb ? 0 : 1;
        if(std::fabs(aa-bb) <= 32*epsilon*scale) {
            const Coordinate quarter = Coordinate(0.25);
            using V = decltype(v[0]-v[0]);
            const V center{
                (v[0].x*quarter+v[2].x*quarter)+(v[1].x*quarter+v[3].x*quarter),
                (v[0].y*quarter+v[2].y*quarter)+(v[1].y*quarter+v[3].y*quarter),
                (v[0].z*quarter+v[2].z*quarter)+(v[1].z*quarter+v[3].z*quarter)};
            for(int i=0; i<4; ++i) visit(v[i],v[(i+1)%4],center);
            return;
        }
    }
    visit(v[first],v[(first+1)%4],v[(first+2)%4]);
    visit(v[first],v[(first+2)%4],v[(first+3)%4]);
}

template<class Faces, class V, class MagnetizedTriangle, class ChargedQuad>
RAD_CLASSIC_HEX_HD V HexahedronH(const Faces& faces, const V& center, const V& magnetization,
                                const RAD_CLASSIC_REAL* sigma, int count, const V& point,
                                MagnetizedTriangle magnetized, ChargedQuad charged)
{
    V result{RAD_CLASSIC_VALUE(0.),RAD_CLASSIC_VALUE(0.),RAD_CLASSIC_VALUE(0.)};
    bool sigma_is_zero = true;
    for(int face=0; face<count && sigma_is_zero; ++face)
        if(sigma[face] != RAD_CLASSIC_VALUE(0.)) sigma_is_zero = false;
    if(sigma_is_zero && (magnetization.x != RAD_CLASSIC_VALUE(0.) || magnetization.y != RAD_CLASSIC_VALUE(0.) || magnetization.z != RAD_CLASSIC_VALUE(0.))) {
        for(int face=0; face<count; ++face) {
            ForEachQuadTriangle(faces[face], [&](const V& a, const V& b, const V& c) {
                result += magnetized(a,b,c,magnetization,point,center);
            });
        }
    } else {
        for(int face=0; face<count; ++face) {
            const V contribution = charged(face,sigma[face]);
            result.x += contribution.x;
            result.y += contribution.y;
            result.z += contribution.z;
        }
        result.x *= RAD_CLASSIC_VALUE(RadConst::INV_FOUR_PI);
        result.y *= RAD_CLASSIC_VALUE(RadConst::INV_FOUR_PI);
        result.z *= RAD_CLASSIC_VALUE(RadConst::INV_FOUR_PI);
    }
    return result;
}

template<class V>
RAD_CLASSIC_HEX_HD int OrderTriangleVertices(const V* (&v)[3])
{
    int sign = 1;
    for(int i=1; i<3; ++i) {
        for(int j=i; j>0 && TraceVertexLess(*v[j], *v[j-1]); --j) {
            const V* previous = v[j-1];
            v[j-1] = v[j];
            v[j] = previous;
            sign = -sign;
        }
    }
    return sign;
}

// Volatile intermediates enforce the rounding points of TwoSum and
// TwoProduct even when the caller permits reassociation and contraction.
RAD_CLASSIC_HEX_HD inline double TraceTwoSum(double a, double b, double& error)
{
    volatile double sum = a+b;
    volatile double b_virtual = sum-a;
    volatile double a_virtual = sum-b_virtual;
    volatile double a_error = a-a_virtual;
    volatile double b_error = b-b_virtual;
    error = a_error+b_error;
    return sum;
}

RAD_CLASSIC_HEX_HD inline double TraceTwoProduct(double a, double b, double& error)
{
    volatile double product = a*b;
    error = std::fma(a,b,-product);
    return product;
}

// The retained binary64 coordinates are integer multiples of 2^-252
// (1e-60 lies in binade 2^-200). Difference tails share that grid.
// Every determinant term and its product residual lies on the 2^-756
// grid, since each term uses at most three coordinate factors.
template<class V>
RAD_CLASSIC_HEX_HD V TraceSideCoordinates(const V& v)
{
    constexpr double floor = 1e-60;
    return {std::abs(v.x) < floor ? 0 : v.x,
            std::abs(v.y) < floor ? 0 : v.y,
            std::abs(v.z) < floor ? 0 : v.z};
}

#if defined(__CUDACC__) && !defined(_MSC_VER)
#define RAD_TRACE_NOINLINE __noinline__
#elif defined(_MSC_VER)
#define RAD_TRACE_NOINLINE __declspec(noinline)
#elif defined(__GNUC__)
#define RAD_TRACE_NOINLINE __attribute__((noinline))
#else
#define RAD_TRACE_NOINLINE
#endif

template<class V>
RAD_CLASSIC_HEX_HD RAD_TRACE_NOINLINE double TraceExactVolume(
    const V& v0, const V& v1, const V& v2, const V& point)
{
    const double left[3][3] = {{v0.x,v0.y,v0.z},{v1.x,v1.y,v1.z},{v2.x,v2.y,v2.z}};
    const double right[3][3] = {{point.x,point.y,point.z},{v0.x,v0.y,v0.z},{v0.x,v0.y,v0.z}};
    double difference[3][3][2];
    for(int row=0; row<3; ++row)
        for(int column=0; column<3; ++column)
            difference[row][column][1] = TraceTwoSum(
                left[row][column],-right[row][column],difference[row][column][0]);

    // Six permutations, eight products of difference components, and
    // at most four expansion terms per triple product.
    double expansion[192];
    int count = 0;
    const auto add = [&](double term) {
        if(term == 0.) return;
        int used = 0;
        for(int k=0; k<count; ++k) {
            double residual;
            term = TraceTwoSum(term,expansion[k],residual);
            if(residual != 0.) expansion[used++] = residual;
        }
        if(term != 0.) expansion[used++] = term;
        count = used;
    };
    for(int i=0; i<3; ++i) {
        for(int direction=1; direction<=2; ++direction) {
            const int j = (i+direction)%3, k = (i+2*direction)%3;
            for(double a : difference[0][i])
                for(double b : difference[1][j])
                    for(double c : difference[2][k]) {
                        if(a == 0. || b == 0. || c == 0.) continue;
                        if(direction == 2) c = -c;
                        double ab_error;
                        const double ab = TraceTwoProduct(a,b,ab_error);
                        double high_error, low_error;
                        const double high = TraceTwoProduct(ab,c,high_error);
                        const double low = TraceTwoProduct(ab_error,c,low_error);
                        add(low_error);
                        add(low);
                        add(high_error);
                        add(high);
                    }
        }
    }
    double volume = 0.;
    for(int i=0; i<count; ++i) volume += expansion[i];
    return volume;
}
#undef RAD_TRACE_NOINLINE

// Cross product of the two coordinate differences, retaining the tails
// that would otherwise disappear when a small displacement is subtracted
// from an edge endpoint far from the observation point.
RAD_CLASSIC_HEX_HD inline double TraceEdgeMinor(
    double x, double y, double px, double py, double qx, double qy)
{
    double ax_tail, ay_tail, ex_tail, ey_tail;
    const auto ax = TraceTwoSum(x,-px,ax_tail);
    const auto ay = TraceTwoSum(y,-py,ay_tail);
    const auto ex = TraceTwoSum(qx,-x,ex_tail);
    const auto ey = TraceTwoSum(qy,-y,ey_tail);
    double left_tail, right_tail;
    const auto left = TraceTwoProduct(ax,ey,left_tail);
    const auto right = TraceTwoProduct(ay,ex,right_tail);
    double leading_tail;
    const auto leading = TraceTwoSum(left,-right,leading_tail);
    const auto correction = leading_tail + (left_tail-right_tail)
        + (ax*ey_tail-ay*ex_tail) + (ax_tail*ey-ay_tail*ex)
        + (ax_tail*ey_tail-ay_tail*ex_tail);
    return leading+correction;
}

template<class V>
RAD_CLASSIC_HEX_HD RAD_CLASSIC_REAL TraceSolidAngle(
    const V& point, const V& v0, const V& v1, const V& v2)
{
    // Both sides of an interface must evaluate the same triangle arithmetic.
    const V* v[3] = {&v0, &v1, &v2};
    const int sign = OrderTriangleVertices(v);
    const auto a = *v[0]-point, b = *v[1]-point, c = *v[2]-point;
    const auto aa = a.x*a.x+a.y*a.y+a.z*a.z;
    const auto bb = b.x*b.x+b.y*b.y+b.z*b.z;
    const auto cc = c.x*c.x+c.y*c.y+c.z*c.z;
    const auto squared_scale = aa+bb+cc;
    // Leave headroom for the fourth-degree edge-distance intermediates.
    constexpr double limit = sizeof(RAD_CLASSIC_REAL) == sizeof(float) ? 1e8 : 1e70;
    if(!(squared_scale <= limit*limit)) {
#if defined(__CUDA_ARCH__)
        asm("trap;");
#else
        throw std::domain_error("Classic field coordinates exceed the solid-angle range");
#endif
    }
    const auto exact_side_volume = [&]() {
        return RAD_CLASSIC_VALUE(TraceExactVolume(
            TraceSideCoordinates(*v[0]), TraceSideCoordinates(*v[1]),
            TraceSideCoordinates(*v[2]), TraceSideCoordinates(point)));
    };
    const auto ab = *v[1]-*v[0], ac = *v[2]-*v[0];
    const RAD_CLASSIC_REAL nx = ab.y*ac.z-ab.z*ac.y;
    const RAD_CLASSIC_REAL ny = ab.z*ac.x-ab.x*ac.z;
    const RAD_CLASSIC_REAL nz = ab.x*ac.y-ab.y*ac.x;
    auto numerator = a.x*nx+a.y*ny+a.z*nz;
    const auto permanent = std::abs(a.x)*(std::abs(ab.y*ac.z)+std::abs(ab.z*ac.y))
                         + std::abs(a.y)*(std::abs(ab.z*ac.x)+std::abs(ab.x*ac.z))
                         + std::abs(a.z)*(std::abs(ab.x*ac.y)+std::abs(ab.y*ac.x));
    // With normal intermediates each contribution has three differences,
    // two products and at most five additions. gamma(10), including error
    // in the computed permanent, is below 16 times machine epsilon.
    constexpr auto epsilon = sizeof(RAD_CLASSIC_REAL) == sizeof(float) ? FLT_EPSILON : DBL_EPSILON;
    // Each ray moves by at most 2 sqrt(3) times the coordinate floor.
    // Multilinearity and Hadamard bound the volume perturbation by
    // 32 times the floor times the sum of squared ray lengths, with
    // a floor-squared term for rays shorter than the coordinate floor.
    // Refine whenever snapping can affect a rounded determinant.
    const auto snap_bound = (32e-60/epsilon)*(squared_scale + 1e-120);
    const bool exact_volume = std::abs(numerator) <= RAD_CLASSIC_VALUE(16.*epsilon)*permanent + snap_bound;
    if(exact_volume)
        numerator = exact_side_volume();
    if(numerator == RAD_CLASSIC_VALUE(0.)) return RAD_CLASSIC_VALUE(0.);
    const RAD_CLASSIC_REAL ra = std::sqrt(aa);
    const RAD_CLASSIC_REAL rb = std::sqrt(bb);
    const RAD_CLASSIC_REAL rc = std::sqrt(cc);
    const auto dot = [](const V& u, const V& w) {
        return u.x*w.x+u.y*w.y+u.z*w.z;
    };
    const auto dab = dot(a,b), dbc = dot(b,c), dca = dot(c,a);
    const auto radius_product = ra*rb*rc;
    auto denominator = radius_product + dab*rc + dca*rb + dbc*ra;
    // Re-evaluate the same angle in edge coordinates when cancellation
    // threatens the direct denominator. Choose the most antiparallel pair.
    if(std::abs(denominator) < RAD_CLASSIC_VALUE(0.125)*radius_product) {
        // Both atan2 arguments can now be small. A correct sign alone
        // cannot preserve the angle when the determinant has lost digits.
        // The forward bound gives less than 1e-13 radians of angle
        // error if the determinant exceeds 1/16 of the permanent.
        if(!exact_volume && std::abs(numerator) < RAD_CLASSIC_VALUE(0.0625)*permanent)
            numerator = exact_side_volume();
        int i = 0;
        if(dbc*ra < dab*rc) i = 1;
        if(dca*rb < (i == 0 ? dab*rc : dbc*ra)) i = 2;
        const V rays[3] = {a,b,c};
        const RAD_CLASSIC_REAL lengths[3] = {ra,rb,rc};
        const int j = (i+1)%3, k = (i+2)%3;
        const auto& u = rays[i];
        const auto& w = rays[k];
        const auto& start = *v[i];
        const auto& end = *v[j];
        const V wedge{
            RAD_CLASSIC_VALUE(TraceEdgeMinor(start.y,start.z,point.y,point.z,end.y,end.z)),
            RAD_CLASSIC_VALUE(TraceEdgeMinor(start.z,start.x,point.z,point.x,end.z,end.x)),
            RAD_CLASSIC_VALUE(TraceEdgeMinor(start.x,start.y,point.x,point.y,end.x,end.y))};
        const auto r = lengths[i];
        // r*s + u.v = |u cross v|^2 / (r*s - u.v).
        // Recover the perpendicular component of v from the same cross product.
        const auto pair = dot(wedge,wedge)/(r*lengths[j]-dot(u,rays[j]));
        const V perpendicular{wedge.y*u.z-wedge.z*u.y,
                              wedge.z*u.x-wedge.x*u.z,
                              wedge.x*u.y-wedge.y*u.x};
        denominator = pair*(lengths[k]+dot(u,w)/r)+dot(perpendicular,w)/r;
    }
    return RAD_CLASSIC_VALUE(2.*sign)*std::atan2(numerator, denominator);
}

RAD_CLASSIC_HEX_HD inline int TraceFaceVertexCount(int count, int) { return count; }

template<class Counts>
RAD_CLASSIC_HEX_HD int TraceFaceVertexCount(const Counts& counts, int face) { return counts[face]; }

// The oriented flux on a closed surface, with incident triangles omitted,
// gives the fraction of directions in the interior at the observation point.
template<class Faces, class V, class Counts>
RAD_CLASSIC_HEX_HD RAD_CLASSIC_REAL MagnetizationFraction(
    const Faces& faces, int count, const V& point, const Counts& vertices_per_face)
{
    auto lower = faces[0][0], upper = lower;
    for(int face=0; face<count; ++face) {
        for(int k=0; k<TraceFaceVertexCount(vertices_per_face, face); ++k) {
            const auto& v = faces[face][k];
            if(v.x < lower.x) lower.x = v.x;
            if(v.y < lower.y) lower.y = v.y;
            if(v.z < lower.z) lower.z = v.z;
            if(v.x > upper.x) upper.x = v.x;
            if(v.y > upper.y) upper.y = v.y;
            if(v.z > upper.z) upper.z = v.z;
        }
    }
    if(point.x < lower.x || point.x > upper.x || point.y < lower.y ||
       point.y > upper.y || point.z < lower.z || point.z > upper.z)
        return RAD_CLASSIC_VALUE(0.);

    RAD_CLASSIC_REAL angle = RAD_CLASSIC_VALUE(0.);
    for(int face=0; face<count; ++face) {
        const auto& v = faces[face];
        if(TraceFaceVertexCount(vertices_per_face, face) == 4) {
            ForEachQuadTriangle(v, [&](const V& a, const V& b, const V& c) {
                angle += TraceSolidAngle(point,a,b,c);
            });
        } else {
            angle += TraceSolidAngle(point,v[0],v[1],v[2]);
        }
    }
    return angle*RAD_CLASSIC_VALUE(RadConst::INV_FOUR_PI);
}

template<class V, class ChargedTriangle>
RAD_CLASSIC_HEX_HD V QuadChargeField(const V& obs, const V& V0, const V& V1,
                                    const V& V2, const V& V3, const V& center,
                                    RAD_CLASSIC_REAL sigma, ChargedTriangle evaluate)
{
    V H_total{RAD_CLASSIC_VALUE(0.0), RAD_CLASSIC_VALUE(0.0), RAD_CLASSIC_VALUE(0.0)};

    // Standard triangle split for quadrilateral
    // Triangle 1: V0, V1, V2 (indices 0, 1, 2)
    // Triangle 2: V0, V2, V3 (indices 0, 2, 3)
    V tri_verts[2][3] = {
        {V0, V1, V2},
        {V0, V2, V3}
    };

    for(int iTri = 0; iTri < 2; iTri++)
    {
        const V& T0 = tri_verts[iTri][0];
        const V& T1 = tri_verts[iTri][1];
        const V& T2 = tri_verts[iTri][2];

        // Compute triangle normal
        V edge1, edge2, tri_normal;
        edge1.x = T1.x - T0.x; edge1.y = T1.y - T0.y; edge1.z = T1.z - T0.z;
        edge2.x = T2.x - T0.x; edge2.y = T2.y - T0.y; edge2.z = T2.z - T0.z;

        tri_normal.x = edge1.y * edge2.z - edge1.z * edge2.y;
        tri_normal.y = edge1.z * edge2.x - edge1.x * edge2.z;
        tri_normal.z = edge1.x * edge2.y - edge1.y * edge2.x;

        RAD_CLASSIC_REAL norm_len = sqrt(tri_normal.x*tri_normal.x + tri_normal.y*tri_normal.y + tri_normal.z*tri_normal.z);
        if(norm_len < 1e-20) continue;

        // Normalize
        tri_normal.x /= norm_len;
        tri_normal.y /= norm_len;
        tri_normal.z /= norm_len;

        // Compute triangle center
        V tri_center;
        tri_center.x = (T0.x + T1.x + T2.x) / RAD_CLASSIC_VALUE(3.0);
        tri_center.y = (T0.y + T1.y + T2.y) / RAD_CLASSIC_VALUE(3.0);
        tri_center.z = (T0.z + T1.z + T2.z) / RAD_CLASSIC_VALUE(3.0);

        // Check if normal points outward (away from element center)
        V to_center;
        to_center.x = tri_center.x - center.x;
        to_center.y = tri_center.y - center.y;
        to_center.z = tri_center.z - center.z;

        RAD_CLASSIC_REAL dot_prod = tri_normal.x * to_center.x + tri_normal.y * to_center.y + tri_normal.z * to_center.z;

        // Sign factor: +1 if normal points outward, -1 if inward
        RAD_CLASSIC_REAL sign_factor = (dot_prod >= RAD_CLASSIC_VALUE(0.0)) ? RAD_CLASSIC_VALUE(1.0) : -RAD_CLASSIC_VALUE(1.0);

        // Compute field from this triangle with sign-corrected sigma
        V H_tri = evaluate(obs, T0, T1, T2, sigma * sign_factor);

        H_total.x += H_tri.x;
        H_total.y += H_tri.y;
        H_total.z += H_tri.z;
    }

    return H_total;
}

struct Vec2 { RAD_CLASSIC_REAL x, y; };
struct FaceBasis {
    Vec3 vertices[3];
    Vec3 basis_a, basis_b, basis_c, face_origin;
    Vec2 local_v[3];
    RAD_CLASSIC_REAL charge_sign, EPSG;
    RAD_CLASSIC_REAL DS[3], XD[3], YD[3];
    bool valid;
};

RAD_CLASSIC_HEX_HD inline RAD_CLASSIC_REAL FaceMaximum(RAD_CLASSIC_REAL a, RAD_CLASSIC_REAL b) { return a<b ? b : a; }

RAD_CLASSIC_HEX_HD inline FaceBasis BuildFaceBasis(
    const Vec3& V0, const Vec3& V1, const Vec3& V2, const Vec3& elemCentroid)
{
    FaceBasis basis{};
    auto fill = [&]() {
#define RAD_CLASSIC_VEC Vec3
#define RAD_CLASSIC_VEC2 Vec2
#define RAD_CLASSIC_MAX FaceMaximum
#include "rad_classic_face_basis.inc"
#undef RAD_CLASSIC_MAX
#undef RAD_CLASSIC_VEC2
#undef RAD_CLASSIC_VEC
    };
    fill();
    return basis;
}

RAD_CLASSIC_HEX_HD inline Vec3 MagnetizedFaceField(
    const FaceBasis& basis, RAD_CLASSIC_REAL orientation, const Vec3& m, const Vec3& obsPoint)
{
    if(!basis.valid) return {};
    const RAD_CLASSIC_REAL sigma = (m.x*basis.basis_c.x + m.y*basis.basis_c.y + m.z*basis.basis_c.z)*orientation;
#define RAD_CLASSIC_VEC Vec3
#define RAD_CLASSIC_MAX FaceMaximum
#define RAD_CLASSIC_INV_FOUR_PI RAD_CLASSIC_VALUE(RadConst::INV_FOUR_PI)
#include "rad_classic_face_magnetization.inc"
#undef RAD_CLASSIC_INV_FOUR_PI
#undef RAD_CLASSIC_MAX
#undef RAD_CLASSIC_VEC
}

RAD_CLASSIC_HEX_HD inline Vec3 MagnetizedFace(
    const Vec3& V0, const Vec3& V1, const Vec3& V2,
    const Vec3& m, const Vec3& obsPoint, const Vec3& center)
{
    const Vec3* vertices[3] = {&V0, &V1, &V2};
    OrderTriangleVertices(vertices);
    const auto basis = BuildFaceBasis(*vertices[0], *vertices[1], *vertices[2], center);
    return MagnetizedFaceField(basis,basis.charge_sign,m,obsPoint);
}

RAD_CLASSIC_HEX_HD inline Vec3 OrientedMagnetizedFace(
    const Vec3& v0, const Vec3& v1, const Vec3& v2, const Vec3& m, const Vec3& obsPoint)
{
    const Vec3* vertices[3] = {&v0, &v1, &v2};
    const int sign = OrderTriangleVertices(vertices);
    const auto basis = BuildFaceBasis(*vertices[0], *vertices[1], *vertices[2], *vertices[0]);
    return MagnetizedFaceField(basis,RAD_CLASSIC_VALUE(sign),m,obsPoint);
}

RAD_CLASSIC_HEX_HD inline Vec3 ChargedFace(const Vec3& obs, const Vec3& v0,
                                         const Vec3& v1, const Vec3& v2, RAD_CLASSIC_REAL sigma)
{
#define RAD_CLASSIC_VEC Vec3
#include "rad_classic_face_charge.inc"
#undef RAD_CLASSIC_VEC
}

RAD_CLASSIC_HEX_HD inline RAD_CLASSIC_REAL SolidAngle(const Vec3& obs, const Vec3& v0,
                                           const Vec3& v1, const Vec3& v2)
{
#define RAD_CLASSIC_VEC Vec3
#include "rad_classic_solid_angle.inc"
#undef RAD_CLASSIC_VEC
}

} // namespace RAD_CLASSIC_NAMESPACE

#undef RAD_CLASSIC_VALUE
#undef RAD_CLASSIC_REAL
#undef RAD_CLASSIC_NAMESPACE
#undef RAD_CLASSIC_HEX_HD
#endif
