#ifndef RAD_CLASSIC_HEX_INCLUDED
#define RAD_CLASSIC_HEX_INCLUDED
#include <cmath>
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
            const auto& v = faces[face];
            result += magnetized(v[0],v[1],v[2],magnetization,point,center);
            result += magnetized(v[0],v[2],v[3],magnetization,point,center);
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

template<class Faces, class V, class SolidAngle>
RAD_CLASSIC_HEX_HD bool HexahedronContains(const Faces& faces, int count, const V& point,
                                          SolidAngle solid_angle)
{
    const RAD_CLASSIC_REAL four_pi = RAD_CLASSIC_VALUE(4.0) * RAD_CLASSIC_VALUE(3.14159265358979323846);
    const RAD_CLASSIC_REAL tolerance = RAD_CLASSIC_VALUE(0.1);
    RAD_CLASSIC_REAL angle = RAD_CLASSIC_VALUE(0.);
    for(int face=0; face<count; ++face) {
        const auto& v = faces[face];
        angle += solid_angle(point,v[0],v[1],v[2]);
        angle += solid_angle(point,v[0],v[2],v[3]);
    }
    return std::fabs(std::fabs(angle) - four_pi) < four_pi * tolerance;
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

RAD_CLASSIC_HEX_HD inline Vec3 MagnetizedFace(
    const Vec3& V0, const Vec3& V1, const Vec3& V2,
    const Vec3& m, const Vec3& obsPoint, const Vec3& center)
{
    const auto basis = BuildFaceBasis(V0,V1,V2,center);
    if(!basis.valid) return {};
    const RAD_CLASSIC_REAL sigma = (m.x*basis.basis_c.x + m.y*basis.basis_c.y + m.z*basis.basis_c.z)
                         * basis.charge_sign;
#define RAD_CLASSIC_VEC Vec3
#define RAD_CLASSIC_MAX FaceMaximum
#define RAD_CLASSIC_INV_FOUR_PI RAD_CLASSIC_VALUE(RadConst::INV_FOUR_PI)
#include "rad_classic_face_magnetization.inc"
#undef RAD_CLASSIC_INV_FOUR_PI
#undef RAD_CLASSIC_MAX
#undef RAD_CLASSIC_VEC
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
