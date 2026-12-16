#pragma once

#include "rad_classic_field_kernel.h"
#include "rad_classic_bernstein.h"
#include "rad_constants.h"

#include <array>

namespace rad_classic_field {

inline constexpr double FarMagnetDistanceRatio = 32.;
inline constexpr double FarCurrentDistanceRatio = 24.;
inline constexpr double FarBoxTolerance = 1.e-10;
// Fitted in units of the leading-order source amplitude. The original fit
// used a different error normalization and underestimated some magnet cases.
inline constexpr double FarBoxBernsteinConstant = 128.;

inline double FarDot(Vec3 a, Vec3 b)
{
    return a.x*b.x + a.y*b.y + a.z*b.z;
}

inline Vec3 FarCross(Vec3 a, Vec3 b)
{
    return {a.y*b.z-a.z*b.y, a.z*b.x-a.x*b.z, a.x*b.y-a.y*b.x};
}

inline Vec3 FarScale(Vec3 v, double s)
{
    return {v.x*s,v.y*s,v.z*s};
}

inline bool OutsideFarBox(Vec3 offset, double radius2, double minimum_ratio)
{
    return radius2 > 0. && FarDot(offset,offset) >= minimum_ratio*minimum_ratio*radius2;
}

// Compare to the inverse of rho = t + sqrt(1+t*t). These thresholds give
// exactly ceil(log(3*C/tau)/(2*log(rho))) without transcendental work per pair.
inline int FarBoxOrder(double half, double clearance)
{
    static const auto threshold = [] {
        std::array<double,4> t{};
        const double exponent = BernsteinLogTarget(3.*FarBoxBernsteinConstant,FarBoxTolerance);
        for(int i=0; i<4; ++i) t[i] = BernsteinClearanceRatio(i+1,exponent);
        return t;
    }();
    for(int i=0; i<4; ++i)
        if(clearance >= threshold[i]*half) return i+1;
    return 0;
}

struct FarBoxRule {
    double node[4], weight[4];
};

inline constexpr FarBoxRule FarBoxRules[] = {
    {{0.},{1.}},
    {{-.57735026918962576451,.57735026918962576451},{.5,.5}},
    {{-.77459666924148337704,0.,.77459666924148337704},
     {5./18.,4./9.,5./18.}},
    {{-.86113631159405257522,-.33998104358485626480,
       .33998104358485626480,.86113631159405257522},
     {.17392742256872692869,.32607257743127307131,
      .32607257743127307131,.17392742256872692869}},
};

template<bool Magnetic>
inline bool EvaluateFarBox(Vec3 offset, const std::array<Vec3,3>& axis,
                           Vec3 half, Vec3 density, Vec3& field)
{
    const double radius2 = FarDot(half,half);
    constexpr double minimum_ratio = Magnetic ? FarMagnetDistanceRatio : FarCurrentDistanceRatio;
    if(!OutsideFarBox(offset,radius2,minimum_ratio) || !(half.x > 0. && half.y > 0. && half.z > 0.))
        return false;
    const double clearance = std::sqrt(FarDot(offset,offset))-std::sqrt(radius2);
    const int n0 = FarBoxOrder(half.x,clearance);
    const int n1 = FarBoxOrder(half.y,clearance);
    const int n2 = FarBoxOrder(half.z,clearance);
    const int count = n0*n1*n2;
    if(count == 0 || count > (Magnetic ? 64 : 36)) return false;

    const auto& q0 = FarBoxRules[n0-1];
    const auto& q1 = FarBoxRules[n1-1];
    const auto& q2 = FarBoxRules[n2-1];
    Vec3 integral{};
    if constexpr(Magnetic) {
        const Vec3 step0 = FarScale(axis[0],half.x);
        const Vec3 step1 = FarScale(axis[1],half.y);
        const Vec3 step2 = FarScale(axis[2],half.z);
        for(int i=0; i<n0; ++i) {
            const Vec3 r0 = offset-FarScale(step0,q0.node[i]);
            for(int j=0; j<n1; ++j) {
                const Vec3 r1 = r0-FarScale(step1,q1.node[j]);
                const double weight = q0.weight[i]*q1.weight[j];
                for(int k=0; k<n2; ++k) {
                    const Vec3 r = r1-FarScale(step2,q2.node[k]);
                    const double r2 = FarDot(r,r);
                    const double projection = 3.*FarDot(density,r)/r2;
                    const double scale = weight*q2.weight[k]/(r2*std::sqrt(r2));
                    integral += FarScale(FarScale(r,projection)-density,scale);
                }
            }
        }
    } else {
        // Current-block coordinates are axis aligned. Reuse the transverse
        // distance and integrate the scalar and axial terms along each column.
        for(int i=0; i<n0; ++i) {
            const double x = offset.x-half.x*q0.node[i];
            for(int j=0; j<n1; ++j) {
                const double y = offset.y-half.y*q1.node[j];
                const double transverse2 = x*x+y*y;
                double scalar = 0., axial = 0.;
                for(int k=0; k<n2; ++k) {
                    const double z = offset.z-half.z*q2.node[k];
                    const double r2 = transverse2+z*z;
                    const double term = q2.weight[k]/(r2*std::sqrt(r2));
                    scalar += term;
                    axial += z*term;
                }
                const double weight = q0.weight[i]*q1.weight[j];
                integral += FarScale({x*scalar,y*scalar,axial},weight);
            }
        }
        integral = FarCross(density,integral);
    }
    field = FarScale(integral,8.*half.x*half.y*half.z*RadConst::INV_FOUR_PI);
    return true;
}

template<class Faces, class V>
inline bool EvaluateFarMagnet(const Faces& faces, const V& center, const V& point,
                              const V& magnetization, V& field)
{
    const auto vector = [](const V& v) { return Vec3{v.x,v.y,v.z}; };
    const Vec3 c = vector(center), offset = vector(point)-c;
    const Vec3 corner = vector(faces[0][0])-c;
    if(!OutsideFarBox(offset,FarDot(corner,corner),FarMagnetDistanceRatio)) return false;

    const Vec3 a = FarScale(vector(faces[0][1])-vector(faces[0][0]),.5);
    const Vec3 b = FarScale(vector(faces[0][3])-vector(faces[0][0]),.5);
    const Vec3 h = FarScale(corner,-1.)-a-b;
    const Vec3 half{std::sqrt(FarDot(a,a)),std::sqrt(FarDot(b,b)),std::sqrt(FarDot(h,h))};
    if(!(half.x > 0. && half.y > 0. && half.z > 0.)) return false;
    const std::array<Vec3,3> axis{{FarScale(a,1./half.x),FarScale(b,1./half.y),FarScale(h,1./half.z)}};
    constexpr double tolerance = 1.e-13;
    if(std::abs(FarDot(axis[0],axis[1])) > tolerance ||
       std::abs(FarDot(axis[0],axis[2])) > tolerance ||
       std::abs(FarDot(axis[1],axis[2])) > tolerance) return false;

    // A general hexahedron can have warped faces or varying cross section.
    // Qualify the actual vertices before treating its volume as a rectangular box.
    constexpr std::array<unsigned,6> side_masks{0x55,0xaa,0x33,0xcc,0x0f,0xf0};
    unsigned sides = 0;
    for(int f=0; f<6; ++f) {
        unsigned mask = 0;
        for(int j=0; j<4; ++j) {
            const Vec3 v = vector(faces[f][j])-c;
            const double x = FarDot(v,axis[0]), y = FarDot(v,axis[1]), z = FarDot(v,axis[2]);
            if(std::abs(std::abs(x)-half.x) > tolerance*half.x ||
               std::abs(std::abs(y)-half.y) > tolerance*half.y ||
               std::abs(std::abs(z)-half.z) > tolerance*half.z) return false;
            mask |= 1u << ((x>0.) + 2*(y>0.) + 4*(z>0.));
        }
        for(unsigned side=0; side<side_masks.size(); ++side)
            if(mask == side_masks[side]) sides |= 1u << side;
    }
    if(sides != 0x3f) return false;

    Vec3 value{};
    if(!EvaluateFarBox<true>(offset,axis,half,vector(magnetization),value)) return false;
    field = V(value.x,value.y,value.z);
    return true;
}

} // namespace rad_classic_field
