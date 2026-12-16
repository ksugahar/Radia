#pragma once

#include "rad_classic_field_kernel.h"
#include "rad_classic_bernstein.h"
#include "rad_constants.h"

#include <algorithm>
#include <array>
#include <stdexcept>

namespace rad_classic_field {

inline constexpr double FarMagnetDistanceRatio = 32.;
inline constexpr double FarCurrentDistanceRatio = 20.;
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
    double node[5], weight[5];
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
    {{-.90617984593866399280,-.53846931010568309104,0.,
       .53846931010568309104,.90617984593866399280},
     {.11846344252809454376,.23931433524968323402,.28444444444444444444,
      .23931433524968323402,.11846344252809454376}},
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

// Retain the measured tensor-product fast path for verified rectangular
// magnets. Faces use the same local coordinates as the general rule.
template<class FaceVertices>
inline bool TryFarRectangularMagnet(FaceVertices vertices, Vec3 offset,
                                   Vec3 density, Vec3& field)
{
    std::array<std::array<Vec3,4>,6> faces{};
    for(int f=0; f<6; ++f) {
        int count = 0;
        vertices(f,[&](Vec3 v) {
            if(count < 4) faces[f][count] = v;
            ++count;
        });
        if(count != 4) return false;
    }
    const Vec3 corner = faces[0][0];
    if(!OutsideFarBox(offset,FarDot(corner,corner),FarMagnetDistanceRatio)) return false;
    const Vec3 a = FarScale(faces[0][1]-corner,.5);
    const Vec3 b = FarScale(faces[0][3]-corner,.5);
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
            const Vec3 v = faces[f][j];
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

    return EvaluateFarBox<true>(offset,axis,half,density,field);
}

// Integrate the zero-net-charge surface source with the constant kernel
// removed. Form the kernel difference without subtracting close radii.
template<class FaceVertices>
inline bool EvaluateFarPolyhedron(int faces, FaceVertices vertices, Vec3 offset,
                                  Vec3 magnetization, Vec3& field)
{
    if(faces == 6 && TryFarRectangularMagnet(vertices,offset,magnetization,field)) return true;
    double radius2 = 0.;
    for(int f=0; f<faces; ++f)
        vertices(f,[&](Vec3 v) { radius2 = std::max(radius2,FarDot(v,v)); });
    if(!OutsideFarBox(offset,radius2,FarMagnetDistanceRatio)) return false;

    const double distance = std::sqrt(FarDot(offset,offset));
    const double radius = std::sqrt(radius2);
    // A single-face field scales as area/distance^2. Convert the bound
    // to the volume-source scale, which decays as 1/distance^3.
    const double ratio = distance/radius;
    const int order = BernsteinOrder(ratio-1.,
        BernsteinLogTarget(3.*FarBoxBernsteinConstant*ratio,FarBoxTolerance),4);
    if(order == 0) throw std::runtime_error("Far polyhedron quadrature order exceeds available rules");
    const auto& u_rule = FarBoxRules[order];
    const auto& v_rule = FarBoxRules[order-1];
    const Vec3 direction = FarScale(offset,1./distance);
    Vec3 integral{};
    for(int f=0; f<faces; ++f) {
        Vec3 anchor{}, previous{}, normal{};
        int count = 0;
        bool have_normal = false;
        vertices(f,[&](Vec3 vertex) {
            const Vec3 p = FarScale(vertex,1./distance);
            if(count == 0) anchor = p;
            if(count++ >= 2) {
                const Vec3 a = previous-anchor, b = p-anchor;
                const Vec3 cross = FarCross(a,b);
                const double area = std::sqrt(FarDot(cross,cross));
                if(have_normal && std::abs(FarDot(normal,b)) > 1.e-13*radius/distance)
                    throw std::runtime_error("Non-planar face in far polyhedron field");
                if(area > 0.) {
                    if(!have_normal) {
                        normal = FarScale(cross,1./area);
                        have_normal = true;
                    }
                    const double orientation = FarDot(normal,anchor) >= 0. ? 1. : -1.;
                    const double charge = orientation*FarDot(magnetization,cross);
                    // Duffy map. The extra u node integrates the Jacobian u.
                    for(int i=0; i<=order; ++i) {
                        const double u = .5*(1.+u_rule.node[i]);
                        const double weight = charge*u*u_rule.weight[i];
                        for(int j=0; j<order; ++j) {
                            const double v = .5*(1.+v_rule.node[j]);
                            const Vec3 source = anchor-FarScale(a,-u*(1.-v))-FarScale(b,-u*v);
                            const double delta = FarDot(source,source)-2.*FarDot(direction,source);
                            const double q = std::sqrt(1.+delta);
                            const double inverse_cube = 1./(q*q*q);
                            const double difference = -delta*(1.+q+q*q)/(1.+q)*inverse_cube;
                            integral += FarScale(FarScale(direction,difference)-FarScale(source,inverse_cube),
                                                 weight*v_rule.weight[j]);
                        }
                    }
                }
            }
            previous = p;
        });
    }
    field = FarScale(integral,RadConst::INV_FOUR_PI);
    return true;
}

} // namespace rad_classic_field
