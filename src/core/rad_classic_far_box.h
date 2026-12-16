#pragma once

#include "rad_classic_field_kernel.h"
#include "rad_classic_bernstein.h"
#include "rad_constants.h"

#include <algorithm>
#include <array>
#include <stdexcept>

#if !defined(__CUDACC__) && (defined(__AVX__) || (defined(_MSC_VER) && defined(_M_X64)))
#define RAD_CLASSIC_FAR_PACKED
#include <immintrin.h>
#if defined(_MSC_VER) && defined(_M_X64)
#include <intrin.h>
#endif
#endif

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
    std::array<Vec3,4> first;
    int first_count = 0;
    vertices(0,[&](Vec3 v) {
        if(first_count < 4) first[first_count] = v;
        ++first_count;
    });
    if(first_count != 4) return false;
    const Vec3 corner = first[0];
    if(!OutsideFarBox(offset,FarDot(corner,corner),FarMagnetDistanceRatio)) return false;
    const Vec3 a = FarScale(first[1]-corner,.5);
    const Vec3 b = FarScale(first[3]-corner,.5);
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
    const auto axis_aligned = [](Vec3 edge) {
        return int(edge.x != 0.) + int(edge.y != 0.) + int(edge.z != 0.) == 1;
    };
    const bool world_aligned = axis_aligned(a) && axis_aligned(b) && axis_aligned(h);
    const Vec3 extent = world_aligned
        ? Vec3{std::abs(a.x)+std::abs(b.x)+std::abs(h.x),
               std::abs(a.y)+std::abs(b.y)+std::abs(h.y),
               std::abs(a.z)+std::abs(b.z)+std::abs(h.z)}
        : half;
    const Vec3 limit = FarScale(extent,tolerance);
    unsigned sides = 0;
    for(int f=0; f<6; ++f) {
        int count = 0;
        bool fits = true;
        unsigned mask = 0;
        const auto qualify = [&](Vec3 v) {
            const Vec3 coordinates = world_aligned
                ? v : Vec3{FarDot(v,axis[0]),FarDot(v,axis[1]),FarDot(v,axis[2])};
            fits &= std::abs(std::abs(coordinates.x)-extent.x) <= limit.x &&
                    std::abs(std::abs(coordinates.y)-extent.y) <= limit.y &&
                    std::abs(std::abs(coordinates.z)-extent.z) <= limit.z;
            mask |= 1u << ((coordinates.x>0.) + 2*(coordinates.y>0.) + 4*(coordinates.z>0.));
            ++count;
        };
        if(f == 0) {
            for(Vec3 v : first) qualify(v);
        } else vertices(f,qualify);
        if(count != 4 || !fits) return false;
        switch(mask) {
        case 0x55: sides |= 1u; break;
        case 0xaa: sides |= 2u; break;
        case 0x33: sides |= 4u; break;
        case 0xcc: sides |= 8u; break;
        case 0x0f: sides |= 16u; break;
        case 0xf0: sides |= 32u; break;
        default: return false;
        }
    }
    if(sides != 0x3f) return false;

    return EvaluateFarBox<true>(offset,axis,half,density,field);
}

inline int FarPolyhedronOrder(double ratio)
{
    // Find each order's crossover once using the same source-scale
    // Bernstein bound. The clearance term grows faster than the target
    // beyond the switch, so the accepted ratios form a single interval.
    static const auto thresholds = [] {
        std::array<double,4> result{};
        const auto order_at = [](double ratio) {
            return BernsteinOrder(ratio-1.,
                BernsteinLogTarget(3.*FarBoxBernsteinConstant*ratio,FarBoxTolerance),4);
        };
        for(int n=1; n<=4; ++n) {
            const auto accepts = [&](double ratio) {
                const int order = order_at(ratio);
                return order > 0 && order <= n;
            };
            double low = FarMagnetDistanceRatio, high = low;
            while(!accepts(high)) high *= 2.;
            while(true) {
                const double mid = low+.5*(high-low);
                if(mid == low || mid == high) break;
                if(accepts(mid)) high = mid;
                else low = mid;
            }
            result[n-1] = high;
        }
        return result;
    }();
    for(int n=1; n<=4; ++n)
        if(ratio >= thresholds[n-1]) return n;
    return 0;
}

// Integrate the zero-net-charge surface source with the constant kernel
// removed. Form the kernel difference without subtracting close radii.
template<bool Packed, class FaceVertices>
#if defined(_MSC_VER) && defined(_M_X64)
__declspec(noinline)
#endif
inline bool EvaluateFarPolyhedronImpl(int faces, FaceVertices vertices, Vec3 offset,
                                  Vec3 magnetization, Vec3& field)
{
    // Small elements fit in a stack buffer. Reuse their transformed
    // vertices between the radius check and face quadrature.
    std::array<Vec3,24> stored_vertices;
    std::array<int,7> face_start{};
    int stored_count = 0;
    bool stored = faces <= 6;
    double radius2 = 0.;
    for(int f=0; f<faces; ++f) {
        vertices(f,[&](Vec3 v) {
            radius2 = std::max(radius2,FarDot(v,v));
            if(stored) {
                if(stored_count < static_cast<int>(stored_vertices.size()))
                    stored_vertices[stored_count++] = v;
                else stored = false;
            }
        });
        if(stored) face_start[f+1] = stored_count;
    }
    if(!OutsideFarBox(offset,radius2,FarMagnetDistanceRatio)) return false;

    const double distance = std::sqrt(FarDot(offset,offset));
    const double radius = std::sqrt(radius2);
    // A single-face field scales as area/distance^2. FarPolyhedronOrder
    // converts the bound to the volume-source scale, which decays as 1/distance^3.
    const int order = FarPolyhedronOrder(distance/radius);
    if(order == 0) throw std::runtime_error("Far polyhedron quadrature order exceeds available rules");
    const auto& u_rule = FarBoxRules[order];
    const auto& v_rule = FarBoxRules[order-1];
    const double inverse_distance = 1./distance;
    const double plane_tolerance = 1.e-13*radius*inverse_distance;
    const Vec3 direction = FarScale(offset,inverse_distance);
    Vec3 integral{};
#ifdef RAD_CLASSIC_FAR_PACKED
    __m256d one, twice, dx, dy, dz, v, v_weight, hx, hy, hz;
    if constexpr(Packed) {
        one = _mm256_set1_pd(1.);
        const __m256d half = _mm256_set1_pd(.5);
        twice = _mm256_set1_pd(2.);
        dx = _mm256_set1_pd(direction.x);
        dy = _mm256_set1_pd(direction.y);
        dz = _mm256_set1_pd(direction.z);
        v = _mm256_mul_pd(half,_mm256_add_pd(one,_mm256_loadu_pd(v_rule.node)));
        v_weight = _mm256_loadu_pd(v_rule.weight);
        hx = hy = hz = _mm256_setzero_pd();
    }
#endif
    for(int f=0; f<faces; ++f) {
        Vec3 anchor{}, previous{}, normal{};
        int count = 0;
        double normal2 = 0., orientation = 1.;
        const auto visit = [&](Vec3 vertex) {
            const Vec3 p = FarScale(vertex,inverse_distance);
            if(count == 0) anchor = p;
            if(count++ >= 2) {
                const Vec3 a = previous-anchor, b = p-anchor;
                const Vec3 cross = FarCross(a,b);
                const double height = FarDot(normal,b);
                if(normal2 > 0. && height*height > plane_tolerance*plane_tolerance*normal2)
                    throw std::runtime_error("Non-planar face in far polyhedron field");
                const double area2 = FarDot(cross,cross);
                if(area2 > 0.) {
                    if(normal2 == 0.) {
                        normal = cross;
                        normal2 = area2;
                        orientation = FarDot(normal,anchor) >= 0. ? 1. : -1.;
                    }
                    const double charge = orientation*FarDot(magnetization,cross);
                    // Duffy map. The extra u node integrates the Jacobian u.
                    for(int i=0; i<=order; ++i) {
                        const double u = .5*(1.+u_rule.node[i]);
                        const double weight = charge*u*u_rule.weight[i];
#ifdef RAD_CLASSIC_FAR_PACKED
                        if constexpr(Packed) {
                            // Each lane corresponds to one v node. Unused lanes
                            // have zero weight in the short Gauss rules.
                            const auto component = [&](double origin, double edge_a, double edge_b) {
                                return _mm256_add_pd(_mm256_set1_pd(origin+u*edge_a),
                                                     _mm256_mul_pd(v,_mm256_set1_pd(u*(edge_b-edge_a))));
                            };
                            const __m256d x = component(anchor.x,a.x,b.x);
                            const __m256d y = component(anchor.y,a.y,b.y);
                            const __m256d z = component(anchor.z,a.z,b.z);
                            const auto dot = [](__m256d x1, __m256d y1, __m256d z1,
                                                __m256d x2, __m256d y2, __m256d z2) {
                                return _mm256_add_pd(_mm256_add_pd(_mm256_mul_pd(x1,x2),
                                                                   _mm256_mul_pd(y1,y2)),
                                                     _mm256_mul_pd(z1,z2));
                            };
                            const __m256d delta = _mm256_sub_pd(dot(x,y,z,x,y,z),
                                                                _mm256_mul_pd(twice,dot(dx,dy,dz,x,y,z)));
                            const __m256d q2 = _mm256_add_pd(one,delta);
                            const __m256d q = _mm256_sqrt_pd(q2);
                            const __m256d plus = _mm256_add_pd(one,q);
                            const __m256d scale = _mm256_div_pd(_mm256_mul_pd(_mm256_set1_pd(weight),v_weight),
                                                               _mm256_mul_pd(_mm256_mul_pd(q2,q),plus));
                            const __m256d source_scale = _mm256_mul_pd(scale,plus);
                            const __m256d direction_scale = _mm256_mul_pd(
                                _mm256_sub_pd(_mm256_setzero_pd(),delta),
                                _mm256_mul_pd(scale,_mm256_add_pd(plus,q2)));
                            const auto accumulate = [&](__m256d sum, __m256d d, __m256d p) {
                                return _mm256_add_pd(sum,_mm256_sub_pd(_mm256_mul_pd(d,direction_scale),
                                                                      _mm256_mul_pd(p,source_scale)));
                            };
                            hx = accumulate(hx,dx,x);
                            hy = accumulate(hy,dy,y);
                            hz = accumulate(hz,dz,z);
                        } else
#endif
                        {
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
            }
            previous = p;
        };
        if(stored) {
            for(int i=face_start[f]; i<face_start[f+1]; ++i) visit(stored_vertices[i]);
        } else vertices(f,visit);
    }
#ifdef RAD_CLASSIC_FAR_PACKED
    if constexpr(Packed) {
        const auto sum = [](__m256d value) {
            const __m128d pair = _mm_add_pd(_mm256_castpd256_pd128(value),_mm256_extractf128_pd(value,1));
            return _mm_cvtsd_f64(_mm_add_sd(pair,_mm_unpackhi_pd(pair,pair)));
        };
        integral = {sum(hx),sum(hy),sum(hz)};
    }
#endif
    field = FarScale(integral,RadConst::INV_FOUR_PI);
    return true;
}

template<class FaceVertices>
inline bool EvaluateFarPolyhedron(int faces, FaceVertices vertices, Vec3 offset,
                                  Vec3 magnetization, Vec3& field)
{
    if(faces == 6 && TryFarRectangularMagnet(vertices,offset,magnetization,field)) return true;
#if defined(RAD_CLASSIC_FAR_PACKED) && defined(_MSC_VER) && defined(_M_X64)
    static const bool has_avx = [] {
        int info[4];
        __cpuid(info,1);
        constexpr int avx_and_osxsave = (1 << 28) | (1 << 27);
        return (info[2] & avx_and_osxsave) == avx_and_osxsave && (_xgetbv(0) & 6) == 6;
    }();
    if(has_avx) return EvaluateFarPolyhedronImpl<true>(faces,vertices,offset,magnetization,field);
#elif defined(RAD_CLASSIC_FAR_PACKED)
    return EvaluateFarPolyhedronImpl<true>(faces,vertices,offset,magnetization,field);
#endif
    return EvaluateFarPolyhedronImpl<false>(faces,vertices,offset,magnetization,field);
}

} // namespace rad_classic_field

#undef RAD_CLASSIC_FAR_PACKED
