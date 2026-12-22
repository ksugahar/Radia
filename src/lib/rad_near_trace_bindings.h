#pragma once

#include <array>
#include <atomic>
#include <cmath>
#include <limits>
#include <vector>

namespace radia_near_trace {
struct Vec {
    double x, y, z;
    Vec operator+(Vec b) const { return {x+b.x, y+b.y, z+b.z}; }
    Vec operator-(Vec b) const { return {x-b.x, y-b.y, z-b.z}; }
    Vec operator*(double a) const { return {x*a, y*a, z*a}; }
    Vec operator/(double a) const { return {x/a, y/a, z/a}; }
};
inline double Dot(Vec a, Vec b) { return (a.x*b.x + a.y*b.y) + a.z*b.z; }
inline Vec Cross(Vec a, Vec b) {
    return {a.y*b.z-a.z*b.y, a.z*b.x-a.x*b.z, a.x*b.y-a.y*b.x};
}
inline double Norm(Vec a) { return std::sqrt(Dot(a,a)); }

struct Panel {
    std::array<Vec,3> vertex, tangent, edge_direction;
    Vec cross, normal, center;
    double area2, radius;
    explicit Panel(const double* coordinates) {
        for (int j=0; j<3; ++j)
            vertex[j]={coordinates[3*j],coordinates[3*j+1],coordinates[3*j+2]};
        cross=Cross(vertex[1]-vertex[0],vertex[2]-vertex[0]);
        area2=Norm(cross);
        if (!(area2>0) || !std::isfinite(area2))
            throw std::invalid_argument("degenerate near-trace triangle");
        normal=cross/area2;
        center=(vertex[0]+vertex[1]+vertex[2])/3.;
        radius=0;
        for (int j=0; j<3; ++j) {
            const auto edge=vertex[(j+1)%3]-vertex[j];
            tangent[j]=edge/Norm(edge);
            edge_direction[j]=Cross(tangent[j],normal);
            radius=std::max(radius,Norm(vertex[j]-center));
        }
    }
};

inline bool Integrate(const Panel& target, const Panel& source, const double* rule,
                      size_t count, double* result) {
    for (int j=0; j<9; ++j) result[j]=0;
    const double plane_tolerance=32*std::numeric_limits<double>::epsilon()*std::sqrt(target.area2);
    bool coplanar=true;
    for (auto vertex : source.vertex)
        coplanar &= std::abs(Dot(vertex-target.vertex[0],target.normal))<=plane_tolerance;
    if (coplanar) return true;
    constexpr double inv_four_pi=0.079577471545947667884;
    for (size_t q=0; q<count; ++q,rule+=4) {
        const auto x=target.vertex[0]*rule[0]+target.vertex[1]*rule[1]+target.vertex[2]*rule[2];
        std::array<Vec,3> v;
        std::array<double,3> d;
        for (int j=0; j<3; ++j) {
            v[j]=source.vertex[j]-x;
            d[j]=Norm(v[j]);
        }
        const double height=Dot(x-source.vertex[0],source.normal);
        const double angle=2*std::atan2(std::abs(Dot(v[0],Cross(v[1],v[2]))),
            d[0]*d[1]*d[2]+(Dot(v[0],v[1])*d[2]+Dot(v[1],v[2])*d[0]+Dot(v[2],v[0])*d[1]));
        Vec edges{0,0,0};
        for (int j=0; j<3; ++j) {
            const auto tangent=source.tangent[j];
            const double offset=Norm(Cross(v[j],tangent));
            if (offset==0) return false;
            const double integral=std::asinh(Dot(v[(j+1)%3],tangent)/offset)
                                  -std::asinh(Dot(v[j],tangent)/offset);
            edges=edges+source.edge_direction[j]*integral;
        }
        const auto gradient=(source.normal*((height>0)-(height<0))*angle+edges)*inv_four_pi;
        for (int j=0; j<3; ++j) {
            const auto applied=Cross(target.cross,Cross((x-source.vertex[j])/source.area2,gradient));
            for (int i=0; i<3; ++i)
                result[3*i+j]+=rule[3]*Dot((x-target.vertex[i])/target.area2,applied);
        }
    }
    return true;
}

inline py::array_t<double> Blocks(
    py::array_t<double,py::array::c_style|py::array::forcecast> triangles,
    py::array_t<int,py::array::c_style|py::array::forcecast> signs,
    py::array_t<int64_t,py::array::c_style|py::array::forcecast> target,
    py::array_t<int64_t,py::array::c_style|py::array::forcecast> source,
    py::array_t<double,py::array::c_style|py::array::forcecast> low,
    py::array_t<double,py::array::c_style|py::array::forcecast> high) {
    if (triangles.ndim()!=3 || triangles.shape(1)!=3 || triangles.shape(2)!=3 ||
        signs.ndim()!=2 || signs.shape(0)!=triangles.shape(0) || signs.shape(1)!=3 ||
        target.ndim()!=1 || source.ndim()!=1 || target.size()!=source.size() ||
        low.ndim()!=2 || high.ndim()!=2 || low.shape(1)!=4 || high.shape(1)!=4)
        throw std::invalid_argument("invalid near-trace array dimensions");
    const auto n=target.size();
    py::array_t<double> out({n,py::ssize_t{3},py::ssize_t{3}});
    std::vector<Panel> panels;
    panels.reserve(triangles.shape(0));
    for (py::ssize_t j=0; j<triangles.shape(0); ++j) panels.emplace_back(triangles.data()+9*j);
    const auto *t=target.data(), *s=source.data();
    const auto *orientation=signs.data();
    auto *values=out.mutable_data();
    const auto *low_data=low.data(), *high_data=high.data();
    const auto low_count=low.shape(0), high_count=high.shape(0);
    std::atomic<int> failure{0};
    {
        py::gil_scoped_release release;
        ngcore::ParallelFor(ngcore::IntRange(n), [&](size_t k) {
            if (t[k]<0 || s[k]<0 || size_t(t[k])>=panels.size() || size_t(s[k])>=panels.size()) {
                failure.store(1,std::memory_order_relaxed);
                return;
            }
            const auto& a=panels[t[k]];
            const auto& b=panels[s[k]];
            const bool separated=Norm(a.center-b.center)>=2*(a.radius+b.radius);
            auto *block=values+9*k;
            if (!Integrate(a,b,separated?low_data:high_data,separated?low_count:high_count,block)) {
                failure.store(2,std::memory_order_relaxed);
                return;
            }
            for (int i=0; i<3; ++i)
                for (int j=0; j<3; ++j)
                    block[3*i+j]*=orientation[3*t[k]+i]*orientation[3*s[k]+j];
        });
    }
    if (failure.load()==1) throw std::invalid_argument("near-trace pair index out of range");
    if (failure.load()==2) throw std::invalid_argument("source edge line coincides with a quadrature point");
    return out;
}
}
