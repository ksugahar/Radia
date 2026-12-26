#include "rad_hdiv_field_evaluator.h"

#include "rad_hdiv_field_tree.h"
#include "rad_hdiv_field_derivatives.h"
#include <type_traits>

#ifndef RADIA_FIELD_SERIAL_ONLY
#include <core/taskmanager.hpp>
#endif

#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdint>
#include <iomanip>
#include <limits>
#include <mutex>
#include <numeric>
#include <sstream>
#include <stdexcept>

#define RAD_FIELD_NAMESPACE rad_hdiv
#define RAD_FIELD_KERNEL
#include "rad_field_source_kernel.inc"
#undef RAD_FIELD_KERNEL
#undef RAD_FIELD_NAMESPACE

namespace rad_hdiv {
namespace {

using CompensatedVec3 = FieldCompensated3;

using Vec = std::array<double, 3>;

double Dot(const Vec& a, const Vec& b) {
    return a[0]*b[0] + a[1]*b[1] + a[2]*b[2];
}

Vec Cross(const Vec& a, const Vec& b) {
    return {a[1]*b[2] - a[2]*b[1],
            a[2]*b[0] - a[0]*b[2],
            a[0]*b[1] - a[1]*b[0]};
}

double Norm(const Vec& a) {
    return std::sqrt(Dot(a, a));
}

double Det(const Vec& a, const Vec& b, const Vec& c) {
    return Dot(a, Cross(b, c));
}

// Polynomial coefficients are monomials of (x - origin).  The kernels see the
// source and the target translated by the same origin.
using TetSource = FieldTetSource;

using TriSource = FieldTriSource;

using CubicTriSource = FieldCubicTriSource;



using CurvedTetSource = FieldCurvedTetSource;

using CurvedTriSource = FieldCurvedTriSource;

struct PointSource {
    Vec position{};
    double strength = 0.0;
};

using SourceKind = FieldSourceKind;

struct FieldTriangleSurfaces {
    const std::vector<TriSource>& triangles;
    std::size_t count;
    void vertices(std::size_t index,double v[9]) const {
        for(int i=0;i<3;++i)for(int k=0;k<3;++k)v[3*i+k]=triangles[index].v[i][k];
    }
    double center(std::size_t index,const double*,int k) const {
        return triangles[index].origin[k];
    }
    double charge(std::size_t index,const double*,const double* point) const {
        const auto& source=triangles[index];
        return TrianglePolynomialCharge(source.sigma0,source.slope,source.hessian,source.origin,point);
    }
};
} // namespace

std::runtime_error UndefinedTriangleField(const char* operation, std::size_t index,
                                          const double r[3], const char* reason) {
    std::ostringstream message;
    message << std::setprecision(std::numeric_limits<double>::max_digits10)
            << operation << ": " << reason
            << " for TRI source " << index << " at target ("
            << r[0] << ", " << r[1] << ", " << r[2] << ')';
    return std::runtime_error(message.str());
}

namespace {

struct SourceAtom {
    SourceKind kind = SourceKind::Point;
    std::size_t index = 0;
    Vec center{};
    Vec lower{};
    Vec upper{};
    double charge = 0.0;
    Vec raw_first{};
    std::array<double, 9> raw_second{};
};

struct ImageTerm {
    int mask = 0;
    double sign = 1.0;
    double angle = 0.0;                 // rotation about +z; 0 == pure mirror (the historical path)
};

struct TreeNode {
    std::size_t begin = 0;
    std::size_t end = 0;
    int left = -1;
    int right = -1;
    Vec center{};
    Vec lower{};
    Vec upper{};
    double radius = 0.0;
    double charge = 0.0;
    Vec dipole{};
    std::array<double, 9> second{};

    bool IsLeaf() const { return left < 0; }
};

constexpr std::array<double, 4> GL_X = {
    0.06943184420297371, 0.33000947820757187,
    0.6699905217924281, 0.9305681557970262
};
constexpr std::array<double, 4> GL_W = {
    0.1739274225687269, 0.3260725774312731,
    0.3260725774312731, 0.1739274225687269
};
constexpr std::array<double, 5> GL5_X = {
    0.04691007703066802, 0.23076534494715845, 0.5,
    0.7692346550528415, 0.9530899229693319
};
constexpr std::array<double, 5> GL5_W = {
    0.11846344252809454, 0.23931433524968323, 0.28444444444444444,
    0.23931433524968323, 0.11846344252809454
};

int PolynomialIndex(int ax, int ay, int az) {
    const int degree=ax+ay+az;
    int index=0;
    for(int d=0;d<degree;++d)index+=(d+1)*(d+2)/2;
    for(int x=0;x<ax;++x)index+=degree-x+1;
    return index+ay;
}

double TetDensity(const TetSource& source, const Vec& x) {
    double powers[3][7]{};
    for (int axis = 0; axis < 3; ++axis) {
        powers[axis][0] = 1.0;
        for (int degree = 1; degree <= source.degree; ++degree)
            powers[axis][degree] = powers[axis][degree-1]*(x[axis]-source.origin[axis]);
    }
    double value=0.0;
    for(int total=0;total<=source.degree;++total)
        for(int ax=0;ax<=total;++ax)
            for(int ay=0;ay<=total-ax;++ay){
                const int az=total-ax-ay;
                value+=source.coefficient[PolynomialIndex(ax,ay,az)]*
                    powers[0][ax]*powers[1][ay]*powers[2][az];
            }
    return value;
}

void AddMoment(SourceAtom& atom, const Vec& x, double dq) {
    atom.charge += dq;
    for (int i = 0; i < 3; ++i) {
        atom.raw_first[i] += dq * x[i];
        for (int j = 0; j < 3; ++j)
            atom.raw_second[3*i+j] += dq * x[i] * x[j];
    }
}

template <std::size_t N>
void SetBounds(SourceAtom& atom, const double (&vertices)[N][3]) {
    for (int k = 0; k < 3; ++k) {
        atom.lower[k] = atom.upper[k] = vertices[0][k];
        for (std::size_t i = 1; i < N; ++i) {
            atom.lower[k] = std::min(atom.lower[k], vertices[i][k]);
            atom.upper[k] = std::max(atom.upper[k], vertices[i][k]);
        }
        atom.center[k] = 0.5 * (atom.lower[k] + atom.upper[k]);
    }
}

SourceAtom MakeTetAtom(const TetSource& source, std::size_t index) {
    SourceAtom atom;
    atom.kind = SourceKind::Tet;
    atom.index = index;
    SetBounds(atom, source.v);
    const Vec e1 = {source.v[1][0]-source.v[0][0], source.v[1][1]-source.v[0][1], source.v[1][2]-source.v[0][2]};
    const Vec e2 = {source.v[2][0]-source.v[0][0], source.v[2][1]-source.v[0][1], source.v[2][2]-source.v[0][2]};
    const Vec e3 = {source.v[3][0]-source.v[0][0], source.v[3][1]-source.v[0][1], source.v[3][2]-source.v[0][2]};
    const double jacobian = std::fabs(Det(e1, e2, e3));
    const int quadrature_order = source.degree > 3 ? 5 : 4;
    auto point = [&](int i) { return quadrature_order == 5 ? GL5_X[i] : GL_X[i]; };
    auto weight = [&](int i) { return quadrature_order == 5 ? GL5_W[i] : GL_W[i]; };
    for (int iu = 0; iu < quadrature_order; ++iu)
        for (int iv = 0; iv < quadrature_order; ++iv)
            for (int iw = 0; iw < quadrature_order; ++iw) {
        const double u = point(iu), v = point(iv), w = point(iw);
        const double l0 = (1.0-u)*(1.0-v)*(1.0-w);
        const double l1 = u;
        const double l2 = (1.0-u)*v;
        const double l3 = (1.0-u)*(1.0-v)*w;
        Vec x{};
        for (int k = 0; k < 3; ++k)
            x[k] = l0*source.v[0][k] + l1*source.v[1][k] + l2*source.v[2][k] + l3*source.v[3][k];
        const double rho = TetDensity(source,x);
        const double quadrature_weight = weight(iu)*weight(iv)*weight(iw)
                                       * jacobian*(1.0-u)*(1.0-u)*(1.0-v);
        AddMoment(atom, x, rho*quadrature_weight);
    }
    return atom;
}

SourceAtom MakeTriAtom(const TriSource& source, std::size_t index) {
    SourceAtom atom;
    atom.kind = SourceKind::Triangle;
    atom.index = index;
    SetBounds(atom, source.v);
    const Vec e1 = {source.v[1][0]-source.v[0][0], source.v[1][1]-source.v[0][1], source.v[1][2]-source.v[0][2]};
    const Vec e2 = {source.v[2][0]-source.v[0][0], source.v[2][1]-source.v[0][1], source.v[2][2]-source.v[0][2]};
    const double jacobian = Norm(Cross(e1, e2));
    for (int iu = 0; iu < 4; ++iu) for (int iv = 0; iv < 4; ++iv) {
        const double u = GL_X[iu], v = GL_X[iv];
        const double l0 = (1.0-u)*(1.0-v);
        const double l1 = u;
        const double l2 = (1.0-u)*v;
        Vec x{};
        for (int k = 0; k < 3; ++k)
            x[k] = l0*source.v[0][k] + l1*source.v[1][k] + l2*source.v[2][k];
        const Vec y = {x[0]-source.origin[0], x[1]-source.origin[1], x[2]-source.origin[2]};
        double sigma = source.sigma0 + source.slope[0]*y[0]
                     + source.slope[1]*y[1] + source.slope[2]*y[2];
        for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j)
            sigma += y[i]*source.hessian[i][j]*y[j];
        const double weight = GL_W[iu]*GL_W[iv]*jacobian*(1.0-u);
        AddMoment(atom, x, sigma*weight);
    }
    return atom;
}

SourceAtom MakeCubicTriAtom(const CubicTriSource& source, std::size_t index) {
    SourceAtom atom;
    atom.kind = SourceKind::CubicTriangle;
    atom.index = index;
    SetBounds(atom, source.v);
    const Vec e1 = {source.v[1][0]-source.v[0][0], source.v[1][1]-source.v[0][1], source.v[1][2]-source.v[0][2]};
    const Vec e2 = {source.v[2][0]-source.v[0][0], source.v[2][1]-source.v[0][1], source.v[2][2]-source.v[0][2]};
    const double jacobian = Norm(Cross(e1, e2));
    for (int iu = 0; iu < 4; ++iu) for (int iv = 0; iv < 4; ++iv) {
        const double u = GL_X[iu], v = GL_X[iv];
        const double l0 = (1.0-u)*(1.0-v);
        const double l1 = u;
        const double l2 = (1.0-u)*v;
        Vec x{};
        for (int k = 0; k < 3; ++k)
            x[k] = l0*source.v[0][k] + l1*source.v[1][k] + l2*source.v[2][k];
        double powers[3][5]{};
        for (int axis = 0; axis < 3; ++axis) {
            powers[axis][0] = 1.0;
            for (int degree = 1; degree <= source.degree; ++degree)
                powers[axis][degree] = powers[axis][degree-1]*(x[axis]-source.origin[axis]);
        }
        double sigma = 0.0;
        for(int total=0;total<=source.degree;++total)
            for(int ax=0;ax<=total;++ax)
                for(int ay=0;ay<=total-ax;++ay){
                    const int az=total-ax-ay;
                    sigma += source.coefficient[PolynomialIndex(ax,ay,az)]
                           * powers[0][ax]*powers[1][ay]*powers[2][az];
                }
        const double weight = GL_W[iu]*GL_W[iv]*jacobian*(1.0-u);
        AddMoment(atom, x, sigma*weight);
    }
    return atom;
}

SourceAtom MakePointAtom(const PointSource& source, std::size_t index) {
    SourceAtom atom;
    atom.kind = SourceKind::Point;
    atom.index = index;
    atom.center = atom.lower = atom.upper = source.position;
    AddMoment(atom, source.position, source.strength);
    return atom;
}





SourceAtom MakeCurvedTetAtom(const CurvedTetSource& source, std::size_t index, bool reference_charge) {
    SourceAtom atom;
    atom.kind = SourceKind::CurvedTet;
    atom.index = index;
    SetBounds(atom, source.nodes);
    for (int ia = 0; ia < 4; ++ia) for (int ib = 0; ib < 4; ++ib) for (int ic = 0; ic < 4; ++ic) {
        const double a = GL_X[ia], b = GL_X[ib], c = GL_X[ic];
        const double xi = a;
        const double eta = b*(1.0-a);
        const double zeta = c*(1.0-a)*(1.0-b);
        double x[3], jacobian;
        CurvedTetMapMeasure(source.nodes, xi, eta, zeta, x, jacobian);
        const double weight = GL_W[ia]*GL_W[ib]*GL_W[ic]
                            *(1.0-a)*(1.0-a)*(1.0-b)*(reference_charge ? 1.0 : jacobian);
        AddMoment(atom, {x[0], x[1], x[2]},
                  CurvedTetDensity(source, xi, eta, zeta)*weight);
    }
    return atom;
}

SourceAtom MakeCurvedTriAtom(const CurvedTriSource& source, std::size_t index, bool reference_charge) {
    SourceAtom atom;
    atom.kind = SourceKind::CurvedTriangle;
    atom.index = index;
    SetBounds(atom, source.nodes);
    for (int iu = 0; iu < 4; ++iu) for (int iv = 0; iv < 4; ++iv) {
        const double xi = GL_X[iu];
        const double eta = GL_X[iv]*(1.0-xi);
        double x[3], jacobian;
        CurvedTriMapMeasure(source.nodes, xi, eta, x, jacobian);
        const double weight = GL_W[iu]*GL_W[iv]*(1.0-xi)*(reference_charge ? 1.0 : jacobian);
        AddMoment(atom, {x[0], x[1], x[2]}, CurvedTriDensity(source, xi, eta)*weight);
    }
    return atom;
}

void CopyOrigin(const std::vector<double>& origins, std::size_t record, double origin[3]) {
    for (int k = 0; k < 3; ++k)
        origin[k] = origins.empty() ? 0.0 : origins[3*record+k];
}

} // namespace

struct HDivFieldEvaluator::Impl {
    FieldEvaluatorOptions options;
    std::vector<TetSource> tets;
    std::vector<TriSource> triangles;
    double triangle_charge_floor = 0.0;
    std::vector<CubicTriSource> cubic_triangles;
    std::vector<CurvedTetSource> curved_tets;
    std::vector<CurvedTriSource> curved_triangles;
    std::vector<PointSource> points;
    std::vector<MappedTensorHost> mapped_hosts;
    bool host_moments = false;
    std::vector<MappedTensorHost> gradient_hosts;   // replace every atom in the gradient
    bool reference_charge = false;
    std::vector<double> gauss_points;
    std::vector<double> gauss_weights;
    std::vector<SourceAtom> atoms;
    std::vector<ImageTerm> images;
    std::vector<std::size_t> order;
    std::vector<TreeNode> nodes;
    Vec lower{};
    Vec upper{};
    mutable std::atomic<Algorithm> last_algorithm{Algorithm::Direct};


    struct FarHost {
        std::size_t begin=0, end=0;   // atoms of the host
    };
    std::vector<FarHost> far_hosts;
    std::vector<FieldMultipole> far_moments;   // of the hosts, until the tree holds them
    FieldTree far_tree;
    FieldTree gradient_tree;                   // of gradient_hosts, built by the first gradient
    std::once_flag gradient_tree_built;
    std::vector<MappedHost<4>> simplex_hosts;  // TET and TRI sources for the derivatives, in the order of far_hosts
    std::once_flag simplex_hosts_built;

    template<class Source>
    void AppendFarHosts(const std::vector<Source>& sources, std::size_t offset, std::size_t width) {
        if (sources.size()%width != 0)
            throw std::logic_error("Invalid affine field host decomposition");
        const std::size_t known=far_hosts.size();
        far_hosts.resize(known+sources.size()/width);
        far_moments.resize(far_hosts.size());
        const auto fill=[&](std::size_t index) {
            const std::size_t i=index*width;
            FieldMultipole host{};
            const auto& first=sources[i];
            if (width > 1) {
                std::copy_n(first.origin,3,host.center);
            } else {
                const double count=sizeof(first.v)/sizeof(first.v[0]);
                for (const auto& vertex : first.v)
                    for (int axis=0;axis<3;++axis) host.center[axis]+=vertex[axis]/count;
            }
            for (std::size_t j=i;j<i+width;++j)
                for (const auto& vertex : sources[j].v)
                    host.radius2=std::max(host.radius2,FieldSquaredDistance(vertex,host.center));
            if (!(host.radius2>0 && std::isfinite(host.radius2)))
                throw std::runtime_error("Invalid affine field host radius");
            for (std::size_t j=i;j<i+width;++j) {
                const auto& source=sources[j];
                if constexpr (std::is_same_v<Source,TriSource>) {
                    double polynomial[10]={};
                    const double hessian[9]={source.hessian[0][0],source.hessian[0][1],source.hessian[0][2],
                                             source.hessian[1][0],source.hessian[1][1],source.hessian[1][2],
                                             source.hessian[2][0],source.hessian[2][1],source.hessian[2][2]};
                    FieldQuadraticPolynomial(source.sigma0,source.slope,hessian,polynomial);
                    IntegrateFarHostSimplex(host,source.v,source.origin,polynomial,2);
                } else {
                    IntegrateFarHostSimplex(host,source.v,source.origin,source.coefficient,source.degree);
                }
            }
            for (double value : host.moments)
                if (!std::isfinite(value)) throw std::runtime_error("Nonfinite affine field moment");
            far_hosts[known+index]={offset+i,offset+i+width};
            far_moments[known+index]=host;
        };
        ForHosts(sources.size()/width,fill);
    }

    // Fills moments[index] for all hosts, over the threads when there are any.
    template<class Fill>
    static void ForHosts(std::size_t count, const Fill& fill) {
#ifdef RADIA_FIELD_SERIAL_ONLY
        for (std::size_t index=0;index<count;++index) fill(index);
#else
        ngcore::RegionTaskManager task_manager;
        ngcore::ParallelFor(ngcore::IntRange(count),fill);
#endif
    }

    static FieldMultipole ExpandMappedHost(const MappedTensorHost& host) {
        FieldMultipole expansion{};
        std::copy_n(host.centre,3,expansion.center);
        expansion.radius2=host.radius*host.radius;
        if (!(expansion.radius2>0 && std::isfinite(expansion.radius2)))
            throw std::runtime_error("Invalid mapped field host radius");
        host.expand(expansion);
        for (double value : expansion.moments)
            if (!std::isfinite(value)) throw std::runtime_error("Nonfinite mapped field moment");
        return expansion;
    }

    void BuildGradientTree() {
        if (gradient_hosts.empty()) return;   // the mapped hosts of the field serve the gradient
        std::call_once(gradient_tree_built,[&] {
            std::vector<FieldMultipole> moments(gradient_hosts.size());
            ForHosts(moments.size(),[&](std::size_t index) { moments[index]=ExpandMappedHost(gradient_hosts[index]); });
            FieldTree tree=BuildFieldTree(moments);
            SumFieldTreeMoments(moments,tree);
            gradient_tree=std::move(tree);
        });
    }

    // A straight simplex as a collapsed cube, x = v0 + u e1 + (1-u) v e2 + (1-u)(1-v) w e3. The density times the Jacobian has degree
    // three per axis at most, so its values at four places per axis fix it.
    template<class Density>
    static MappedHost<4> SimplexHost(const double (*v)[3], int dimension, Density&& density) {
        const auto map=[&](const double* u, double* x) {
            const double share[3]={u[0],(1-u[0])*u[1],(1-u[0])*(1-u[1])*u[2]};
            for (int k=0;k<3;++k) {
                x[k]=v[0][k];
                for (int i=0;i<dimension;++i) x[k]+=share[i]*(v[i+1][k]-v[0][k]);
            }
        };
        double nodes[81]={};
        for (int m=0;m<(dimension==3 ? 27 : 9);++m) {
            const double u[3]={.5*(m%3),.5*(m/3%3),.5*(m/9)};
            map(u,nodes+3*m);
        }
        MappedHost<4> host;
        SetMappedHostGeometry(host,nodes,dimension);
        double e[3][3]={};
        for (int i=0;i<dimension;++i) for (int k=0;k<3;++k) e[i][k]=v[i+1][k]-v[0][k];
        const Vec normal=Cross(Vec{e[0][0],e[0][1],e[0][2]},Vec{e[1][0],e[1][1],e[1][2]});
        const double measure=dimension==3 ? std::fabs(normal[0]*e[2][0]+normal[1]*e[2][1]+normal[2]*e[2][2]) : Norm(normal);
        double value[64]={};
        for (int m=0;m<(dimension==3 ? 64 : 16);++m) {
            const double u[3]={(m%4)/3.,(m/4%4)/3.,(m/16)/3.};
            double x[3];
            map(u,x);
            value[m]=density(x)*measure*(1-u[0])*(dimension==3 ? (1-u[0])*(1-u[1]) : 1);
        }
        for (int axis=0;axis<dimension;++axis) {
            const int step=axis==0 ? 1 : axis==1 ? 4 : 16;
            for (int m=0;m<64;++m) {
                if (m/step%4) continue;
                const double a=value[m],b=value[m+step],c=value[m+2*step],d=value[m+3*step];
                value[m+step]=(-11*a+18*b-9*c+2*d)/2;
                value[m+2*step]=4.5*(2*a-5*b+4*c-d);
                value[m+3*step]=4.5*(-a+3*b-3*c+d);
            }
        }
        for (int m=0;m<64;++m) host.c[m][3]=value[m];
        return host;
    }

    void BuildSimplexHosts() {
        std::call_once(simplex_hosts_built,[&] {
            std::vector<MappedHost<4>> hosts(tets.size()+triangles.size());
            ForHosts(hosts.size(),[&](std::size_t index) {
                if (index<tets.size()) {
                    const TetSource& tet=tets[index];
                    for (int i=4;i<(tet.degree<=3 ? 20 : 84);++i)
                        if (tet.coefficient[i]!=0) throw std::runtime_error("HDivFieldEvaluator.potential_taylor: straight TET charges of degree two and more are not implemented");
                    hosts[index]=SimplexHost(tet.v,3,[&](const double* x) { return TetDensity(tet,{x[0],x[1],x[2]}); });
                } else {
                    const TriSource& face=triangles[index-tets.size()];
                    hosts[index]=SimplexHost(face.v,2,[&](const double* x) {
                        return TrianglePolynomialCharge(face.sigma0,face.slope,face.hessian,face.origin,x);
                    });
                }
            });
            simplex_hosts=std::move(hosts);
        });
    }

    struct SimplexForms {
        void Face(const double (&v)[3][3], const SimplexDensity& density, double* field) const {
            const double target[3]={};
            QuadTriField(v,target,density.constant,density.slope,density.hessian,field);
        }
        void Cell(const double (&v)[4][3], const SimplexDensity& density, double* field) const {
            const double target[3]={};
            TetVolFieldLinear(v,target,density.constant,density.slope,field);
        }
    };
    // A density about `origin` as a polynomial of the position from the target.
    static SimplexDensity AboutTarget(double constant, const double* slope, const double (*hessian)[3], const double* origin, const double* target) {
        SimplexDensity out;
        out.constant=constant;
        for (int k=0;k<3;++k) {
            const double from=target[k]-origin[k];
            out.slope[k]=slope[k];
            out.constant+=slope[k]*from;
            if (slope[k]!=0) out.degree=std::max(out.degree,1);
            if (!hessian) continue;
            for (int l=0;l<3;++l) {
                out.hessian[k][l]=.5*(hessian[k][l]+hessian[l][k]);
                out.slope[k]+=2*out.hessian[k][l]*(target[l]-origin[l]);
                out.constant+=from*out.hessian[k][l]*(target[l]-origin[l]);
                if (out.hessian[k][l]!=0) out.degree=2;
            }
        }
        return out;
    }

    // One TET or TRI source: by parts near the target, by quadrature far from it, where the boundary terms cancel.
    bool AddSimplexTaylor(std::size_t index, const MappedRules& rules, const double* target, int degree, double* taylor) const {
        const MappedHost<4>& host=simplex_hosts[index];
        double distance;
        if (!MappedAirDistance(host,target,distance)) return false;
        if (distance>6*host.radius) return AddMappedTaylorOf(host,rules,target,degree,taylor);
        if (!MappedHostCharged(host)) return true;
        const auto local=[&](const double* vertex, double* out) { for (int k=0;k<3;++k) out[k]=vertex[k]-target[k]; };
        WithTaylorDegree(degree,[&](auto l) {
            constexpr int L=decltype(l)::value;
            if (index<tets.size()) {
                const TetSource& tet=tets[index];
                double v[4][3];
                for (int i=0;i<4;++i) local(tet.v[i],v[i]);
                const double slope[3]={tet.coefficient[PolynomialIndex(1,0,0)],tet.coefficient[PolynomialIndex(0,1,0)],tet.coefficient[PolynomialIndex(0,0,1)]};
                AddTetTaylor<L>(v,AboutTarget(tet.coefficient[0],slope,nullptr,tet.origin,target),rules,SimplexForms{},taylor);
            } else {
                const TriSource& face=triangles[index-tets.size()];
                double v[3][3];
                for (int i=0;i<3;++i) local(face.v[i],v[i]);
                AddTriTaylor<L>(v,AboutTarget(face.sigma0,face.slope,face.hessian,face.origin,target),rules,SimplexForms{},taylor);
            }
        });
        return true;
    }

    void PrepareTaylor(bool expand) {
        if (!gradient_hosts.empty()) { if (expand) BuildGradientTree(); return; }
        if (!mapped_hosts.empty() && mapped_hosts.size()==atoms.size()) return;
        if (atoms.size()!=tets.size()+triangles.size())
            throw std::runtime_error("HDivFieldEvaluator.potential_taylor: curved TET, cubic TRI and point sources are not implemented");
        BuildSimplexHosts();
    }

    void EvaluateTaylorAt(const double r[3], int degree, double* taylor, bool expand) const {
        const double margin=1+field_taylor_margin*(degree-1);
        static const MappedRules rules=MakeMappedRules();
        const auto& hosts=gradient_hosts.empty() ? mapped_hosts : gradient_hosts;
        const FieldTree& tree=gradient_hosts.empty() ? far_tree : gradient_tree;
        const std::size_t count=hosts.empty() ? simplex_hosts.size() : hosts.size();
        std::fill_n(taylor,FieldTaylorCount(degree),0.);
        for (std::size_t index=0;index<=images.size();++index) {
            double seen[3]={r[0],r[1],r[2]}, sum[FieldTaylorCount(field_taylor_limit)]={};
            MappedImage image;
            if (index) {
                const ImageTerm& term=images[index-1];
                ImageInversePoint(term,r,seen);
                image={term.mask,term.sign,std::cos(term.angle),std::sin(term.angle)};
            }
            const auto exact=[&](std::size_t host) {
                if (hosts.empty() ? AddSimplexTaylor(host,rules,seen,degree,sum) : hosts[host].derivatives(seen,degree,sum)) return;
                char text[256];
                std::snprintf(text,sizeof(text),"HDivFieldEvaluator.potential_taylor: the target (%.12g, %.12g, %.12g) must lie in the air: "
                              "it is in the iron, on its surface, or too near to it",r[0],r[1],r[2]);
                throw std::runtime_error(text);
            };
            WithTaylorDegree(degree,[&](auto l) {
                constexpr int L=decltype(l)::value;
                if (expand) WalkFieldTree(tree.nodes.data(),seen,[&](const FieldTreeNode& node) { AddFarTaylor<L>(node.expansion,seen,sum); },
                                          [&](int position) { exact(static_cast<std::size_t>(tree.order[position])); },margin);
                else for (std::size_t host=0;host<count;++host) exact(host);
                AddImageTaylor<L>(image,sum,taylor);
            });
        }
        taylor[0]=0;   // the potential itself is not formed near a straight simplex
        for (int k=0;k<FieldTaylorCount(degree);++k)
            if (!std::isfinite(taylor[k])) throw std::runtime_error("HDivFieldEvaluator.potential_taylor: nonfinite result");
    }

    void BuildFarTree() {
        far_tree=BuildFieldTree(far_moments);
        SumFieldTreeMoments(far_moments,far_tree);
        far_moments={};
    }

    void BuildFarHosts(std::size_t tet_width, std::size_t tri_width) {
        AppendFarHosts(tets,0,tet_width);
        AppendFarHosts(triangles,tets.size(),tri_width);
        AppendFarHosts(cubic_triangles,tets.size()+triangles.size(),tri_width);
        BuildFarTree();
    }

    void ValidateOptions() {
        if (options.leaf_size < 1) throw std::invalid_argument("HDivFieldEvaluator: leaf_size must be >= 1");
        if (!(options.theta > 0.0 && options.theta < 1.0))
            throw std::invalid_argument("HDivFieldEvaluator: theta must be in (0,1)");
        if (options.tree_min_sources < 2)
            throw std::invalid_argument("HDivFieldEvaluator: tree_min_sources must be >= 2");
        if (options.auto_min_work < 1)
            throw std::invalid_argument("HDivFieldEvaluator: auto_min_work must be >= 1");
        if (!(options.tree_relative_tolerance > 0.0 && options.tree_relative_tolerance < 1.0))
            throw std::invalid_argument("HDivFieldEvaluator: tree_relative_tolerance must be in (0,1)");
        if (options.probe_count < 1)
            throw std::invalid_argument("HDivFieldEvaluator: probe_count must be >= 1");
    }

    void SetImages(std::vector<int> masks, std::vector<double> signs) {
        if (masks.size() != signs.size())
            throw std::invalid_argument("HDivFieldEvaluator: image_masks and image_signs size mismatch");
        images.reserve(masks.size());
        for (std::size_t i = 0; i < masks.size(); ++i) {
            if (masks[i] < 0 || masks[i] > 7)
                throw std::invalid_argument("HDivFieldEvaluator: each image mask must be in [0,7] "
                                            "(0 = pure rotation, requires a non-zero rotation angle)");
            if (!std::isfinite(signs[i]))
                throw std::invalid_argument("HDivFieldEvaluator: image signs must be finite");
            images.push_back({masks[i], signs[i], 0.0});
        }
    }

    void SetImageRotations(std::vector<double> angles) {
        if (angles.empty()) {
            for (ImageTerm& image : images) image.angle = 0.0;
        } else {
            if (angles.size() != images.size())
                throw std::invalid_argument(
                    "HDivFieldEvaluator: image rotation angles must match the image count");
            for (std::size_t i = 0; i < angles.size(); ++i) {
                if (!std::isfinite(angles[i]))
                    throw std::invalid_argument("HDivFieldEvaluator: image rotation angles must be finite");
                images[i].angle = angles[i];
            }
        }
        for (const ImageTerm& image : images)
            if (image.mask == 0 && image.angle == 0.0)
                throw std::invalid_argument(
                    "HDivFieldEvaluator: an image with mask 0 and rotation angle 0 is the IDENTITY -- it "
                    "would double the direct term; give it a mirror mask or a non-zero rotation angle");
    }

    // T^-1 on an eval point: mirror on the mask axes, then rotate by -angle (see the charge Gram's
    // ImageEvalPoint -- a mirror is an involution so the historical code could not distinguish the two;
    // a rotation is not, and using +angle here silently reads the wrong image).
    static void ImageInversePoint(const ImageTerm& image, const double v[3], double o[3]) {
        double t[3] = {v[0], v[1], v[2]};
        for (int axis = 0; axis < 3; ++axis) if (image.mask & (1 << axis)) t[axis] = -t[axis];
        if (image.angle != 0.0) {
            const double a = -image.angle, c = std::cos(a), s = std::sin(a);
            const double x = t[0], y = t[1];
            t[0] = c*x - s*y;  t[1] = s*x + c*y;
        }
        o[0] = t[0]; o[1] = t[1]; o[2] = t[2];
    }

    // T forward on a field vector: rotate by +angle, then mirror.
    static void ImageForwardVector(const ImageTerm& image, const double v[3], double o[3]) {
        double t[3] = {v[0], v[1], v[2]};
        if (image.angle != 0.0) {
            const double c = std::cos(image.angle), s = std::sin(image.angle);
            const double x = t[0], y = t[1];
            t[0] = c*x - s*y;  t[1] = s*x + c*y;
        }
        for (int axis = 0; axis < 3; ++axis) if (image.mask & (1 << axis)) t[axis] = -t[axis];
        o[0] = t[0]; o[1] = t[1]; o[2] = t[2];
    }

    int BuildNode(std::size_t begin, std::size_t end, int depth) {
        TreeNode node;
        node.begin = begin;
        node.end = end;
        const double inf = std::numeric_limits<double>::infinity();
        node.lower = {inf, inf, inf};
        node.upper = {-inf, -inf, -inf};
        Vec raw_first{};
        std::array<double, 9> raw_second{};
        for (std::size_t pos = begin; pos < end; ++pos) {
            const SourceAtom& atom = atoms[order[pos]];
            node.charge += atom.charge;
            for (int k = 0; k < 3; ++k) {
                node.lower[k] = std::min(node.lower[k], atom.lower[k]);
                node.upper[k] = std::max(node.upper[k], atom.upper[k]);
                raw_first[k] += atom.raw_first[k];
            }
            for (int k = 0; k < 9; ++k) raw_second[k] += atom.raw_second[k];
        }
        for (int k = 0; k < 3; ++k) node.center[k] = 0.5*(node.lower[k] + node.upper[k]);
        Vec half = {0.5*(node.upper[0]-node.lower[0]),
                    0.5*(node.upper[1]-node.lower[1]),
                    0.5*(node.upper[2]-node.lower[2])};
        node.radius = Norm(half);
        for (int i = 0; i < 3; ++i) {
            node.dipole[i] = raw_first[i] - node.charge*node.center[i];
            for (int j = 0; j < 3; ++j) {
                node.second[3*i+j] = raw_second[3*i+j]
                    - node.center[i]*raw_first[j] - raw_first[i]*node.center[j]
                    + node.charge*node.center[i]*node.center[j];
            }
        }
        const int index = static_cast<int>(nodes.size());
        nodes.push_back(node);
        const std::size_t count = end - begin;
        if (count <= (host_moments ? 1 : static_cast<std::size_t>(options.leaf_size)) || depth >= 64) return index;

        Vec center_lower = {inf, inf, inf};
        Vec center_upper = {-inf, -inf, -inf};
        for (std::size_t pos = begin; pos < end; ++pos) {
            const Vec& c = atoms[order[pos]].center;
            for (int k = 0; k < 3; ++k) {
                center_lower[k] = std::min(center_lower[k], c[k]);
                center_upper[k] = std::max(center_upper[k], c[k]);
            }
        }
        int axis = 0;
        if (center_upper[1]-center_lower[1] > center_upper[axis]-center_lower[axis]) axis = 1;
        if (center_upper[2]-center_lower[2] > center_upper[axis]-center_lower[axis]) axis = 2;
        if (!(center_upper[axis] > center_lower[axis])) return index;
        const std::size_t mid = begin + count/2;
        std::nth_element(order.begin()+begin, order.begin()+mid, order.begin()+end,
            [&](std::size_t a, std::size_t b) { return atoms[a].center[axis] < atoms[b].center[axis]; });
        const int left = BuildNode(begin, mid, depth+1);
        const int right = BuildNode(mid, end, depth+1);
        nodes[index].left = left;
        nodes[index].right = right;
        return index;
    }

    void AppendPolynomialTets(const std::vector<double>& volume, const std::vector<double>& surface,
                              const std::vector<double>& volume_origins, const std::vector<double>& surface_origins) {
        tets.resize(volume.size()/32);
        for (std::size_t e = 0; e < tets.size(); ++e) {
            TetSource& source = tets[e];
            source.degree = 3;
            const double* block = volume.data()+32*e;
            for (int i = 0; i < 4; ++i) for (int k = 0; k < 3; ++k)
                source.v[i][k] = block[3*i+k];
            std::copy_n(block+12,20,source.coefficient);
            CopyOrigin(volume_origins, e, source.origin);
            atoms.push_back(MakeTetAtom(source,e));
        }
        triangles.resize(surface.size()/22);
        for (std::size_t e = 0; e < triangles.size(); ++e) {
            TriSource& source = triangles[e];
            const double* block = surface.data()+22*e;
            for (int i = 0; i < 3; ++i) for (int k = 0; k < 3; ++k)
                source.v[i][k] = block[3*i+k];
            source.sigma0 = block[9];
            for (int k = 0; k < 3; ++k) source.slope[k] = block[10+k];
            for (int i = 0; i < 3; ++i) for (int k = 0; k < 3; ++k)
                source.hessian[i][k] = block[13+3*i+k];
            CopyOrigin(surface_origins, e, source.origin);
            atoms.push_back(MakeTriAtom(source,e));
        }
    }

    void BuildTree() {
        triangle_charge_floor = TriangleChargeFloor(FieldTriangleSurfaces{triangles,triangles.size()});
        if (atoms.empty()) throw std::invalid_argument("HDivFieldEvaluator: at least one source is required");
        order.resize(atoms.size());
        std::iota(order.begin(), order.end(), std::size_t(0));
        nodes.reserve(2*atoms.size());
        BuildNode(0, atoms.size(), 0);
        lower = nodes[0].lower;
        upper = nodes[0].upper;
    }





    bool HasChargedTriangleBoundary(std::size_t index, const double r[3], unsigned edges,
                               const Vec& normal) const {
        return !TriangleBoundaryCancels(FieldTriangleSurfaces{triangles,triangles.size()},
                                        index,r,edges,normal.data(),triangle_charge_floor);
    }

    void AddExact(const SourceAtom& atom, const double r[3], double out[3],
                  std::size_t* offending = nullptr) const {
        if (atom.kind == SourceKind::MappedTensor) {
            MappedPart<3> part;
            mapped_hosts[atom.index].field(r, part);
            if (part.failed || !MappedConverged(part))
                throw std::runtime_error("Mapped field quadrature failed to converge: the target lies on the surface of a source host, or nearer to it than about 1e-12 of its size");
            for (int k = 0; k < 3; ++k) out[k] += part.fine[k];
            return;
        }
        if (atom.kind == SourceKind::Point) {
            const auto& source=points[atom.index];
            AddCloudPoint(source.position.data(),source.strength,r,out);
            return;
        }
        if (atom.kind == SourceKind::Triangle) {
            const auto& source = triangles[atom.index];
            double v[3][3], local_r[3], value[3];
            Vec normal;
            Translate(source.v, source.origin, r, v, local_r);
            const unsigned edges = TriangleBoundaryEdges(v, local_r, normal.data());
            if (edges) {
                if (HasChargedTriangleBoundary(atom.index, r, edges, normal)) {
                    if (offending) {
                        *offending = std::min(*offending, atom.index);
                        return;
                    }
                    throw UndefinedTriangleField("HDivFieldEvaluator.field", atom.index, r,
                                                 "undefined charged edge or vertex field");
                }
                QuadTriFieldOnBoundary(v, local_r, source.sigma0, source.slope,
                                       source.hessian, edges, value);
            } else {
                QuadTriField(v, local_r, source.sigma0, source.slope, source.hessian, value);
            }
            for (int k = 0; k < 3; ++k) out[k] += value[k];
            return;
        }
        FieldSourceView view{tets.data(),triangles.data(),cubic_triangles.data(),
            curved_tets.data(),curved_triangles.data(),nullptr,
            gauss_points.data(),gauss_weights.data(),static_cast<int>(gauss_points.size()), reference_charge};
        AddFieldSource(view,{atom.kind,atom.index},r,out);
    }

    void AddExactDirectional(const SourceAtom& atom, const double r[3],
                             const double direction[3],
                             double derivative[3]) const {
        const double zero_v4[4][3]{};
        const double zero_v3[3][3]{};
        if (atom.kind == SourceKind::Tet) {
            const TetSource& source = tets[atom.index];
            const int coefficient_count = source.degree <= 3 ? 20 : 84;
            for (int index = 0; index < coefficient_count; ++index) {
                const bool linear = index == 0
                    || index == PolynomialIndex(1, 0, 0)
                    || index == PolynomialIndex(0, 1, 0)
                    || index == PolynomialIndex(0, 0, 1);
                if (!linear && source.coefficient[index] != 0.0)
                    throw std::runtime_error(
                        "HDivFieldEvaluator.field_gradient: polynomial "
                        "TET degree above one is not implemented");
            }
            const double gradient[3] = {
                source.coefficient[PolynomialIndex(1, 0, 0)],
                source.coefficient[PolynomialIndex(0, 1, 0)],
                source.coefficient[PolynomialIndex(0, 0, 1)]};
            const double zero_gradient[3]{};
            double field[3];
            double term[3];
            double v[4][3], local_r[3];
            Translate(source.v, source.origin, r, v, local_r);
            TetVolFieldLinearDirectional(
                v, zero_v4, local_r, direction,
                source.coefficient[0], 0.0,
                gradient, zero_gradient, field, term);
            for (int axis = 0; axis < 3; ++axis)
                derivative[axis] += term[axis];
        } else if (atom.kind == SourceKind::Triangle) {
            const TriSource& source = triangles[atom.index];
            const double zero_slope[3]{};
            const double zero_hessian[3][3]{};
            double field[3];
            double term[3];
            double v[3][3], local_r[3];
            Translate(source.v, source.origin, r, v, local_r);
            QuadTriFieldDirectional(
                v, zero_v3, local_r, direction,
                source.sigma0, 0.0, source.slope, zero_slope,
                source.hessian, zero_hessian, field, term);
            for (int axis = 0; axis < 3; ++axis) {
                if (!std::isfinite(term[axis]))
                    throw UndefinedTriangleField(
                        "HDivFieldEvaluator.field_gradient", atom.index, r, "non-finite directional field");
            }
            for (int axis = 0; axis < 3; ++axis)
                derivative[axis] += term[axis];
        } else if (atom.kind == SourceKind::CubicTriangle) {
            throw std::runtime_error(
                "HDivFieldEvaluator.field_gradient: cubic TRI source is not implemented");
        } else if (atom.kind == SourceKind::Point) {
            const PointSource& source = points[atom.index];
            const double delta[3] = {
                r[0]-source.position[0], r[1]-source.position[1],
                r[2]-source.position[2]};
            const double radius2 = delta[0]*delta[0]
                + delta[1]*delta[1] + delta[2]*delta[2];
            if (radius2 <= 1e-300) return;
            const double inverse_radius3 =
                1.0/(radius2*std::sqrt(radius2));
            const double projection = delta[0]*direction[0]
                + delta[1]*direction[1] + delta[2]*direction[2];
            const double scale = source.strength*inverse_radius3;
            for (int axis = 0; axis < 3; ++axis)
                derivative[axis] += scale*(direction[axis]
                    - 3.0*delta[axis]*projection/radius2);
        } else {
            throw std::runtime_error(
                "HDivFieldEvaluator.field_gradient: curved TET/TRI "
                "sources are not implemented");
        }
    }

    // Gradient of the sources at one target. `near_atoms` receives the atoms that were not expanded.
    void EvaluateBaseGradient(const double r[3], double gradient[9], bool expand, std::vector<std::size_t>& near_atoms) const {
        std::fill(gradient, gradient+9, 0.0);
        near_atoms.clear();
        if (expand && !far_hosts.empty()) {
            double sum[6] = {};
            WalkFieldTree(far_tree.nodes.data(), r, [&](const FieldTreeNode& node) { AddFarHost<6>(node.expansion, r, sum); },
                          [&](int position) {
                const FarHost& host = far_hosts[static_cast<std::size_t>(far_tree.order[position])];
                for (std::size_t i = host.begin; i < host.end; ++i) near_atoms.push_back(i);
            });
            for (int k = 0; k < 6; ++k) gradient[gradient_row[k]] = gradient[gradient_mirrored[k]] = sum[k];
        } else {
            near_atoms.resize(atoms.size());
            std::iota(near_atoms.begin(), near_atoms.end(), std::size_t{0});
        }
        for (int input = 0; input < 3; ++input) {
            double direction[3] = {0.0, 0.0, 0.0};
            direction[input] = 1.0;
            double column[3] = {0.0, 0.0, 0.0};
            for (std::size_t atom : near_atoms)
                AddExactDirectional(atoms[atom], r, direction, column);
            for (int output = 0; output < 3; ++output)
                gradient[3*output+input] += column[output];
        }
    }

    // Places of xx, yy, zz, xy, xz, yz in the matrix.
    static constexpr int gradient_row[6] = {0, 4, 8, 1, 2, 5}, gradient_mirrored[6] = {0, 4, 8, 3, 6, 7};

    // Gradient of mapped hosts that hold all charges, with all images.
    void EvaluateMappedGradient(const std::vector<MappedTensorHost>& hosts, const FieldTree& tree, const double r[3], double gradient[9],
                                bool expand) const {
        MappedTotal<6> total;
        for (std::size_t index = 0; index <= images.size(); ++index) {
            double seen[3] = {r[0], r[1], r[2]};
            MappedImage image;
            if (index) {
                const ImageTerm& term = images[index-1];
                ImageInversePoint(term, r, seen);
                image = {term.mask, term.sign, std::cos(term.angle), std::sin(term.angle)};
            }
            const auto exact = [&](const MappedTensorHost& host) {
                MappedPart<6> part;
                const bool held = host.gradient(seen, part);
                total.Add(part, image, held);
            };
            if (expand) {
                double sum[6] = {}, turned[6];
                WalkFieldTree(tree.nodes.data(), seen, [&](const FieldTreeNode& node) { AddFarHost<6>(node.expansion, seen, sum); },
                              [&](int position) { exact(hosts[static_cast<std::size_t>(tree.order[position])]); });
                MappedImageValue(image, sum, turned, static_cast<MappedSum<6>*>(nullptr));
                for (int k = 0; k < 6; ++k) total.value[k] += turned[k];
            } else {
                for (const MappedTensorHost& host : hosts) exact(host);
            }
        }
        if (!total.Finish()) ThrowNoGradient(r);
        for (int k = 0; k < 6; ++k) gradient[gradient_row[k]] = gradient[gradient_mirrored[k]] = total.value[k];
    }

    [[noreturn]] static void ThrowNoGradient(const double r[3]) {
        char text[320];
        std::snprintf(text, sizeof(text), "HDivFieldEvaluator.field_gradient: no gradient at target (%.12g, %.12g, %.12g): it lies on the "
                      "surface of the iron, on a face where the charge density jumps, or too near to an edge", r[0], r[1], r[2]);
        throw std::runtime_error(text);
    }

    // The closed forms of flat TET and TRI sources return the mean of both sides at a target on a face. Refuse it where the sides
    // differ: a charged face, or a jump of the volume density, which is zero where the TETs do not fill the space around the target.
    // near_atoms[i] lists the atoms near the target seen by image i; no other atom touches it.
    void CheckFlatGradientExists(const double r[3], const double gradient[9], const std::vector<std::vector<std::size_t>>& near_atoms) const {
        double low = 0.0, high = 0.0, solid = 0.0, surface = 0.0, charged = 0.0, normal[3] = {};
        bool held = false, on_face = false, bent = false;
        for (std::size_t index = 0; index <= images.size(); ++index) {
            const ImageTerm* image = index ? &images[index-1] : nullptr;
            const double sign = image ? image->sign : 1.0;
            double seen[3] = {r[0], r[1], r[2]};
            if (image) ImageInversePoint(*image, r, seen);
            const Vec x{seen[0], seen[1], seen[2]};
            // Signed distance to the plane of a, b, c, positive on the side of `inner`.
            const auto distance = [&](const double* a, const double* b, const double* c, const double* inner, double* unit) {
                const double u[3] = {b[0]-a[0], b[1]-a[1], b[2]-a[2]}, v[3] = {c[0]-a[0], c[1]-a[1], c[2]-a[2]};
                unit[0] = u[1]*v[2]-u[2]*v[1]; unit[1] = u[2]*v[0]-u[0]*v[2]; unit[2] = u[0]*v[1]-u[1]*v[0];
                const double size = std::sqrt(unit[0]*unit[0]+unit[1]*unit[1]+unit[2]*unit[2]);
                double here = 0.0, side = 0.0;
                for (int k = 0; k < 3; ++k) {
                    unit[k] /= size;
                    here += unit[k]*(seen[k]-a[k]);
                    side += unit[k]*(inner[k]-a[k]);
                }
                return side < 0.0 ? -here : here;
            };
            const auto slack = [&](const double* a, const double* b) {
                double size = 0.0;
                for (int k = 0; k < 3; ++k) size = std::max({size, std::fabs(a[k]), std::fabs(b[k]), std::fabs(a[k]-b[k])});
                return 1e-15*size;
            };
            for (std::size_t atom : near_atoms[index]) {
                if (atoms[atom].kind != SourceKind::Tet) continue;
                const TetSource& tet = tets[atoms[atom].index];
                const double tolerance = slack(tet.v[0], tet.v[1]);
                bool touched[4] = {}, outside = false;
                for (int f = 0; f < 4 && !outside; ++f) {
                    double unit[3];
                    const double d = distance(tet.v[(f+1)%4], tet.v[(f+2)%4], tet.v[(f+3)%4], tet.v[f], unit);
                    outside = !(d >= -tolerance);
                    touched[f] = d <= tolerance;
                }
                if (outside) continue;
                const double density = sign*TetDensity(tet, x);
                low = held ? std::min(low, density) : density;
                high = held ? std::max(high, density) : density;
                held = true;
                for (int f = 0; f < 4; ++f) {
                    if (touched[f]) { on_face = true; continue; }   // a touched face subtends no angle
                    double e[3][3], l[3];
                    for (int i = 0; i < 3; ++i) {
                        for (int k = 0; k < 3; ++k) e[i][k] = tet.v[(f+1+i)%4][k]-seen[k];
                        l[i] = std::sqrt(e[i][0]*e[i][0]+e[i][1]*e[i][1]+e[i][2]*e[i][2]);
                    }
                    const auto dot = [&](int i, int j) { return e[i][0]*e[j][0]+e[i][1]*e[j][1]+e[i][2]*e[j][2]; };
                    const double triple = e[0][0]*(e[1][1]*e[2][2]-e[1][2]*e[2][1]) - e[0][1]*(e[1][0]*e[2][2]-e[1][2]*e[2][0])
                                        + e[0][2]*(e[1][0]*e[2][1]-e[1][1]*e[2][0]);
                    solid += 2.0*std::atan2(std::fabs(triple), l[0]*l[1]*l[2]+dot(0, 1)*l[2]+dot(1, 2)*l[0]+dot(2, 0)*l[1]);
                }
            }
            for (std::size_t atom : near_atoms[index]) {
                if (atoms[atom].kind != SourceKind::Triangle) continue;
                const TriSource& face = triangles[atoms[atom].index];
                const double tolerance = slack(face.v[0], face.v[1]);
                double unit[3], edge_normal[3], tip[3];
                if (std::fabs(distance(face.v[0], face.v[1], face.v[2], face.v[0], unit)) > tolerance) continue;
                bool outside = false;
                for (int i = 0; i < 3 && !outside; ++i) {
                    for (int k = 0; k < 3; ++k) tip[k] = face.v[i][k]+unit[k];   // the plane through the edge and the normal
                    outside = !(distance(face.v[i], face.v[(i+1)%3], tip, face.v[(i+2)%3], edge_normal) >= -tolerance);
                }
                if (outside) continue;
                const double charge = sign*TrianglePolynomialCharge(face.sigma0, face.slope, face.hessian, face.origin, seen);
                double turned[3] = {unit[0], unit[1], unit[2]};
                if (image) ImageForwardVector(*image, unit, turned);
                const double along = turned[0]*normal[0]+turned[1]*normal[1]+turned[2]*normal[2];
                if (on_face && charged > 0.0 && std::fabs(along) < 1.0-1e-9) bent = true;
                std::copy_n(turned, 3, normal);
                on_face = true;
                surface += charge;                       // the two sides of a mirror plane cancel
                charged = std::max(charged, std::fabs(charge));
            }
        }
        if (!on_face) return;
        if (held && solid < 4.0*mappedPi*(1.0-1e-5)) { low = std::min(low, 0.0); high = std::max(high, 0.0); }
        double size = 0.0;
        for (int k = 0; k < 9; ++k) size += gradient[k]*gradient[k];
        if (std::fabs(surface) > triangle_charge_floor || (bent && charged > triangle_charge_floor)
            || !(4.0*mappedPi/3.0*(high-low) <= mappedTolerance*std::sqrt(size))) ThrowNoGradient(r);
    }

    void EvaluatePhysicalGradient(const double r[3], double gradient[9], bool expand) const {
        if (!gradient_hosts.empty()) { EvaluateMappedGradient(gradient_hosts, gradient_tree, r, gradient, expand); return; }
        if (!mapped_hosts.empty()) { EvaluateMappedGradient(mapped_hosts, far_tree, r, gradient, expand); return; }
        std::vector<std::vector<std::size_t>> near_atoms(1+images.size());
        EvaluateBaseGradient(r, gradient, expand, near_atoms[0]);
        for (std::size_t index = 0; index < images.size(); ++index) {
            const ImageTerm& image = images[index];
            double reflected[3], base[9];
            ImageInversePoint(image, r, reflected);
            EvaluateBaseGradient(reflected, base, expand, near_atoms[index+1]);
            for (int input = 0; input < 3; ++input) {
                double direction[3] = {0.0, 0.0, 0.0};
                direction[input] = 1.0;
                double inverse_direction[3];
                ImageInversePoint(image, direction, inverse_direction);
                double column[3] = {0.0, 0.0, 0.0};
                for (int output = 0; output < 3; ++output)
                    for (int axis = 0; axis < 3; ++axis) column[output] += base[3*output+axis]*inverse_direction[axis];
                double mapped[3];
                ImageForwardVector(image, column, mapped);
                for (int output = 0; output < 3; ++output)
                    gradient[3*output+input] +=
                        image.sign*mapped[output];
            }
        }
        if (!tets.empty()) CheckFlatGradientExists(r, gradient, near_atoms);
    }

    void AddMultipole(const TreeNode& node, const double r[3], double out[3]) const {
        AddFieldMultipole(node.center.data(), node.charge, node.dipole.data(),
                          node.second.data(), r, out);
    }

    void AddTree(int node_index, const double r[3], double out[3]) const {
        const TreeNode& node = nodes[node_index];
        const Vec R = {r[0]-node.center[0], r[1]-node.center[1], r[2]-node.center[2]};
        const double distance = Norm(R);
        if ((!node.IsLeaf() || host_moments) && distance > 0.0 && node.radius/distance <= options.theta) {
            AddMultipole(node, r, out);
            return;
        }
        if (node.IsLeaf()) {
            for (std::size_t pos = node.begin; pos < node.end; ++pos) AddExact(atoms[order[pos]], r, out);
            return;
        }
        AddTree(node.left, r, out);
        AddTree(node.right, r, out);
    }

    void EvaluateBase(const double r[3], double out[3], HDivFieldEvaluator::Algorithm algorithm) const {
        out[0] = out[1] = out[2] = 0.0;
        if (algorithm == HDivFieldEvaluator::Algorithm::Tree) {
            AddTree(0, r, out);
        } else if (algorithm == HDivFieldEvaluator::Algorithm::Multipole && !far_hosts.empty()) {
            CompensatedVec3 accumulated;
            WalkFieldTree(far_tree.nodes.data(),r,[&](const FieldTreeNode& node) {
                double value[3] = {};
                AddFarHost<3>(node.expansion,r,value);
                accumulated.Add(value);
            },[&](int position) {
                const FarHost& host=far_hosts[static_cast<std::size_t>(far_tree.order[position])];
                for (std::size_t i=host.begin;i<host.end;++i) {
                    double exact[3] = {};
                    AddExact(atoms[i],r,exact);
                    accumulated.Add(exact);
                }
            });
            accumulated.Store(out);
        } else {
            // Every source owns exactly one atom, and AddExact dispatches on
            // the source degree.  Summing per source kind here once called
            // the cubic kernels unconditionally and dropped the degree 4-6
            // terms of affine HEX BDM2 sources.
            CompensatedVec3 accumulated;
            for (const SourceAtom& atom : atoms) {
                double value[3] = {0.0, 0.0, 0.0};
                AddExact(atom, r, value);
                accumulated.Add(value);
            }
            accumulated.Store(out);
        }
    }

    void EvaluatePhysical(const double r[3], double out[3], HDivFieldEvaluator::Algorithm algorithm) const {
        double base[3];
        EvaluateBase(r, base, algorithm);
        CompensatedVec3 accumulated;
        accumulated.Add(base);
        for (const ImageTerm& image : images) {
            double reflected[3];
            ImageInversePoint(image, r, reflected);
            double value[3], mapped[3];
            EvaluateBase(reflected, value, algorithm);
            ImageForwardVector(image, value, mapped);
            for (int axis = 0; axis < 3; ++axis)
                accumulated.Add(axis, image.sign*mapped[axis]);
        }
        accumulated.Store(out);
    }

    // Atom-parallel direct sum for SMALL observation batches.  The
    // point-parallel Evaluate leaves the pool idle when n_observations is
    // below the thread count (measured on the production C-type: a
    // single-point exact call cost ~90 ms serial while the large-batch
    // throughput was 11.5 ms/point at 8 threads), so the parallelism moves
    // INSIDE the source sum.  The chunked compensated reduction changes
    // the summation order, so a small-batch result may differ from the
    // same point evaluated inside a large batch at the last-ULP level.
#ifndef RADIA_FIELD_SERIAL_ONLY
    void EvaluateBaseDirectParallel(const double r[3], double out[3]) const {
        const std::size_t total = atoms.size();
        const std::size_t threads = static_cast<std::size_t>(
            std::max(1, ngcore::TaskManager::GetMaxThreads()));
        const std::size_t chunk_count = std::min<std::size_t>(total, 4*threads);
        if (chunk_count <= 1) {
            EvaluateBase(r, out, HDivFieldEvaluator::Algorithm::Direct);
            return;
        }
        std::vector<std::array<double, 3>> partial(chunk_count);
        std::vector<std::size_t> offending(chunk_count, triangles.size());
        ngcore::ParallelFor(ngcore::IntRange(chunk_count), [&](std::size_t chunk) {
            const std::size_t begin = chunk*total/chunk_count;
            const std::size_t end = (chunk+1)*total/chunk_count;
            CompensatedVec3 accumulated;
            for (std::size_t index = begin; index < end; ++index) {
                double value[3] = {0.0, 0.0, 0.0};
                AddExact(atoms[index], r, value, &offending[chunk]);
                accumulated.Add(value);
            }
            accumulated.Store(partial[chunk].data());
        });
        CompensatedVec3 accumulated;
        const auto source_index = *std::min_element(offending.begin(), offending.end());
        if (source_index < triangles.size())
            throw UndefinedTriangleField("HDivFieldEvaluator.field", source_index, r,
                                         "undefined charged edge or vertex field");
        for (const auto& value : partial) accumulated.Add(value.data());
        accumulated.Store(out);
    }

    void EvaluatePhysicalParallel(const double r[3], double out[3],
                                  HDivFieldEvaluator::Algorithm algorithm) const {
        if (algorithm == HDivFieldEvaluator::Algorithm::Tree ||
            (algorithm == HDivFieldEvaluator::Algorithm::Multipole && !far_hosts.empty())) {
            // Tree traversal per point is already cheap; no inner region.
            EvaluatePhysical(r, out, algorithm);
            return;
        }
        double base[3];
        EvaluateBaseDirectParallel(r, base);
        CompensatedVec3 accumulated;
        accumulated.Add(base);
        for (const ImageTerm& image : images) {
            double reflected[3];
            ImageInversePoint(image, r, reflected);
            double value[3], mapped[3];
            EvaluateBaseDirectParallel(reflected, value);
            ImageForwardVector(image, value, mapped);
            for (int axis = 0; axis < 3; ++axis)
                accumulated.Add(axis, image.sign*mapped[axis]);
        }
        accumulated.Store(out);
    }

#endif

    bool TreePassesProbe(const double* observations, std::size_t n_observations) const {
        const std::size_t count = std::min<std::size_t>(
            n_observations, static_cast<std::size_t>(options.probe_count));
        if (count == 0) return false;
        std::vector<std::size_t> indices;
        indices.reserve(count);
        auto add_index = [&](std::size_t index) {
            if (indices.size() < count
                    && std::find(indices.begin(), indices.end(), index) == indices.end())
                indices.push_back(index);
        };
        add_index(0);
        add_index(n_observations-1);
        std::size_t min_axis[3] = {0, 0, 0}, max_axis[3] = {0, 0, 0};
        std::size_t nearest = 0, farthest = 0;
        double nearest_d2 = std::numeric_limits<double>::infinity(), farthest_d2 = -1.0;
        for (std::size_t i = 0; i < n_observations; ++i) {
            const double* r = observations+3*i;
            for (int axis = 0; axis < 3; ++axis) {
                if (r[axis] < observations[3*min_axis[axis]+axis]) min_axis[axis] = i;
                if (r[axis] > observations[3*max_axis[axis]+axis]) max_axis[axis] = i;
            }
            double distance2 = 0.0;
            for (int axis = 0; axis < 3; ++axis) {
                const double delta = r[axis] < lower[axis] ? lower[axis]-r[axis]
                                   : r[axis] > upper[axis] ? r[axis]-upper[axis] : 0.0;
                distance2 += delta*delta;
            }
            if (distance2 < nearest_d2) { nearest_d2 = distance2; nearest = i; }
            if (distance2 > farthest_d2) { farthest_d2 = distance2; farthest = i; }
        }
        add_index(nearest);
        add_index(farthest);
        for (int axis = 0; axis < 3; ++axis) { add_index(min_axis[axis]); add_index(max_axis[axis]); }
        const std::size_t grid = std::max<std::size_t>(count*2, 2);
        for (std::size_t i = 0; i < grid && indices.size() < count; ++i)
            add_index(i*(n_observations-1)/(grid-1));
        for (std::size_t i = 0; i < n_observations && indices.size() < count; ++i) add_index(i);
        const std::size_t probe_count = indices.size();
        std::vector<double> direct(3*probe_count), tree(3*probe_count);
        const auto direct_start = std::chrono::steady_clock::now();
        for (std::size_t i = 0; i < probe_count; ++i)
            EvaluatePhysical(observations+3*indices[i], direct.data()+3*i,
                             HDivFieldEvaluator::Algorithm::Direct);
        const auto direct_end = std::chrono::steady_clock::now();
        for (std::size_t i = 0; i < probe_count; ++i)
            EvaluatePhysical(observations+3*indices[i], tree.data()+3*i,
                             HDivFieldEvaluator::Algorithm::Tree);
        const auto tree_end = std::chrono::steady_clock::now();
        double direct_scale2 = 0.0, error2 = 0.0;
        for (std::size_t i = 0; i < probe_count; ++i) {
            double value2 = 0.0, delta2 = 0.0;
            for (int k = 0; k < 3; ++k) {
                value2 += direct[3*i+k]*direct[3*i+k];
                const double delta = tree[3*i+k]-direct[3*i+k];
                delta2 += delta*delta;
            }
            direct_scale2 = std::max(direct_scale2, value2);
            error2 = std::max(error2, delta2);
        }
        const double relative_error = std::sqrt(error2)/std::max(std::sqrt(direct_scale2), 1e-300);
        const auto direct_ns = std::chrono::duration_cast<std::chrono::nanoseconds>(direct_end-direct_start).count();
        const auto tree_ns = std::chrono::duration_cast<std::chrono::nanoseconds>(tree_end-direct_end).count();
        return relative_error <= options.tree_relative_tolerance && tree_ns*20 < direct_ns*19;
    }
};

HDivFieldEvaluator::HDivFieldEvaluator(std::unique_ptr<Impl> impl) : m_impl(std::move(impl)) {}
void HDivFieldEvaluator::SetImageRotations(std::vector<double> angles)
{
    m_impl->SetImageRotations(std::move(angles));
}

HDivFieldEvaluator::~HDivFieldEvaluator() = default;

namespace {
// One origin per record, or none (global coefficients).
void CheckOrigins(const std::vector<double>& origins, std::size_t records,
                  const char* name) {
    if (!origins.empty() && origins.size() != 3*records)
        throw std::invalid_argument(std::string(name) + ": origin count mismatch");
    for (double value : origins)
        if (!std::isfinite(value))
            throw std::invalid_argument(std::string(name) + ": origins must be finite");
}

}

std::shared_ptr<HDivFieldEvaluator> HDivFieldEvaluator::FromTet(
    std::vector<double> volume, std::vector<double> surface,
    std::vector<int> image_masks, std::vector<double> image_signs,
    const FieldEvaluatorOptions& options,
    std::vector<double> volume_origins, std::vector<double> surface_origins) {
    if (volume.size()%16 != 0 || surface.size()%22 != 0)
        throw std::invalid_argument("HDivFieldEvaluator.from_tet: volume/surface shape mismatch");
    CheckOrigins(volume_origins, volume.size()/16, "HDivFieldEvaluator.from_tet");
    CheckOrigins(surface_origins, surface.size()/22, "HDivFieldEvaluator.from_tet");
    auto impl = std::make_unique<Impl>();
    impl->options = options;
    impl->ValidateOptions();
    impl->SetImages(std::move(image_masks), std::move(image_signs));
    impl->tets.resize(volume.size()/16);
    for (std::size_t e = 0; e < impl->tets.size(); ++e) {
        TetSource& source = impl->tets[e];
        source.degree = 1;
        const double* block = volume.data()+16*e;
        for (int i = 0; i < 4; ++i) for (int k = 0; k < 3; ++k) source.v[i][k] = block[3*i+k];
        source.coefficient[0] = block[12];
        source.coefficient[PolynomialIndex(1,0,0)] = block[13];
        source.coefficient[PolynomialIndex(0,1,0)] = block[14];
        source.coefficient[PolynomialIndex(0,0,1)] = block[15];
        CopyOrigin(volume_origins, e, source.origin);
        impl->atoms.push_back(MakeTetAtom(source, e));
    }
    impl->triangles.resize(surface.size()/22);
    for (std::size_t e = 0; e < impl->triangles.size(); ++e) {
        TriSource& source = impl->triangles[e];
        const double* block = surface.data()+22*e;
        for (int i = 0; i < 3; ++i) for (int k = 0; k < 3; ++k) source.v[i][k] = block[3*i+k];
        source.sigma0 = block[9];
        for (int k = 0; k < 3; ++k) source.slope[k] = block[10+k];
        for (int i = 0; i < 3; ++i) for (int k = 0; k < 3; ++k) source.hessian[i][k] = block[13+3*i+k];
        CopyOrigin(surface_origins, e, source.origin);
        impl->atoms.push_back(MakeTriAtom(source, e));
    }
    impl->BuildFarHosts(1,1);
    impl->BuildTree();
    return std::shared_ptr<HDivFieldEvaluator>(new HDivFieldEvaluator(std::move(impl)));
}

std::shared_ptr<HDivFieldEvaluator> HDivFieldEvaluator::FromPolynomialTet(
    std::vector<double> volume, std::vector<double> surface,
    std::vector<int> image_masks, std::vector<double> image_signs,
    const FieldEvaluatorOptions& options,
    std::vector<double> volume_origins, std::vector<double> surface_origins) {
    if (volume.size()%32 != 0 || surface.size()%22 != 0)
        throw std::invalid_argument(
            "HDivFieldEvaluator.from_polynomial_tet: volume/surface shape mismatch");
    CheckOrigins(volume_origins, volume.size()/32, "HDivFieldEvaluator.from_polynomial_tet");
    CheckOrigins(surface_origins, surface.size()/22, "HDivFieldEvaluator.from_polynomial_tet");
    auto impl = std::make_unique<Impl>();
    impl->options = options;
    impl->ValidateOptions();
    impl->SetImages(std::move(image_masks), std::move(image_signs));
    impl->AppendPolynomialTets(volume, surface, volume_origins, surface_origins);
    impl->BuildFarHosts(6,2);
    impl->BuildTree();
    return std::shared_ptr<HDivFieldEvaluator>(new HDivFieldEvaluator(std::move(impl)));
}

std::shared_ptr<HDivFieldEvaluator> HDivFieldEvaluator::FromCubicPolynomialTet(
    std::vector<double> volume, std::vector<double> surface,
    std::vector<int> image_masks, std::vector<double> image_signs,
    const FieldEvaluatorOptions& options,
    std::vector<double> volume_origins, std::vector<double> surface_origins) {
    if (volume.size()%32 != 0 || surface.size()%29 != 0)
        throw std::invalid_argument(
            "HDivFieldEvaluator.from_cubic_polynomial_tet: volume/surface shape mismatch");
    CheckOrigins(volume_origins, volume.size()/32, "HDivFieldEvaluator.from_cubic_polynomial_tet");
    CheckOrigins(surface_origins, surface.size()/29, "HDivFieldEvaluator.from_cubic_polynomial_tet");
    auto impl = std::make_unique<Impl>();
    impl->options = options;
    impl->ValidateOptions();
    impl->SetImages(std::move(image_masks), std::move(image_signs));
    impl->tets.resize(volume.size()/32);
    for (std::size_t e = 0; e < impl->tets.size(); ++e) {
        TetSource& source = impl->tets[e];
        source.degree = 3;
        const double* block = volume.data()+32*e;
        for (int i = 0; i < 4; ++i) for (int k = 0; k < 3; ++k)
            source.v[i][k] = block[3*i+k];
        std::copy_n(block+12,20,source.coefficient);
        CopyOrigin(volume_origins, e, source.origin);
        impl->atoms.push_back(MakeTetAtom(source,e));
    }
    impl->cubic_triangles.resize(surface.size()/29);
    for (std::size_t e = 0; e < impl->cubic_triangles.size(); ++e) {
        CubicTriSource& source = impl->cubic_triangles[e];
        source.degree = 3;
        const double* block = surface.data()+29*e;
        for (int i = 0; i < 3; ++i) for (int k = 0; k < 3; ++k)
            source.v[i][k] = block[3*i+k];
        std::copy_n(block+9,20,source.coefficient);
        CopyOrigin(surface_origins, e, source.origin);
        impl->atoms.push_back(MakeCubicTriAtom(source,e));
    }
    impl->BuildFarHosts(1,1);
    impl->BuildTree();
    return std::shared_ptr<HDivFieldEvaluator>(new HDivFieldEvaluator(std::move(impl)));
}

std::shared_ptr<HDivFieldEvaluator>
HDivFieldEvaluator::FromSexticQuarticPolynomialTet(
    std::vector<double> volume, std::vector<double> surface,
    std::vector<int> image_masks, std::vector<double> image_signs,
    const FieldEvaluatorOptions& options,
    std::vector<double> volume_origins, std::vector<double> surface_origins) {
    if (volume.size()%96 != 0 || surface.size()%44 != 0)
        throw std::invalid_argument(
            "HDivFieldEvaluator.from_sextic_quartic_polynomial_tet: "
            "volume/surface shape mismatch");
    CheckOrigins(volume_origins, volume.size()/96,
                 "HDivFieldEvaluator.from_sextic_quartic_polynomial_tet");
    CheckOrigins(surface_origins, surface.size()/44,
                 "HDivFieldEvaluator.from_sextic_quartic_polynomial_tet");
    auto impl = std::make_unique<Impl>();
    impl->options = options;
    impl->ValidateOptions();
    impl->SetImages(std::move(image_masks), std::move(image_signs));
    impl->tets.resize(volume.size()/96);
    for (std::size_t e = 0; e < impl->tets.size(); ++e) {
        TetSource& source = impl->tets[e];
        source.degree = 6;
        const double* block = volume.data()+96*e;
        for (int i = 0; i < 4; ++i)
            for (int k = 0; k < 3; ++k) source.v[i][k] = block[3*i+k];
        std::copy_n(block+12,84,source.coefficient);
        CopyOrigin(volume_origins, e, source.origin);
        impl->atoms.push_back(MakeTetAtom(source,e));
    }
    impl->cubic_triangles.resize(surface.size()/44);
    for (std::size_t e = 0; e < impl->cubic_triangles.size(); ++e) {
        CubicTriSource& source = impl->cubic_triangles[e];
        source.degree = 4;
        const double* block = surface.data()+44*e;
        for (int i = 0; i < 3; ++i)
            for (int k = 0; k < 3; ++k) source.v[i][k] = block[3*i+k];
        std::copy_n(block+9,35,source.coefficient);
        CopyOrigin(surface_origins, e, source.origin);
        impl->atoms.push_back(MakeCubicTriAtom(source,e));
    }
    impl->BuildFarHosts(6,2);
    impl->BuildTree();
    return std::shared_ptr<HDivFieldEvaluator>(
        new HDivFieldEvaluator(std::move(impl)));
}

std::shared_ptr<HDivFieldEvaluator> HDivFieldEvaluator::FromCloud(
    std::vector<double> xyz, std::vector<double> strength,
    std::vector<int> image_masks, std::vector<double> image_signs,
    const FieldEvaluatorOptions& options) {
    if (xyz.size() != 3*strength.size())
        throw std::invalid_argument("HDivFieldEvaluator.from_cloud: xyz/strength shape mismatch");
    auto impl = std::make_unique<Impl>();
    impl->options = options;
    impl->ValidateOptions();
    impl->SetImages(std::move(image_masks), std::move(image_signs));
    impl->points.resize(strength.size());
    for (std::size_t i = 0; i < strength.size(); ++i) {
        impl->points[i].position = {xyz[3*i], xyz[3*i+1], xyz[3*i+2]};
        impl->points[i].strength = strength[i];
        impl->atoms.push_back(MakePointAtom(impl->points[i], i));
    }
    impl->BuildTree();
    return std::shared_ptr<HDivFieldEvaluator>(new HDivFieldEvaluator(std::move(impl)));
}

std::shared_ptr<HDivFieldEvaluator> HDivFieldEvaluator::FromMappedTensor(
    std::vector<MappedTensorHost> hosts, std::vector<int> image_masks,
    std::vector<double> image_signs, const FieldEvaluatorOptions& options, bool host_moments,
    std::vector<double> volume, std::vector<double> surface,
    std::vector<double> volume_origins, std::vector<double> surface_origins) {
    if (volume.size()%32 != 0 || surface.size()%22 != 0)
        throw std::invalid_argument("HDivFieldEvaluator.from_mapped_tensor: volume/surface shape mismatch");
    CheckOrigins(volume_origins, volume.size()/32, "HDivFieldEvaluator.from_mapped_tensor");
    CheckOrigins(surface_origins, surface.size()/22, "HDivFieldEvaluator.from_mapped_tensor");
    auto impl = std::make_unique<Impl>();
    impl->options = options;
    impl->ValidateOptions();
    impl->SetImages(std::move(image_masks), std::move(image_signs));
    impl->host_moments = host_moments;
    impl->AppendPolynomialTets(volume, surface, volume_origins, surface_origins);
    impl->AppendFarHosts(impl->tets, 0, 1);
    impl->AppendFarHosts(impl->triangles, impl->tets.size(), 1);
    impl->mapped_hosts = std::move(hosts);
    for (std::size_t i = 0; i < impl->mapped_hosts.size(); ++i) {
        auto& host = impl->mapped_hosts[i];
        SourceAtom atom;
        atom.kind = SourceKind::MappedTensor;
        atom.index = i;
        SetBounds(atom, host.support);
        impl->far_hosts.push_back({impl->atoms.size(), impl->atoms.size()+1});
        for (std::size_t q = 0; q < host.strength.size(); ++q) {
            const Vec x = {host.xyz[3*q], host.xyz[3*q+1], host.xyz[3*q+2]};
            AddMoment(atom, x, host.strength[q]);
        }
        impl->atoms.push_back(atom);
        host.xyz = {};
        host.strength = {};
    }
    const std::size_t straight = impl->far_moments.size();
    impl->far_moments.resize(impl->far_hosts.size());
    Impl::ForHosts(impl->mapped_hosts.size(), [&](std::size_t index) {
        impl->far_moments[straight+index] = Impl::ExpandMappedHost(impl->mapped_hosts[index]);
    });
    impl->BuildFarTree();
    impl->BuildTree();
    return std::shared_ptr<HDivFieldEvaluator>(new HDivFieldEvaluator(std::move(impl)));
}

void HDivFieldEvaluator::SetGradientHosts(std::vector<MappedTensorHost> hosts) {
    for (MappedTensorHost& host : hosts) { host.xyz = {}; host.strength = {}; }   // samples serve the field only
    if (!m_impl->gradient_hosts.empty()) throw std::logic_error("HDivFieldEvaluator: the gradient hosts are already set");
    m_impl->gradient_hosts = std::move(hosts);
}

std::shared_ptr<HDivFieldEvaluator> HDivFieldEvaluator::FromCurvedTet(
    std::vector<double> volume, std::vector<double> surface,
    std::vector<double> gauss_points, std::vector<double> gauss_weights,
    std::vector<int> image_masks, std::vector<double> image_signs,
    const FieldEvaluatorOptions& options, bool reference_charge) {
    if (volume.size()%34 != 0 || surface.size()%24 != 0)
        throw std::invalid_argument("HDivFieldEvaluator.from_curved_tet: volume/surface shape mismatch");
    if (gauss_points.empty() || gauss_points.size() != gauss_weights.size())
        throw std::invalid_argument("HDivFieldEvaluator.from_curved_tet: invalid Gauss rule");
    auto impl = std::make_unique<Impl>();
    impl->options = options;
    impl->ValidateOptions();
    impl->SetImages(std::move(image_masks), std::move(image_signs));
    impl->reference_charge = reference_charge;
    impl->gauss_points = std::move(gauss_points);
    impl->gauss_weights = std::move(gauss_weights);
    impl->curved_tets.resize(volume.size()/34);
    for (std::size_t e = 0; e < impl->curved_tets.size(); ++e) {
        CurvedTetSource& source = impl->curved_tets[e];
        const double* block = volume.data()+34*e;
        for (int i = 0; i < 10; ++i) for (int k = 0; k < 3; ++k)
            source.nodes[i][k] = block[3*i+k];
        for (int i = 0; i < 4; ++i) source.coefficient[i] = block[30+i];
        impl->atoms.push_back(MakeCurvedTetAtom(source, e, reference_charge));
    }
    impl->curved_triangles.resize(surface.size()/24);
    for (std::size_t e = 0; e < impl->curved_triangles.size(); ++e) {
        CurvedTriSource& source = impl->curved_triangles[e];
        const double* block = surface.data()+24*e;
        for (int i = 0; i < 6; ++i) for (int k = 0; k < 3; ++k)
            source.nodes[i][k] = block[3*i+k];
        for (int i = 0; i < 6; ++i) source.coefficient[i] = block[18+i];
        impl->atoms.push_back(MakeCurvedTriAtom(source, e, reference_charge));
    }
    impl->BuildTree();
    return std::shared_ptr<HDivFieldEvaluator>(new HDivFieldEvaluator(std::move(impl)));
}

void HDivFieldEvaluator::Evaluate(const double* observations, std::size_t n_observations,
                                  double* output, Algorithm algorithm) const {
#ifdef RADIA_FIELD_SERIAL_ONLY
    EvaluateSerial(observations, n_observations, output, algorithm);
#else
    if (!observations || !output) {
        if (n_observations == 0) return;
        throw std::invalid_argument("HDivFieldEvaluator.field: null observation/output buffer");
    }
    const bool automatic = algorithm == Algorithm::Auto;
    if (automatic) algorithm = AlgorithmFor(n_observations);
    if (automatic && algorithm == Algorithm::Tree && !m_impl->TreePassesProbe(observations, n_observations))
        algorithm = Algorithm::Direct;
    m_impl->last_algorithm.store(algorithm, std::memory_order_relaxed);

    // HEX/WEDGE are retained as a point cloud.  For a small target batch, the
    // point-source loop is cheaper than opening a fresh TaskManager region,
    // especially on the first field call after a large solve.  Keep large field
    // maps parallel; express the threshold in physical+IMA interactions rather
    // than target count so reduced-domain solves follow the same cost model.
    constexpr std::size_t kSerialCloudInteractions = 4'000'000;
    constexpr std::size_t kSingleTargetParallelCloudSources = 4'096;
    const std::size_t worker_count = static_cast<std::size_t>(
        std::max(1, ngcore::TaskManager::GetMaxThreads()));
    const long double cloud_interactions = static_cast<long double>(m_impl->points.size())
        * static_cast<long double>(n_observations)
        * static_cast<long double>(1+m_impl->images.size());
    // A reference-orbit tracker calls the evaluator one point at a time.  The
    // aggregate work can be enormous even though each individual call falls
    // below the ordinary field-map threshold, so use the deterministic
    // atom-parallel direct path once the point cloud can occupy the pool.
    const bool parallel_single_target_direct =
        (algorithm == Algorithm::Direct ||
         (algorithm == Algorithm::Multipole && m_impl->far_hosts.empty()))
        && n_observations < worker_count
        && m_impl->points.size() >= kSingleTargetParallelCloudSources;
    if (!m_impl->points.empty()
            && cloud_interactions <= static_cast<long double>(kSerialCloudInteractions)
            && !parallel_single_target_direct) {
        for (std::size_t index = 0; index < n_observations; ++index) {
            const double* r = observations+3*index;
            double total[3];
            m_impl->EvaluatePhysical(r, total, algorithm);
            output[3*index] = total[0];
            output[3*index+1] = total[1];
            output[3*index+2] = total[2];
        }
        return;
    }
    ngcore::RegionTaskManager task_manager;
    if (n_observations < worker_count) {
        // Too few points to occupy the pool point-parallel (the dominant
        // cost of orbit trackers and per-step RK consumers); parallelize
        // over the source atoms inside each point instead.
        for (std::size_t index = 0; index < n_observations; ++index) {
            const double* r = observations+3*index;
            double total[3];
            m_impl->EvaluatePhysicalParallel(r, total, algorithm);
            output[3*index] = total[0];
            output[3*index+1] = total[1];
            output[3*index+2] = total[2];
        }
        return;
    }
    ngcore::ParallelFor(ngcore::IntRange(n_observations), [&](std::size_t index) {
        const double* r = observations+3*index;
        double total[3];
        m_impl->EvaluatePhysical(r, total, algorithm);
        output[3*index] = total[0];
        output[3*index+1] = total[1];
        output[3*index+2] = total[2];
    });
#endif
}

void HDivFieldEvaluator::EvaluateSerial(const double* observations, std::size_t n_observations,
                                        double* output, Algorithm algorithm) const {
    if (!observations || !output) {
        if (n_observations == 0) return;
        throw std::invalid_argument("HDivFieldEvaluator.field: null observation/output buffer");
    }
    const bool automatic = algorithm == Algorithm::Auto;
    if (automatic) algorithm = AlgorithmFor(n_observations);
    if (automatic && algorithm == Algorithm::Tree && !m_impl->TreePassesProbe(observations, n_observations))
        algorithm = Algorithm::Direct;
    m_impl->last_algorithm.store(algorithm, std::memory_order_relaxed);
    for (std::size_t index = 0; index < n_observations; ++index) {
        const double* r = observations+3*index;
        double total[3];
        m_impl->EvaluatePhysical(r, total, algorithm);
        output[3*index] = total[0];
        output[3*index+1] = total[1];
        output[3*index+2] = total[2];
    }
}

namespace {
bool GradientExpands(HDivFieldEvaluator::Algorithm algorithm) {
    if (algorithm == HDivFieldEvaluator::Algorithm::Multipole) return true;
    if (algorithm == HDivFieldEvaluator::Algorithm::Direct) return false;
    throw std::invalid_argument("HDivFieldEvaluator.field_gradient: algorithm must be 'direct' or 'multipole'");
}
}

void HDivFieldEvaluator::EvaluateGradient(
    const double* observations, std::size_t n_observations,
    double* gradient_out, Algorithm algorithm) const {
#ifdef RADIA_FIELD_SERIAL_ONLY
    EvaluateGradientSerial(observations, n_observations, gradient_out, algorithm);
#else
    if (!observations || !gradient_out) {
        if (n_observations == 0) return;
        throw std::invalid_argument(
            "HDivFieldEvaluator.field_gradient: null observation/output buffer");
    }
    const bool expand = GradientExpands(algorithm);
    if (expand) m_impl->BuildGradientTree();
    ngcore::RegionTaskManager task_manager;
    ngcore::ParallelFor(
        ngcore::IntRange(n_observations), [&](std::size_t index) {
            m_impl->EvaluatePhysicalGradient(
                observations+3*index, gradient_out+9*index, expand);
        });
#endif
}

void HDivFieldEvaluator::EvaluateGradientSerial(
    const double* observations, std::size_t n_observations,
    double* gradient_out, Algorithm algorithm) const {
    if (!observations || !gradient_out) {
        if (n_observations == 0) return;
        throw std::invalid_argument(
            "HDivFieldEvaluator.field_gradient: null observation/output buffer");
    }
    const bool expand = GradientExpands(algorithm);
    if (expand) m_impl->BuildGradientTree();
    for (std::size_t index = 0; index < n_observations; ++index)
        m_impl->EvaluatePhysicalGradient(
            observations+3*index, gradient_out+9*index, expand);
}

void HDivFieldEvaluator::EvaluateTaylor(const double* observations, std::size_t n_observations, int degree, double* taylor_out,
                                        Algorithm algorithm) const {
    if (degree<1 || degree>field_taylor_limit) throw std::invalid_argument("HDivFieldEvaluator.potential_taylor: degree must be in [1, 8]");
    const bool expand=GradientExpands(algorithm);
    m_impl->PrepareTaylor(expand);
    Impl::ForHosts(n_observations,[&](std::size_t index) {
        m_impl->EvaluateTaylorAt(observations+3*index,degree,taylor_out+FieldTaylorCount(degree)*index,expand);
    });
}

HDivFieldEvaluator::Algorithm HDivFieldEvaluator::AlgorithmFor(std::size_t n_observations) const {
    // IMA is a roundoff-level reduced/full contract.  Different full/reduced
    // source trees need not share the same low-rank truncation, so automatic
    // field evaluation stays on the exact analytic/cloud sum when images exist.
    if (!m_impl->images.empty()) return Algorithm::Direct;
    const std::size_t source_count = SourceCount();
    if (source_count < m_impl->options.tree_min_sources) return Algorithm::Direct;
    const long double work = static_cast<long double>(source_count)
                           * static_cast<long double>(n_observations)
                           * static_cast<long double>(1+m_impl->images.size());
    return work >= static_cast<long double>(m_impl->options.auto_min_work)
        ? Algorithm::Tree : Algorithm::Direct;
}

HDivFieldEvaluator::Algorithm HDivFieldEvaluator::ParseAlgorithm(const std::string& name) {
    if (name == "auto") return Algorithm::Auto;
    if (name == "direct") return Algorithm::Direct;
    if (name == "tree") return Algorithm::Tree;
    if (name == "multipole") return Algorithm::Multipole;
    throw std::invalid_argument("HDivFieldEvaluator.field: algorithm must be 'auto', 'direct', 'tree', or 'multipole'");
}

const char* HDivFieldEvaluator::AlgorithmName(Algorithm algorithm) {
    if (algorithm == Algorithm::Auto) return "auto";
    if (algorithm == Algorithm::Direct) return "direct";
    if (algorithm == Algorithm::Multipole) return "multipole";
    return "tree";
}

FieldCloudSnapshot HDivFieldEvaluator::ExportCloudSnapshot() const {
    if (m_impl->points.size() != m_impl->atoms.size())
        throw std::invalid_argument("CUDA cloud boundary rejects analytic/curved element sources");
    return ExportSnapshot();
}

FieldCloudSnapshot HDivFieldEvaluator::ExportSnapshot() const {
    if (!m_impl->mapped_hosts.empty() || m_impl->reference_charge)
        throw std::invalid_argument("This field source cannot be exported in the legacy CUDA snapshot");
    FieldCloudSnapshot packed;
    packed.theta=m_impl->options.theta;
    packed.order=m_impl->order;
    packed.tets=m_impl->tets;
    packed.triangles=m_impl->triangles;
    packed.cubic_triangles=m_impl->cubic_triangles;
    packed.curved_tets=m_impl->curved_tets;
    packed.curved_triangles=m_impl->curved_triangles;
    packed.gauss_points=m_impl->gauss_points;
    packed.gauss_weights=m_impl->gauss_weights;
    for (const auto& atom:m_impl->atoms) packed.sources.push_back({atom.kind,atom.index});
    for(const auto& point:m_impl->points) {
        FieldCloudPoint p{};
        std::copy(point.position.begin(),point.position.end(),p.position);
        p.strength=point.strength; packed.points.push_back(p);
    }
    // BuildNode emits preorder. A subtree ends at its parent's next sibling.
    packed.nodes.resize(m_impl->nodes.size());
    auto pack = [&](auto&& self,int index,int escape)->void {
        const auto& n=m_impl->nodes[index]; auto& p=packed.nodes[index];
        p.begin=n.begin; p.end=n.end; p.left=n.left; p.escape=escape;
        std::copy(n.center.begin(),n.center.end(),p.center);
        std::copy(n.dipole.begin(),n.dipole.end(),p.dipole);
        std::copy(n.second.begin(),n.second.end(),p.second);
        p.radius=n.radius; p.charge=n.charge;
        if(!n.IsLeaf()) { self(self,n.left,n.right); self(self,n.right,escape); }
    };
    if (!packed.nodes.empty()) pack(pack,0,-1);
    for(const auto& image:m_impl->images)
        packed.images.push_back({image.mask,image.sign,image.angle});
    return packed;
}

std::size_t HDivFieldEvaluator::SourceCount() const { return m_impl->atoms.size(); }
std::size_t HDivFieldEvaluator::ImageCount() const { return m_impl->images.size(); }
std::size_t HDivFieldEvaluator::TreeNodeCount() const { return m_impl->nodes.size(); }
int HDivFieldEvaluator::LeafSize() const { return m_impl->options.leaf_size; }
double HDivFieldEvaluator::Theta() const { return m_impl->options.theta; }
std::size_t HDivFieldEvaluator::TreeMinSources() const { return m_impl->options.tree_min_sources; }
std::size_t HDivFieldEvaluator::AutoMinWork() const { return m_impl->options.auto_min_work; }
double HDivFieldEvaluator::TreeRelativeTolerance() const { return m_impl->options.tree_relative_tolerance; }
int HDivFieldEvaluator::ProbeCount() const { return m_impl->options.probe_count; }
const char* HDivFieldEvaluator::SourceRepresentation() const {
    if (!m_impl->mapped_hosts.empty()) return "mapped-tensor";
    if (!m_impl->curved_tets.empty() || !m_impl->curved_triangles.empty()) return "curved-element-exact";
    if (!m_impl->tets.empty() || !m_impl->triangles.empty()
            || !m_impl->cubic_triangles.empty()) return "analytic-tet";
    return "element-cloud";
}
HDivFieldEvaluator::Algorithm HDivFieldEvaluator::LastAlgorithm() const {
    return m_impl->last_algorithm.load(std::memory_order_relaxed);
}
std::size_t HDivFieldEvaluator::FieldHostCount() const {
    const auto hosts = m_impl->far_hosts.empty() ? m_impl->atoms.size() : m_impl->far_hosts.size();
    return hosts*(1+m_impl->images.size());
}

std::size_t HDivFieldEvaluator::FarFieldPairCount(const double* observations, std::size_t count) const {
    std::size_t accepted=0;
    auto add=[&](const double* point) {
        if (!m_impl->far_hosts.empty())
            WalkFieldTree(m_impl->far_tree.nodes.data(),point,
                          [&](const FieldTreeNode& node) { accepted+=static_cast<std::size_t>(node.end-node.begin); },[](int) {});
    };
    for (std::size_t i=0;i<count;++i) {
        add(observations+3*i);
        for (const auto& image : m_impl->images) {
            double reflected[3];
            m_impl->ImageInversePoint(image,observations+3*i,reflected);
            add(reflected);
        }
    }
    return accepted;
}

void HDivFieldEvaluator::Bounds(double lower[3], double upper[3]) const {
    for (int k = 0; k < 3; ++k) { lower[k] = m_impl->lower[k]; upper[k] = m_impl->upper[k]; }
}

} // namespace rad_hdiv
