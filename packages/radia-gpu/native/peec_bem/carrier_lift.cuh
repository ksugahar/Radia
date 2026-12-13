#pragma once

#include "weak_reaction.cuh"

namespace radia_device_surface {

struct CarrierQuadrature {
    const double* points;
    const double* weights;
    int count;
};

__device__ inline Vector carrier_h(const FilamentSegment* ring, int count, Vector target) {
    Vector total{};
    for (int i = 0; i < count; ++i) {
        const auto h=finite_segment_kernel(ring[i],target);
        total.x+=h.x;
        total.y+=h.y;
        total.z+=h.z;
    }
    return total;
}

// Parent indices describe a rooted spanning tree on the open surface.
// The root points to itself. Device pointer doubling integrates all root paths.
static __global__ void integrate_carrier_edges(int n, const Vector* open_vertices,
        const int* parent, const FilamentSegment* ring, int count,
        CarrierQuadrature rule, double* edge_values) {
    const int child=blockIdx.x*blockDim.x+threadIdx.x;
    if (child>=n) return;
    const Vector start=open_vertices[parent[child]], end=open_vertices[child];
    const Vector edge=subtract(end,start);
    double work=0.;
    if (parent[child]!=child) {
        for (int q=0;q<rule.count;++q) {
            const double u=rule.points[q];
            const Vector point{start.x+u*edge.x,start.y+u*edge.y,start.z+u*edge.z};
            work-=rule.weights[q]*dot(carrier_h(ring,count,point),edge);
        }
    }
    edge_values[child]=work;
}

static __global__ void accumulate_tree_paths(int n,const int* parent,const double* delta,
        int* next_parent,double* next_delta) {
    const int i=blockIdx.x*blockDim.x+threadIdx.x;
    if (i<n) {
        const int p=parent[i];
        next_parent[i]=parent[p];
        next_delta[i]=delta[i]+delta[p];
    }
}

// Per-face quadrature for the closed P1 L2 projection of -H_carrier.n.
// Use the same normalized [0,1] Gauss-Legendre Duffy rule as the CPU path.
static __global__ void carrier_normal_load(int count,P1Geometry geometry,
        const Vector* vertices,const FilamentSegment* ring,int ring_count,
        CarrierQuadrature rule,double* local_load) {
    const int f=blockIdx.x*blockDim.x+threadIdx.x;
    if (f>=count) return;
    const auto* tri=geometry.triangles+3*f;
    const auto a=vertices[tri[0]], b=vertices[tri[1]], c=vertices[tri[2]];
    const auto normal=normal_from_vertices(tri,vertices);
    const double area=12.*geometry.coefficients[f].mass_off_diagonal;
    double values[3]{};
    for (int i=0;i<rule.count;++i) {
        for (int j=0;j<rule.count;++j) {
            const double u=rule.points[i], v=rule.points[j];
            const double lambda[3]={1.-u,u*(1.-v),u*v};
            const Vector point{lambda[0]*a.x+lambda[1]*b.x+lambda[2]*c.x,
                               lambda[0]*a.y+lambda[1]*b.y+lambda[2]*c.y,
                               lambda[0]*a.z+lambda[1]*b.z+lambda[2]*c.z};
            const double contribution=-2.*u*rule.weights[i]*rule.weights[j]*area*
                                      dot(carrier_h(ring,ring_count,point),normal);
            for (int k=0;k<3;++k) values[k]+=lambda[k]*contribution;
        }
    }
    for (int k=0;k<3;++k) local_load[3*f+k]=values[k];
}

// Gather the normal load and the impedance-weighted cut lift into the
// closed nodal space. The caller applies the resident mass inverse.
static __global__ void gather_carrier_loads(P1Geometry geometry,const int64_t* open_triangles,
        const double* local_normal_load,const double* theta,
        const cuDoubleComplex* panel_impedance,cuDoubleComplex uniform_impedance,
        cuDoubleComplex* neumann_rhs,cuDoubleComplex* weighted_stiffness_theta) {
    const int i=blockIdx.x*blockDim.x+threadIdx.x;
    if (i>=geometry.vertices) return;
    double normal=0.;
    cuDoubleComplex stiffness{};
    for (int p=geometry.support_offsets[i];p<geometry.support_offsets[i+1];++p) {
        const auto support=geometry.supports[p];
        const int f=support.triangle;
        const int j=support.local_vertex;
        normal+=local_normal_load[3*f+j];
        double row=0.;
        const auto& terms=geometry.coefficients[f];
        for (int k=0;k<3;++k) row+=terms.stiffness[3*j+k]*theta[open_triangles[3*f+k]];
        const auto z=panel_impedance ? panel_impedance[f] : uniform_impedance;
        stiffness=cuCadd(stiffness,cuCmul(z,make_cuDoubleComplex(row,0.)));
    }
    neumann_rhs[i]=make_cuDoubleComplex(normal,0.);
    weighted_stiffness_theta[i]=stiffness;
}

} // namespace radia_device_surface
