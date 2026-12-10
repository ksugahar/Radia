#pragma once

#include "weak_reaction.cuh"
#include "resident_gmres.cuh"

namespace radia_device_surface {

using radia_device_krylov::DeviceScalar;

struct LoopFace {
    Vector carrier_current;
    Vector nodal_current[3];
    double area;
};

static __global__ void make_loop_currents(int count,P1Geometry closed_geometry,
        const int64_t* open_triangles,const Vector* vertices,
        const double* theta,LoopFace* output) {
    const int f=blockIdx.x*blockDim.x+threadIdx.x;
    if (f>=count) return;
    const auto* closed=closed_geometry.triangles+3*f;
    const auto* cut=open_triangles+3*f;
    const auto& local=closed_geometry.coefficients[f];
    const Vector normal=normal_from_vertices(closed,vertices);
    LoopFace& result=output[f];
    result.carrier_current={};
    result.area=12.0*local.mass_off_diagonal;
    for (int k=0;k<3;++k) {
        const Vector current=cross(normal,multiply(local.gradients[k],-1.0));
        result.nodal_current[k]=current;
        result.carrier_current.x+=theta[cut[k]]*current.x;
        result.carrier_current.y+=theta[cut[k]]*current.y;
        result.carrier_current.z+=theta[cut[k]]*current.z;
    }
}

static __global__ void scatter_cartesian_loop(int count,const LoopFace* faces,
                                               double* x,double* y,double* z) {
    const int f=blockIdx.x*blockDim.x+threadIdx.x;
    if (f>=count) return;
    const Vector value=faces[f].carrier_current;
    x[f]=value.x;
    y[f]=value.y;
    z[f]=value.z;
}

// Builds the tangential-current part of the magnetic row and the full
// impedance-weighted electric row. The caller adds the normal term
// -mu0*(0.5 M.T q - DL.T q) with its own resident layer applies.
static __global__ void loop_rows(P1Geometry geometry,const LoopFace* faces,
        const double* potential_x,const double* potential_y,const double* potential_z,
        const DeviceScalar* panel_impedance,DeviceScalar uniform_impedance,double mu0,
        DeviceScalar* electric,DeviceScalar* tangential_magnetic) {
    const int v=blockIdx.x*blockDim.x+threadIdx.x;
    if (v>=geometry.vertices) return;
    DeviceScalar e{};
    double m=0.;
    for (int s=geometry.support_offsets[v];s<geometry.support_offsets[v+1];++s) {
        const auto incident=geometry.supports[s];
        const int f=incident.triangle;
        const auto& face=faces[f];
        const Vector current=face.nodal_current[incident.local_vertex];
        const Vector a{potential_x[f],potential_y[f],potential_z[f]};
        m+=mu0*dot(current,a);
        const auto z=panel_impedance ? panel_impedance[f] : uniform_impedance;
        e=cuCadd(e,cuCmul(z,make_cuDoubleComplex(face.area*dot(current,face.carrier_current),0.)));
    }
    electric[v]=e;
    tangential_magnetic[v]=make_cuDoubleComplex(m,0.);
}

static __global__ void loop_diagonal_terms(int count,const LoopFace* faces,
        const double* x,const double* y,const double* z,
        const DeviceScalar* panel_impedance,DeviceScalar uniform_impedance,
        const ComplexVector* external_a,double mu0,DeviceScalar* terms) {
    const int f=blockIdx.x*blockDim.x+threadIdx.x;
    if (f>=count) return;
    const auto& face=faces[f];
    const auto impedance=panel_impedance ? panel_impedance[f] : uniform_impedance;
    terms[f]=cuCmul(impedance,make_cuDoubleComplex(face.area*dot(face.carrier_current,face.carrier_current),0.));
    terms[count+f]=make_cuDoubleComplex(mu0*dot(face.carrier_current,Vector{x[f],y[f],z[f]}),0.);
    terms[2*count+f]=cuCmul(dot(face.carrier_current,external_a[f]),make_cuDoubleComplex(face.area,0.));
}

} // namespace radia_device_surface
