#pragma once

#include "weak_reaction.cuh"

namespace radia_device_surface {

struct FaceHeat {
    double power_density;
    double tangential_field_squared;
};

static __global__ void panel_heat(int count,P1Geometry geometry,
        const cuDoubleComplex* phi,const int64_t* open_triangles,const double* theta,
        const cuDoubleComplex* panel_impedance,cuDoubleComplex uniform_impedance,FaceHeat* output) {
    const int f=blockIdx.x*blockDim.x+threadIdx.x;
    if (f>=count) return;
    const auto* closed=geometry.triangles+3*f;
    const auto& local=geometry.coefficients[f];
    const auto alpha=theta ? phi[geometry.vertices] : make_cuDoubleComplex(0.,0.);
    ComplexVector gradient{};
    for (int k=0;k<3;++k) {
        auto value=phi[closed[k]];
        if (theta) {
            const int64_t cut=open_triangles[3*f+k];
            value=cuCadd(value,cuCmul(make_cuDoubleComplex(theta[cut],0.),alpha));
        }
        gradient=add(gradient,multiply(local.gradients[k],value));
    }
    const auto z=panel_impedance ? panel_impedance[f] : uniform_impedance;
    const double h_squared=power(gradient);
    output[f]={.5*cuCreal(z)*h_squared,h_squared};
}

// The flat P1 triangle integral of each nodal test function is area/3.
// Lumped mass projection preserves total panel power at matched ordering.
static __global__ void lump_panel_heat(P1Geometry geometry,const FaceHeat* heat,
        double* nodal_heat,double* nodal_field_amplitude,double* node_power) {
    const int node=blockIdx.x*blockDim.x+threadIdx.x;
    if (node>=geometry.vertices) return;
    double mass=0.,energy=0.,field=0.;
    for (int p=geometry.support_offsets[node];p<geometry.support_offsets[node+1];++p) {
        const int f=geometry.supports[p].triangle;
        const double weight=4.*geometry.coefficients[f].mass_off_diagonal;
        mass+=weight;
        energy+=weight*heat[f].power_density;
        field+=weight*heat[f].tangential_field_squared;
    }
    nodal_heat[node]=energy/mass;
    nodal_field_amplitude[node]=sqrt(field/mass);
    node_power[node]=energy;
}

} // namespace radia_device_surface
