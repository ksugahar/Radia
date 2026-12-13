#pragma once

#include "weak_reaction.cuh"

namespace radia_device_surface {

static __global__ void incident_vector_potential(const FilamentSegment* segments,int segment_count,
        const cuDoubleComplex* currents,const Vector* targets,int count,double mu0,ComplexVector* result) {
    const int i=blockIdx.x*blockDim.x+threadIdx.x;
    if (i>=count) return;
    constexpr double inv4pi=0.07957747154594766788;
    ComplexVector a{};
    for (int j=0;j<segment_count;++j) {
        const auto segment=segments[j];
        const auto line=subtract(segment.end,segment.start);
        const double length=sqrt(dot(line,line));
        if (length<1e-15) continue;
        const auto direction=multiply(line,1./length);
        const auto from_start=subtract(targets[i],segment.start);
        const auto from_end=subtract(targets[i],segment.end);
        const double axis=dot(from_start,direction);
        const double numerator=fmax(length-axis+sqrt(dot(from_end,from_end)),1e-30);
        const double denominator=fmax(-axis+sqrt(dot(from_start,from_start)),1e-30);
        const double weight=mu0*inv4pi*log(numerator/denominator);
        a=add(a,multiply(multiply(direction,weight),currents[segment.coil_current_index]));
    }
    result[i]=a;
}

__device__ inline ComplexVector conjugate(ComplexVector a) {
    return {cuConj(a.x),cuConj(a.y),cuConj(a.z)};
}

__device__ inline cuDoubleComplex pair_fields(ComplexVector a,ComplexVector b) {
    return cuCadd(cuCadd(cuCmul(a.x,b.x),cuCmul(a.y,b.y)),cuCmul(a.z,b.z));
}

static __global__ void evaluate_loop_reaction(int triangles,P1Geometry geometry,
        const int64_t* open_triangles,const double* theta,const Vector* vertices,
        const ComplexVector* vector_potential,const cuDoubleComplex* incident_phi,
        const cuDoubleComplex* solution,const cuDoubleComplex* panel_impedance,
        cuDoubleComplex uniform_impedance,double omega,WeakReactionSums* result) {
    const int f=blockIdx.x*blockDim.x+threadIdx.x;
    if (f>=triangles) return;
    const auto* closed=geometry.triangles+3*f;
    const auto* open=open_triangles+3*f;
    const auto derivative=geometry.coefficients[f];
    const auto alpha=solution[geometry.vertices];
    const double area=12.*derivative.mass_off_diagonal;
    const auto normal=normal_from_vertices(closed,vertices);
    ComplexVector field{},incident{},current{};
    for (int k=0;k<3;++k) {
        const auto tangent=multiply(derivative.gradients[k],-1.);
        const auto potential=cuCadd(solution[closed[k]],cuCmul(alpha,make_cuDoubleComplex(theta[open[k]],0.)));
        field=add(field,multiply(tangent,potential));
        incident=add(incident,multiply(tangent,incident_phi[closed[k]]));
        current=add(current,multiply(cross(normal,tangent),potential));
    }

    const auto z=panel_impedance ? panel_impedance[f] : uniform_impedance;
    const auto omega_factor=cuCmul(make_cuDoubleComplex(0.,-1./omega),z);
    const auto a=vector_potential[f];
    const auto port=cuCadd(pair_fields(current,a),cuCmul(omega_factor,pair_fields(incident,field)));
    const auto drive=cuCadd(pair_fields(current,conjugate(a)),
                             cuCmul(omega_factor,pair_fields(conjugate(incident),field)));
    const double field_square_area=area*power(field);
    atomicAdd(&result->field_square_area,field_square_area);
    atomicAdd(&result->workpiece_power,.5*cuCreal(z)*field_square_area);
    atomicAdd(&result->dL_real_numerator,area*cuCreal(port));
    atomicAdd(&result->dL_imag_numerator,area*cuCimag(port));
    atomicAdd(&result->conjugate_reaction_power,-.5*omega*area*cuCimag(drive));
}

} // namespace radia_device_surface
