#pragma once

#include "filament_coupling.cuh"

namespace radia_device_surface {

__device__ inline double power(ComplexVector a) {
    const auto square = [](cuDoubleComplex x) { return cuCreal(x)*cuCreal(x)+cuCimag(x)*cuCimag(x); };
    return square(a.x)+square(a.y)+square(a.z);
}

__device__ inline ComplexVector triangle_gradient(const TriangleP1& geometry,
        const int64_t* vertices, const cuDoubleComplex* potential) {
    ComplexVector result{};
    for (int i = 0; i < 3; ++i)
        result = add(result, multiply(geometry.gradients[i],potential[vertices[i]]));
    return result;
}

__device__ inline Vector normal_from_vertices(const int64_t* corners, const Vector* vertices) {
    const Vector a = vertices[corners[0]], b = vertices[corners[1]], c = vertices[corners[2]];
    const Vector normal = cross(subtract(b,a),subtract(c,a));
    return multiply(normal,1.0/sqrt(dot(normal,normal)));
}

static __global__ void projection_error(int count, P1Geometry geometry, const Vector* vertices,
                                       const ComplexVector* incident, const cuDoubleComplex* potential,
                                       double* sums) {
    const int t = blockIdx.x*blockDim.x+threadIdx.x;
    if (t >= count) return;
    const auto* corners = geometry.triangles+3*t;
    const auto& local = geometry.coefficients[t];
    const auto average = add(add(incident[corners[0]],incident[corners[1]]),incident[corners[2]]);
    const Vector normal = normal_from_vertices(corners,vertices);
    const auto normal_h = cuCmul(make_cuDoubleComplex(-1.,0.),dot(normal,average));
    const auto tangent_sum = add(average,multiply(normal,normal_h));
    ComplexVector gradient = triangle_gradient(local,corners,potential);
    const auto scaled = [](cuDoubleComplex x) { return cuCmul(make_cuDoubleComplex(1./3.,0.),x); };
    const ComplexVector tangent{scaled(tangent_sum.x),scaled(tangent_sum.y),scaled(tangent_sum.z)};
    const double area = 12.0*local.mass_off_diagonal;
    atomicAdd(sums,area*power(add(gradient,tangent)));
    atomicAdd(sums+1,area*power(tangent));
}

struct WeakReactionSums {
    double workpiece_power;
    double dL_real_numerator;
    double dL_imag_numerator;
    double conjugate_reaction_power;
    double field_square_area;
};

static __global__ void evaluate_weak_reaction(
        int count, P1Geometry geometry, const Vector* vertices,
        const ComplexVector* incident_at_centroids,
        const cuDoubleComplex* incident_phi, const cuDoubleComplex* total_phi,
        const cuDoubleComplex* panel_impedance, cuDoubleComplex uniform_impedance,
        double omega, double mu_0, WeakReactionSums* sums) {
    const int t = blockIdx.x*blockDim.x+threadIdx.x;
    if (t >= count) return;
    const auto* corners = geometry.triangles+3*t;
    const auto& local = geometry.coefficients[t];
    const double area = 12.0*local.mass_off_diagonal;
    const Vector normal = normal_from_vertices(corners,vertices);
    const auto z = panel_impedance ? panel_impedance[t] : uniform_impedance;
    const auto phi_sum = cuCadd(cuCadd(total_phi[corners[0]],total_phi[corners[1]]),total_phi[corners[2]]);
    const auto normal_h = dot(normal,incident_at_centroids[t]);
    const auto magnetic_weight = cuCmul(phi_sum,make_cuDoubleComplex(area*mu_0/3.0,0.));
    const auto grad = triangle_gradient(local,corners,total_phi);
    const auto drive = triangle_gradient(local,corners,incident_phi);
    const auto contraction = [&](ComplexVector left) {
        return cuCadd(cuCadd(cuCmul(left.x,grad.x),cuCmul(left.y,grad.y)),cuCmul(left.z,grad.z));
    };
    const auto electric_weight = cuCmul(z,make_cuDoubleComplex(0.,-area/omega));
    const auto bilinear = cuCadd(cuCmul(magnetic_weight,normal_h),
                                cuCmul(electric_weight,contraction(drive)));
    const auto conjugate = cuCadd(cuCmul(magnetic_weight,cuConj(normal_h)),
        cuCmul(electric_weight,contraction({cuConj(drive.x),cuConj(drive.y),cuConj(drive.z)})));
    const double field_square_area=area*power(grad);
    atomicAdd(&sums->field_square_area,field_square_area);
    atomicAdd(&sums->workpiece_power,.5*cuCreal(z)*field_square_area);
    atomicAdd(&sums->dL_real_numerator,cuCreal(bilinear));
    atomicAdd(&sums->dL_imag_numerator,cuCimag(bilinear));
    atomicAdd(&sums->conjugate_reaction_power,-.5*omega*cuCimag(conjugate));
}

} // namespace radia_device_surface
