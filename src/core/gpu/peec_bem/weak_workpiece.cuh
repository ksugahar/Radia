#pragma once

#include "weak_reaction.cuh"
#include "sibc_operator.cuh"
#include "projected_poisson.cuh"

namespace radia_device_surface {
using radia_device_krylov::DeviceWorkspace;
using radia_device_krylov::Report;

static __global__ void assemble_gauge_and_diagonals(P1Geometry geometry,
        DeviceScalar* gauge, double* mass_diag, double* stiffness_diag) {
    const int node = blockIdx.x*blockDim.x + threadIdx.x;
    if (node >= geometry.vertices) return;
    double mass = 0., stiffness = 0.;
    for (int i = geometry.support_offsets[node]; i < geometry.support_offsets[node+1]; ++i) {
        const auto face = geometry.supports[i];
        const auto& term = geometry.coefficients[face.triangle];
        mass += 2.0*term.mass_off_diagonal;
        stiffness += term.stiffness[4*face.local_vertex];
    }
    mass_diag[node] = mass;
    stiffness_diag[node] = stiffness;
    gauge[node] = make_cuDoubleComplex(2.0*mass,0.0);
}

static __global__ void add_poisson_gauge(int n, const DeviceScalar* input,
                                          const DeviceScalar* stiffness,
                                          DeviceScalar* output) {
    const int i = blockIdx.x*blockDim.x+threadIdx.x;
    if (i < n) output[i] = cuCadd(stiffness[i],input[n]);
}

static __global__ void scale_diagonal(int count, const double* diagonal,
                                      double scale, const DeviceScalar* input,
                                      DeviceScalar* output) {
    const int i = blockIdx.x*blockDim.x+threadIdx.x;
    if (i >= count) return;
    const double factor = scale/diagonal[i];
    output[i] = make_cuDoubleComplex(factor*cuCreal(input[i]),factor*cuCimag(input[i]));
}

static __global__ void initialize_ones(int n, DeviceScalar* output) {
    const int i = blockIdx.x*blockDim.x+threadIdx.x;
    if (i < n) output[i] = make_cuDoubleComplex(1.,0.);
}

struct WeakSolve {
    Report incident_projection;
    Report bem;
    double incident_gradient_projection_error;
    std::size_t nested_mass_scalar_readback_bytes;
    std::size_t nested_mass_scalar_parameter_bytes;
};

// Flat connected genus-zero chain. Geometry, segment currents, surface
// impedance, matrix handles and the two solution buffers are device-owned
// by the caller. The production front end must validate mesh topology
// (in particular the handle mode) before invoking this path.
template<class SingleLayer, class DoubleLayer>
WeakSolve solve_genus_zero(cublasHandle_t blas, P1Geometry geometry, int triangle_count,
                          const Vector* vertices, const FilamentSegment* segments,
                          int segment_count, const DeviceScalar* currents,
                          const DeviceScalar* panel_impedance, DeviceScalar uniform_impedance,
                          double omega, double mu_0, SingleLayer sl, DoubleLayer dl,
                          DeviceScalar* incident_phi, DeviceScalar* total_phi,
                          double inner_tolerance, double outer_tolerance) {
    using radia_device_krylov::check;
    const int n = geometry.vertices, threads = 128, blocks = (n+threads-1)/threads;
    if (n <= 0 || triangle_count <= 0 || segment_count <= 0 || !incident_phi || !total_phi || incident_phi == total_phi)
        throw std::invalid_argument("invalid weak SIBC inputs");
    cudaStream_t stream;
    check(cublasGetStream(blas,&stream));
    DeviceWorkspace gauge(n), ones(n), rhs(n+1), mass(n), stiffness(n);
    // The scalar diagonals are row arrays. A complex workspace allocates
    // enough bytes and retains alignment; the actual scalar layout is real.
    DeviceWorkspace mass_diagonal_storage(n), stiffness_diagonal_storage(n);
    double* const mass_diagonal = reinterpret_cast<double*>(mass_diagonal_storage.data);
    double* const stiffness_diagonal = reinterpret_cast<double*>(stiffness_diagonal_storage.data);
    DeviceWorkspace field_storage(3*std::size_t(n));
    auto* const field = reinterpret_cast<ComplexVector*>(field_storage.data);
    assemble_gauge_and_diagonals<<<blocks,threads,0,stream>>>(geometry,gauge.data,mass_diagonal,stiffness_diagonal);
    initialize_ones<<<blocks,threads,0,stream>>>(n,ones.data);
    incident_h<<<blocks,threads,0,stream>>>(segments,segment_count,currents,vertices,n,field);
    poisson_rhs<<<blocks,threads,0,stream>>>(geometry,field,rhs.data);
    check(cudaGetLastError());
    check(cudaMemsetAsync(rhs.data+n,0,sizeof(DeviceScalar),stream));
    check(cudaMemsetAsync(incident_phi,0,std::size_t(n+1)*sizeof(DeviceScalar),stream));

    const auto run_local = [&](const DeviceScalar* input, DeviceScalar* mv, DeviceScalar* kv,
                               const DeviceScalar* z, DeviceScalar uniform) {
        apply_p1<<<blocks,threads,0,stream>>>(geometry,z,uniform,input,mv,kv);
        check(cudaGetLastError());
    };
    const auto unweighted = make_cuDoubleComplex(1.,0.);
    const auto diagonal = [&](const double* values, double s, const DeviceScalar* x, DeviceScalar* y) {
        scale_diagonal<<<blocks,threads,0,stream>>>(n,values,s,x,y);
        check(cudaGetLastError());
    };
    const auto poisson_stiffness = [&](const DeviceScalar* x,DeviceScalar* y) {
        run_local(x,mass.data,y,nullptr,unweighted);
    };
    const auto poisson_precondition = [&](const DeviceScalar* x,DeviceScalar* y) {
        diagonal(stiffness_diagonal,1.,x,y);
    };
    const Report projected=solve_projected_poisson(blas,n,incident_phi,rhs.data,ones.data,
        poisson_stiffness,poisson_precondition,6000,inner_tolerance);

    DeviceWorkspace projection_sums(1);
    auto* const device_sums = reinterpret_cast<double*>(projection_sums.data);
    check(cudaMemsetAsync(device_sums,0,2*sizeof(double),stream));
    projection_error<<<(triangle_count+threads-1)/threads,threads,0,stream>>>(
        triangle_count,geometry,vertices,field,incident_phi,device_sums);
    check(cudaGetLastError());
    double projection[2];
    check(cudaMemcpyAsync(projection,device_sums,sizeof(projection),cudaMemcpyDeviceToHost,stream));
    check(cudaStreamSynchronize(stream));
    const double projection_relative = std::sqrt(projection[0]/std::max(projection[1],1e-300));
    if (!(projection_relative <= 0.1))
        throw std::runtime_error("weak SIBC incident field projection exceeds the existing 10% limit");

    run_local(incident_phi,rhs.data,stiffness.data,nullptr,unweighted);
    check(cudaMemsetAsync(rhs.data+n,0,sizeof(DeviceScalar),stream));
    check(cudaMemsetAsync(total_phi,0,std::size_t(n+1)*sizeof(DeviceScalar),stream));
    std::size_t mass_readback = 0, mass_parameters = 0;
    const auto mass_apply = [&](const DeviceScalar* x, DeviceScalar* y) {
        run_local(x,y,stiffness.data,nullptr,unweighted);
    };
    const auto mass_precondition = [&](const DeviceScalar* x, DeviceScalar* y) {
        diagonal(mass_diagonal,1.,x,y);
    };
    const auto mass_inverse = [&](const DeviceScalar* body_rhs, DeviceScalar* solution) {
        check(cudaMemsetAsync(solution,0,std::size_t(n)*sizeof(DeviceScalar),stream));
        const auto report = radia_device_krylov::gmres(blas,n,solution,body_rhs,
            mass_apply,mass_precondition,24,150,inner_tolerance);
        mass_readback += report.scalar_readback_bytes;
        mass_parameters += report.scalar_parameter_bytes;
    };
    const auto weighted_local = [&](const DeviceScalar* x, DeviceScalar* mv, DeviceScalar* kv) {
        run_local(x,mv,kv,panel_impedance,uniform_impedance);
    };
    GaugeSibcOperator assembled(blas,n,gauge.data,omega,mu_0,weighted_local,mass_inverse,sl,dl);
    const auto body_precondition = [&](const DeviceScalar* x, DeviceScalar* y) {
        diagonal(mass_diagonal,2.,x,y);
        check(cudaMemcpyAsync(y+n,x+n,sizeof(DeviceScalar),cudaMemcpyDeviceToDevice,stream));
    };
    const Report solved = radia_device_krylov::gmres(blas,n+1,total_phi,rhs.data,
        [&](const DeviceScalar* x, DeviceScalar* y) { assembled(x,y); },
        body_precondition,100,3000,outer_tolerance);
    return {projected,solved,projection_relative,mass_readback,mass_parameters};
}

} // namespace radia_device_surface
