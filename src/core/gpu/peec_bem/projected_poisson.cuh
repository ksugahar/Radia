#pragma once

#include "resident_gmres.cuh"

namespace radia_device_surface {
using radia_device_krylov::DeviceScalar;

// The real surface stiffness is SPD on the zero-mean subspace of a
// connected closed mesh. The coupled PEEC/BEM operator still uses GMRES.
template<class Stiffness, class Diagonal>
radia_device_krylov::Report solve_projected_poisson(cublasHandle_t handle, int n,
        DeviceScalar* solution,const DeviceScalar* rhs,const DeviceScalar* ones,
        Stiffness stiffness,Diagonal diagonal,int max_iterations,double tolerance) {
    using radia_device_krylov::DeviceWorkspace;
    using radia_device_krylov::check;
    if (n<2 || max_iterations<=0 || !(tolerance>0.))
        throw std::invalid_argument("invalid projected surface Poisson controls");
    cudaStream_t stream;
    check(cublasGetStream(handle,&stream));
    radia_device_krylov::Report report{};
    DeviceWorkspace load(n),residual(n),preconditioned(n),direction(n),action(n);
    const auto copy=[&](const DeviceScalar* src,DeviceScalar* dst){
        check(cublasZcopy(handle,n,src,1,dst,1));
    };
    const auto axpy=[&](DeviceScalar alpha,const DeviceScalar* src,DeviceScalar* dst){
        check(cublasZaxpy(handle,n,&alpha,src,1,dst,1));
        report.scalar_parameter_bytes+=sizeof(alpha);
    };
    const auto mean=[&](const DeviceScalar* src) {
        DeviceScalar sum{};
        check(cublasZdotu(handle,n,ones,1,src,1,&sum));
        report.scalar_readback_bytes+=sizeof(sum);
        return make_cuDoubleComplex(sum.x/n,sum.y/n);
    };
    const auto zero_mean=[&](DeviceScalar* src) {
        const auto normalized=mean(src);
        axpy(make_cuDoubleComplex(-normalized.x,-normalized.y),ones,src);
    };
    const auto norm=[&](const DeviceScalar* vector) {
        double scalar;
        check(cublasDznrm2(handle,n,vector,1,&scalar));
        report.scalar_readback_bytes+=sizeof(scalar);
        return scalar;
    };
    const auto energy=[&](const DeviceScalar* x,const DeviceScalar* y) {
        DeviceScalar scalar{};
        check(cublasZdotc(handle,n,x,1,y,1,&scalar));
        report.scalar_readback_bytes+=sizeof(scalar);
        if (!(std::isfinite(scalar.x) && scalar.x>0.))
            throw std::runtime_error("positive surface Poisson energy required by CG");
        return scalar.x;
    };
    const DeviceScalar lambda=mean(rhs);
    copy(rhs,load.data);
    axpy(make_cuDoubleComplex(-lambda.x,-lambda.y),ones,load.data);
    check(cudaMemsetAsync(solution,0,(n+1)*sizeof(DeviceScalar),stream));
    copy(load.data,residual.data);
    const double denominator=std::max(norm(rhs),1e-300);
    report.relative_residual=norm(residual.data)/denominator;
    double previous_rz=0.;
    bool restart=true;
    while (report.relative_residual>tolerance && report.iterations<max_iterations) {
        diagonal(residual.data,preconditioned.data);
        zero_mean(preconditioned.data);
        const double rz=energy(residual.data,preconditioned.data);
        if (restart) copy(preconditioned.data,direction.data);
        else {
            const auto beta=make_cuDoubleComplex(rz/previous_rz,0.);
            check(cublasZscal(handle,n,&beta,direction.data,1));
            report.scalar_parameter_bytes+=sizeof(beta);
            axpy(make_cuDoubleComplex(1.,0.),preconditioned.data,direction.data);
        }
        stiffness(direction.data,action.data);
        const double step=rz/energy(direction.data,action.data);
        axpy(make_cuDoubleComplex(step,0.),direction.data,solution);
        axpy(make_cuDoubleComplex(-step,0.),action.data,residual.data);
        previous_rz=rz;
        ++report.iterations;
        report.relative_residual=norm(residual.data)/denominator;
        restart=report.relative_residual<=tolerance;
        if (restart) {
            zero_mean(solution);
            stiffness(solution,action.data);
            copy(load.data,residual.data);
            axpy(make_cuDoubleComplex(-1.,0.),action.data,residual.data);
            report.relative_residual=norm(residual.data)/denominator;
        }
    }
    // Certify both equations of the original augmented formulation.
    zero_mean(solution);
    check(cudaMemcpyAsync(solution+n,&lambda,sizeof(lambda),cudaMemcpyHostToDevice,stream));
    report.scalar_parameter_bytes+=sizeof(lambda);
    stiffness(solution,action.data);
    copy(load.data,residual.data);
    axpy(make_cuDoubleComplex(-1.,0.),action.data,residual.data);
    const double top=norm(residual.data);
    const auto solution_mean=mean(solution);
    const double bottom=n*cuCabs(solution_mean);
    report.relative_residual=std::hypot(top,bottom)/denominator;
    if (!(report.relative_residual<=tolerance))
        throw std::runtime_error("surface Poisson true residual / tolerance = "+
            std::to_string(report.relative_residual/tolerance)+" after "+std::to_string(report.iterations)+" iterations");
    return report;
}

} // namespace radia_device_surface
