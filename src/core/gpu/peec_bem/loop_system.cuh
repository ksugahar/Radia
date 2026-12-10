#pragma once

#include "loop_border.cuh"

namespace radia_device_surface {

static __global__ void combine_loop_column_rhs(int count,const DeviceScalar* weighted_inverse,
        const DeviceScalar* carrier_flux,double omega_mu0,DeviceScalar* rhs) {
    const int i=blockIdx.x*blockDim.x+threadIdx.x;
    if (i<count)
        rhs[i]=cuCsub(cuCmul(make_cuDoubleComplex(0.,-1./omega_mu0),weighted_inverse[i]),
                      carrier_flux[i]);
}

static __global__ void combine_loop_work_row(int count,const DeviceScalar* electric,
        const DeviceScalar* magnetic,double omega,DeviceScalar* combined) {
    const int i=blockIdx.x*blockDim.x+threadIdx.x;
    if (i<count)
        combined[i]=cuCadd(electric[i],cuCmul(make_cuDoubleComplex(0.,omega),magnetic[i]));
}

static __global__ void loop_rhs_tail(int n,DeviceScalar source,double omega,DeviceScalar* rhs) {
    rhs[n]=cuCmul(make_cuDoubleComplex(0.,-omega),source);
    rhs[n+1]=make_cuDoubleComplex(0.,0.);
}

static __global__ void rescale_loop_rows(int n,double border,double gauge,DeviceScalar* vector) {
    vector[n]=cuCmul(make_cuDoubleComplex(border,0.),vector[n]);
    vector[n+1]=cuCmul(make_cuDoubleComplex(gauge,0.),vector[n+1]);
}

struct BorderedReport {
    Report scaled;
    double unscaled_relative_residual;
};

template<class GaugeSibc,class Preconditioner>
BorderedReport solve_loop_border(cublasHandle_t handle,int n,GaugeSibc& body,
        Preconditioner preconditioner,const DeviceScalar* row,const DeviceScalar* column,
        DeviceScalar diagonal,const DeviceScalar* gauge,const DeviceScalar* body_rhs,
        DeviceScalar excitation,double omega,DeviceScalar* output,double tolerance) {
    using radia_device_krylov::check;
    if (n<=0 || !(omega>0.) || !(tolerance>0.))
        throw std::invalid_argument("invalid loop border solve");
    cudaStream_t stream;
    check(cublasGetStream(handle,&stream));
    const int count=n+2;
    DeviceWorkspace physical_rhs(count), scaled_rhs(count), residual(count);
    double row_norm,gauge_norm;
    check(cublasDznrm2(handle,n,row,1,&row_norm));
    check(cublasDznrm2(handle,n,gauge,1,&gauge_norm));
    if (!std::isfinite(row_norm) || !std::isfinite(gauge_norm) || !std::isfinite(cuCabs(diagonal)))
        throw std::runtime_error("nonfinite loop border coefficients");
    const double border_scale=1./std::max({row_norm,cuCabs(diagonal),1e-30});
    const double gauge_scale=1./std::max(gauge_norm,1e-30);
    check(cudaMemcpyAsync(physical_rhs.data,body_rhs,n*sizeof(DeviceScalar),cudaMemcpyDeviceToDevice,stream));
    loop_rhs_tail<<<1,1,0,stream>>>(n,excitation,omega,physical_rhs.data);
    check(cudaGetLastError());
    check(cudaMemcpyAsync(scaled_rhs.data,physical_rhs.data,count*sizeof(DeviceScalar),
                          cudaMemcpyDeviceToDevice,stream));
    rescale_loop_rows<<<1,1,0,stream>>>(n,border_scale,gauge_scale,scaled_rhs.data);
    check(cudaGetLastError());

    LoopSibcOperator physical(handle,n,body,row,column,diagonal);
    const auto scaled = [&](const DeviceScalar* src,DeviceScalar* dst) {
        physical(src,dst);
        rescale_loop_rows<<<1,1,0,stream>>>(n,border_scale,gauge_scale,dst);
        check(cudaGetLastError());
    };
    check(cudaMemsetAsync(output,0,count*sizeof(DeviceScalar),stream));
    const auto report=radia_device_krylov::gmres(handle,count,output,scaled_rhs.data,
        scaled,preconditioner,100,500,tolerance);

    physical(output,residual.data);
    const auto negative=make_cuDoubleComplex(-1.,0.);
    check(cublasZaxpy(handle,count,&negative,physical_rhs.data,1,residual.data,1));
    double residual_norm,rhs_norm;
    check(cublasDznrm2(handle,count,residual.data,1,&residual_norm));
    check(cublasDznrm2(handle,count,physical_rhs.data,1,&rhs_norm));
    const double relative=residual_norm/std::max(rhs_norm,1e-300);
    if (!(relative<=1e-6)) throw std::runtime_error("unscaled loop physical residual exceeds 1e-6");
    return {report,relative};
}

} // namespace radia_device_surface
