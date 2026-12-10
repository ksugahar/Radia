#pragma once

#include "sibc_operator.cuh"

namespace radia_device_surface {

static __global__ void complete_loop_border(int n, const DeviceScalar* input,
                                             const DeviceScalar* base, const DeviceScalar* loop_col,
                                             DeviceScalar loop_diag, DeviceScalar* output) {
    const int i=blockIdx.x*blockDim.x+threadIdx.x;
    if (i<n) output[i]=cuCadd(base[i],cuCmul(loop_col[i],input[n]));
    else if (i==n) output[n]=cuCadd(output[n],cuCmul(loop_diag,input[n]));
    else if (i==n+1) output[n+1]=base[n];
}

// Retains both physical rows in the same operation. Callers manage
// scaling of the two bordered equations and certify the unscaled action.
template<class GaugeSibc>
class LoopSibcOperator {
public:
    LoopSibcOperator(cublasHandle_t blas,int nodes,GaugeSibc& surface_operator,
                      const DeviceScalar* electric_magnetic_row,
                      const DeviceScalar* loop_column,DeviceScalar loop_diagonal)
        : handle(blas), n(nodes), base(surface_operator), row(electric_magnetic_row),
          column(loop_column), diagonal(loop_diagonal), input(n+1), result(n+1) {
        if (nodes<=0 || !row || !column) throw std::invalid_argument("invalid resident loop border");
    }

    void operator()(const DeviceScalar* physical_input,DeviceScalar* physical_output) {
        using radia_device_krylov::check;
        cudaStream_t stream;
        check(cublasGetStream(handle,&stream));
        check(cudaMemcpyAsync(input.data,physical_input,n*sizeof(DeviceScalar),cudaMemcpyDeviceToDevice,stream));
        check(cudaMemcpyAsync(input.data+n,physical_input+n+1,sizeof(DeviceScalar),cudaMemcpyDeviceToDevice,stream));
        base(input.data,result.data);
        check(cublasSetPointerMode(handle,CUBLAS_POINTER_MODE_DEVICE));
        const auto work=cublasZdotu(handle,n,row,1,physical_input,1,physical_output+n);
        const auto restored=cublasSetPointerMode(handle,CUBLAS_POINTER_MODE_HOST);
        check(work);
        check(restored);
        complete_loop_border<<<(n+129)/128,128,0,stream>>>(
            n,physical_input,result.data,column,diagonal,physical_output);
        check(cudaGetLastError());
    }

private:
    cublasHandle_t handle;
    int n;
    GaugeSibc& base;
    const DeviceScalar* row;
    const DeviceScalar* column;
    DeviceScalar diagonal;
    radia_device_krylov::DeviceWorkspace input,result;
};

} // namespace radia_device_surface
