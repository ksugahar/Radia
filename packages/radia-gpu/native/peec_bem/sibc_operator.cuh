#pragma once

#include "resident_gmres.cuh"

namespace radia_device_surface {

using radia_device_krylov::DeviceScalar;

static __global__ void compose_gauge_sibc(int n, const DeviceScalar* gauge, const DeviceScalar* x,
                                  const DeviceScalar* mass, const DeviceScalar* sl,
                                  const DeviceScalar* dl, DeviceScalar* out) {
        const int i = blockIdx.x*blockDim.x+threadIdx.x;
        if (i >= n) return;
        const auto half = make_cuDoubleComplex(.5,0.);
        out[i] = cuCadd(cuCadd(cuCsub(cuCmul(half,mass[i]),dl[i]),sl[i]),cuCmul(x[n],gauge[i]));
    }

// Operators passed to the composition use caller-owned device buffers.
// solve_mass must invert the consistent mass, with accuracy checked
// separately, before SL acts on flux. This is the host reference's order.
template<class LocalApply, class MassSolve, class SingleLayer, class DoubleLayer>
class GaugeSibcOperator {
public:
    GaugeSibcOperator(cublasHandle_t blas, int count, const DeviceScalar* gauge,
                       double omega, double mu_0, LocalApply local, MassSolve solve_mass,
                       SingleLayer single, DoubleLayer double_layer)
        : handle(blas), nodes(count), gauge_weights(gauge),
          flux_scale(make_cuDoubleComplex(0.0,-1.0/(omega*mu_0))),
          apply_local(local), mass_solve(solve_mass), apply_sl(single), apply_dl(double_layer),
          mass(count), stiffness(count), flux(count), sl(count), dl(count) {
        if (count <= 0 || !(omega > 0.0) || !(mu_0 > 0.0))
            throw std::invalid_argument("SIBC operator requires positive frequency and geometry size");
        cublasPointerMode_t mode;
        radia_device_krylov::check(cublasGetPointerMode(handle,&mode));
        if (mode != CUBLAS_POINTER_MODE_HOST)
            throw std::invalid_argument("SIBC operator expects host scalar parameters");
    }

    void operator()(const DeviceScalar* x, DeviceScalar* result) {
        using radia_device_krylov::check;
        apply_local(x,mass.data,stiffness.data);
        mass_solve(stiffness.data,flux.data);
        check(cublasZscal(handle,nodes,&flux_scale,flux.data,1));
        apply_sl(flux.data,sl.data);
        apply_dl(x,dl.data);
        cudaStream_t stream;
        check(cublasGetStream(handle,&stream));
        compose_gauge_sibc<<<(nodes+127)/128,128,0,stream>>>(nodes,gauge_weights,x,mass.data,sl.data,dl.data,result);
        check(cudaGetLastError());
        // Only this dot's result needs device pointer mode. No transfer
        // of the gauge scalar or either vector occurs.
        check(cublasSetPointerMode(handle,CUBLAS_POINTER_MODE_DEVICE));
        const auto status = cublasZdotu(handle,nodes,gauge_weights,1,x,1,result+nodes);
        const auto restored = cublasSetPointerMode(handle,CUBLAS_POINTER_MODE_HOST);
        check(status);
        check(restored);
    }

private:
    cublasHandle_t handle;
    int nodes;
    const DeviceScalar* gauge_weights;
    DeviceScalar flux_scale;
    LocalApply apply_local;
    MassSolve mass_solve;
    SingleLayer apply_sl;
    DoubleLayer apply_dl;
    radia_device_krylov::DeviceWorkspace mass, stiffness, flux, sl, dl;
};

} // namespace radia_device_surface
