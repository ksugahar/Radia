#pragma once

#include "resident_peec_fixed.cuh"

namespace radia_peec_device {

static __global__ void scatter_series(int count, const int* filament, const DeviceScalar* x,
                                       DeviceScalar* on_segments) {
    const int s = blockIdx.x*blockDim.x+threadIdx.x;
    if (s < count) on_segments[s] = x[filament[s]];
}

static __global__ void gather_series(int count, const int* offsets, const int* segment,
        const DeviceScalar* lx, const double* resistance, const DeviceScalar* added_z,
        double omega, const DeviceScalar* x, DeviceScalar* out) {
    const int i = blockIdx.x*blockDim.x+threadIdx.x;
    if (i >= count) return;
    DeviceScalar flux{};
    double loss = 0.0;
    for (int p = offsets[i]; p < offsets[i+1]; ++p) {
        const int s = segment[p];
        flux = cuCadd(flux,lx[s]);
        loss += resistance[s];
    }
    const DeviceScalar local = cuCadd(make_cuDoubleComplex(loss,0.),
                                       added_z ? added_z[i] : DeviceScalar{});
    out[i] = cuCsub(cuCadd(cuCmul(make_cuDoubleComplex(0.,omega),flux),
                           cuCmul(local,x[i])),x[count]);
}

static __global__ void segment_dc(int count, const Segment* geometry, double* resistance) {
    const int s=blockIdx.x*blockDim.x+threadIdx.x;
    if (s>=count) return;
    const Segment g=geometry[s];
    resistance[s]=g.length/(g.sigma*g.width*g.height);
}

static __global__ void fill_bundle_rhs(int filaments, const DeviceScalar* emf,
                                       DeviceScalar port_current, DeviceScalar* rhs) {
    const int i = blockIdx.x*blockDim.x+threadIdx.x;
    if (i < filaments) rhs[i] = emf ? cuCsub(DeviceScalar{},emf[i]) : DeviceScalar{};
    else if (i == filaments) rhs[i] = port_current;
}

static __global__ void bundle_ones(int filaments, DeviceScalar* result) {
    const int i = blockIdx.x*blockDim.x+threadIdx.x;
    if (i<filaments) result[i]=make_cuDoubleComplex(1.,0.);
}

// Series chain reduction C.T L C. The port constraint is bilinear,
// matching solve_loop_bundle; Hermitian products are used in Krylov.
class ResidentSeriesBundle {
public:
    ResidentSeriesBundle(cublasHandle_t handle,const std::vector<Segment>& geometry,
                         const std::vector<int>& mapping,int filaments,int leaf_size,double aca_eps)
        : blas(handle), n(static_cast<int>(geometry.size())),
          k(verify_size(geometry,mapping,filaments)),
          inductance(geometry,leaf_size,aca_eps), segment_to_filament(mapping),
          fanout_index(make_offsets(mapping,k)), ordered_segments(make_order(mapping,k)),
          resistance(n), segment_x(n), segment_flux(n), one(k), rhs(k+1) {
        cudaStream_t stream;
        radia_device_krylov::check(cublasGetStream(blas,&stream));
        segment_dc<<<(n+127)/128,128,0,stream>>>(n,inductance.device_segments(),resistance.data());
        bundle_ones<<<(k+127)/128,128,0,stream>>>(k,one.data);
        radia_device_krylov::check(cudaGetLastError());
        radia_device_krylov::check(cudaStreamSynchronize(stream));
    }

    Report solve(double omega,const DeviceScalar* internal_impedance,
                 const DeviceScalar* emf,DeviceScalar port_current,DeviceScalar* currents_and_voltage,
                 double tolerance) {
        using radia_device_krylov::check;
        if (!std::isfinite(omega) || omega<0.0)
            throw std::invalid_argument("invalid bundled PEEC angular frequency");
        cudaStream_t stream;
        check(cublasGetStream(blas,&stream));
        fill_bundle_rhs<<<(k+128)/128,128,0,stream>>>(k,emf,port_current,rhs.data);
        check(cudaGetLastError());
        const auto apply = [&](const DeviceScalar* x,DeviceScalar* y) {
            scatter_series<<<(n+127)/128,128,0,stream>>>(n,segment_to_filament.data(),x,segment_x.data);
            inductance.apply_inductance(segment_x.data,segment_flux.data,stream);
            gather_series<<<(k+127)/128,128,0,stream>>>(k,fanout_index.data(),ordered_segments.data(),
                segment_flux.data,resistance.data(),internal_impedance,omega,x,y);
            check(cudaGetLastError());
            check(cublasSetPointerMode(blas,CUBLAS_POINTER_MODE_DEVICE));
            const auto status=cublasZdotu(blas,k,one.data,1,x,1,y+k);
            const auto restored=cublasSetPointerMode(blas,CUBLAS_POINTER_MODE_HOST);
            check(status);
            check(restored);
        };
        const auto identity = [&](const DeviceScalar* x,DeviceScalar* y) {
            check(cublasZcopy(blas,k+1,x,1,y,1));
        };
        check(cudaMemsetAsync(currents_and_voltage,0,std::size_t(k+1)*sizeof(DeviceScalar),stream));
        return radia_device_krylov::gmres(blas,k+1,currents_and_voltage,rhs.data,
            apply,identity,std::min(k+1,64),500,tolerance);
    }

    struct DeviceGeometry {
        int segments, filaments;
        const Segment* geometry;
        const int* segment_to_filament;
        const int* offsets;
        const int* ordered_segments;
    };

    DeviceGeometry geometry_view() const {
        return {n,k,inductance.device_segments(),segment_to_filament.data(),
                fanout_index.data(),ordered_segments.data()};
    }

    const radia_device_aca::Ledger& stats() const { return inductance.stats(); }

private:
    static int verify_size(const std::vector<Segment>& geometry,
                           const std::vector<int>& mapping,int k) {
        if (k<=0 || geometry.empty() || geometry.size()!=mapping.size())
            throw std::invalid_argument("invalid PEEC bundle geometry mapping");
        std::vector<int> counts(k);
        for (int i:mapping) {
            if (i<0 || i>=k) throw std::invalid_argument("PEEC bundle filament outside range");
            ++counts[i];
        }
        if (*std::min_element(counts.begin(),counts.end())<=0)
            throw std::invalid_argument("each PEEC bundle filament must contain a segment");
        return k;
    }

    static std::vector<int> make_offsets(const std::vector<int>& indices,int k) {
        std::vector<int> offsets(k+1);
        for (int key:indices) ++offsets[key+1];
        std::partial_sum(offsets.begin(),offsets.end(),offsets.begin());
        return offsets;
    }

    static std::vector<int> make_order(const std::vector<int>& indices,int k) {
        std::vector<int> positions=make_offsets(indices,k), result(indices.size());
        for (std::size_t i=0;i<indices.size();++i) result[positions[indices[i]]++]=i;
        return result;
    }

    cublasHandle_t blas;
    int n,k;
    ResidentPEEC inductance;
    radia_device_aca::Buffer<int> segment_to_filament,fanout_index,ordered_segments;
    radia_device_aca::Buffer<double> resistance;
    radia_device_krylov::DeviceWorkspace segment_x,segment_flux,one,rhs;
};

} // namespace radia_peec_device
