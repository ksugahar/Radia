#pragma once

#include "resident_matrix.cuh"
#include "peec_filament_entry_fixed.cuh"
#include "resident_gmres.cuh"

namespace radia_peec_device {

using radia_peec_filament::Segment;
using radia_device_krylov::DeviceScalar;
using radia_device_krylov::Report;

struct Entries {
    const Segment* geometry;
    __device__ double operator()(int row, int col) const {
        return radia_peec_filament::entry(geometry,row,col);
    }
};

struct SegmentDiagonal {
    double inductance;
    double resistance;
};

static __global__ void assemble_diagonal(const Segment* geometry, int n, SegmentDiagonal* output) {
    const int i = blockIdx.x*blockDim.x+threadIdx.x;
    if (i >= n) return;
    const Segment value = geometry[i];
    output[i] = {radia_peec_filament::SelfInductance(value),
                 value.length/(value.sigma*value.width*value.height)};
}

static __global__ void impedance(int n, double omega, const SegmentDiagonal* diagonal,
                                  const double* resistance, const DeviceScalar* surface_impedance,
                                  const DeviceScalar* x, DeviceScalar* lx, bool inverse_diagonal) {
    const int i = blockIdx.x*blockDim.x+threadIdx.x;
    if (i >= n) return;
    const double r = resistance ? resistance[i] : diagonal[i].resistance;
    const DeviceScalar z = surface_impedance ? surface_impedance[i] : DeviceScalar{};
    if (inverse_diagonal) {
        lx[i] = cuCdiv(x[i],cuCadd(z,make_cuDoubleComplex(r,omega*diagonal[i].inductance)));
    } else {
        lx[i] = cuCadd(cuCmul(make_cuDoubleComplex(0.,omega),lx[i]),
                       cuCmul(cuCadd(z,make_cuDoubleComplex(r,0.)),x[i]));
    }
}

class ResidentPEEC {
public:
    ResidentPEEC(const std::vector<Segment>& input, int leaf_size, double aca_eps)
        : n(input.size()),
          geometry(verify(input)), diagonal(n),
          inductance(radia_device_aca::Partition(points(input),leaf_size),
                     Entries{geometry.data()},aca_eps) {
        assemble_diagonal<<<(n+127)/128,128>>>(geometry.data(),n,diagonal.data());
        radia_device_krylov::check(cudaGetLastError());
        radia_device_krylov::check(cudaDeviceSynchronize());
    }

    template<class T>
    void apply_inductance(const T* x, T* y, cudaStream_t stream = nullptr) const {
        inductance.mult(x,y,stream);
    }

    Report solve(cublasHandle_t handle, double omega, DeviceScalar* currents,
                 const DeviceScalar* potential, const double* resistance,
                 const DeviceScalar* surface_impedance, int restart, int max_iterations,
                 double rtol) const {
        if (!std::isfinite(omega) || omega < 0.0)
            throw std::invalid_argument("invalid PEEC angular frequency");
        cudaStream_t stream;
        radia_device_krylov::check(cublasGetStream(handle,&stream));
        const auto apply = [&](const DeviceScalar* x, DeviceScalar* y) {
            apply_inductance(x,y,stream);
            impedance<<<(n+127)/128,128,0,stream>>>(n,omega,diagonal.data(),
                        resistance,surface_impedance,x,y,false);
            radia_device_krylov::check(cudaGetLastError());
        };
        const auto precondition = [&](const DeviceScalar* x, DeviceScalar* y) {
            impedance<<<(n+127)/128,128,0,stream>>>(n,omega,diagonal.data(),
                        resistance,surface_impedance,x,y,true);
            radia_device_krylov::check(cudaGetLastError());
        };
        return radia_device_krylov::gmres(handle,n,currents,potential,apply,precondition,
                                         restart,max_iterations,rtol);
    }

    const Segment* device_segments() const { return geometry.data(); }

    const radia_device_aca::Ledger& stats() const { return inductance.stats(); }

private:
    static const std::vector<Segment>& verify(const std::vector<Segment>& values) {
        if (values.empty() || values.size() > std::size_t(std::numeric_limits<int>::max()))
            throw std::invalid_argument("invalid PEEC segment count");
        for (const Segment& s : values) {
            for (double dim : {s.width,s.height,s.length,s.sigma})
                if (!(dim > 0) || !std::isfinite(dim))
                    throw std::invalid_argument("PEEC segment dimensions and conductivity must be finite and positive");
            const double norm = std::hypot(s.direction.x,s.direction.y,s.direction.z);
            if (!std::isfinite(norm) || std::abs(norm-1.0) > 1e-10)
                throw std::invalid_argument("PEEC segment direction must be normalized");
            if (!std::isfinite(s.center.x) || !std::isfinite(s.center.y) ||
                !std::isfinite(s.center.z)) throw std::invalid_argument("invalid PEEC segment center");
        }
        return values;
    }

    static std::vector<radia_device_aca::Partition::Point> points(const std::vector<Segment>& input) {
        std::vector<radia_device_aca::Partition::Point> support;
        support.reserve(input.size());
        for (const Segment& s : input)
            support.push_back({{s.center.x,s.center.y,s.center.z},
                               .5*std::hypot(s.width,s.height,s.length)});
        return support;
    }

    int n;
    radia_device_aca::Buffer<Segment> geometry;
    radia_device_aca::Buffer<SegmentDiagonal> diagonal;
    radia_device_aca::ResidentMatrix inductance;
};

} // namespace radia_peec_device
