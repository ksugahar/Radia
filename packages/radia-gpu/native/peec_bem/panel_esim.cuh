#pragma once

#include "resident_matrix.cuh"
#include "surface_heat.cuh"
#include "resident_gmres.cuh"
#include <cstring>
#include <cfloat>

namespace radia_device_surface {

struct PanelFieldRange {
    unsigned long long lo,hi;
    int invalid;
};

static __global__ void summarize_panel_field(int count,const FaceHeat* field,PanelFieldRange* range) {
    const int i=blockIdx.x*blockDim.x+threadIdx.x;
    if (i>=count) return;
    const double value=sqrt(field[i].tangential_field_squared);
    if (!isfinite(value)) {
        atomicExch(&range->invalid,1);
        return;
    }
    const auto bits=static_cast<unsigned long long>(__double_as_longlong(fmax(value,1e-3)));
    atomicMin(&range->lo,bits);
    atomicMax(&range->hi,bits);
}

struct ESIMTable {
    const double* log_field;
    const DeviceScalar* impedance;
    int knots;
};

static __global__ void apply_panel_table(int count,ESIMTable table,const FaceHeat* field,
        const DeviceScalar* previous,double relaxation,DeviceScalar* updated,double* mismatch,
        int* invalid) {
    const int panel=blockIdx.x*blockDim.x+threadIdx.x;
    if (panel>=count) return;
    const double magnitude=sqrt(field[panel].tangential_field_squared);
    const double value=log(fmax(magnitude,1e-3));
    if (!isfinite(magnitude)) {
        atomicOr(invalid,1);
        return;
    }
    const double rounding=32.*DBL_EPSILON*fmax(1.,fabs(value));
    if (value<table.log_field[0]-rounding || value>table.log_field[table.knots-1]+rounding) {
        atomicOr(invalid,2);
        return;
    }
    int first=0,last=table.knots-1;
    while (last-first>1) {
        const int mid=first+(last-first)/2;
        if (table.log_field[mid]<=value) first=mid;
        else last=mid;
    }
    const double fraction=table.knots==1 ? 0. :
        fmin(1.,fmax(0.,(value-table.log_field[first])/(table.log_field[last]-table.log_field[first])));
    const auto a=table.impedance[first], b=table.impedance[last];
    const auto expected=make_cuDoubleComplex(a.x+fraction*(b.x-a.x),a.y+fraction*(b.y-a.y));
    const auto current=previous[panel];
    const auto error=cuCsub(expected,current);
    mismatch[panel]=cuCabs(error)/fmax(cuCabs(current),1e-30);
    updated[panel]=cuCadd(current,cuCmul(make_cuDoubleComplex(relaxation,0.),error));
    if (!isfinite(mismatch[panel]) || !isfinite(updated[panel].x) ||
        !isfinite(updated[panel].y) || updated[panel].x<0.) atomicOr(invalid,1);
}

struct PanelESIMReport {
    std::vector<double> iteration_mismatch;
    std::size_t scalar_readback_bytes=0,table_upload_bytes=0;
};

// SolveHeldState computes the field using the provided resident panel Zs.
// After nonlinear convergence the state is re-solved at the relaxed Zs.
// The caller certifies the final held state with the exact material cell law.
template<class SolveHeldState,class TableProvider>
PanelESIMReport solve_panel_picard(cublasHandle_t handle,int panels,TableProvider prepare_table,
        DeviceScalar* held,FaceHeat* field,SolveHeldState solve_field,
        int max_iterations,double relaxation,double tolerance) {
    using radia_device_krylov::check;
    using radia_device_aca::Buffer;
    if (panels<=0 ||
        max_iterations<=0 || !(relaxation>0. && relaxation<=1.) || !(tolerance>0. && tolerance<1.))
        throw std::invalid_argument("invalid resident ESIM controls");
    cudaStream_t stream;
    check(cublasGetStream(handle,&stream));
    Buffer<DeviceScalar> work(panels);
    Buffer<double> errors(panels);
    Buffer<int> invalid(1);
    PanelESIMReport report;
    Buffer<PanelFieldRange> device_range(1);
    std::unique_ptr<Buffer<double>> knots;
    std::unique_ptr<Buffer<DeviceScalar>> impedance;
    ESIMTable table{};
    const auto resize_table=[&] {
        PanelFieldRange range{0x7ff0000000000000ULL,0ULL,0};
        check(cudaMemcpyAsync(device_range.data(),&range,sizeof(range),cudaMemcpyHostToDevice,stream));
        summarize_panel_field<<<(panels+127)/128,128,0,stream>>>(panels,field,device_range.data());
        check(cudaGetLastError());
        check(cudaMemcpyAsync(&range,device_range.data(),sizeof(range),cudaMemcpyDeviceToHost,stream));
        check(cudaStreamSynchronize(stream));
        report.scalar_readback_bytes+=sizeof(range);
        if (range.invalid) throw std::runtime_error("resident ESIM panel field is not finite");
        double lo,hi;
        std::memcpy(&lo,&range.lo,sizeof(lo));
        std::memcpy(&hi,&range.hi,sizeof(hi));
        auto [fields,impedances]=prepare_table(lo,hi);
        if (fields.empty() || fields.size()!=impedances.size())
            throw std::invalid_argument("resident ESIM table must match fields to impedances");
        for (std::size_t i=0;i<fields.size();++i) {
            if (!std::isfinite(fields[i]) ||
                !std::isfinite(impedances[i].x) || !std::isfinite(impedances[i].y) ||
                impedances[i].x<0. || (i && fields[i]<=fields[i-1]))
                throw std::invalid_argument("resident ESIM table must be finite, passive and sorted");
        }
        knots=std::make_unique<Buffer<double>>(fields);
        impedance=std::make_unique<Buffer<DeviceScalar>>(impedances);
        table={knots->data(),impedance->data(),static_cast<int>(fields.size())};
        report.table_upload_bytes+=fields.size()*(sizeof(double)+sizeof(DeviceScalar));
    };
    for (int step=0;step<max_iterations;++step) {
        solve_field(held,field);
        if (!table.knots) resize_table();
        const auto update=[&] {
            check(cudaMemsetAsync(invalid.data(),0,sizeof(int),stream));
            apply_panel_table<<<(panels+127)/128,128,0,stream>>>(panels,table,field,held,relaxation,
                work.data(),errors.data(),invalid.data());
            check(cudaGetLastError());
            int rejected;
            check(cudaMemcpyAsync(&rejected,invalid.data(),sizeof(int),cudaMemcpyDeviceToHost,stream));
            check(cudaStreamSynchronize(stream));
            report.scalar_readback_bytes+=sizeof(int);
            return rejected;
        };
        int rejected=update();
        if (rejected&1) throw std::runtime_error("resident ESIM constitutive update is not finite and passive");
        if (rejected&2) {
            resize_table();
            rejected=update();
        }
        if (rejected) throw std::runtime_error("resident ESIM field is outside its expanded table");        int largest;
        check(cublasIdamax(handle,panels,errors.data(),1,&largest));
        double mismatch;
        check(cudaMemcpyAsync(&mismatch,errors.data()+largest-1,sizeof(double),cudaMemcpyDeviceToHost,stream));
        check(cudaStreamSynchronize(stream));
        report.scalar_readback_bytes+=sizeof(largest)+sizeof(mismatch);
        report.iteration_mismatch.push_back(mismatch);
        check(cudaMemcpyAsync(held,work.data(),panels*sizeof(DeviceScalar),cudaMemcpyDeviceToDevice,stream));
        if (mismatch<=tolerance) {
            solve_field(held,field);
            return report;
        }
    }
    throw std::runtime_error("resident panel ESIM failed to converge in the configured iteration budget");
}

} // namespace radia_device_surface
