#pragma once

#include "series_bundle_fixed.cuh"

namespace radia_peec_device {

using radia_peec_filament::Vector;

__device__ inline Vector delta(Vector a,Vector b){return {a.x-b.x,a.y-b.y,a.z-b.z};}
__device__ inline double dot(Vector a,Vector b){return a.x*b.x+a.y*b.y+a.z*b.z;}

__device__ inline Vector midpoint(const Segment& segment){return segment.center;}

static __global__ void prepare_proximity(int filaments,const int* offsets,const int* segments,
        const Segment* geometry,DeviceScalar self_per_m,Vector* targets,double* lengths,
        DeviceScalar* self,DeviceScalar* working) {
    const int i=blockIdx.x*blockDim.x+threadIdx.x;
    if (i>=filaments) return;
    Vector total{};
    double length=0.0;
    for (int p=offsets[i];p<offsets[i+1];++p) {
        const auto& piece=geometry[segments[p]];
        const Vector point=midpoint(piece);
        total.x+=point.x;total.y+=point.y;total.z+=point.z;
        length+=piece.length;
    }
    const double inv=1.0/(offsets[i+1]-offsets[i]);
    targets[i]={total.x*inv,total.y*inv,total.z*inv};
    lengths[i]=length;
    self[i]=working[i]=cuCmul(self_per_m,make_cuDoubleComplex(length,0.));
}

__device__ inline Vector proximity_kernel(const Segment& s,Vector target) {
    constexpr double inverse_four_pi=0.07957747154594766788;
    const Vector length{s.length*s.direction.x,s.length*s.direction.y,s.length*s.direction.z};
    const Vector center_delta=delta(target,s.center);
    const Vector a{center_delta.x+.5*length.x,center_delta.y+.5*length.y,center_delta.z+.5*length.z};
    const Vector b{center_delta.x-.5*length.x,center_delta.y-.5*length.y,center_delta.z-.5*length.z};
    const Vector direction{length.y*a.z-length.z*a.y,length.z*a.x-length.x*a.z,length.x*a.y-length.y*a.x};
    const double angle=dot(length,a)/fmax(sqrt(dot(a,a)),1e-12)-dot(length,b)/fmax(sqrt(dot(b,b)),1e-12);
    const double weight=inverse_four_pi*angle/fmax(dot(direction,direction),1e-24);
    return {weight*direction.x,weight*direction.y,weight*direction.z};
}

static __global__ void update_proximity(int filaments,int count,const Segment* geometry,
        const int* segment_to_filament,const Vector* targets,const double* lengths,
        const DeviceScalar* currents,const DeviceScalar* self,const DeviceScalar* working,
        double surface_resistance,double arc_per_filament,double current_floor_squared,
        DeviceScalar* candidate,DeviceScalar* difference) {
    const int i=blockIdx.x*blockDim.x+threadIdx.x;
    if (i>=filaments) return;
    DeviceScalar h[3]{};
    for (int s=0;s<count;++s) {
        const int coil=segment_to_filament[s];
        if (coil==i) continue;
        const auto point=proximity_kernel(geometry[s],targets[i]);
        const double field[3]={point.x,point.y,point.z};
        for (int d=0;d<3;++d)
            h[d]=cuCadd(h[d],cuCmul(currents[coil],make_cuDoubleComplex(field[d],0.0)));
    }
    double h_squared=0.0;
    for (int d=0;d<3;++d) h_squared+=cuCreal(h[d])*cuCreal(h[d])+cuCimag(h[d])*cuCimag(h[d]);
    const double i_squared=cuCreal(currents[i])*cuCreal(currents[i])+cuCimag(currents[i])*cuCimag(currents[i]);
    const double correction=.5*surface_resistance*arc_per_filament*lengths[i]*h_squared/
                             fmax(i_squared,current_floor_squared);
    candidate[i]=cuCadd(self[i],make_cuDoubleComplex(correction,correction));
    difference[i]=cuCsub(candidate[i],working[i]);
}

struct ProximityReport {
    int outer_iterations;
    double relative_impedance_change;
    Report final_linear;
};

// Same isolated-conductor plus neighbour-field correction as the weak CPU
// PEEC route. The scalar isolated impedance is an input material model.
class ResidentProximity {
public:
    ResidentProximity(cublasHandle_t handle,ResidentSeriesBundle& bundle)
        : blas(handle), coil(bundle), layout(bundle.geometry_view()),
          n(layout.segments), k(layout.filaments),
          targets(k), lengths(k), self(k), working(k), candidate(k), difference(k) {}

    ProximityReport solve(double omega,double sigma, int n_peri,double perimeter,
                         DeviceScalar internal_impedance_per_m,double dc_resistance_per_m,
                         DeviceScalar port_current,DeviceScalar* result,
                         int max_iterations,double tolerance,double relaxation) {
        using radia_device_krylov::check;
        if (!(omega>0.0) || !(sigma>0.0) || n_peri<=0 || k%n_peri!=0 ||
            !(perimeter>0.0) || !(dc_resistance_per_m>0.0) || max_iterations<=0 ||
            !(tolerance>0.0) || !(relaxation>0.0 && relaxation<=1.0) ||
            !(cuCabs(port_current)>0.0))
            throw std::invalid_argument("invalid PEEC proximity controls");
        constexpr double mu_0=4e-7*RadConst::PI;
        const double surface_r=1.0/(sigma*std::sqrt(2.0/(omega*mu_0*sigma)));
        const double floor=cuCabs(port_current)/(10.0*k);
        const auto self_per_m=cuCmul(make_cuDoubleComplex(n_peri,0.),
                            cuCsub(internal_impedance_per_m,make_cuDoubleComplex(dc_resistance_per_m,0.)));
        cudaStream_t stream;
        check(cublasGetStream(blas,&stream));
        prepare_proximity<<<(k+127)/128,128,0,stream>>>(k,layout.offsets,layout.ordered_segments,
            layout.geometry,self_per_m,targets.data(),lengths.data(),self.data,working.data);
        check(cudaGetLastError());
        for (int i=0;i<max_iterations;++i) {
            coil.solve(omega,working.data,nullptr,port_current,result,1e-10);
            update_proximity<<<(k+127)/128,128,0,stream>>>(k,n,layout.geometry,layout.segment_to_filament,
                targets.data(),lengths.data(),result,self.data,working.data,surface_r,perimeter/n_peri,
                floor*floor,candidate.data,difference.data);
            check(cudaGetLastError());
            double dn,wn;
            check(cublasDznrm2(blas,k,difference.data,1,&dn));
            check(cublasDznrm2(blas,k,working.data,1,&wn));
            const double relative=dn/std::max(wn,1e-30);
            if (!std::isfinite(relative)) throw std::runtime_error("nonfinite PEEC proximity iteration");
            if (relative<tolerance)
                return {i+1,relative,coil.solve(omega,candidate.data,nullptr,port_current,result,1e-10)};
            const auto alpha=make_cuDoubleComplex(relaxation,0.);
            check(cublasZaxpy(blas,k,&alpha,difference.data,1,working.data,1));
        }
        throw std::runtime_error("PEEC proximity iteration did not converge");
    }

private:
    cublasHandle_t blas;
    ResidentSeriesBundle& coil;
    ResidentSeriesBundle::DeviceGeometry layout;
    int n,k;
    radia_device_aca::Buffer<Vector> targets;
    radia_device_aca::Buffer<double> lengths;
    radia_device_krylov::DeviceWorkspace self,working,candidate,difference;
};

} // namespace radia_peec_device
