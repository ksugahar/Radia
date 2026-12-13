#pragma once

#include "resident_matrix.cuh"
#include "carrier_lift.cuh"
#include "loop_work_terms.cuh"
#include "loop_system.cuh"
#include "loop_reaction.cuh"
#include "weak_workpiece.cuh"

namespace radia_device_surface {

struct UnitCarrier {
    const Vector* open_vertices;
    const int64_t* open_triangles;
    const int* parent;
    const FilamentSegment* ring;
    const int* seam_pairs;
    int open_nodes, ring_segments, seam_count;
};

struct CohomologySolve {
    BorderedReport field;
    double carrier_jump, carrier_jump_std;
    double reciprocal_work_error, faraday_error;
};

static __global__ void carrier_jump_moments(int count,const int* seam,const double* theta,double* moments) {
    const int i=blockIdx.x*blockDim.x+threadIdx.x;
    if (i<count) {
        const double jump=theta[seam[2*i+1]]-theta[seam[2*i]];
        atomicAdd(moments,jump);
        atomicAdd(moments+1,jump*jump);
    }
}

static __global__ void correct_magnetic_row(int count,const DeviceScalar* mass_q,
        const DeviceScalar* transpose_dl_q,double mu0,DeviceScalar* magnetic_row) {
    const int i=blockIdx.x*blockDim.x+threadIdx.x;
    if (i<count) magnetic_row[i].x-=mu0*(.5*mass_q[i].x-transpose_dl_q[i].x);
}

template<class Sl,class Dl,class DlTranspose,class P0,class P0Transpose>
CohomologySolve solve_genus_one(cublasHandle_t handle,P1Geometry surface,int faces,
        const Vector* vertices,UnitCarrier carrier,CarrierQuadrature edge_rule,CarrierQuadrature face_rule,
        const DeviceScalar* panel_z,DeviceScalar uniform_z,double omega,double mu0,
        const DeviceScalar* incident_phi,const ComplexVector* incident_a,
        Sl single,Dl double_layer,DlTranspose dl_transpose,P0 p0,P0Transpose p0_transpose,
        double* theta,DeviceScalar* solution,double outer_tolerance) {
    using radia_device_krylov::check;
    const int n=surface.vertices,no=carrier.open_nodes;
    if (n<=0 || faces<=0 || no<=n || carrier.ring_segments<3 || carrier.seam_count<3)
        throw std::invalid_argument("invalid cohomology carrier topology");
    const auto blocks=[](int size){return (size+127)/128;};
    cudaStream_t stream;
    check(cublasGetStream(handle,&stream));

    radia_device_aca::Buffer<int> parent_first(no),parent_second(no);
    radia_device_aca::Buffer<double> sum_first(no),sum_second(no);
    int* parent=parent_first.data();
    int* next_parent=parent_second.data();
    double* path=sum_first.data();
    double* next_path=sum_second.data();
    check(cudaMemcpyAsync(parent,carrier.parent,no*sizeof(int),cudaMemcpyDeviceToDevice,stream));
    integrate_carrier_edges<<<blocks(no),128,0,stream>>>(no,carrier.open_vertices,parent,
        carrier.ring,carrier.ring_segments,edge_rule,path);
    for (std::size_t stride=1;stride<std::size_t(no);stride*=2) {
        accumulate_tree_paths<<<blocks(no),128,0,stream>>>(no,parent,path,next_parent,next_path);
        std::swap(parent,next_parent);
        std::swap(path,next_path);
    }
    check(cudaMemcpyAsync(theta,path,no*sizeof(double),cudaMemcpyDeviceToDevice,stream));
    radia_device_aca::Buffer<double> moments(2);
    check(cudaMemsetAsync(moments.data(),0,2*sizeof(double),stream));
    carrier_jump_moments<<<blocks(carrier.seam_count),128,0,stream>>>(
        carrier.seam_count,carrier.seam_pairs,theta,moments.data());
    check(cudaGetLastError());
    double host_moments[2];
    check(cudaMemcpyAsync(host_moments,moments.data(),sizeof(host_moments),cudaMemcpyDeviceToHost,stream));
    check(cudaStreamSynchronize(stream));
    const double jump=host_moments[0]/carrier.seam_count;
    const double jump_std=std::sqrt(std::max(0.,host_moments[1]/carrier.seam_count-jump*jump));
    if (!std::isfinite(jump) || !(std::abs(std::abs(jump)-1.)<=.005) || !(jump_std<=.005))
        throw std::runtime_error("unit carrier jump exceeds the existing cohomology tolerance");

    radia_device_aca::Buffer<double> load(3*std::size_t(faces)),mass_diag(n),stiffness_diag(n);
    DeviceWorkspace cut(n),q_rhs(n),q(n),cut_scaled(n),mass_q(n),dt_q(n),sl_q(n);
    DeviceWorkspace gauge(n),scratch_k(n),column(n),row_e(n),row_m(n),row(n),body_rhs(n);
    DeviceWorkspace ones(std::max(faces,n)),diagonal_terms(3*std::size_t(faces));
    carrier_normal_load<<<blocks(faces),128,0,stream>>>(faces,surface,vertices,carrier.ring,
        carrier.ring_segments,face_rule,load.data());
    gather_carrier_loads<<<blocks(n),128,0,stream>>>(surface,carrier.open_triangles,load.data(),theta,
        panel_z,uniform_z,q_rhs.data,cut.data);
    assemble_gauge_and_diagonals<<<blocks(n),128,0,stream>>>(surface,gauge.data,mass_diag.data(),
                                                                      stiffness_diag.data());
    initialize_ones<<<blocks(std::max(faces,n)),128,0,stream>>>(std::max(faces,n),ones.data);
    check(cudaGetLastError());
    const auto local=[&](const DeviceScalar* x,DeviceScalar* m,DeviceScalar* k) {
        apply_p1<<<blocks(n),128,0,stream>>>(surface,panel_z,uniform_z,x,m,k);
        check(cudaGetLastError());
    };
    const auto mass=[&](const DeviceScalar* x,DeviceScalar* y){local(x,y,scratch_k.data);};
    const auto scaled_mass_diag=[&](double scale,const DeviceScalar* x,DeviceScalar* y) {
        scale_diagonal<<<blocks(n),128,0,stream>>>(n,mass_diag.data(),scale,x,y);
        check(cudaGetLastError());
    };
    const auto invert=[&](const DeviceScalar* rhs,DeviceScalar* output) {
        check(cudaMemsetAsync(output,0,n*sizeof(DeviceScalar),stream));
        radia_device_krylov::gmres(handle,n,output,rhs,mass,
            [&](const DeviceScalar* x,DeviceScalar* y){scaled_mass_diag(1.,x,y);},24,150,1e-11);
    };
    invert(q_rhs.data,q.data);
    invert(cut.data,cut_scaled.data);
    combine_loop_column_rhs<<<blocks(n),128,0,stream>>>(n,cut_scaled.data,q.data,omega*mu0,cut.data);
    check(cudaGetLastError());
    single(cut.data,column.data);
    mass(q.data,mass_q.data);
    dl_transpose(q.data,dt_q.data);
    single(q.data,sl_q.data);
    mass(incident_phi,body_rhs.data);

    radia_device_aca::Buffer<LoopFace> local_loop(faces);
    radia_device_aca::Buffer<double> x(faces),y(faces),z(faces),px(faces),py(faces),pz(faces);
    make_loop_currents<<<blocks(faces),128,0,stream>>>(faces,surface,carrier.open_triangles,vertices,theta,
                                                       local_loop.data());
    scatter_cartesian_loop<<<blocks(faces),128,0,stream>>>(faces,local_loop.data(),x.data(),y.data(),z.data());
    check(cudaGetLastError());
    p0_transpose(x.data(),px.data());
    p0_transpose(y.data(),py.data());
    p0_transpose(z.data(),pz.data());
    loop_rows<<<blocks(n),128,0,stream>>>(surface,local_loop.data(),px.data(),py.data(),pz.data(),panel_z,
                                          uniform_z,mu0,row_e.data,row_m.data);
    correct_magnetic_row<<<blocks(n),128,0,stream>>>(n,mass_q.data,dt_q.data,mu0,row_m.data);
    combine_loop_work_row<<<blocks(n),128,0,stream>>>(n,row_e.data,row_m.data,omega,row.data);
    loop_diagonal_terms<<<blocks(faces),128,0,stream>>>(faces,local_loop.data(),px.data(),py.data(),pz.data(),
        panel_z,uniform_z,incident_a,mu0,diagonal_terms.data);
    check(cudaGetLastError());
    const auto dotu=[&](int count,const DeviceScalar* a,const DeviceScalar* b) {
        DeviceScalar value;
        check(cublasZdotu(handle,count,a,1,b,1,&value));
        return value;
    };
    const auto electric=dotu(faces,ones.data,diagonal_terms.data);
    const auto magnetic=cuCadd(dotu(faces,ones.data,diagonal_terms.data+faces),
        cuCmul(make_cuDoubleComplex(mu0,0.),dotu(n,q.data,sl_q.data)));
    if (!(cuCreal(magnetic)>0.) || !std::isfinite(cuCreal(magnetic)))
        throw std::runtime_error("unit carrier exterior magnetic work is nonpositive");
    const auto source=cuCsub(dotu(faces,ones.data,diagonal_terms.data+2*faces),
                              dotu(n,row_m.data,incident_phi));
    const auto i_omega=make_cuDoubleComplex(0.,omega);

    // Evaluate the opposite P0 action independently to check reciprocity.
    p0(x.data(),px.data());
    p0(y.data(),py.data());
    p0(z.data(),pz.data());
    DeviceWorkspace reverse(n);
    loop_rows<<<blocks(n),128,0,stream>>>(surface,local_loop.data(),px.data(),py.data(),pz.data(),panel_z,
                                         uniform_z,mu0,row_e.data,reverse.data);
    correct_magnetic_row<<<blocks(n),128,0,stream>>>(n,mass_q.data,dt_q.data,mu0,reverse.data);
    check(cudaGetLastError());
    const auto negative=make_cuDoubleComplex(-1.,0.);
    check(cublasZaxpy(handle,n,&negative,row_m.data,1,reverse.data,1));
    const auto max_abs=[&](const DeviceScalar* values) {
        int index;
        DeviceScalar value;
        check(cublasIzamax(handle,n,values,1,&index));
        check(cudaMemcpyAsync(&value,values+index-1,sizeof(value),cudaMemcpyDeviceToHost,stream));
        check(cudaStreamSynchronize(stream));
        return cuCabs(value);
    };
    const double reciprocity=max_abs(reverse.data)/std::max({max_abs(row_m.data),cuCabs(magnetic),1e-300});
    if (!(reciprocity<=1e-6)) throw std::runtime_error("magnetic loop work reciprocity exceeds 1e-6");

    GaugeSibcOperator body(handle,n,gauge.data,omega,mu0,local,invert,single,double_layer);
    const auto precondition=[&](const DeviceScalar* x_,DeviceScalar* y_) {
        scaled_mass_diag(2.,x_,y_);
        check(cudaMemcpyAsync(y_+n,x_+n,2*sizeof(DeviceScalar),cudaMemcpyDeviceToDevice,stream));
    };
    const auto solved=solve_loop_border(handle,n,body,precondition,row.data,column.data,
        cuCadd(electric,cuCmul(i_omega,magnetic)),gauge.data,body_rhs.data,source,omega,solution,outer_tolerance);
    DeviceScalar alpha;
    check(cudaMemcpyAsync(&alpha,solution+n,sizeof(alpha),cudaMemcpyDeviceToHost,stream));
    check(cudaStreamSynchronize(stream));
    const auto v=cuCadd(dotu(n,row_e.data,solution),cuCmul(electric,alpha));
    const auto flux=cuCmul(i_omega,cuCadd(source,cuCadd(dotu(n,row_m.data,solution),cuCmul(magnetic,alpha))));
    const double faraday=cuCabs(cuCadd(v,flux))/std::max({cuCabs(v),cuCabs(flux),1e-30});
    if (!(faraday<=1e-6)) throw std::runtime_error("loop Faraday residual exceeds 1e-6");
    return {solved,jump,jump_std,reciprocity,faraday};
}

} // namespace radia_device_surface
