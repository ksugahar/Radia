#pragma once

#include "bem_flat_entries.cuh"
#include "resident_proximity_fixed.cuh"
#include "weak_workpiece.cuh"
#include "resident_batched_matrix.cuh"
#include "surface_heat.cuh"
#include "resident_cohomology.cuh"
#include "panel_esim.cuh"
#include "src/core/rad_bem_galerkin.cpp"
#include <chrono>
#include <complex>
#include <functional>

namespace radia_weak_device {
namespace surface=radia_device_surface;
using surface::Vector;
using Face=std::array<int64_t,3>;
using radia_device_krylov::DeviceWorkspace;
using namespace radia_bem_device;

struct CohomologyGeometry {
    std::vector<Vector> vertices;
    std::vector<Face> triangles;
    std::vector<int> parent;
    std::vector<Vector> ring;
    std::vector<std::array<int,2>> seam;
};

struct WorkpieceGeometry {
    std::vector<Vector> vertices;
    std::vector<Face> faces;
    std::vector<surface::FilamentSegment> segments;
};

struct Excitation {
    std::vector<radia_peec_device::Segment> branches;
    std::vector<int> filament;
    int windings, perimeter_filaments, max_proximity_iterations;
    double port_current, frequency, conductivity, perimeter;
    std::complex<double> internal_impedance;
    double dc_resistance, proximity_tolerance, relaxation;
    double workpiece_aca_tolerance = 1e-9;
    double workpiece_linear_tolerance = 1e-9;
};

struct PanelMaterial {
    using Table=std::pair<std::vector<double>,std::vector<cuDoubleComplex>>;
    std::function<Table(double,double)> prepare_table;
    int max_iterations;
    double relaxation, tolerance;
};

struct Result {
    std::vector<double> panel_field_amplitude;
    std::vector<std::complex<double>> held_impedance;
    surface::PanelESIMReport material_iterations;
    bool has_loop;
    surface::CohomologySolve loop;
    std::complex<double> loop_current;
    double frozen_power_W, frozen_field_square_area, loop_elapsed_s;
    radia_device_aca::Ledger loop_single_layer;
    surface::WeakReactionSums powers;
    surface::WeakSolve body;
    radia_peec_device::ProximityReport coil;
    std::complex<double> port_voltage;
    std::vector<double> heat_W_per_m2, field_amplitude;
    radia_device_aca::Ledger single_layer, double_layer, inductance;
    double projected_power_W;
    std::size_t geometry_H2D_bytes;
    double workpiece_assembly_s, coil_assembly_s, coil_solve_s, body_solve_and_post_s;
};

struct P0Entry {
    FlatEntries source;
    __device__ double operator()(int a,int b) const { return source.pair<false,true>(a,b,0,0); }
};

struct BlasHandle {
    cublasHandle_t value;
    BlasHandle() { radia_device_krylov::check(cublasCreate(&value)); }
    ~BlasHandle() { cublasDestroy(value); }
    BlasHandle(const BlasHandle&)=delete;
    BlasHandle& operator=(const BlasHandle&)=delete;
};
void check(cudaError_t code) {
    if (code != cudaSuccess) throw std::runtime_error(cudaGetErrorString(code));
}

template<class T> struct Device {
    T* data = nullptr;
    explicit Device(std::size_t n) { check(cudaMalloc(&data, n*sizeof(T))); }
    ~Device() { if (data) cudaFree(data); }
    Device(const Device&) = delete;
    Device& operator=(const Device&) = delete;
    explicit Device(const std::vector<T>& source) : Device(source.size()) {
        check(cudaMemcpy(data, source.data(), source.size()*sizeof(T), cudaMemcpyHostToDevice));
    }
};

__global__ void triangle_geometry(const double* nodes, int count, double* centers, double* diameters) {
    int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= count) return;
    const double* p = nodes + 18*i;
    for (int d = 0; d < 3; ++d) centers[3*i+d] = (p[d]+p[3+d]+p[6+d])/3.0;
    double max_squared = 0.0;
    for (int edge = 0; edge < 3; ++edge) {
        const int next = (edge+1)%3;
        const double dx = p[3*next]-p[3*edge];
        const double dy = p[3*next+1]-p[3*edge+1];
        const double dz = p[3*next+2]-p[3*edge+2];
        max_squared = fmax(max_squared, dx*dx+dy*dy+dz*dz);
    }
    diameters[i] = sqrt(max_squared);
}

struct RegularOwner {
    Device<double> xi, eta, w;
    int count;
    explicit RegularOwner(const radia::bem::TriQuad& q) : xi(q.xi), eta(q.eta), w(q.w), count(q.n()) {}
    RegularRule view() const { return {xi.data, eta.data, w.data, count}; }
};

struct SingularOwner {
    Device<double> xi_a, eta_a, xi_b, eta_b, w;
    int count;
    explicit SingularOwner(const radia::bem::SSQuad& q)
        : xi_a(q.xi_a), eta_a(q.eta_a), xi_b(q.xi_b), eta_b(q.eta_b), w(q.w), count(q.n()) {}
    SSQuad view() const { return {xi_a.data, eta_a.data, xi_b.data, eta_b.data, w.data, count}; }
};

inline Result solve_genus_zero(const WorkpieceGeometry& fixture,const Excitation& coil_input,
                               std::complex<double> impedance,const std::vector<cuDoubleComplex>& panel,
                               const CohomologyGeometry* loop=nullptr,const PanelMaterial* material=nullptr) {
    const int windings=coil_input.windings;
    if (fixture.vertices.empty() || fixture.faces.empty() || fixture.segments.empty() ||
        (!panel.empty() && panel.size()!=fixture.faces.size()) || windings<=0 ||
        !(coil_input.frequency>0.) || !(std::abs(coil_input.port_current)>0.))
        throw std::invalid_argument("invalid weak PEEC/BEM inputs");
    for (const auto& f:fixture.faces)
        for (int64_t i:f)
            if (i<0 || std::size_t(i)>=fixture.vertices.size())
                throw std::invalid_argument("invalid workpiece vertex index");
    for (const auto& segment:fixture.segments)
        if (segment.coil_current_index<0 || segment.coil_current_index>=windings)
            throw std::invalid_argument("invalid field segment winding");
    const auto start=std::chrono::steady_clock::now();
    const int n=static_cast<int>(fixture.vertices.size());
    const int t=static_cast<int>(fixture.faces.size());
    constexpr int threads=128;
    constexpr double mu_0=4e-7*radia_bem_device::PI;
    const double omega=2.0*radia_bem_device::PI*coil_input.frequency;
    const auto z=make_cuDoubleComplex(impedance.real(),impedance.imag());
    std::vector<std::vector<Support>> by_vertex(n);
    std::vector<int64_t> triangles;
    std::vector<double> p2;
    std::vector<surface::FaceSupport> local_supports;
    std::vector<Support> supports;
    std::vector<int> offsets{0};
    std::vector<radia_device_aca::Partition::Point> coordinates;
    for (const auto& v:fixture.vertices) coordinates.push_back({{v.x,v.y,v.z},0.0});
    for (int f=0;f<t;++f) {
        const auto& face=fixture.faces[f];
        triangles.insert(triangles.end(),face.begin(),face.end());
        for (int q=0;q<3;++q) {
            const int64_t v=face[q], other=face[(q+1)%3];
            by_vertex[v].push_back({f,q});
            const auto a=fixture.vertices[v], b=fixture.vertices[other];
            coordinates[v].radius=std::max(coordinates[v].radius,
                                            std::hypot(a.x-b.x,a.y-b.y,a.z-b.z));
            p2.insert(p2.end(),{a.x,a.y,a.z});
        }
        for (int q=0;q<3;++q) {
            const auto a=fixture.vertices[face[q]], b=fixture.vertices[face[(q+1)%3]];
            p2.insert(p2.end(),{.5*(a.x+b.x),.5*(a.y+b.y),.5*(a.z+b.z)});
        }
    }
    for (const auto& list:by_vertex) {
        supports.insert(supports.end(),list.begin(),list.end());
        for (const auto item:list) local_supports.push_back({item.triangle,item.local});
        offsets.push_back(static_cast<int>(supports.size()));
    }
    const auto near=radia::bem::pick_tri_quad(7), mid=radia::bem::make_stroud_7();
    radia::bem::TriQuad far;
    far.xi={1./3.}; far.eta={1./3.}; far.w={.5};
    radia::bem::SSQuad cv,ce,id;
    radia::bem::build_ss_common_vertex(6,cv);
    radia::bem::build_ss_common_edge(6,ce);
    radia::bem::build_ss_identical(6,id);
    RegularOwner n_rule(near),m_rule(mid),f_rule(far);
    SingularOwner s_cv(cv),s_ce(ce),s_id(id);
    Device<int64_t> tri_d(triangles);
    Device<double> p2_d(p2), centroids(t*3), diameters(t);
    Device<int> offsets_d(offsets), invalid(1);
    Device<Support> support_d(supports);
    Device<surface::FaceSupport> local_d(local_supports);
    Device<surface::Vector> vertices_d(fixture.vertices);
    Device<surface::TriangleP1> local(t);
    Device<surface::FilamentSegment> segments(fixture.segments);
    check(cudaMemset(invalid.data,0,sizeof(int)));
    surface::assemble_p1<<<(t+threads-1)/threads,threads>>>(
        vertices_d.data,tri_d.data,t,local.data,invalid.data);
    triangle_geometry<<<(t+threads-1)/threads,threads>>>(p2_d.data,t,centroids.data,diameters.data);
    check(cudaGetLastError());
    int rejected;
    check(cudaMemcpy(&rejected,invalid.data,sizeof(int),cudaMemcpyDeviceToHost));
    if (rejected) throw std::runtime_error("degenerate workpiece geometry");

    Device<FlatTriangle> affine_geometry(t);
    prepare_flat_triangles<<<(t+threads-1)/threads,threads>>>(p2_d.data,t,affine_geometry.data);
    check(cudaGetLastError());
    check(cudaDeviceSynchronize());

    const P1Entries source{tri_d.data,p2_d.data,centroids.data,diameters.data,offsets_d.data,
                           support_d.data,n_rule.view(),m_rule.view(),f_rule.view(),
                           s_cv.view(),s_ce.view(),s_id.view()};
    const radia_device_aca::Partition partition(coordinates,16);
    const FlatEntries affine{source,affine_geometry.data};

    const radia_device_aca::ResidentBatchedMatrix sl(partition,AffineP1Entry<false>{affine},coil_input.workpiece_aca_tolerance,true);
    const radia_device_aca::ResidentBatchedMatrix dl(partition,AffineP1Entry<true>{affine},coil_input.workpiece_aca_tolerance);
    auto panel_impedance=panel.empty() ? nullptr : std::make_unique<Device<cuDoubleComplex>>(panel);
    const auto* panel_z=panel.empty() ? nullptr : panel_impedance->data;
    const auto after_build=std::chrono::steady_clock::now();
    const auto single = [&](const cuDoubleComplex* in,cuDoubleComplex* out){sl.mult(in,out);};
    const auto double_layer = [&](const cuDoubleComplex* in,cuDoubleComplex* out){dl.mult(in,out);};
    const surface::P1Geometry geometry{tri_d.data,offsets_d.data,local_d.data,local.data,n};
    DeviceWorkspace incident(n+1), total(n+1);
    BlasHandle blas;
    radia_peec_device::ResidentSeriesBundle coil(blas.value,coil_input.branches,coil_input.filament,windings,32,1e-9);
    radia_peec_device::ResidentProximity proximity(blas.value,coil);
    DeviceWorkspace currents(windings+1);
    const auto after_coil_build=std::chrono::steady_clock::now();
    const auto coil_report=proximity.solve(omega,coil_input.conductivity,
        coil_input.perimeter_filaments,coil_input.perimeter,
        make_cuDoubleComplex(coil_input.internal_impedance.real(),coil_input.internal_impedance.imag()),
        coil_input.dc_resistance,make_cuDoubleComplex(coil_input.port_current,0.),
        currents.data,coil_input.max_proximity_iterations,coil_input.proximity_tolerance,coil_input.relaxation);
    const auto after_coil_solve=std::chrono::steady_clock::now();
    surface::WeakSolve body_report{};
    surface::CohomologySolve loop_report{};
    radia_device_aca::Ledger loop_stats{};
    cuDoubleComplex alpha{};
    std::unique_ptr<DeviceWorkspace> loop_solution;
    std::unique_ptr<Device<int64_t>> open_triangles;
    std::unique_ptr<Device<double>> theta;
    double loop_elapsed=0.;
    std::unique_ptr<Device<surface::Vector>> opened;
    std::unique_ptr<Device<int>> tree,seam_d;
    std::unique_ptr<Device<surface::FilamentSegment>> ring_d;
    std::unique_ptr<Device<double>> x4_d,w4_d,x6_d,w6_d;
    std::unique_ptr<radia_device_aca::ResidentMatrix> p0;
    std::unique_ptr<Device<surface::ComplexVector>> external_a;
    surface::UnitCarrier carrier{};
    if (loop) {
        const int no=static_cast<int>(loop->vertices.size());
        if (loop->triangles.size()!=fixture.faces.size() || loop->parent.size()!=loop->vertices.size())
            throw std::invalid_argument("cohomology cut mapping does not cover the same workpiece faces");
        std::vector<int64_t> open;
        for (const auto& face:loop->triangles)
            for (int64_t i:face) {
                if (i<0 || i>=no) throw std::invalid_argument("invalid cut face");
                open.push_back(i);
            }
        for (int parent:loop->parent)
            if (parent<0 || parent>=no) throw std::invalid_argument("invalid carrier tree");
        std::vector<int> seam;
        for (auto pair:loop->seam)
            for (int i:pair) {
                if (i<0 || i>=no) throw std::invalid_argument("invalid carrier seam pair");
                seam.push_back(i);
            }
        std::vector<surface::FilamentSegment> ring;
        for (std::size_t i=0;i<loop->ring.size();++i)
            ring.push_back({loop->ring[i],loop->ring[(i+1)%loop->ring.size()],0});
        opened=std::make_unique<Device<surface::Vector>>(loop->vertices);
        open_triangles=std::make_unique<Device<int64_t>>(open);
        tree=std::make_unique<Device<int>>(loop->parent);
        seam_d=std::make_unique<Device<int>>(seam);
        ring_d=std::make_unique<Device<surface::FilamentSegment>>(ring);
        theta=std::make_unique<Device<double>>(no);
        loop_solution=std::make_unique<DeviceWorkspace>(n+2);
        std::vector<radia_device_aca::Partition::Point> face_points;
        face_points.reserve(t);
        for (const auto& f:fixture.faces) {
            const auto a=fixture.vertices[f[0]],b=fixture.vertices[f[1]],c=fixture.vertices[f[2]];
            auto distance=[](Vector x,Vector y){return std::hypot(x.x-y.x,x.y-y.y,x.z-y.z);};
            face_points.push_back({{(a.x+b.x+c.x)/3.,(a.y+b.y+c.y)/3.,(a.z+b.z+c.z)/3.},
                std::max({distance(a,b),distance(b,c),distance(c,a)})});
        }
        const radia_device_aca::Partition p0_partition(face_points,16);
        p0=std::make_unique<radia_device_aca::ResidentMatrix>(p0_partition,P0Entry{affine},1e-9);
        loop_stats=p0->stats();
        const std::vector<double> x4{.06943184420297371,.33000947820757187,.6699905217924281,.9305681557970262};
        const std::vector<double> w4{.17392742256872692,.32607257743127305,.32607257743127305,.17392742256872692};
        const std::vector<double> x6{.033765242898423975,.16939530676686776,.3806904069584015,
                                    .6193095930415985,.8306046932331322,.966234757101576};
        const std::vector<double> w6{.08566224618958517,.1803807865240693,.23395696728634552,
                                    .23395696728634552,.1803807865240693,.08566224618958517};
        x4_d=std::make_unique<Device<double>>(x4);
        w4_d=std::make_unique<Device<double>>(w4);
        x6_d=std::make_unique<Device<double>>(x6);
        w6_d=std::make_unique<Device<double>>(w6);
        carrier={opened->data,open_triangles->data,tree->data,ring_d->data,seam_d->data,
            no,static_cast<int>(ring.size()),static_cast<int>(loop->seam.size())};
        external_a=std::make_unique<Device<surface::ComplexVector>>(t);
        surface::incident_vector_potential<<<(t+threads-1)/threads,threads>>>(segments.data,
            static_cast<int>(fixture.segments.size()),currents.data,
            reinterpret_cast<const surface::Vector*>(centroids.data),t,mu_0,external_a->data);
        check(cudaGetLastError());
    }
    Device<surface::FaceHeat> panel_heat_data(t);
    const auto solve_held=[&](const cuDoubleComplex* held,surface::FaceHeat* field) {
        body_report=surface::solve_genus_zero(blas.value,geometry,t,vertices_d.data,
            segments.data,static_cast<int>(fixture.segments.size()),currents.data,held,z,omega,mu_0,
            single,double_layer,incident.data,total.data,1e-11,coil_input.workpiece_linear_tolerance);
        if (loop) {
            const auto loop_start=std::chrono::steady_clock::now();
            loop_report=surface::solve_genus_one(blas.value,geometry,t,vertices_d.data,carrier,
                {x4_d->data,w4_d->data,4},{x6_d->data,w6_d->data,6},held,z,omega,mu_0,
                incident.data,external_a->data,single,double_layer,
                [&](const cuDoubleComplex* x,cuDoubleComplex* y){dl.mult<true>(x,y);},
                [&](const double* x,double* y){p0->mult(x,y);},
                [&](const double* x,double* y){p0->mult<true>(x,y);},theta->data,loop_solution->data,1e-10);
            loop_elapsed+=std::chrono::duration<double>(
                std::chrono::steady_clock::now()-loop_start).count();
        }
        surface::panel_heat<<<(t+threads-1)/threads,threads>>>(t,geometry,
            loop_solution ? loop_solution->data : total.data,
            open_triangles ? open_triangles->data : nullptr,theta ? theta->data : nullptr,held,z,field);
        check(cudaGetLastError());
    };
    surface::PanelESIMReport material_iterations;
    if (material) {
        if (panel.empty() || !material->prepare_table)
            throw std::invalid_argument("resident ESIM requires a face-ordered seed and constitutive table provider");
        material_iterations=surface::solve_panel_picard(blas.value,t,material->prepare_table,
            panel_impedance->data,panel_heat_data.data,solve_held,material->max_iterations,
            material->relaxation,material->tolerance);    } else solve_held(panel_z,panel_heat_data.data);

    static_assert(sizeof(surface::Vector)==3*sizeof(double));
    Device<surface::ComplexVector> h_at_centroids(t);
    surface::incident_h<<<(t+threads-1)/threads,threads>>>(
        segments.data,static_cast<int>(fixture.segments.size()),currents.data,
        reinterpret_cast<const surface::Vector*>(centroids.data),t,h_at_centroids.data);
    Device<surface::WeakReactionSums> totals(1);
    check(cudaMemset(totals.data,0,sizeof(surface::WeakReactionSums)));
    surface::evaluate_weak_reaction<<<(t+threads-1)/threads,threads>>>(t,geometry,vertices_d.data,
        h_at_centroids.data,incident.data,total.data,panel_z,z,omega,mu_0,totals.data);
    check(cudaGetLastError());
    surface::WeakReactionSums output{};
    check(cudaMemcpy(&output,totals.data,sizeof(output),cudaMemcpyDeviceToHost));
    const double frozen_power=output.workpiece_power;
    const double frozen_field_square_area=output.field_square_area;
    if (loop) {
        check(cudaMemset(totals.data,0,sizeof(surface::WeakReactionSums)));
        surface::evaluate_loop_reaction<<<(t+threads-1)/threads,threads>>>(t,geometry,open_triangles->data,
            theta->data,vertices_d.data,external_a->data,incident.data,loop_solution->data,
            panel_z,z,omega,totals.data);
        check(cudaGetLastError());
        check(cudaMemcpy(&output,totals.data,sizeof(output),cudaMemcpyDeviceToHost));
        check(cudaMemcpy(&alpha,loop_solution->data+n,sizeof(alpha),cudaMemcpyDeviceToHost));
    }
    Device<double> heat(n),amplitude(n),power_by_node(n);
    surface::lump_panel_heat<<<(n+threads-1)/threads,threads>>>(geometry,panel_heat_data.data,
        heat.data,amplitude.data,power_by_node.data);
    check(cudaGetLastError());
    Result result{};
    result.powers=output;
    result.material_iterations=std::move(material_iterations);
    if (material) {
        std::vector<surface::FaceHeat> final_fields(t);
        std::vector<cuDoubleComplex> held(t);
        check(cudaMemcpy(final_fields.data(),panel_heat_data.data,t*sizeof(surface::FaceHeat),cudaMemcpyDeviceToHost));
        check(cudaMemcpy(held.data(),panel_z,t*sizeof(cuDoubleComplex),cudaMemcpyDeviceToHost));
        for (int i=0;i<t;++i) {
            result.panel_field_amplitude.push_back(std::sqrt(final_fields[i].tangential_field_squared));
            result.held_impedance.emplace_back(held[i].x,held[i].y);
        }
    }
    result.has_loop=loop!=nullptr;
    result.loop=loop_report;
    result.loop_current={alpha.x,alpha.y};
    result.frozen_power_W=frozen_power;
    result.frozen_field_square_area=frozen_field_square_area;
    result.loop_elapsed_s=loop_elapsed;
    result.loop_single_layer=loop_stats;
    result.body=body_report;
    result.coil=coil_report;
    result.single_layer=sl.stats();
    result.double_layer=dl.stats();
    result.inductance=coil.stats();
    const auto quad_values=3*std::size_t(near.n()+mid.n()+far.n())+
                           5*std::size_t(cv.n()+ce.n()+id.n());
    result.geometry_H2D_bytes=triangles.size()*sizeof(int64_t)+p2.size()*sizeof(double)+
        offsets.size()*sizeof(int)+supports.size()*sizeof(Support)+
        local_supports.size()*sizeof(surface::FaceSupport)+fixture.vertices.size()*sizeof(Vector)+
        fixture.segments.size()*sizeof(surface::FilamentSegment)+quad_values*sizeof(double)+
        panel.size()*sizeof(cuDoubleComplex)+coil_input.branches.size()*sizeof(radia_peec_device::Segment)+
        (2*coil_input.filament.size()+windings+1)*sizeof(int);
    result.heat_W_per_m2.resize(n);
    result.field_amplitude.resize(n);
    cuDoubleComplex voltage;
    check(cudaMemcpy(&voltage,currents.data+windings,sizeof(voltage),cudaMemcpyDeviceToHost));
    result.port_voltage={voltage.x,voltage.y};
    check(cudaMemcpy(result.heat_W_per_m2.data(),heat.data,n*sizeof(double),cudaMemcpyDeviceToHost));
    check(cudaMemcpy(result.field_amplitude.data(),amplitude.data,n*sizeof(double),cudaMemcpyDeviceToHost));
    radia_device_krylov::check(cublasDasum(blas.value,n,power_by_node.data,1,&result.projected_power_W));
    const double allowed=1e-8*std::max(output.workpiece_power,1e-30);
    if (!std::isfinite(result.projected_power_W) || std::abs(result.projected_power_W-output.workpiece_power)>allowed)
        throw std::runtime_error("solved qsurf projection does not conserve BEM surface loss");
    if (!std::isfinite(output.workpiece_power) || !std::isfinite(output.conjugate_reaction_power) ||
        !std::isfinite(output.dL_real_numerator) || !std::isfinite(output.dL_imag_numerator) ||
        output.workpiece_power<0. || output.conjugate_reaction_power<0. ||
        std::abs(output.workpiece_power-output.conjugate_reaction_power)>0.1*std::max(output.workpiece_power,1e-30))
        throw std::runtime_error("weak SIBC conjugate reaction power differs from surface loss");
    const auto elapsed=[](auto start,auto end){return std::chrono::duration<double>(end-start).count();};
    result.workpiece_assembly_s=elapsed(start,after_build);
    result.coil_assembly_s=elapsed(after_build,after_coil_build);
    result.coil_solve_s=elapsed(after_coil_build,after_coil_solve);
    result.body_solve_and_post_s=elapsed(after_coil_solve,std::chrono::steady_clock::now());
    return result;
}

} // namespace radia_weak_device
