#include "weak_genus_zero.cuh"

#include <pybind11/complex.h>
#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

namespace {
namespace py=pybind11;
namespace weak=radia_weak_device;
template<class T> using Array=py::array_t<T,py::array::c_style|py::array::forcecast>;

template<class T>
void require_columns(const Array<T>& values,int columns,const char* name) {
    if (values.ndim()!=2 || values.shape(1)!=columns)
        throw std::invalid_argument(std::string(name)+" has the wrong shape");
}

weak::Vector vector(const double* p) { return {p[0],p[1],p[2]}; }

py::dict ledger(const radia_device_aca::Ledger& item) {
    py::dict result;
    result["structure_H2D_bytes"]=item.structure_host_to_device;
    result["rank_status_D2H_bytes"]=item.ranks_device_to_host;
    result["coefficient_storage_bytes"]=item.coefficient_slots*sizeof(double);
    result["compressed_leaves"]=item.compressed_leaves;
    result["dense_promotions"]=item.dense_promotions;
    return result;
}

py::dict solve_weak_genus_zero(const Array<double>& vertices,const Array<int64_t>& faces,
        const Array<double>& field_segments,const Array<int>& field_winding,
        const Array<double>& branch_geometry,const Array<int>& cross_section,
        const Array<int>& parent,const Array<int>& filament,weak::Excitation scalar,
        std::complex<double> impedance,const Array<std::complex<double>>& panel_impedance,
        py::object loop_data = py::none(),py::object esim_data=py::none()) {
    require_columns(vertices,3,"vertices");
    require_columns(faces,3,"faces");
    require_columns(field_segments,6,"field_segments");
    require_columns(branch_geometry,10,"branch_geometry");
    const auto ns=field_segments.shape(0);
    const auto nb=branch_geometry.shape(0);
    if (field_winding.ndim()!=1 || field_winding.size()!=ns || cross_section.ndim()!=1 ||
        cross_section.size()!=nb || parent.ndim()!=1 || parent.size()!=nb ||
        filament.ndim()!=1 || filament.size()!=nb || panel_impedance.ndim()!=1 ||
        (panel_impedance.size()!=0 && panel_impedance.size()!=faces.shape(0)))
        throw std::invalid_argument("weak geometry or impedance layout mismatch");
    weak::WorkpieceGeometry geometry;
    geometry.vertices.reserve(vertices.shape(0));
    geometry.faces.reserve(faces.shape(0));
    geometry.segments.reserve(ns);
    for (py::ssize_t i=0;i<vertices.shape(0);++i)
        geometry.vertices.push_back(vector(vertices.data(i,0)));
    for (py::ssize_t i=0;i<faces.shape(0);++i) {
        const auto* triangle=faces.data(i,0);
        geometry.faces.push_back({triangle[0],triangle[1],triangle[2]});
    }
    for (py::ssize_t i=0;i<ns;++i) {
        const auto* segment=field_segments.data(i,0);
        geometry.segments.push_back({vector(segment),vector(segment+3),*field_winding.data(i)});
    }
    scalar.branches.reserve(nb);
    scalar.filament.assign(filament.data(),filament.data()+nb);
    for (py::ssize_t i=0;i<nb;++i) {
        const auto* g=branch_geometry.data(i,0);
        const auto kind=*cross_section.data(i);
        if (kind<0 || kind>1) throw std::invalid_argument("unsupported branch cross-section");
        scalar.branches.push_back({
            {g[0],g[1],g[2]},{g[3],g[4],g[5]},g[6],g[7],g[8],g[9],
            static_cast<radia_peec_filament::CrossSectionType>(kind),*parent.data(i)});
    }
    std::vector<cuDoubleComplex> panel;
    panel.reserve(panel_impedance.size());
    for (py::ssize_t i=0;i<panel_impedance.size();++i) {
        const std::complex<double> z=*panel_impedance.data(i);
        if (!std::isfinite(z.real()) || !std::isfinite(z.imag()) || z.real()<0.)
            throw std::invalid_argument("panel impedance must be finite and passive");
        panel.push_back(make_cuDoubleComplex(z.real(),z.imag()));
    }
    if (panel.empty() && (!std::isfinite(impedance.real()) ||
                          !std::isfinite(impedance.imag()) || impedance.real()<0.))
        throw std::invalid_argument("uniform impedance must be finite and passive");
    std::unique_ptr<weak::CohomologyGeometry> loop;
    if (!loop_data.is_none()) {
        if (vertices.shape(0)>10000 || faces.shape(0)>20000)
            throw std::invalid_argument("GPU weak genus-1 retains its 10000-node and 20000-face limits");
        const auto parameters=loop_data.cast<py::dict>();
        const auto open_vertices=parameters["vertices"].cast<Array<double>>();
        const auto open_faces=parameters["triangles"].cast<Array<int64_t>>();
        const auto tree=parameters["parent"].cast<Array<int>>();
        const auto ring=parameters["ring"].cast<Array<double>>();
        const auto seam=parameters["seam"].cast<Array<int>>();
        require_columns(open_vertices,3,"open_vertices");
        require_columns(open_faces,3,"open_triangles");
        require_columns(ring,3,"carrier_ring");
        require_columns(seam,2,"seam");
        if (tree.ndim()!=1 || tree.size()!=open_vertices.shape(0) ||
            open_faces.shape(0)!=faces.shape(0))
            throw std::invalid_argument("invalid cohomology parent or face layout");
        loop=std::make_unique<weak::CohomologyGeometry>();
        loop->parent.assign(tree.data(),tree.data()+tree.size());
        for (py::ssize_t i=0;i<open_vertices.shape(0);++i)
            loop->vertices.push_back(vector(open_vertices.data(i,0)));
        for (py::ssize_t i=0;i<open_faces.shape(0);++i) {
            const auto* f=open_faces.data(i,0);
            loop->triangles.push_back({f[0],f[1],f[2]});
        }
        for (py::ssize_t i=0;i<ring.shape(0);++i)
            loop->ring.push_back(vector(ring.data(i,0)));
        for (py::ssize_t i=0;i<seam.shape(0);++i) {
            const auto* p=seam.data(i,0);
            loop->seam.push_back({p[0],p[1]});
        }
    }

    py::function table_provider;
    std::unique_ptr<weak::PanelMaterial> material;
    if (!esim_data.is_none()) {
        const auto settings=esim_data.cast<py::dict>();
        material=std::make_unique<weak::PanelMaterial>();
        material->max_iterations=settings["max_iterations"].cast<int>();
        material->relaxation=settings["relaxation"].cast<double>();
        material->tolerance=settings["tolerance"].cast<double>();
        table_provider=settings["prepare_table"].cast<py::function>();
        // The synchronous solve may copy this callback while the GIL is released.
        material->prepare_table=[&table_provider](double minimum,double maximum) {
            py::gil_scoped_acquire acquire;
            const auto payload=table_provider(minimum,maximum).cast<py::tuple>();
            if (payload.size()!=2) throw std::invalid_argument("ESIM provider must return fields and impedances");
            const auto fields=payload[0].cast<Array<double>>();
            const auto values=payload[1].cast<Array<std::complex<double>>>();
            if (fields.ndim()!=1 || values.ndim()!=1 || fields.size()!=values.size() || fields.size()==0)
                throw std::invalid_argument("ESIM provider returned inconsistent table arrays");
            weak::PanelMaterial::Table table;
            table.first.assign(fields.data(),fields.data()+fields.size());
            table.second.reserve(values.size());
            for (py::ssize_t i=0;i<values.size();++i) {
                const auto z=*values.data(i);
                table.second.push_back(make_cuDoubleComplex(z.real(),z.imag()));
            }
            return table;
        };
    }

    weak::Result out;
    {
        py::gil_scoped_release release;
        out=weak::solve_genus_zero(geometry,scalar,impedance,panel,loop.get(),material.get());
    }
    const double current_squared=scalar.port_current*scalar.port_current;
    const double omega=2.*RadConst::PI*scalar.frequency;
    const double dr=-omega*out.powers.dL_imag_numerator/current_squared;
    const double dr_power=2.*out.powers.workpiece_power/current_squared;
    py::dict result;
    result["workpiece_loss_W"]=out.powers.workpiece_power;
    result["conjugate_reaction_power_W"]=out.powers.conjugate_reaction_power;
    result["delta_L_nH"]=1e9*out.powers.dL_real_numerator/current_squared;
    result["delta_R_mOhm"]=1e3*dr;
    result["delta_R_power_mOhm"]=1e3*dr_power;
    result["delta_R_power_relative_difference"]=std::abs(dr-dr_power)/std::max(std::abs(dr_power),1e-30);
    result["coil_voltage_V"]=out.port_voltage;
    result["coil_proximity_iterations"]=out.coil.outer_iterations;
    result["coil_true_residual"]=out.coil.final_linear.relative_residual;
    result["bem_true_residual"]=out.has_loop ? out.loop.field.unscaled_relative_residual
                                             : out.body.bem.relative_residual;
    if (out.has_loop) {
        py::dict loop_result;
        loop_result["current_A"]=out.loop_current;
        loop_result["frozen_power_W"]=out.frozen_power_W;
        loop_result["frozen_field_square_area"]=out.frozen_field_square_area;
        loop_result["loop_elapsed_s"]=out.loop_elapsed_s;
        loop_result["theta_jump"]=out.loop.carrier_jump;
        loop_result["theta_jump_std"]=out.loop.carrier_jump_std;
        loop_result["reciprocal_work_error"]=out.loop.reciprocal_work_error;
        loop_result["faraday_relative_error"]=out.loop.faraday_error;
        result["loop"]=loop_result;
    }
    result["incident_projection_relative_error"]=out.body.incident_gradient_projection_error;
    result["projected_power_W"]=out.projected_power_W;
    py::array_t<double> heat(out.heat_W_per_m2.size()),field(out.field_amplitude.size());
    std::copy(out.heat_W_per_m2.begin(),out.heat_W_per_m2.end(),heat.mutable_data());
    std::copy(out.field_amplitude.begin(),out.field_amplitude.end(),field.mutable_data());
    result["surface_heat_W_per_m2"]=heat;
    result["surface_field_amplitude_A_per_m"]=field;
    if (material) {
        result["held_panel_impedance"]=out.held_impedance;
        result["panel_field_amplitude"]=out.panel_field_amplitude;
        result["esim_iteration_mismatch"]=out.material_iterations.iteration_mismatch;
    }
    py::dict timings;
    timings["workpiece_assembly_s"]=out.workpiece_assembly_s;
    timings["coil_assembly_s"]=out.coil_assembly_s;
    timings["coil_solve_s"]=out.coil_solve_s;
    timings["body_solve_and_post_s"]=out.body_solve_and_post_s;
    result["timings"]=timings;
    py::dict transfers;
    transfers["geometry_H2D_bytes"]=out.geometry_H2D_bytes;
    transfers["coefficient_H2D_bytes"]=0;
    transfers["coil_to_body_H2D_bytes"]=0;
    transfers["single_layer"]=ledger(out.single_layer);
    transfers["double_layer"]=ledger(out.double_layer);
    transfers["inductance"]=ledger(out.inductance);
    if (out.has_loop) transfers["loop_single_layer"]=ledger(out.loop_single_layer);
    transfers["heat_and_field_D2H_bytes"]=2*sizeof(double)*out.heat_W_per_m2.size();
    if (material) {
        transfers["esim_table_H2D_bytes"]=out.material_iterations.table_upload_bytes;
        transfers["esim_scalars_D2H_bytes"]=out.material_iterations.scalar_readback_bytes;
        transfers["esim_final_field_and_Z_D2H_bytes"]=
            out.panel_field_amplitude.size()*(sizeof(double)+sizeof(cuDoubleComplex));
    }
    result["transfer_ledger"]=transfers;
    return result;
}
} // namespace

PYBIND11_MODULE(_peec_bem_cuda,module) {
    py::class_<weak::Excitation>(module,"Excitation")
        .def(py::init<>())
        .def_readwrite("windings",&weak::Excitation::windings)
        .def_readwrite("perimeter_filaments",&weak::Excitation::perimeter_filaments)
        .def_readwrite("max_proximity_iterations",&weak::Excitation::max_proximity_iterations)
        .def_readwrite("port_current",&weak::Excitation::port_current)
        .def_readwrite("frequency",&weak::Excitation::frequency)
        .def_readwrite("conductivity",&weak::Excitation::conductivity)
        .def_readwrite("perimeter",&weak::Excitation::perimeter)
        .def_readwrite("internal_impedance",&weak::Excitation::internal_impedance)
        .def_readwrite("dc_resistance",&weak::Excitation::dc_resistance)
        .def_readwrite("proximity_tolerance",&weak::Excitation::proximity_tolerance)
        .def_readwrite("relaxation",&weak::Excitation::relaxation)
        .def_readwrite("workpiece_aca_tolerance",&weak::Excitation::workpiece_aca_tolerance)
        .def_readwrite("workpiece_linear_tolerance",&weak::Excitation::workpiece_linear_tolerance);
    module.def("solve_weak",&solve_weak_genus_zero,
        py::arg("vertices"),py::arg("faces"),py::arg("field_segments"),py::arg("field_winding"),
        py::arg("branch_geometry"),py::arg("cross_section"),py::arg("parent"),py::arg("filament"),
        py::arg("excitation"),py::arg("impedance"),py::arg("panel_impedance"),py::arg("loop_data")=py::none(),
        py::arg("esim_data")=py::none());
}
