#include "rad_beam_transfer_pybind.h"

#include "rad_beam_ngsolve.h"
#include "rad_beam_transfer.h"

#include "rad_nanobind_array.h"

#include <python_comp.hpp>
#include <nanobind/stl/string.h>
#include <nanobind/stl/vector.h>

#include <algorithm>
#include <cstdint>
#include <cstring>
#include <memory>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace py = nanobind;

namespace {

using F64Array = radia::ConstNumpyArray<double>;

radia::beam::GridFunctionMagneticInput GridFunctionMagneticInput(
        const std::string& value) {
    if (value == "magnetic_flux_density")
        return radia::beam::GridFunctionMagneticInput::MagneticFluxDensity;
    if (value == "hcurl_vector_potential")
        return radia::beam::GridFunctionMagneticInput::HCurlVectorPotential;
    throw std::invalid_argument(
        "field_representation must be 'magnetic_flux_density' or "
        "'hcurl_vector_potential'");
}

const char* GridFunctionMagneticInputName(
        radia::beam::GridFunctionMagneticInput value) {
    return value ==
        radia::beam::GridFunctionMagneticInput::HCurlVectorPotential
        ? "hcurl_vector_potential"
        : "magnetic_flux_density";
}

void RequireShape(const F64Array& buffer,
                  const std::vector<Py_ssize_t>& expected,
                  const char* name) {
    if (buffer.ndim() != static_cast<Py_ssize_t>(expected.size()))
        throw std::invalid_argument(std::string(name) +
                                    " has the wrong number of dimensions");
    for (Py_ssize_t axis = 0; axis < buffer.ndim(); ++axis) {
        if (buffer.shape(axis) != expected[static_cast<std::size_t>(axis)])
            throw std::invalid_argument(std::string(name) +
                                        " has the wrong shape");
    }
}

template <typename Value>
void CopyValue(Value& destination, const double* source) {
    std::copy(source, source + destination.values.size(),
              destination.values.begin());
}

std::vector<radia::beam::DynamicsSegment6> ReadSegments(
        const F64Array& lengths, const F64Array& a,
        const py::object& f2_object, const py::object& f3_object,
        const py::object& names_object) {
    const auto lengths_buffer = lengths;
    if (lengths_buffer.ndim() != 1 || lengths_buffer.shape(0) <= 0)
        throw std::invalid_argument("lengths must have shape (n_segment,)");
    const Py_ssize_t count = lengths_buffer.shape(0);
    const auto a_buffer = a;
    RequireShape(a_buffer, {count, 6, 6}, "A");

    F64Array f2;
    F64Array f3;
    const double* f2_data = nullptr;
    const double* f3_data = nullptr;
    if (!f2_object.is_none()) {
        f2 = radia::ContiguousNumpyInput<double>(f2_object);
        const auto buffer = f2;
        RequireShape(buffer, {count, 6, 6, 6}, "F2");
        f2_data = buffer.data();
    }
    if (!f3_object.is_none()) {
        f3 = radia::ContiguousNumpyInput<double>(f3_object);
        const auto buffer = f3;
        RequireShape(buffer, {count, 6, 6, 6, 6}, "F3");
        f3_data = buffer.data();
    }

    std::vector<std::string> names(static_cast<std::size_t>(count));
    if (!names_object.is_none()) {
        names = py::cast<std::vector<std::string>>(names_object);
        if (names.size() != static_cast<std::size_t>(count))
            throw std::invalid_argument(
                "names must contain one string per segment");
    }

    const double* length_data =
        lengths_buffer.data();
    const double* a_data = a_buffer.data();
    std::vector<radia::beam::DynamicsSegment6> segments(
        static_cast<std::size_t>(count));
    for (Py_ssize_t index = 0; index < count; ++index) {
        auto& segment = segments[static_cast<std::size_t>(index)];
        segment.length_m = length_data[index];
        segment.name = names[static_cast<std::size_t>(index)];
        CopyValue(segment.jet.a_per_m, a_data + index * 36);
        if (f2_data)
            CopyValue(segment.jet.f2_per_m, f2_data + index * 216);
        if (f3_data)
            CopyValue(segment.jet.f3_per_m, f3_data + index * 1296);
    }
    return segments;
}

template <typename Value>
ngcore::NumpyArray<double> ValueArray(const Value& value,
                               const std::vector<Py_ssize_t>& shape) {
    ngcore::NumpyArray<double> output(shape);
    if (output.size() != value.values.size())
        throw std::logic_error("beam output shape does not match value size");
    std::memcpy(output.mutable_data(), value.values.data(),
                value.values.size() * sizeof(double));
    return output;
}

template <typename Value, typename Selector>
ngcore::NumpyArray<double> StackValues(std::size_t count,
                                const std::vector<Py_ssize_t>& item_shape,
                                Selector selector) {
    std::vector<Py_ssize_t> shape;
    shape.reserve(item_shape.size() + 1);
    shape.push_back(static_cast<Py_ssize_t>(count));
    shape.insert(shape.end(), item_shape.begin(), item_shape.end());
    ngcore::NumpyArray<double> output(shape);
    double* destination = output.mutable_data();
    for (std::size_t index = 0; index < count; ++index) {
        const Value& value = selector(index);
        if (output.size() / count != value.values.size())
            throw std::logic_error("beam output shape does not match stacked value size");
        std::memcpy(destination + index * value.values.size(),
                    value.values.data(), value.values.size() * sizeof(double));
    }
    return output;
}

py::dict ReportDictionary(const radia::beam::VariationalReport6& report) {
    py::dict output;
    output["schema"] = "radia.beam.variational-map.result.v1";
    output["backend"] = "native-cpp";
    output["factorial_convention"] =
        "u_out = R*u + 1/2*T[u,u] + 1/6*U[u,u,u]";
    output["coordinate_order"] = py::make_tuple(
        "x", "px_over_p0", "y", "py_over_p0", "sigma", "delta");
    output["maximum_order"] = report.maximum_order;
    output["R"] = ValueArray(report.endpoint_map.r, {6, 6});
    output["T"] = ValueArray(report.endpoint_map.t, {6, 6, 6});
    output["U"] = ValueArray(report.endpoint_map.u, {6, 6, 6, 6});

    ngcore::NumpyArray<double> station_s(report.stations.size());
    for (std::size_t index = 0; index < report.stations.size(); ++index)
        station_s.mutable_data()[index] = report.stations[index].path_length_m;
    output["station_s_m"] = std::move(station_s);
    output["station_R"] = StackValues<radia::beam::Matrix6>(
        report.stations.size(), {6, 6},
        [&](std::size_t index) -> const radia::beam::Matrix6& {
            return report.stations[index].map_from_start.r;
        });
    output["station_T"] = StackValues<radia::beam::Tensor3Map6>(
        report.stations.size(), {6, 6, 6},
        [&](std::size_t index) -> const radia::beam::Tensor3Map6& {
            return report.stations[index].map_from_start.t;
        });
    output["station_U"] = StackValues<radia::beam::Tensor4Map6>(
        report.stations.size(), {6, 6, 6, 6},
        [&](std::size_t index) -> const radia::beam::Tensor4Map6& {
            return report.stations[index].map_from_start.u;
        });
    output["station_R_to_end"] = StackValues<radia::beam::Matrix6>(
        report.stations.size(), {6, 6},
        [&](std::size_t index) -> const radia::beam::Matrix6& {
            return report.stations[index].r_to_end;
        });

    py::list region_names;
    ngcore::NumpyArray<double> region_bounds(
        {static_cast<Py_ssize_t>(report.regions.size()),
         static_cast<Py_ssize_t>(2)});
    auto& bounds = region_bounds.mutable_unchecked<2>();
    for (std::size_t index = 0; index < report.regions.size(); ++index) {
        region_names.append(report.regions[index].name);
        bounds(static_cast<Py_ssize_t>(index), 0) =
            report.regions[index].s_begin_m;
        bounds(static_cast<Py_ssize_t>(index), 1) =
            report.regions[index].s_end_m;
    }
    output["region_names"] = std::move(region_names);
    output["region_bounds_m"] = std::move(region_bounds);
    output["region_T"] = StackValues<radia::beam::Tensor3Map6>(
        report.regions.size(), {6, 6, 6},
        [&](std::size_t index) -> const radia::beam::Tensor3Map6& {
            return report.regions[index].t_at_end;
        });
    output["region_U_direct"] = StackValues<radia::beam::Tensor4Map6>(
        report.regions.size(), {6, 6, 6, 6},
        [&](std::size_t index) -> const radia::beam::Tensor4Map6& {
            return report.regions[index].u_direct_at_end;
        });
    output["region_U_local_cascade"] =
        StackValues<radia::beam::Tensor4Map6>(
            report.regions.size(), {6, 6, 6, 6},
            [&](std::size_t index) -> const radia::beam::Tensor4Map6& {
                return report.regions[index].u_local_cascade_at_end;
            });

    ngcore::NumpyArray<std::int64_t> pair_indices(
        {static_cast<Py_ssize_t>(report.region_pairs.size()),
         static_cast<Py_ssize_t>(2)});
    auto& pairs = pair_indices.mutable_unchecked<2>();
    for (std::size_t index = 0; index < report.region_pairs.size(); ++index) {
        pairs(static_cast<Py_ssize_t>(index), 0) =
            static_cast<std::int64_t>(
                report.region_pairs[index].upstream_region);
        pairs(static_cast<Py_ssize_t>(index), 1) =
            static_cast<std::int64_t>(
                report.region_pairs[index].downstream_region);
    }
    output["pair_regions"] = std::move(pair_indices);
    output["pair_U_cascade"] = StackValues<radia::beam::Tensor4Map6>(
        report.region_pairs.size(), {6, 6, 6, 6},
        [&](std::size_t index) -> const radia::beam::Tensor4Map6& {
            return report.region_pairs[index].u_cascade_at_end;
        });

    py::dict diagnostics;
    diagnostics["integration_steps"] =
        report.diagnostics.integration_steps;
    diagnostics["R_composition_error"] =
        report.diagnostics.r_composition_error;
    diagnostics["T_reconstruction_error"] =
        report.diagnostics.t_reconstruction_error;
    diagnostics["U_reconstruction_error"] =
        report.diagnostics.u_reconstruction_error;
    diagnostics["T_symmetry_defect"] =
        report.diagnostics.t_input_symmetry_defect;
    diagnostics["U_symmetry_defect"] =
        report.diagnostics.u_input_symmetry_defect;
    output["diagnostics"] = std::move(diagnostics);
    return output;
}

std::vector<radia::beam::Vector3> Vector3Rows(
        const F64Array& values, Py_ssize_t count, const char* name) {
    const auto buffer = values;
    RequireShape(buffer, {count, 3}, name);
    const double* data = buffer.data();
    std::vector<radia::beam::Vector3> output(
        static_cast<std::size_t>(count));
    for (Py_ssize_t row = 0; row < count; ++row)
        for (Py_ssize_t component = 0; component < 3; ++component)
            output[static_cast<std::size_t>(row)][
                static_cast<std::size_t>(component)] =
                data[row * 3 + component];
    return output;
}

py::dict GridFunctionReportDictionary(
        const radia::beam::GridFunctionTransferReport6& report) {
    using radia::beam::kGridFunctionSampleCount;
    py::dict output = ReportDictionary(report.transfer);
    const bool linear_schema = report.multipole_order == 1 &&
        report.transfer.maximum_order == 1;
    output["schema"] = linear_schema
        ? "radia.beam.grid-function-linear-map.result.v1"
        : "radia.beam.grid-function-multipole-map.result.v1";
    output["backend"] = "native-cpp-ngsolve-gridfunction";
    output["field_source"] = "ngsolve.GridFunction";
    output["field_representation"] =
        GridFunctionMagneticInputName(report.magnetic_input);
    output["magnetic_evaluation"] = report.magnetic_input ==
            radia::beam::GridFunctionMagneticInput::HCurlVectorPotential
        ? "ngsolve-native-curl(A)"
        : "direct-B";
    output["grid_function_space_class"] =
        report.grid_function_space_class;
    output["grid_function_space_order"] =
        report.grid_function_space_order;
    output["linearization_order"] = report.multipole_order;
    output["magnetic_rigidity_t_m"] = report.magnetic_rigidity_t_m;
    output["sample_radius_m"] = report.sample_radius_m;
    output["fit_model"] =
        "nine-point transverse harmonic multipole expansion through order " +
        std::to_string(report.multipole_order);
    output["frame_convention"] = report.periodic_frame
        ? "right-handed periodic minimal-twist frame from Bishop/RMF "
          "holonomy correction"
        : "right-handed Bishop/RMF double reflection seeded by "
          "initial_horizontal";
    output["periodic_frame"] = report.periodic_frame;
    output["frame_holonomy_correction_rad"] =
        report.frame_holonomy_correction_rad;

    const Py_ssize_t count = static_cast<Py_ssize_t>(
        report.linearizations.size());
    ngcore::NumpyArray<double> positions(
        std::vector<Py_ssize_t>{count, 3});
    ngcore::NumpyArray<double> horizontal(
        std::vector<Py_ssize_t>{count, 3});
    ngcore::NumpyArray<double> vertical(
        std::vector<Py_ssize_t>{count, 3});
    ngcore::NumpyArray<double> tangent(
        std::vector<Py_ssize_t>{count, 3});
    ngcore::NumpyArray<double> center_field(
        std::vector<Py_ssize_t>{count, 3});
    ngcore::NumpyArray<double> fitted_center_field(
        std::vector<Py_ssize_t>{count, 3});
    ngcore::NumpyArray<double> gradients(
        std::vector<Py_ssize_t>{count, 3, 2});
    ngcore::NumpyArray<double> raw_positions(
        std::vector<Py_ssize_t>{count, static_cast<Py_ssize_t>(kGridFunctionSampleCount), 3});
    ngcore::NumpyArray<double> raw_fields(
        std::vector<Py_ssize_t>{count, static_cast<Py_ssize_t>(kGridFunctionSampleCount), 3});
    const auto width = static_cast<Py_ssize_t>(report.multipole_order + 1);
    auto field_taylor = radia::NumpyOutput<double>({count, 3, width, width});
    double* field_data = field_taylor.data();
    ngcore::NumpyArray<double> curvature(count);
    ngcore::NumpyArray<double> normal_gradient(count);
    ngcore::NumpyArray<double> skew_gradient(count);
    ngcore::NumpyArray<double> divergence(count);
    ngcore::NumpyArray<double> curl_mismatch(count);
    ngcore::NumpyArray<double> center_bias(count);
    ngcore::NumpyArray<double> rms_residual(count);
    ngcore::NumpyArray<double> maximum_residual(count);
    ngcore::NumpyArray<std::int64_t> fit_rank(count);
    ngcore::NumpyArray<double> vertical_force_residual(count);
    ngcore::NumpyArray<double> fit_condition(count);
    const Py_ssize_t multipole_columns = static_cast<Py_ssize_t>(
        report.multipole_order + 1);
    ngcore::NumpyArray<double> normal_multipoles(
        std::vector<Py_ssize_t>{count, multipole_columns});
    ngcore::NumpyArray<double> skew_multipoles(
        std::vector<Py_ssize_t>{count, multipole_columns});
    ngcore::NumpyArray<double> multipole_rms_residual(count);
    ngcore::NumpyArray<double> multipole_maximum_residual(count);
    ngcore::NumpyArray<std::int64_t> multipole_fit_rank(count);
    ngcore::NumpyArray<double> multipole_fit_condition(count);

    for (Py_ssize_t index = 0; index < count; ++index) {
        const auto& value = report.linearizations[
            static_cast<std::size_t>(index)];
        for (Py_ssize_t component = 0; component < 3; ++component) {
            positions.mutable_data()[index * 3 + component] =
                value.reference_position_m[component];
            horizontal.mutable_data()[index * 3 + component] =
                value.horizontal_axis[component];
            vertical.mutable_data()[index * 3 + component] =
                value.vertical_axis[component];
            tangent.mutable_data()[index * 3 + component] =
                value.tangent_axis[component];
            center_field.mutable_data()[index * 3 + component] =
                value.center_field_local_t[component];
            fitted_center_field.mutable_data()[index * 3 + component] =
                value.fitted_center_field_local_t[component];
            for (Py_ssize_t derivative = 0; derivative < 2; ++derivative)
                gradients.mutable_data()[
                    (index * 3 + component) * 2 + derivative] =
                    value.field_gradient_local_t_per_m[
                        component * 2 + derivative];
        }
        for (Py_ssize_t sample = 0; sample < static_cast<Py_ssize_t>(kGridFunctionSampleCount); ++sample)
            for (Py_ssize_t component = 0; component < 3; ++component) {
                raw_positions.mutable_data()[
                    (index * kGridFunctionSampleCount + sample) * 3 + component] =
                    value.sample_positions_m[sample * 3 + component];
                raw_fields.mutable_data()[
                    (index * kGridFunctionSampleCount + sample) * 3 + component] =
                    value.sample_fields_local_t[sample * 3 + component];
            }
        curvature.mutable_data()[index] = value.curvature_per_m;
        vertical_force_residual.mutable_data()[index] =
            value.reference_vertical_force_residual_per_m;
        normal_gradient.mutable_data()[index] =
            value.normal_gradient_per_m2;
        skew_gradient.mutable_data()[index] = value.skew_gradient_per_m2;
        divergence.mutable_data()[index] =
            value.transverse_divergence_t_per_m;
        curl_mismatch.mutable_data()[index] =
            value.transverse_curl_mismatch_t_per_m;
        center_bias.mutable_data()[index] = value.center_fit_bias_t;
        rms_residual.mutable_data()[index] = value.rms_fit_residual_t;
        maximum_residual.mutable_data()[index] =
            value.maximum_fit_residual_t;
        for (const auto* component : {&value.field.bx, &value.field.by, &value.field.bs})
            for (Py_ssize_t x = 0; x < width; ++x)
                for (Py_ssize_t y = 0; y < width; ++y)
                    *field_data++ = (*component)[x][y];
        fit_rank.mutable_data()[index] = static_cast<std::int64_t>(
            value.fit_rank);
        fit_condition.mutable_data()[index] =
            value.scaled_design_condition;
        for (Py_ssize_t order = 0; order < multipole_columns; ++order) {
            normal_multipoles.mutable_data()[
                index * multipole_columns + order] =
                value.multipoles.normal_t_per_m_power[
                    static_cast<std::size_t>(order)];
            skew_multipoles.mutable_data()[
                index * multipole_columns + order] =
                value.multipoles.skew_t_per_m_power[
                    static_cast<std::size_t>(order)];
        }
        multipole_rms_residual.mutable_data()[index] =
            value.multipole_rms_fit_residual_t;
        multipole_maximum_residual.mutable_data()[index] =
            value.multipole_maximum_fit_residual_t;
        multipole_fit_rank.mutable_data()[index] =
            static_cast<std::int64_t>(value.multipole_fit_rank);
        multipole_fit_condition.mutable_data()[index] =
            value.multipole_scaled_design_condition;
    }
    output["reference_positions_m"] = std::move(positions);
    output["frame_horizontal"] = std::move(horizontal);
    output["frame_vertical"] = std::move(vertical);
    output["frame_tangent"] = std::move(tangent);
    output["center_field_local_t"] = std::move(center_field);
    output["fitted_center_field_local_t"] =
        std::move(fitted_center_field);
    output["field_gradient_local_t_per_m"] = std::move(gradients);
    output["field_sample_positions_m"] = std::move(raw_positions);
    output["field_samples_local_t"] = std::move(raw_fields);
    output["curvature_per_m"] = std::move(curvature);
    output["reference_vertical_force_residual_per_m"] =
        std::move(vertical_force_residual);
    output["normal_gradient_per_m2"] = std::move(normal_gradient);
    output["skew_gradient_per_m2"] = std::move(skew_gradient);
    output["transverse_divergence_t_per_m"] = std::move(divergence);
    output["transverse_curl_mismatch_t_per_m"] =
        std::move(curl_mismatch);
    output["center_fit_bias_t"] = std::move(center_bias);
    output["rms_fit_residual_t"] = std::move(rms_residual);
    output["maximum_fit_residual_t"] = std::move(maximum_residual);
    output["field_taylor_t_per_m_power"] = std::move(field_taylor);
    output["fit_rank"] = std::move(fit_rank);
    output["scaled_design_condition"] = std::move(fit_condition);
    output["multipole_normal_t_per_m_power"] =
        std::move(normal_multipoles);
    output["multipole_skew_t_per_m_power"] =
        std::move(skew_multipoles);
    output["multipole_rms_fit_residual_t"] =
        std::move(multipole_rms_residual);
    output["multipole_maximum_fit_residual_t"] =
        std::move(multipole_maximum_residual);
    output["multipole_fit_rank"] = std::move(multipole_fit_rank);
    output["multipole_scaled_design_condition"] =
        std::move(multipole_fit_condition);
    output["local_A_per_m"] = StackValues<radia::beam::Matrix6>(
        report.linearizations.size(), {6, 6},
        [&](std::size_t index) -> const radia::beam::Matrix6& {
            return report.linearizations[index].a_per_m;
        });
    output["local_F2_per_m"] =
        StackValues<radia::beam::Tensor3Map6>(
            report.linearizations.size(), {6, 6, 6},
            [&](std::size_t index)
                -> const radia::beam::Tensor3Map6& {
                return report.linearizations[index]
                    .dynamics_jet.f2_per_m;
            });
    output["local_F3_per_m"] =
        StackValues<radia::beam::Tensor4Map6>(
            report.linearizations.size(), {6, 6, 6, 6},
            [&](std::size_t index)
                -> const radia::beam::Tensor4Map6& {
                return report.linearizations[index]
                    .dynamics_jet.f3_per_m;
            });
    return output;
}

}  // namespace

void ExportBeamTransfer(py::module_& module) {
    py::class_<radia::beam::NGSolveGridFunctionField,
               radia::beam::Field>(
        module, "BeamNGSolveGridFunctionField")
        .def(py::new_([](
                std::shared_ptr<ngcomp::GridFunction> field,
                const std::string& field_representation) {
            if (!field) throw py::type_error("grid_function must be a GridFunction");
            return std::make_shared<
                radia::beam::NGSolveGridFunctionField>(
                    std::move(field),
                    GridFunctionMagneticInput(field_representation));
        }), py::arg("grid_function"),
            py::arg("field_representation") = "hcurl_vector_potential");

    module.def(
        "_beam_canonical_hamiltonian_jet",
        [](py::object coefficients_input, double magnetic_rigidity_t_m,
           double curvature_sign,
           double reference_beta, py::object reference_curvature) {
            const auto coefficients = radia::ContiguousNumpyInput<double>(coefficients_input);
            const auto buffer = coefficients;
            if (buffer.ndim() != 1 ||
                (buffer.shape(0) != 7 && buffer.shape(0) != 9))
                throw std::invalid_argument(
                    "coefficients must have shape (7,) or (9,)");
            const double* values = buffer.data();
            radia::beam::TransverseMagneticMultipoleExpansion expansion;
            expansion.order = buffer.shape(0) == 9 ? 4 : 3;
            expansion.normal_t_per_m_power = {
                values[0], values[1], values[3], values[5],
                buffer.shape(0) == 9 ? values[7] : 0.0};
            expansion.skew_t_per_m_power = {
                0.0, values[2], values[4], values[6],
                buffer.shape(0) == 9 ? values[8] : 0.0};
            std::optional<double> reference_curvature_per_m;
            if (!reference_curvature.is_none())
                reference_curvature_per_m =
                    py::cast<double>(reference_curvature);
            const auto result =
                radia::beam::BuildCanonicalBodyHamiltonianJet(
                    expansion, magnetic_rigidity_t_m, curvature_sign,
                    reference_beta,
                    reference_curvature_per_m);
            py::dict output;
            output["schema"] =
                "radia.beam.canonical-hamiltonian-jet.result.v1";
            output["backend"] = "native-cpp";
            output["coordinate_order"] = py::make_tuple(
                "x", "px_over_p0", "y", "py_over_p0", "ell", "delta");
            output["poisson_pair_signs"] = py::make_tuple(1, 1, -1);
            output["reference_beta"] = result.reference_beta;
            output["reference_curvature_per_m"] =
                result.reference_curvature_per_m;
            output["field_curvature_per_m"] =
                result.field_curvature_per_m;
            output["H2_per_m"] = ValueArray(result.h2_per_m, {6, 6});
            output["H3_per_m"] =
                ValueArray(result.h3_per_m, {6, 6, 6});
            output["H4_per_m"] =
                ValueArray(result.h4_per_m, {6, 6, 6, 6});
            output["H5_per_m"] =
                ValueArray(result.h5_per_m, {6, 6, 6, 6, 6});
            output["A_per_m"] =
                ValueArray(result.dynamics.a_per_m, {6, 6});
            output["F2_per_m"] =
                ValueArray(result.dynamics.f2_per_m, {6, 6, 6});
            output["F3_per_m"] = ValueArray(
                result.dynamics.f3_per_m, {6, 6, 6, 6});
            output["F4_per_m"] = ValueArray(
                result.dynamics.f4_per_m, {6, 6, 6, 6, 6});
            return output;
        },
        py::arg("coefficients"), py::arg("magnetic_rigidity_t_m"),
        py::arg("curvature_sign") = 1.0,
        py::arg("reference_beta") = 1.0,
        py::arg("reference_curvature_per_m").none() = py::none(),
        R"pbdoc(
Build the native fifth-degree canonical body-multipole Hamiltonian jet.

Seven coefficients stop at octupole; nine add normal/skew decapole.  The
result contains symmetric H2/H3/H4/H5 tensors and J*H dynamics A/F2/F3/F4.
curvature_sign is the charge sign of every harmonic.  When
reference_curvature_per_m is supplied, h(s) is independent of the dipole
field curvature q*B0/(B rho); omitting it retains the legacy equality.
)pbdoc");

    module.def(
        "_beam_variational_map",
        [](py::object lengths_input, py::object a_input, py::object f2, py::object f3,
           py::object names, unsigned maximum_order, double maximum_step_m,
           std::size_t maximum_steps, std::size_t maximum_region_pairs,
           double input_symmetry_tolerance) {
            const auto lengths = radia::ContiguousNumpyInput<double>(lengths_input);
            const auto a = radia::ContiguousNumpyInput<double>(a_input);
            auto segments = ReadSegments(lengths, a, f2, f3, names);
            radia::beam::VariationalOptions options;
            options.maximum_order = maximum_order;
            options.maximum_step_m = maximum_step_m;
            options.maximum_steps = maximum_steps;
            options.maximum_region_pairs = maximum_region_pairs;
            options.input_symmetry_tolerance = input_symmetry_tolerance;
            radia::beam::VariationalReport6 report;
            {
                py::gil_scoped_release release;
                report = radia::beam::PropagateVariationalMap(
                    segments, options);
            }
            return ReportDictionary(report);
        },
        py::arg("lengths_m"), py::arg("A_per_m"),
        py::arg("F2_per_m").none() = py::none(),
        py::arg("F3_per_m").none() = py::none(),
        py::arg("names").none() = py::none(), py::arg("maximum_order") = 3,
        py::arg("maximum_step_m") = 1.0e-3,
        py::arg("maximum_steps") = 1000000,
        py::arg("maximum_region_pairs") = 100000,
        py::arg("input_symmetry_tolerance") = 1.0e-12,
        R"pbdoc(
Propagate a canonical six-dimensional Taylor map through constant jet regions.

The native C++ kernel integrates R/T/U through third order and returns
region-resolved T, direct/local U, and ordered upstream-to-downstream U
cascade attribution. Arrays are C-order with shapes (n,6,6), (n,6,6,6),
and (n,6,6,6,6). The map convention is
u_out = R*u + 1/2*T[u,u] + 1/6*U[u,u,u].
)pbdoc");

    module.def(
        "_beam_grid_function_linear_map",
        [](py::object field_object, py::object lengths_input,
           py::object reference_positions_input, py::object reference_tangents_input,
           double magnetic_rigidity_t_m, py::object initial_horizontal_input,
           double sample_radius_m, py::object names_object,
           double curvature_sign, bool periodic_frame,
           double maximum_step_m, std::size_t maximum_steps,
           const std::string& field_representation) {
            const auto lengths = radia::ContiguousNumpyInput<double>(lengths_input);
            const auto reference_positions = radia::ContiguousNumpyInput<double>(reference_positions_input);
            const auto reference_tangents = radia::ContiguousNumpyInput<double>(reference_tangents_input);
            const auto initial_horizontal = radia::ContiguousNumpyInput<double>(initial_horizontal_input);
            const auto lengths_buffer = lengths;
            if (lengths_buffer.ndim() != 1 || lengths_buffer.shape(0) <= 0)
                throw std::invalid_argument(
                    "lengths_m must have shape (n_segment,)");
            const Py_ssize_t count = lengths_buffer.shape(0);
            const double* length_data = lengths_buffer.data();
            std::vector<double> segment_lengths(
                length_data, length_data + count);
            auto positions = Vector3Rows(
                reference_positions, count, "reference_positions_m");
            auto tangents = Vector3Rows(
                reference_tangents, count, "reference_tangents");
            const auto horizontal_buffer = initial_horizontal;
            RequireShape(horizontal_buffer, {3}, "initial_horizontal");
            const double* horizontal_data = horizontal_buffer.data();

            std::vector<std::string> names;
            if (!names_object.is_none()) {
                names = py::cast<std::vector<std::string>>(names_object);
                if (names.size() != static_cast<std::size_t>(count))
                    throw std::invalid_argument(
                        "names must contain one string per segment");
            }
            std::shared_ptr<ngcomp::GridFunction> field;
            if (!py::try_cast(field_object, field, false) || !field)
                throw py::type_error("field must be a GridFunction");
            radia::beam::GridFunctionLinearizationOptions options;
            options.magnetic_rigidity_t_m = magnetic_rigidity_t_m;
            options.sample_radius_m = sample_radius_m;
            std::copy(horizontal_data, horizontal_data + 3,
                      options.initial_horizontal.begin());
            options.curvature_sign = curvature_sign;
            options.periodic_frame = periodic_frame;
            options.maximum_step_m = maximum_step_m;
            options.maximum_steps = maximum_steps;
            options.magnetic_input =
                GridFunctionMagneticInput(field_representation);

            radia::beam::GridFunctionTransferReport6 report;
            {
                py::gil_scoped_release release;
                report = radia::beam::PropagateGridFunctionLinearMap(
                    field, segment_lengths, positions, tangents, names,
                    options);
            }
            return GridFunctionReportDictionary(report);
        },
        py::arg("field"), py::arg("lengths_m"),
        py::arg("reference_positions_m"),
        py::arg("reference_tangents"),
        py::arg("magnetic_rigidity_t_m"),
        py::arg("initial_horizontal"),
        py::arg("sample_radius_m") = 1.0e-3,
        py::arg("names").none() = py::none(),
        py::arg("curvature_sign") = 1.0,
        py::arg("periodic_frame") = false,
        py::arg("maximum_step_m") = 1.0e-3,
        py::arg("maximum_steps") = 1000000,
        py::arg("field_representation") = "hcurl_vector_potential",
        R"pbdoc(
Build a first-order transfer map by evaluating an NGSolve GridFunction directly.

The C++ adapter samples nine transverse points at each reference station via
NGSolve's mapped GridFunction evaluation. It reports the local field fit,
normal/skew quadrupole profiles, residual diagnostics, and the accumulated
six-dimensional R map without constructing a regular-grid field map.
)pbdoc");

    module.def(
        "_beam_grid_function_multipole_map",
        [](py::object field_object, py::object lengths_input,
           py::object reference_positions_input, py::object reference_tangents_input,
           double magnetic_rigidity_t_m, py::object initial_horizontal_input,
           double sample_radius_m, py::object names_object,
           double curvature_sign,
           unsigned multipole_order, unsigned maximum_map_order,
           bool periodic_frame, double maximum_step_m,
           std::size_t maximum_steps,
           const std::string& field_representation) {
            const auto lengths = radia::ContiguousNumpyInput<double>(lengths_input);
            const auto reference_positions = radia::ContiguousNumpyInput<double>(reference_positions_input);
            const auto reference_tangents = radia::ContiguousNumpyInput<double>(reference_tangents_input);
            const auto initial_horizontal = radia::ContiguousNumpyInput<double>(initial_horizontal_input);
            const auto lengths_buffer = lengths;
            if (lengths_buffer.ndim() != 1 || lengths_buffer.shape(0) <= 0)
                throw std::invalid_argument(
                    "lengths_m must have shape (n_segment,)");
            const Py_ssize_t count = lengths_buffer.shape(0);
            const double* length_data = lengths_buffer.data();
            std::vector<double> segment_lengths(
                length_data, length_data + count);
            auto positions = Vector3Rows(
                reference_positions, count, "reference_positions_m");
            auto tangents = Vector3Rows(
                reference_tangents, count, "reference_tangents");
            const auto horizontal_buffer = initial_horizontal;
            RequireShape(horizontal_buffer, {3}, "initial_horizontal");
            const double* horizontal_data = horizontal_buffer.data();
            std::vector<std::string> names;
            if (!names_object.is_none()) {
                names = py::cast<std::vector<std::string>>(names_object);
                if (names.size() != static_cast<std::size_t>(count))
                    throw std::invalid_argument(
                        "names must contain one string per segment");
            }
            std::shared_ptr<ngcomp::GridFunction> field;
            if (!py::try_cast(field_object, field, false) || !field)
                throw py::type_error("field must be a GridFunction");
            radia::beam::GridFunctionLinearizationOptions options;
            options.magnetic_rigidity_t_m = magnetic_rigidity_t_m;
            options.sample_radius_m = sample_radius_m;
            std::copy(horizontal_data, horizontal_data + 3,
                      options.initial_horizontal.begin());
            options.curvature_sign = curvature_sign;
            options.multipole_order = multipole_order;
            options.maximum_map_order = maximum_map_order;
            options.periodic_frame = periodic_frame;
            options.maximum_step_m = maximum_step_m;
            options.maximum_steps = maximum_steps;
            options.magnetic_input =
                GridFunctionMagneticInput(field_representation);

            radia::beam::GridFunctionTransferReport6 report;
            {
                py::gil_scoped_release release;
                report = radia::beam::PropagateGridFunctionMultipoleMap(
                    field, segment_lengths, positions, tangents, names,
                    options);
            }
            return GridFunctionReportDictionary(report);
        },
        py::arg("field"), py::arg("lengths_m"),
        py::arg("reference_positions_m"),
        py::arg("reference_tangents"),
        py::arg("magnetic_rigidity_t_m"),
        py::arg("initial_horizontal"),
        py::arg("sample_radius_m") = 1.0e-3,
        py::arg("names").none() = py::none(),
        py::arg("curvature_sign") = 1.0,
        py::arg("multipole_order") = 3,
        py::arg("maximum_map_order") = 3,
        py::arg("periodic_frame") = false,
        py::arg("maximum_step_m") = 1.0e-3,
        py::arg("maximum_steps") = 1000000,
        py::arg("field_representation") = "hcurl_vector_potential",
        R"pbdoc(
Fit a moving-frame transverse multipole expansion from an NGSolve field.

The adapter fits the transverse gradient field and longitudinal field on a
25-point grid, then propagates exact canonical A/F2/F3 jets to obtain
R/T/U with region-resolved nonlinear attribution. Canonical py includes Ay.
)pbdoc");
}
