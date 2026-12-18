#include "rad_hdiv_reduced_material.h"
#include "rad_blas.h"

#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>

#include <cmath>
#include <limits>
#include <stdexcept>
#include <vector>

namespace py = pybind11;
namespace {

using RealArray = py::array_t<double, py::array::c_style>;
using IndexArray = py::array_t<std::size_t, py::array::c_style>;
using radia::hdiv::InverseMaterialLaw;

class MaterialLaw {
    RealArray knots, coefficients, integral_base;
    double cap, barrier, cap_field, initial;

public:
    explicit MaterialLaw(const py::dict& payload)
        : knots(payload["knots"].cast<RealArray>().attr("copy")().cast<RealArray>()),
          coefficients(payload["coefficients"].cast<RealArray>().attr("copy")().cast<RealArray>()),
          integral_base(payload["integral_base"].cast<RealArray>().attr("copy")().cast<RealArray>()),
          cap(payload["cap"].cast<double>()), barrier(payload["barrier_slope"].cast<double>()),
          cap_field(payload["last_field"].cast<double>()),
          initial(payload["initial_reluctivity"].cast<double>())
    {
        if (knots.ndim() != 1 || knots.size() < 2 || coefficients.ndim() != 1
            || coefficients.size() / 4 != knots.size() - 1 || coefficients.size() % 4
            || integral_base.ndim() != 1 || integral_base.size() != knots.size())
            throw std::invalid_argument("Invalid inverse material payload shape");
        if (*knots.data() != 0 || !(cap > 0 && cap <= knots.data()[knots.size() - 1])
            || !(barrier > 0 && initial > 0 && cap_field > 0)
            || !std::isfinite(barrier) || !std::isfinite(initial) || !std::isfinite(cap_field))
            throw std::invalid_argument("Invalid inverse material payload parameters");
        for (py::ssize_t i = 0; i < knots.size(); ++i)
            if (!std::isfinite(knots.data()[i]) || !std::isfinite(integral_base.data()[i])
                || (i > 0 && knots.data()[i] <= knots.data()[i - 1]))
                throw std::invalid_argument("Invalid inverse material knots or integrals");
        for (py::ssize_t i = 0; i < coefficients.size(); ++i)
            if (!std::isfinite(coefficients.data()[i]))
                throw std::invalid_argument("Nonfinite inverse material coefficient");
    }

    InverseMaterialLaw View() const {
        return {knots.data(), coefficients.data(), integral_base.data(),
                static_cast<std::size_t>(knots.size()), cap, barrier, cap_field, initial};
    }
};

void CheckFinite(const RealArray& array) {
    for (py::ssize_t i = 0; i < array.size(); ++i)
        if (!std::isfinite(array.data()[i]))
            throw std::invalid_argument("Nonfinite reduced material input");
}

}  // namespace

void BindHDivReducedMaterial(py::module_& module) {
    py::class_<MaterialLaw>(module, "_HDivInverseMaterialLaw")
        .def(py::init<const py::dict&>())
        .def("evaluate", [](const MaterialLaw& law, const RealArray& amplitudes) {
            const auto view = law.View();
            const auto size = amplitudes.size();
            RealArray output({size, py::ssize_t(4)});
            const auto* input = amplitudes.data();
            auto* result = output.mutable_data();
            {
                py::gil_scoped_release release;
                for (py::ssize_t i = 0; i < size; ++i) {
                    if (!std::isfinite(input[i]) || input[i] < 0)
                        throw std::invalid_argument("Material magnitude must be finite and nonnegative");
                    const auto point = view.Evaluate(input[i]);
                    result[4 * i] = point.field;
                    result[4 * i + 1] = point.secant;
                    result[4 * i + 2] = point.differential;
                    result[4 * i + 3] = point.energy;
                }
            }
            return output;
        }, py::arg("amplitudes").noconvert());

    module.def("_solve_hdiv_reduced_spd", [](const RealArray& matrix, const RealArray& rhs) {
        const auto rank = rhs.size();
        if (rhs.ndim() != 1 || rank == 0 || rank > std::numeric_limits<lapack_int>::max()
            || matrix.ndim() != 2 || matrix.shape(0) != rank || matrix.shape(1) != rank)
            throw std::invalid_argument("Invalid reduced Newton system dimensions");
        CheckFinite(matrix);
        CheckFinite(rhs);
        std::vector<double> factor(matrix.data(), matrix.data() + matrix.size());
        RealArray step(rank);
        std::copy_n(rhs.data(), rank, step.mutable_data());
        const auto n = static_cast<lapack_int>(rank);
        const auto info = LAPACKE_dposv(LAPACK_ROW_MAJOR, 'L', n, 1,
                                        factor.data(), n, step.mutable_data(), 1);
        if (info > 0)
            throw std::runtime_error("Reduced Newton tangent is not positive definite");
        if (info < 0)
            throw std::runtime_error("Reduced Newton Cholesky solve failed");
        return step;
    }, py::arg("matrix").noconvert(), py::arg("rhs").noconvert());

    module.def("_assemble_hdiv_reduced_material",
        [](const RealArray& basis, const RealArray& coordinates, const RealArray& weights,
           const IndexArray& regions, const py::list& material_laws, bool with_tangent) {
            if (basis.ndim() != 3 || basis.shape(1) != 3 || coordinates.ndim() != 1
                || coordinates.size() == 0 || basis.shape(2) != coordinates.size()
                || weights.ndim() != 1 || regions.ndim() != 1
                || weights.size() != basis.shape(0) || regions.size() != basis.shape(0))
                throw std::invalid_argument("Invalid reduced material shapes");
            const py::tuple owned_laws(material_laws);
            std::vector<InverseMaterialLaw> laws;
            for (const auto& item : owned_laws)
                laws.push_back(item.cast<const MaterialLaw&>().View());
            CheckFinite(basis);
            CheckFinite(coordinates);
            CheckFinite(weights);
            for (py::ssize_t i = 0; i < weights.size(); ++i)
                if (regions.data()[i] >= laws.size())
                    throw std::invalid_argument("Invalid reduced material region");
            const auto rank = coordinates.size();
            RealArray residual(rank);
            RealArray tangent({with_tangent ? rank : 0, with_tangent ? rank : 0});
            std::fill_n(residual.mutable_data(), residual.size(), 0.);
            std::fill_n(tangent.mutable_data(), tangent.size(), 0.);
            const auto* basis_data = basis.data();
            const auto* coordinate_data = coordinates.data();
            const auto* weight_data = weights.data();
            const auto* region_data = regions.data();
            const auto points = weights.size();
            auto* residual_data = residual.mutable_data();
            auto* tangent_data = with_tangent ? tangent.mutable_data() : nullptr;
            double energy = 0;
            {
                py::gil_scoped_release release;
                radia::hdiv::AssembleReducedMaterial(
                    basis_data, coordinate_data, weight_data, region_data, laws.data(),
                    points, rank, energy, residual_data, tangent_data);
            }
            CheckFinite(residual);
            CheckFinite(tangent);
            if (!std::isfinite(energy))
                throw std::runtime_error("Nonfinite reduced material energy");
            return py::make_tuple(energy, residual, tangent);
        }, py::arg("basis").noconvert(), py::arg("coordinates").noconvert(),
        py::arg("weights").noconvert(), py::arg("regions").noconvert(),
        py::arg("material_laws"), py::arg("with_tangent"));
}
