/* This Source Code Form is subject to the terms of the Mozilla Public
 * License, v. 2.0. If a copy of the MPL was not distributed with this
 * file, You can obtain one at http://mozilla.org/MPL/2.0/. */

/**
 * @file python_module.cpp
 * @brief nanobind module for Radia AMS NGSolve integration
 *
 * Built into the radia wheel as `radia/ams.pyd` via the
 * top-level Radia CMake target `add_ngsolve_python_module(ams ...)`.
 * Usage: `import radia.ams as ams`
 *
 * (`import radia` first to register the NGSolve / MKL DLL search paths
 * on Windows; otherwise the .pyd will fail to load.)
 */

#include <python_comp.hpp>
#include "ams/ngsolve/ams_python_export.hpp"

#include "../../../lib/rad_nanobind_array.h"
#include "ams/ngsolve/piecewise_polynomial.hpp"
#include "ams/ngsolve/high_order_ams.hpp"

namespace py = nanobind;

namespace ngfem {
struct RadiaPolynomialOp {
    std::shared_ptr<const radia::PiecewisePolynomial> law;
    unsigned derivative;
    double operator()(double x) const { return law->Evaluate(x, derivative); }
    Complex operator()(Complex x) const { return (*this)(x.real()); }
    SIMD<double> operator()(SIMD<double> x) const { return law->EvaluateLanes(x, derivative); }
    SIMD<Complex> operator()(SIMD<Complex> x) const { return (*this)(x.real()); }
    template<class T> AutoDiff<1,T> operator()(AutoDiff<1,T> x) const {
        return law->EvaluateDiff(x, derivative);
    }
    template<class T> AutoDiffDiff<1,T> operator()(AutoDiffDiff<1,T> x) const {
        return law->EvaluateDiff2(x, derivative);
    }
};

template<> shared_ptr<CoefficientFunction>
cl_UnaryOpCF<RadiaPolynomialOp>::Diff(const CoefficientFunction* var,
                                      shared_ptr<CoefficientFunction> dir) const {
    if (this == var) return dir;
    return CWMult(UnaryOpCF(c1, RadiaPolynomialOp{lam.law, lam.derivative + 1},
                           "radia_polynomial_derivative"), c1->Diff(var, dir));
}
template<> shared_ptr<CoefficientFunction>
cl_UnaryOpCF<RadiaPolynomialOp>::DiffJacobi(const CoefficientFunction* var,
                                            T_DJC& cache) const {
    return BASE::DiffJacobi(var, cache);
}
}



NB_MODULE(ams, m) {
    // Import NGSolve modules to register BaseMatrix, BilinearForm, etc.
    py::module_::import_("ngsolve.la");
    py::module_::import_("ngsolve.comp");

    ngcore::NanobindModuleInit();

    m.doc() = "Radia AMS iterative solvers and preconditioners for NGSolve\n\n"
              "Provides real and complex HCurl AMS,\n"
              "AMGPreconditioner, and CG/COCR/GMRES iterative solvers\n"
              "for use with NGSolve's sparse linear algebra.\n\n"
              "Based on JP-MARs/sparseSolv (https://github.com/JP-MARs/sparseSolv)";

    ngla::ExportAMSBindings(m);
    using radia::high_order_ams::HighOrderAMS;
    py::class_<HighOrderAMS>(m, "HighOrderAMS",
        "Experimental solver for complex symmetric HCurl volume eddy-current forms "
        "of orders 1 through 3 on tetrahedra and prisms, with fixed sectorial material terms and finite scalar complex right-hand sides.")
        .def(py::init<const ngcomp::BilinearForm&, double, int>(),
             py::arg("Form"), py::arg("Tolerance") = 1e-8,
             py::arg("MaxIterations") = 1000)
        .def("Solve", &HighOrderAMS::Solve, py::arg("rhs"))
        .def_ro("Iterations", &HighOrderAMS::iterations)
        .def_ro("TrueResidual", &HighOrderAMS::true_residual)
        .def_prop_ro("Report", [](const HighOrderAMS& solver) {
            py::dict report;
            report["iterations"] = solver.iterations;
            report["true_residual"] = solver.true_residual;
            report["setup_seconds"] = solver.setup_seconds;
            report["solve_seconds"] = solver.solve_seconds;
            report["unknowns"] = solver.unknowns;
            report["patches"] = solver.patch_count;
            report["largest_patch"] = solver.largest_patch;
            report["stored_factor_entries"] = solver.stored_entries;
            report["growth"] = solver.growth;
            return report;
        });
    m.def("_PiecewisePolynomial", [](
        std::shared_ptr<ngfem::CoefficientFunction> x,
        radia::ConstNumpyArray<double> knots,
        radia::ConstNumpyArray<double> coefficients) {
        if (!x || x->Dimension() != 1 || x->Dimensions().Size() != 0 || x->IsComplex())
            throw py::value_error("expected a real scalar coefficient function");
        const auto breaks = radia::CheckedNumpyView<1>(knots);
        const auto rows = radia::CheckedNumpyView<2>(coefficients);
        if (!breaks.shape(0) || rows.shape(0) != breaks.shape(0) || !rows.shape(1))
            throw py::value_error("expected one nonempty coefficient row per breakpoint");
        std::vector<double> positions(knots.data(), knots.data() + breaks.shape(0));
        std::vector<std::vector<double>> pieces;
        pieces.reserve(rows.shape(0));
        const auto width = rows.shape(1);
        for (std::size_t i = 0; i < rows.shape(0); ++i) {
            const auto* first = coefficients.data() + i * width;
            pieces.emplace_back(first, first + width);
        }
        auto law = std::make_shared<radia::PiecewisePolynomial>(
            std::move(positions), std::move(pieces));
        return ngfem::UnaryOpCF(x, ngfem::RadiaPolynomialOp{law, 0}, "radia_polynomial");
    }, py::arg("x"), py::arg("knots").noconvert(), py::arg("coefficients").noconvert(),
    "Evaluate a real piecewise polynomial. Archiving this coefficient function is unsupported.");
}
