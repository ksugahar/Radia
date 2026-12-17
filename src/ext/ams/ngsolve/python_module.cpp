/* This Source Code Form is subject to the terms of the Mozilla Public
 * License, v. 2.0. If a copy of the MPL was not distributed with this
 * file, You can obtain one at http://mozilla.org/MPL/2.0/. */

/**
 * @file python_module.cpp
 * @brief pybind11 module for Radia AMS NGSolve integration
 *
 * Built into the radia wheel as `radia/ams.pyd` via the
 * top-level Radia CMake target `add_ngsolve_python_module(ams ...)`.
 * Usage: `import radia.ams as ams`
 *
 * (`import radia` first to register the NGSolve / MKL DLL search paths
 * on Windows; otherwise the .pyd will fail to load.)
 */

#include <pybind11/pybind11.h>
#include <pybind11/stl.h>
#include "ams/ngsolve/ams_python_export.hpp"

namespace py = pybind11;

PYBIND11_MODULE(ams, m) {
    // Import NGSolve modules so pybind11 knows about BaseMatrix, BilinearForm, etc.
    py::module_::import("ngsolve.la");
    py::module_::import("ngsolve.comp");

    m.doc() = "Radia AMS iterative solvers and preconditioners for NGSolve\n\n"
              "Provides real and complex HCurl AMS,\n"
              "AMGPreconditioner, and CG/COCR/GMRES iterative solvers\n"
              "for use with NGSolve's sparse linear algebra.\n\n"
              "Based on JP-MARs/sparseSolv (https://github.com/JP-MARs/sparseSolv)";

    ngla::ExportAMSBindings(m);
}
