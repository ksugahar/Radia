#include <chrono>
#include <future>
#include <limits>
#include <iomanip>
#include <sstream>
#ifdef _WIN32
// The SDK's nanobind headers mark inline exception types for export.
// Keep those definitions local to this consumer and restore NB_EXPORT
// before NB_MODULE emits the Python initialization symbol.
#include <nanobind/nb_defs.h>
#pragma push_macro("NB_EXPORT")
#undef NB_EXPORT
#define NB_EXPORT
#include <nanobind/nanobind.h>
#pragma pop_macro("NB_EXPORT")
#else
#include <nanobind/nanobind.h>
#endif
#include <comp.hpp>
#include <nanobind/stl/complex.h>
#include <nanobind/stl/vector.h>
#include <nanobind/stl/shared_ptr.h>
#include <nanobind/stl/array.h>
#include <hddm/solver.hpp>
#ifdef _WIN32
#include <windows.h>
#include <psapi.h>
#undef GetClassName
#endif

namespace {
using namespace ngcomp;

std::vector<Complex> ElementMatrices(const BilinearForm& form, int first, int end)
{
    const auto space = form.GetFESpace();
    if (!space || !space->IsComplex() ||
        !dynamic_cast<const HCurlHighOrderFESpace*>(space.get()))
        throw std::invalid_argument("Expected a complex HCurl BilinearForm");
    if (form.GetFESpace2() || form.UsesEliminateInternal() || form.NonAssemble() ||
        form.NumIntegrators() == 0 || form.GetSpecialElements().Size() != 0)
        throw std::invalid_argument("Expected a volume form with element matrices and no static condensation");

    const auto mesh = space->GetMeshAccess();
    if (first < 0 || first > end || end > mesh->GetNE(VOL))
        throw std::out_of_range("Volume element index out of range");

    for (const auto& integrator : form.Integrators())
        if (integrator->VB() != VOL || integrator->SkeletonForm())
            throw std::invalid_argument("Expected volume integrators without skeleton terms");
    std::vector<size_t> offsets{0};
    Array<DofId> numbers;
    for (int index = first; index < end; ++index) {
        space->GetDofNrs(ElementId(VOL, index), numbers);
        offsets.push_back(offsets.back() + numbers.Size() * numbers.Size());
    }
    std::vector<Complex> values(offsets.back());
    std::vector<std::unique_ptr<LocalHeap>> heaps;
    for (int i = 0; i < ngcore::TaskManager::GetNumThreads(); ++i)
        heaps.push_back(std::make_unique<LocalHeap>(8 * 1024 * 1024, "HDDM element matrix"));
    ngcore::ParallelFor(size_t(end - first), [&](size_t i) {
        const int index = first + int(i);
        auto& heap = *heaps.at(ngcore::TaskManager::GetThreadId());
        HeapReset element_reset(heap);
        const ElementId element(VOL, index);
        const auto& fe = space->GetFE(element, heap);
        const auto& transformation = mesh->GetTrafo(element, heap);
        const auto width = fe.GetNDof();
        const auto offset = offsets[i];
        if (size_t(width) * width != offsets[i + 1] - offset)
            throw ngcore::Exception("Expected element DOF count to match finite element width");
        FlatMatrix<Complex> matrix(width, width, values.data() + offset);
        FlatMatrix<Complex> contribution(width, width, heap);
        for (const auto& integrator : form.Integrators()) {
            if (!integrator->DefinedOn(mesh->GetElIndex(element)) ||
                !integrator->DefinedOnElement(index))
                continue;
            HeapReset reset(heap);
            contribution = 0.0;
            integrator->CalcElementMatrix(fe, transformation, contribution, heap);
            matrix += contribution;
        }
        space->TransformMat(element, matrix, TRANSFORM_MAT_LEFT_RIGHT);
    });
    return values;
}
#include "bridge.inc"
}

NB_MODULE(hddm, module)
{
    namespace nb = nanobind;
    nb::class_<HDDM>(module, "HDDM",
        "Experimental HDDM solver for complex HCurl forms in SI units. "
        "Tolerance is the relative true residual norm(f - K x) / norm(f) on free unknowns. "
        "For an unassembled form, the element matrices computed at construction define the system.")
        .def(nb::init<const ngcomp::BilinearForm&, double, int>(),
             nb::arg("Form"), nb::arg("Tolerance") = 1e-8,
             nb::arg("EdgesPerSubdomain") = 1000)
        .def("Solve", &HDDM::Solve)
        .def_prop_ro("Report", &HDDM::Report,
            "JSON-compatible status, residual, phase times, memory in bytes, mesh and partition "
            "sizes, threads, source divergence and versions.")
        .def_prop_ro("Iterations", &HDDM::Iterations)
        .def_prop_ro("SourceDivergence", &HDDM::SourceDivergence,
            "None when not measured: no Solve yet, a refused RHS or no vertex to check.")
        .def_prop_ro("TrueResidual", &HDDM::TrueResidual,
            "None when the last Solve gave no solution.");
    module.attr("__version__") = HDDM::Version;
}
