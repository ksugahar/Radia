/* This Source Code Form is subject to the terms of the Mozilla Public
 * License, v. 2.0. If a copy of the MPL was not distributed with this
 * file, You can obtain one at http://mozilla.org/MPL/2.0/. */

#pragma once

#include <array>
#include <atomic>
#include <chrono>
#include <future>
#include <functional>
#include <limits>
#include <memory>
#include <mutex>
#include <string>
#include <typeinfo>

#include "high_order_patch.hpp"
#include "ams_wirebasket.hpp"
#include "ams_solvers.hpp"
#include <symbolicintegrator.hpp>

#ifdef _MSC_VER
#pragma float_control(precise, on, push)
#endif

namespace radia::high_order_ams {

class Cycle final : public BaseMatrix {
    std::shared_ptr<SparseMatrix<Complex>> matrix;
    std::shared_ptr<ComplexAMSPreconditioner> coarse;
    size_t edges;
    mutable AutoVector residual, coarse_rhs, correction;

public:
    SparsePatches patches;

    Cycle(std::shared_ptr<SparseMatrix<Complex>> a,
          std::shared_ptr<ComplexAMSPreconditioner> c, const FESpace& space)
        : matrix(std::move(a)), coarse(std::move(c)), edges(coarse->Width()),
          residual(matrix->CreateColVector()), coarse_rhs(coarse->CreateRowVector()),
          correction(coarse->CreateColVector()), patches(*matrix, space, true) {}

    VecFormat RowFormat() const override { return matrix->RowFormat(); }
    VecFormat ColFormat() const override { return matrix->ColFormat(); }
    bool IsComplex() const override { return true; }
    int VHeight() const override { return matrix->VHeight(); }
    int VWidth() const override { return matrix->VWidth(); }
    AutoVector CreateRowVector() const override { return matrix->CreateRowVector(); }
    AutoVector CreateColVector() const override { return matrix->CreateColVector(); }

    void Mult(const BaseVector& b, BaseVector& x) const override {
        x = 0.0;
        patches.Sweep(x, b, false);
        residual = b - (*matrix) * x;
        coarse_rhs = residual.Range(edges);
        correction = (*coarse) * coarse_rhs;
        x.Range(0, edges) += correction;
        patches.Sweep(x, b, true);
    }
};

class HighOrderAMS {
    using Clock = std::chrono::steady_clock;

    std::shared_ptr<const NGS_Object> owner;
    const BilinearForm& form;
    std::shared_ptr<SparseMatrix<Complex>> matrix;
    std::shared_ptr<BilinearForm> condensed;
    std::shared_ptr<BitArray> external_free;
    std::shared_ptr<BitArray> free;
    std::shared_ptr<Cycle> cycle;
    size_t form_stamp, mesh_stamp, space_stamp;
    double tolerance;
    int max_iterations;
    mutable std::mutex mutex;
    std::vector<std::function<bool()>> coefficients_unchanged;
    std::vector<Complex> matrix_entries;

    int curve_order = 0;
    std::array<std::vector<double>, 3> coordinates;
    std::vector<std::vector<double>> curved_points;

    template<class Work>
    static void InRanges(size_t size, Work&& work) {
        const size_t count = std::min(size, size_t(ngcore::TaskManager::GetNumThreads()));
        std::vector<std::exception_ptr> errors(count);
        std::atomic<size_t> next{0};
        ParallelJob([&](const TaskInfo&) {
            for (auto i = next.fetch_add(1); i < count; i = next.fetch_add(1)) {
                try {
                    work(i, size * i / count, size * (i + 1) / count);
                } catch (...) {
                    errors[i] = std::current_exception();
                }
            }
        });
        for (const auto& error : errors)
            if (error)
                std::rethrow_exception(error);
    }

    void CheckGeometry(MeshAccess& mesh, bool capture) {
        if (mesh.GetDeformation() || mesh.GetCurveOrder() != curve_order)
            throw std::invalid_argument("HighOrderAMS mesh geometry changed or has a deformation");
        for (auto& axis : coordinates)
            if (capture)
                axis.resize(mesh.GetNV());
        InRanges(mesh.GetNV(), [&](size_t, size_t begin, size_t end) {
            for (size_t i = begin; i < end; ++i) {
                const auto point = mesh.GetPoint<3>(i);
                for (size_t k = 0; k < coordinates.size(); ++k) {
                    if (capture)
                        coordinates[k][i] = point[k];
                    else if (coordinates[k][i] != point[k])
                        throw std::invalid_argument("HighOrderAMS mesh geometry changed");
                }
            }
        });
        if (curve_order <= 1)
            return;
        if (capture)
            curved_points.resize(mesh.GetNE());
        InRanges(mesh.GetNE(), [&](size_t, size_t begin, size_t end) {
            LocalHeap heap(1024 * 1024, "HighOrderAMS curved geometry");
            for (size_t i = begin; i < end; ++i) {
                HeapReset reset(heap);
                const ElementId element(VOL, i);
                const auto& trafo = mesh.GetTrafo(element, heap);
                const IntegrationRule rule(mesh.GetElType(element), 2 * curve_order + 2);
                auto& saved = curved_points[i];
                if (capture)
                    saved.resize(3 * rule.Size());
                size_t at = 0;
                for (const auto& ip : rule) {
                    HeapReset point_reset(heap);
                    const auto point = trafo(ip, heap).GetPoint();
                    for (double value : point) {
                        if (capture)
                            saved[at] = value;
                        else if (saved[at] != value)
                            throw std::invalid_argument("HighOrderAMS mesh geometry changed");
                        ++at;
                    }
                }
            }
        });
    }

    void CheckMatrix(bool capture) {
        const auto entries = matrix->AsVector().FV<Complex>();
        if (capture)
            matrix_entries.resize(entries.Size());
        InRanges(matrix->Height(), [&](size_t, size_t begin, size_t end) {
            const auto offsets = matrix->GetFirstArray();
            for (size_t i = begin; i < end; ++i) {
                const auto columns = matrix->GetRowIndices(i);
                const auto values = matrix->GetRowValues(i);
                for (size_t j = 0; j < values.Size(); ++j) {
                    const auto value = values(j);
                    auto& saved = matrix_entries[offsets[i] + j];
                    if (!capture) {
                        if (value != saved)
                            throw std::invalid_argument("Assembled matrix changed. Reconstruct HighOrderAMS.");
                        continue;
                    }
                    saved = value;
                    if (!std::isfinite(value.real()) || !std::isfinite(value.imag()))
                        throw std::invalid_argument("Expected a finite complex symmetric matrix");
                    const auto transpose = std::as_const(*matrix)(columns[j], i);
                    if (value != transpose &&
                        std::abs(value - transpose) > 1e-10 * std::max(std::abs(value), std::abs(transpose)))
                        throw std::invalid_argument("Expected a finite complex symmetric matrix");
                }
            }
        });
    }

    static double Seconds(Clock::time_point start) {
        return std::chrono::duration<double>(Clock::now() - start).count();
    }

    // Transform each contribution in NGSolve's basis before restricting to
    // Whitney DOFs. The absolute value applies to the imaginary coefficient,
    // not to signed off-diagonal matrix entries.
    static auto CoarseMatrix(const BilinearForm& form, const FESpace& space) {
        const auto mesh = space.GetMeshAccess();
        const size_t edges = mesh->GetNEdges();
        struct Triplets {
            Array<int> rows, columns;
            Array<double> values;
            int sign = 0;
        };
        std::vector<Triplets> chunks(ngcore::TaskManager::GetNumThreads());
        InRanges(mesh->GetNE(), [&](size_t chunk, size_t begin, size_t end) {
            auto& [rows, columns, values, seen_sign] = chunks[chunk];
            Array<DofId> numbers;
            LocalHeap heap(8 * 1024 * 1024, "HighOrderAMS coarse matrix");
            for (size_t i = begin; i < end; ++i) {
                const ElementId element(VOL, i);
                HeapReset reset(heap);
                const auto type = mesh->GetElType(element);
                if (type != ET_TET && type != ET_PRISM)
                    throw std::invalid_argument("HighOrderAMS supports tetrahedra and prisms");
                space.GetDofNrs(element, numbers);
                const auto& fe = space.GetFE(element, heap);
                const auto& trafo = mesh->GetTrafo(element, heap);
                const auto width = fe.GetNDof();
                if (numbers.Size() != size_t(width))
                    throw std::invalid_argument("Unexpected HCurl element numbering");
                FlatMatrix<Complex> contribution(width, width, heap);
                for (const auto& integrator : form.Integrators()) {
                    if (!integrator->DefinedOn(mesh->GetElIndex(element)) ||
                        !integrator->DefinedOnElement(element.Nr()))
                        continue;
                    HeapReset integral_reset(heap);
                    contribution = 0.0;
                    integrator->CalcElementMatrix(fe, trafo, contribution, heap);
                    space.TransformMat(element, contribution, TRANSFORM_MAT_LEFT_RIGHT);
                    long double imaginary_trace = 0;
                    for (int i = 0; i < width; ++i)
                        imaginary_trace += contribution(i, i).imag();
                    const int sign = imaginary_trace < 0 ? -1 : 1;
                    if (imaginary_trace != 0) {
                        if (seen_sign && sign != seen_sign)
                            throw std::invalid_argument("HighOrderAMS requires one sign for all imaginary material terms");
                        seen_sign = sign;
                    }
                    for (int i = 0; i < width; ++i) {
                        if (numbers[i] < 0 || size_t(numbers[i]) >= edges)
                            continue;
                        for (int j = 0; j < width; ++j) {
                            if (numbers[j] < 0 || size_t(numbers[j]) >= edges)
                                continue;
                            rows.Append(numbers[i]);
                            columns.Append(numbers[j]);
                            values.Append(contribution(i, j).real() + sign * contribution(i, j).imag());
                        }
                    }
                }
            }
        });
        Array<int> rows, columns;
        Array<double> values;
        int sign = 0;
        for (const auto& chunk : chunks) {
            if (sign && chunk.sign && sign != chunk.sign)
                throw std::invalid_argument("HighOrderAMS requires one sign for all imaginary material terms");
            if (chunk.sign)
                sign = chunk.sign;
            rows.Append(chunk.rows);
            columns.Append(chunk.columns);
            values.Append(chunk.values);
        }
        return SparseMatrix<double>::CreateFromCOO(rows, columns, values, edges, edges);
    }

public:
    int iterations = 0;
    double true_residual = std::numeric_limits<double>::quiet_NaN(), setup_seconds = 0, solve_seconds = 0;
    size_t unknowns = 0, patch_count = 0, largest_patch = 0, stored_entries = 0;
    double growth = 1;

    HighOrderAMS(const BilinearForm& input, double tol, int maxiter)
        : owner(input.shared_from_this()), form(input), tolerance(tol), max_iterations(maxiter) {
        const auto start = Clock::now();
        if (!std::isfinite(tol) || tol <= 0 || maxiter <= 0)
            throw std::invalid_argument("Expected positive finite Tolerance and positive MaxIterations");
        const auto space = form.GetFESpace();
        if (!space || typeid(*space) != typeid(HCurlHighOrderFESpace) || !space->IsComplex() ||
            space->GetOrder() < 1 || space->GetOrder() > 3)
            throw std::invalid_argument("Expected a plain complex HCurl space of order 1 through 3");
        if (form.GetFESpace2() || form.UsesEliminateInternal() || form.NonAssemble() ||
            !form.NumIntegrators() || form.GetSpecialElements().Size())
            throw std::invalid_argument("Expected an uncondensed volume bilinear form");
        for (const auto& integrator : form.Integrators()) {
            if (integrator->VB() != VOL || integrator->SkeletonForm())
                throw std::invalid_argument("HighOrderAMS supports volume integrators only");
            if (const auto symbolic = std::dynamic_pointer_cast<SymbolicBilinearFormIntegrator>(integrator)) {
                symbolic->GetIntegrandCF()->TraverseTree([&](CoefficientFunction& cf) {
                    if (auto* parameter = dynamic_cast<ParameterCoefficientFunction<double>*>(&cf)) {
                        const auto value = parameter->GetValue();
                        coefficients_unchanged.emplace_back([parameter, value] {
                            return parameter->GetValue() == value;
                        });
                    }
                    if (dynamic_cast<GridFunctionCoefficientFunction*>(&cf) ||
                        dynamic_cast<PlaceholderCoefficientFunction*>(&cf))
                        throw std::invalid_argument("HighOrderAMS requires fixed material coefficients");
                });
            }
        }
        if (!form.GetNLevels())
            throw std::invalid_argument("Assemble the form before constructing HighOrderAMS");
        matrix = std::dynamic_pointer_cast<SparseMatrix<Complex>>(form.GetMatrixPtr());
        if (!matrix || matrix->IsSymmetricStorage())
            throw std::invalid_argument("Assemble with symmetric=False to store the full complex matrix");
        const auto mesh = space->GetMeshAccess();
        const auto edges = mesh->GetNEdges();
        if (matrix->Height() != space->GetNDof() || matrix->Width() != matrix->Height() ||
            !edges || edges > matrix->Height())
            throw std::invalid_argument("Assembled matrix dimensions do not match the HCurl space");
        free = std::make_shared<BitArray>(*space->GetFreeDofs());
        Array<DofId> numbers;
        auto coarse_free = std::make_shared<BitArray>(edges);
        coarse_free->Clear();
        for (size_t e = 0; e < edges; ++e) {
            static_cast<const HCurlHighOrderFESpace&>(*space).GetEdgeDofNrs(int(e), numbers);
            if (!numbers.Size() || numbers[0] != int(e))
                throw std::invalid_argument("Expected standard Whitney edge numbering");
            if (free->Test(e))
                coarse_free->SetBit(e);
        }
        CheckMatrix(true);
        curve_order = mesh->GetCurveOrder();
        CheckGeometry(*mesh, true);
        auto real = CoarseMatrix(form, *space);
        const auto build_coarse = [&] {
            return std::make_shared<ComplexAMSPreconditioner>(
                real, BuildLowestOrderGradient(*mesh), coarse_free,
                coordinates[0], coordinates[1], coordinates[2], int(edges));
        };
        std::shared_ptr<ComplexAMSPreconditioner> coarse;
        try {
            coarse = ngcore::GetTaskManager()
                ? std::async(std::launch::async, build_coarse).get() : build_coarse();
        } catch (const std::exception& error) {
            throw std::runtime_error(std::string("HighOrderAMS coarse setup failed. Check for singular material terms or mixed imaginary signs: ") + error.what());
        }
        auto flags = form.GetFlags();
        flags.SetFlag("eliminate_internal", true);
        flags.SetFlag("keep_internal", true);
        condensed = CreateBilinearForm(space, "HighOrderAMS condensed operator", flags);
        for (const auto& integrator : form.Integrators())
            condensed->AddIntegrator(integrator);
        LocalHeap heap(16 * 1024 * 1024, "HighOrderAMS condensation");
        try {
            condensed->Assemble(heap);
        } catch (const ngcore::Exception& error) {
            throw std::runtime_error(std::string("HighOrderAMS condensation failed. Check for a singular system or missing mass term: ") + error.what());
        }
        auto schur = std::dynamic_pointer_cast<SparseMatrix<Complex>>(condensed->GetMatrixPtr());
        if (!schur || !condensed->GetHarmonicExtension() ||
            !condensed->GetHarmonicExtensionTrans() || !condensed->GetInnerSolve())
            throw std::runtime_error("Could not build the HighOrderAMS condensed operator");
        external_free = std::make_shared<BitArray>(*space->GetFreeDofs(true));
        cycle = std::make_shared<Cycle>(schur, coarse, *space);
        for (const auto& patch : cycle->patches.Patches()) {
            patch_count += !patch.dofs.empty();
            largest_patch = std::max(largest_patch, patch.dofs.size());
            stored_entries += patch.stored;
            growth = std::max(growth, patch.growth);
        }
        unknowns = matrix->Height();
        form_stamp = form.GetTimeStamp();
        mesh_stamp = mesh->GetTimeStamp();
        space_stamp = space->GetTimeStamp();
        setup_seconds = Seconds(start);
    }

    std::shared_ptr<BaseVector> Solve(const BaseVector& rhs) {
        const std::lock_guard lock(mutex);
        const auto start = Clock::now();
        struct Elapsed {
            double& target;
            Clock::time_point start;
            ~Elapsed() { target = Seconds(start); }
        } elapsed{solve_seconds, start};
        iterations = 0;
        true_residual = std::numeric_limits<double>::quiet_NaN();
        solve_seconds = 0;
        const auto space = form.GetFESpace();
        if (space->GetMeshAccess()->GetDeformation())
            throw std::invalid_argument("HighOrderAMS mesh geometry changed or has a deformation");
        const auto current_free = space->GetFreeDofs();
        if (form.GetTimeStamp() != form_stamp || form.GetMatrixPtr() != matrix ||
            space->GetTimeStamp() != space_stamp || space->GetMeshAccess()->GetTimeStamp() != mesh_stamp ||
            space->GetNDof() != unknowns || current_free->Size() != unknowns)
            throw std::invalid_argument("Form, mesh or space changed. Reconstruct HighOrderAMS.");
        if (!rhs.IsComplex() || rhs.EntrySize() != 2 || rhs.Size() != unknowns)
            throw std::invalid_argument("Expected a scalar complex RHS matching the HCurl space");
        for (const auto& unchanged : coefficients_unchanged)
            if (!unchanged())
                throw std::invalid_argument("Material coefficient changed. Reassemble and reconstruct HighOrderAMS.");
        CheckGeometry(*space->GetMeshAccess(), false);
        CheckMatrix(false);
        auto b = rhs.CreateVector();
        auto x = rhs.CreateVector();
        const auto source = rhs.FV<Complex>();
        auto data = b.FV<Complex>();
        double norm = 0;
        for (size_t i = 0; i < unknowns; ++i) {
            const bool active = free->Test(i);
            if (current_free->Test(i) != active)
                throw std::invalid_argument("FreeDofs changed. Reconstruct HighOrderAMS.");
            if (!std::isfinite(std::abs(source(i))))
                throw std::invalid_argument("Expected finite RHS entries");
            data(i) = active ? source(i) : Complex(0);
            norm = std::hypot(norm, std::abs(data(i)));
        }
        if (!std::isfinite(norm))
            throw std::invalid_argument("RHS norm exceeds double precision range");
        *x = 0.0;
        if (norm == 0) {
            true_residual = 0;
        } else {
            const auto solve = [&] {
                auto schur_rhs = rhs.CreateVector();
                schur_rhs = *b + (*condensed->GetHarmonicExtensionTrans()) * *b;
                const auto reduced = schur_rhs.FV<Complex>();
                double reduced_norm = 0;
                for (size_t i = 0; i < unknowns; ++i)
                    if (external_free->Test(i))
                        reduced_norm = std::hypot(reduced_norm, std::abs(reduced(i)));
                const double reduced_tolerance =
                    reduced_norm > norm ? tolerance * (norm / reduced_norm) : tolerance;
                COCRSolverNGS<Complex> solver(condensed->GetMatrixPtr(), cycle, external_free,
                                             max_iterations, reduced_tolerance);
                try {
                    solver.Mult(*schur_rhs, *x);
                } catch (const ngcore::Exception& error) {
                    iterations = solver.GetIterations();
                    throw std::runtime_error(error.what());
                }
                iterations = solver.GetIterations();
                auto internal = rhs.CreateVector();
                internal = (*condensed->GetInnerSolve()) * *b +
                           (*condensed->GetHarmonicExtension()) * *x;
                *x += *internal;
                auto product = rhs.CreateVector();
                matrix->Mult(*x, *product);
                const auto applied = product.FV<Complex>();
                true_residual = 0;
                for (size_t i = 0; i < unknowns; ++i)
                    if (free->Test(i))
                        true_residual = std::hypot(true_residual, std::abs(data(i) - applied(i)) / norm);
            };
            const auto parts = matrix->GetBalancing().Size();
            const auto* schur = dynamic_cast<const MatrixGraph*>(condensed->GetMatrixPtr().get());
            const auto schur_parts = schur->GetBalancing().Size();
            const auto threads = size_t(ngcore::TaskManager::GetNumThreads());
            if (ngcore::GetTaskManager() &&
                ((parts && parts != threads) || (schur_parts && schur_parts != threads)))
                std::async(std::launch::async, solve).get();
            else
                solve();
        }
        if (!(true_residual <= tolerance))
            throw std::runtime_error("HighOrderAMS did not converge on the original system");
        return x;
    }
};
} // namespace radia::high_order_ams

#ifdef _MSC_VER
#pragma float_control(pop)
#endif
