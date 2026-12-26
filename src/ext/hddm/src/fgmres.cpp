#include "fgmres.hpp"
#include "collective_phase.hpp"

#include <mkl.h>

#include <algorithm>
#include <cmath>
#include <chrono>
#include <stdexcept>
#include <utility>

namespace radia::hddm::detail {

int fgmres(const Apply& op, const Apply& precondition, const InnerProduct& dot,
           const Vector& rhs, double target, int limit, Vector& solution,
           const Communicator& communicator, const Executor& executor,
           double* orthogonalization_seconds, const Projection& project,
           const IterationObserver& observe)
{
    const auto norm = [&](const Vector& v) {
        const double value = std::sqrt(dot(v, v).real());
        if (!std::isfinite(value)) {
            throw std::runtime_error("nonfinite FGMRES norm");
        }
        return value;
    };
    const auto size = rhs.size();
    const auto parallel_ranges = [&](const auto& work) {
        constexpr std::size_t grain = 4096;
        if (executor.workers() == 1 || size <= grain) {
            work(0, size);
            return;
        }
        executor.for_each((size + grain - 1) / grain, [&](std::size_t block, std::size_t) {
            const auto first = block * grain;
            work(first, std::min(first + grain, size));
        });
    };
    const double initial_norm = norm(rhs);
    std::vector<Vector> basis, directions, columns;
    Vector projected_rhs;
    collective_phase(communicator, [&] {
        solution.assign(size, Complex{});
        if (initial_norm != 0) {
            basis.emplace_back(size);
            parallel_ranges([&](std::size_t first, std::size_t last) {
                for (std::size_t i = first; i < last; ++i) {
                    basis.front()[i] = rhs[i] / initial_norm;
                }
            });
            projected_rhs.push_back(initial_norm);
        }
    });
    if (initial_norm == 0) {
        return 0;
    }
    double orthogonalization = 0;
    const auto orthogonalize = [&](Vector& value, Vector& coefficients) {
        const auto start = std::chrono::steady_clock::now();
        Vector projection;
        collective_phase(communicator, [&] { projection.resize(basis.size()); });
        for (int pass = 0; pass < 2; ++pass) {
            if (project) {
                project(basis, value, projection);
            } else {
                for (std::size_t k = 0; k < basis.size(); ++k) {
                    projection[k] = dot(basis[k], value);
                }
            }
            collective_phase(communicator, [&] {
                for (std::size_t k = 0; k < basis.size(); ++k) {
                    coefficients[k] += projection[k];
                }
                parallel_ranges([&](std::size_t first, std::size_t last) {
                    for (std::size_t k = 0; k < basis.size(); ++k) {
                        for (std::size_t i = first; i < last; ++i) {
                            value[i] -= projection[k] * basis[k][i];
                        }
                    }
                });
            });
        }
        const double seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
        orthogonalization += seconds;
        if (orthogonalization_seconds) {
            *orthogonalization_seconds += seconds;
        }
    };
    const auto append_basis = [&](Vector candidate, double length) {
        collective_phase(communicator, [&] {
            parallel_ranges([&](std::size_t first, std::size_t last) {
                for (std::size_t i = first; i < last; ++i) {
                    candidate[i] /= length;
                }
            });
        });
        const auto inner = dot(candidate, rhs);
        collective_phase(communicator, [&] {
            projected_rhs.push_back(inner);
            basis.push_back(std::move(candidate));
        });
    };

    double previous_residual = initial_norm;
    int augmentations = 0;
    for (int iteration = 0; iteration < limit; ++iteration) {
        const auto start = std::chrono::steady_clock::now();
        orthogonalization = 0;
        double kernels = 0;
        const auto timed = [&](const Apply& kernel, const Vector& in, Vector& out) {
            const auto begin = std::chrono::steady_clock::now();
            kernel(in, out);
            kernels += std::chrono::duration<double>(std::chrono::steady_clock::now() - begin).count();
        };
        const auto report = [&] {
            if (observe) {
                const double wall = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
                collective_phase(communicator, [&] { observe(orthogonalization, wall - kernels - orthogonalization); });
            }
        };
        collective_phase(communicator, [&] { directions.emplace_back(size); });
        timed(precondition, basis.back(), directions.back());
        Vector image;
        collective_phase(communicator, [&] { image.resize(size); });
        timed(op, directions.back(), image);

        bool has_direction = false;
        double estimate = 0;
        Vector coefficients;
        MKL_INT cols = 0;
        Vector column;
        collective_phase(communicator, [&] { column.resize(basis.size()); });
        orthogonalize(image, column);
        const double tail = norm(image);
        double column_norm = 0;
        for (const auto value : column) {
            column_norm = std::hypot(column_norm, std::abs(value));
        }
        has_direction = tail > 1e-14 * column_norm;
        if (has_direction) {
            collective_phase(communicator, [&] { column.push_back(tail); });
            append_basis(std::move(image), tail);
        }
        bool dependent = false;
        collective_phase(communicator, [&] {
            columns.push_back(std::move(column));

            const auto rows = static_cast<MKL_INT>(basis.size());
            cols = static_cast<MKL_INT>(columns.size());
            Vector matrix(std::size_t(rows) * cols);
            for (MKL_INT j = 0; j < cols; ++j) {
                std::copy(columns[j].begin(), columns[j].end(), matrix.begin() + std::size_t(rows) * j);
            }
            coefficients = projected_rhs;
            const auto status = LAPACKE_zgels(LAPACK_COL_MAJOR, 'N', rows, cols, 1,
                reinterpret_cast<MKL_Complex16*>(matrix.data()), rows,
                reinterpret_cast<MKL_Complex16*>(coefficients.data()), rows);
            const auto diagonal = std::size_t(cols - 1) * (rows + 1);
            if (status > 0 || (status == 0 &&
                std::abs(matrix[diagonal]) <= 1e-14 * std::hypot(column_norm, tail))) {
                dependent = true;
                columns.pop_back();
                --cols;
                if (cols == 0) {
                    return;
                }
                for (MKL_INT j = 0; j < cols; ++j) {
                    std::fill_n(matrix.begin() + std::size_t(rows) * j, rows, Complex{});
                    std::copy(columns[j].begin(), columns[j].end(), matrix.begin() + std::size_t(rows) * j);
                }
                coefficients = projected_rhs;
                if (LAPACKE_zgels(LAPACK_COL_MAJOR, 'N', rows, cols, 1,
                    reinterpret_cast<MKL_Complex16*>(matrix.data()), rows,
                    reinterpret_cast<MKL_Complex16*>(coefficients.data()), rows) != 0) {
                    throw std::runtime_error("FGMRES retained least squares failed");
                }
            }
            if (status < 0) {
                throw std::runtime_error("FGMRES least squares failed");
            }
            for (MKL_INT i = cols; i < rows; ++i) {
                estimate = std::hypot(estimate, std::abs(coefficients[i]));
            }
        });
        if (!dependent && estimate > target && has_direction && iteration + 1 < limit) {
            report();
            continue;
        }

        Vector candidate;
        collective_phase(communicator, [&] {
            candidate.resize(size);
            parallel_ranges([&](std::size_t first, std::size_t last) {
                std::fill(candidate.begin() + first, candidate.begin() + last, Complex{});
                for (MKL_INT j = 0; j < cols; ++j) {
                    for (std::size_t i = first; i < last; ++i) {
                        candidate[i] += coefficients[j] * directions[j][i];
                    }
                }
            });
        });
        Vector residual;
        collective_phase(communicator, [&] { residual.resize(size); });
        timed(op, candidate, residual);
        collective_phase(communicator, [&] {
            parallel_ranges([&](std::size_t first, std::size_t last) {
                for (std::size_t i = first; i < last; ++i) {
                    residual[i] = rhs[i] - residual[i];
                }
            });
        });
        const double length = norm(residual);
        bool finished = dependent || length <= target || iteration + 1 == limit ||
            length >= previous_residual || ++augmentations > 8;
        if (length < previous_residual) {
            solution.swap(candidate);
            previous_residual = length;
        }
        if (!finished) {
            Vector projection;
            collective_phase(communicator, [&] { projection.resize(basis.size()); });
            orthogonalize(residual, projection);
            const double independent = norm(residual);
            finished = independent <= 1e-14 * length;
            if (!finished) {
                append_basis(std::move(residual), independent);
            }
        }
        report();
        if (finished) {
            return iteration + 1;
        }
    }
    return limit;
}

} // namespace radia::hddm::detail
