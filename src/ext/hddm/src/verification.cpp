#include "collective_phase.hpp"
#include "verification.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace radia::hddm::detail {

std::vector<Complex> verify_solution(const ElementProblem& p,
                     Result& result, const std::vector<std::size_t>& owned_offsets,
                     const Communicator& communicator, const Executor& executor)
{
    std::vector<Complex> residual;
    std::vector<Complex> heat_sum;
    double rhs_norm = 0;
    collective_phase(communicator, [&] {
        if (result.solution.size() != p.rhs.size) {
            throw std::logic_error("solution length differs from unknown count");
        }
        residual.resize(p.rhs.size);
        result.rhs_dot_solution = {};
        for (std::size_t i = 0; i < p.rhs.size; ++i) {
            if (p.free_flags[i]) {
                if (communicator.rank() == 0) {
                    residual[i] = p.rhs[i];
                }
                rhs_norm = std::hypot(rhs_norm, std::abs(p.rhs[i]));
                result.rhs_dot_solution += p.rhs[i] * result.solution[i];
            }
        }

        result.material_heat.assign(p.material_count, 0);
        constexpr std::size_t batch = 4096;
        constexpr std::size_t grain = 32;
        const auto elements = p.unknown_offsets.size - 1;
        std::vector<std::size_t> offsets(batch);
        std::vector<double> heats(batch);
        std::vector<Complex> products;
        std::size_t next = 0;
        for (std::size_t first = 0; first < elements; first += batch) {
            const auto last = std::min(first + batch, elements);
            const auto base = p.unknown_offsets[first];
            products.assign(p.unknown_offsets[last] - base, Complex{});
            for (auto e = first; e < last; ++e) {
                const auto width = p.unknown_offsets[e + 1] - p.unknown_offsets[e];
                offsets[e - first] = owned_offsets.empty() ? next : owned_offsets[e];
                next += owned_offsets.empty() ? width * width : 0;
            }
            executor.for_each((last - first + grain - 1) / grain, [&](std::size_t block, std::size_t) {
              for (auto e = first + block * grain; e < std::min(last, first + (block + 1) * grain); ++e) {
                const auto matrix_offset = offsets[e - first];
                if (matrix_offset == std::numeric_limits<std::size_t>::max()) {
                    continue;
                }
            const auto begin = p.unknown_offsets[e];
            const auto width = p.unknown_offsets[e + 1] - begin;
            double heat = 0;
            for (std::size_t i = 0; i < width; ++i) {
                const int row = p.unknowns[begin + i];
                if (!p.free_flags[row]) {
                    continue;
                }
                Complex product{};
                for (std::size_t j = 0; j < width; ++j) {
                    const int column = p.unknowns[begin + j];
                    if (p.free_flags[column]) {
                        const auto a = p.matrices[matrix_offset + i * width + j];
                        const auto u = result.solution[column];
                        product += a * u;
                        if (p.material_count != 0) {
                            heat += (std::conj(result.solution[row]) * a.imag() * u).real();
                        }
                    }
                }
                products[begin + i - base] = product;
            }
                heats[e - first] = heat;
              }
            });
            // Reduce in element order to retain the serial accumulation order.
            for (auto e = first; e < last; ++e) {
                if (offsets[e - first] == std::numeric_limits<std::size_t>::max()) {
                    continue;
                }
                for (auto i = p.unknown_offsets[e]; i < p.unknown_offsets[e + 1]; ++i) {
                    residual[p.unknowns[i]] -= products[i - base];
                }
                if (p.material_count != 0) {
                    result.material_heat[p.materials[e]] += 0.5 * p.angular_frequency * heats[e - first];
                }
            }
        }
        if (communicator.size() > 1) {
            heat_sum.assign(result.material_heat.begin(), result.material_heat.end());
        }
    });
    if (communicator.size() > 1) {
        communicator.sum(residual);
        communicator.sum(heat_sum);
        for (std::size_t i = 0; i < heat_sum.size(); ++i) {
            result.material_heat[i] = heat_sum[i].real();
        }
    }

    collective_phase(communicator, [&] {
        double residual_norm = 0;
        for (const auto value : residual) {
            const double magnitude = std::abs(value);
            if (!std::isfinite(magnitude)) {
                throw std::runtime_error("nonfinite assembled residual");
            }
            residual_norm = std::hypot(residual_norm, magnitude);
        }
        result.true_residual = rhs_norm == 0
            ? (residual_norm == 0 ? 0 : std::numeric_limits<double>::infinity())
            : residual_norm / rhs_norm;
        if (!std::isfinite(rhs_norm) || !std::isfinite(result.true_residual)) {
            throw std::runtime_error("nonfinite relative residual");
        }
        if (!std::isfinite(result.rhs_dot_solution.real()) ||
            !std::isfinite(result.rhs_dot_solution.imag())) {
            throw std::runtime_error("nonfinite right-hand-side contraction");
        }
        for (const double heat : result.material_heat) {
            if (!std::isfinite(heat)) {
                throw std::runtime_error("nonfinite material heat");
            }
        }
    });
    return residual;
}

} // namespace radia::hddm::detail
