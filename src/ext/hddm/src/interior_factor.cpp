#include "interior_factor.hpp"

#include "dense_factor.hpp"

#include "mkl_triangle.hpp"

#include <algorithm>
#include <cmath>
#include <type_traits>
#include <stdexcept>

namespace radia::hddm::detail {
namespace {

template<class Scalar>
struct Front {
    int first;
    int end;
    std::vector<int> update_rows;
    std::vector<int> children;
    std::vector<Scalar> update;
};

void factor_real(int order, int width, double* matrix, int stride,
                double* inverse_diagonal)
{
    constexpr int factor_block = 48;
    std::vector<double> original_diagonal(width);
    std::vector<double> unscaled;
    for (int j = 0; j < width; ++j) {
        original_diagonal[j] = std::abs(matrix[std::size_t(j) * stride + j]);
    }
    for (int first = 0; first < width; first += factor_block) {
        const int count = std::min(factor_block, width - first);
        const int end = first + count;
        const int trailing = order - end;
        for (int j = first; j < end; ++j) {
            auto* column = matrix + std::size_t(j) * stride;
            const double pivot = std::abs(column[j]);
            if (!std::isfinite(pivot) || !(pivot > 1e-14 * original_diagonal[j])) {
                throw std::runtime_error("pivot lost in dense LDL transpose factorization");
            }
            const double inverse = 1.0 / column[j];
            if (!std::isfinite(inverse)) {
                throw std::runtime_error("nonfinite inverse pivot");
            }
            inverse_diagonal[j] = inverse;
            for (int k = j + 1; k < end; ++k) {
                const double multiplier = column[k] * inverse;
                auto* target = matrix + std::size_t(k) * stride;
                for (int i = k; i < end; ++i) {
                    target[i] -= column[i] * multiplier;
                }
            }
            for (int i = j + 1; i < end; ++i) {
                column[i] = column[i] * inverse;
            }
        }
        if (trailing == 0) {
            continue;
        }
        auto* panel = matrix + std::size_t(first) * stride + end;
        cblas_dtrsm(CblasColMajor, CblasRight, CblasLower, CblasTrans,
                    CblasUnit, trailing, count, 1.0,
                    matrix + std::size_t(first) * stride + first, stride, panel, stride);
        unscaled.resize(std::size_t(trailing) * count);
        for (int j = 0; j < count; ++j) {
            auto* column = panel + std::size_t(j) * stride;
            std::copy_n(column, trailing, unscaled.data() + std::size_t(j) * trailing);
            for (int i = 0; i < trailing; ++i) {
                column[i] = column[i] * inverse_diagonal[first + j];
            }
        }
        hddm_dgemmt(CblasColMajor, CblasLower, CblasNoTrans, CblasTrans,
                     trailing, count, -1.0, panel, stride,
                     unscaled.data(), trailing, 1.0,
                     matrix + std::size_t(end) * stride + end, stride);
    }
}

} // namespace

InteriorFactor::InteriorFactor(const SparseColumns& columns, int interior,
                               std::vector<Complex>& schur, std::vector<Complex>& panel)
{
    const bool real = std::all_of(columns.entries.begin(), columns.entries.end(),
                                 [](const auto& entry) { return entry.second.imag() == 0.0; });
    if (real) {
        std::vector<double> real_schur, real_panel;
        build(columns, interior, real_schur, real_panel, real_values_, real_inverse_diagonal_);
        schur.assign(real_schur.begin(), real_schur.end());
    } else {
        build(columns, interior, schur, panel, values_, inverse_diagonal_);
    }
}

template<class Scalar>
void InteriorFactor::build(const SparseColumns& columns, int interior,
                           std::vector<Scalar>& schur, std::vector<Scalar>& panel,
                           std::vector<Scalar>& values, std::vector<Scalar>& inverse_diagonal)
{
    inverse_diagonal.resize(interior);
    const auto scalar = [](Complex value) -> Scalar {
        if constexpr (std::is_same_v<Scalar, double>) {
            return value.real();
        } else {
            return value;
        }
    };
    const int count = static_cast<int>(columns.size());
    const auto boundary = static_cast<std::size_t>(count - interior);
    schur.assign(std::size_t(boundary) * boundary, Scalar{});
    for (int j = interior; j < count; ++j) {
        for (const auto& [i, value] : columns[j]) {
            schur[std::size_t(j - interior) * boundary + i - interior] += scalar(value);
        }
    }

    std::vector<std::vector<int>> pattern(interior), children(interior);
    std::vector<int> mark(count, -1);
    for (int j = 0; j < interior; ++j) {
        auto& rows = pattern[j];
        const auto insert = [&](int row) {
            if (row > j && mark[row] != j) {
                mark[row] = j;
                rows.push_back(row);
            }
        };
        for (const auto& entry : columns[j]) {
            insert(entry.first);
        }
        for (const int child : children[j]) {
            for (const int row : pattern[child]) {
                insert(row);
            }
        }
        std::sort(rows.begin(), rows.end());
        if (!rows.empty() && rows.front() < interior) {
            children[rows.front()].push_back(j);
        }
    }

    std::vector<Front<Scalar>> fronts;
    std::vector<int> owner(interior);
    for (int first = 0; first < interior;) {
        int end = first + 1;
        while (end < interior && !pattern[end - 1].empty() &&
               pattern[end - 1].front() == end &&
               pattern[end - 1].size() == pattern[end].size() + 1) {
            ++end;
        }
        std::fill(owner.begin() + first, owner.begin() + end,
                  static_cast<int>(fronts.size()));
        fronts.push_back({first, end, std::move(pattern[end - 1]), {}, {}});
        first = end;
    }
    for (std::size_t i = 0; i < fronts.size(); ++i) {
        const auto& rows = fronts[i].update_rows;
        if (!rows.empty() && rows.front() < interior) {
            fronts[owner[rows.front()]].children.push_back(static_cast<int>(i));
        }
    }

    std::size_t row_count = 0, value_count = 0;
    for (const auto& front : fronts) {
        const auto width = static_cast<std::size_t>(front.end - front.first);
        const auto end = std::lower_bound(front.update_rows.begin(), front.update_rows.end(), interior);
        const auto rows = static_cast<std::size_t>(end - front.update_rows.begin());
        row_count += rows;
        value_count += width * rows + (width > 1 ? width * (width + 1) / 2 : 0);
    }
    panels_.reserve(fronts.size());
    rows_.reserve(row_count);
    values.reserve(value_count);
    std::vector<int> position(count, -1);
    std::vector<Scalar> spare_update;
    std::vector<int> child_positions;
    for (auto& front : fronts) {
        const int width = front.end - front.first;
        const int order = width + static_cast<int>(front.update_rows.size());
        panel.resize(std::size_t(order) * order);
        for (int j = 0; j < order; ++j) {
            std::fill_n(panel.data() + std::size_t(j) * order + j, order - j, Scalar{});
        }
        for (int j = 0; j < width; ++j) {
            position[front.first + j] = j;
        }
        for (int j = width; j < order; ++j) {
            position[front.update_rows[j - width]] = j;
        }
        for (int j = 0; j < width; ++j) {
            for (const auto& [row, value] : columns[front.first + j]) {
                if (position[row] < 0) {
                    throw std::logic_error("invalid frontal row structure");
                }
                panel[std::size_t(j) * order + position[row]] += scalar(value);
            }
        }
        for (const int child_index : front.children) {
            auto& child = fronts[child_index];
            const auto size = child.update_rows.size();
            child_positions.resize(size);
            for (std::size_t i = 0; i < size; ++i) {
                const int mapped = position[child.update_rows[i]];
                if (mapped < 0 || (i != 0 && mapped <= child_positions[i - 1])) {
                    throw std::logic_error("invalid child frontal update");
                }
                child_positions[i] = mapped;
            }
            const auto* source = child.update.data();
            for (std::size_t j = 0; j < size; ++j) {
                auto* column = panel.data() + std::size_t(child_positions[j]) * order;
                const auto length = size - j;
                if (static_cast<std::size_t>(child_positions.back() - child_positions[j]) == length - 1) {
                    auto* destination = column + child_positions[j];
                    for (std::size_t i = 0; i < length; ++i) {
                        destination[i] += source[i];
                    }
                } else {
                    for (std::size_t i = j; i < size; ++i) {
                        column[child_positions[i]] += source[i - j];
                    }
                }
                source += length;
            }
            if (child.update.capacity() > spare_update.capacity()) {
                spare_update.swap(child.update);
                spare_update.clear();
            }
            std::vector<Scalar>().swap(child.update);
        }
        if constexpr (std::is_same_v<Scalar, double>) {
            factor_real(order, width, panel.data(), order, inverse_diagonal.data() + front.first);
        } else {
            dense_ldlt(order, width, panel.data(), order, inverse_diagonal.data() + front.first);
        }
        const auto interior_end = std::lower_bound(front.update_rows.begin(),
                                                   front.update_rows.end(), interior);
        const int rows = static_cast<int>(interior_end - front.update_rows.begin());
        panels_.push_back({front.first, width, rows, rows_.size(), values.size()});
        rows_.insert(rows_.end(), front.update_rows.begin(), interior_end);
        if (width > 1) {
            for (int j = 0; j < width; ++j) {
                const auto* column = panel.data() + std::size_t(j) * order;
                values.insert(values.end(), column + j, column + width);
            }
        }
        for (int j = 0; j < width; ++j) {
            const auto* column = panel.data() + std::size_t(j) * order;
            values.insert(values.end(), column + width, column + width + rows);
        }
        const auto size = front.update_rows.size();
        if (size != 0 && front.update_rows.front() < interior) {
            const auto packed_size = size * (size + 1) / 2;
            if (spare_update.capacity() >= packed_size) {
                front.update.swap(spare_update);
            }
            front.update.reserve(packed_size);
            for (std::size_t j = 0; j < size; ++j) {
                const auto* diagonal = panel.data() + std::size_t(width + j) * order + width + j;
                front.update.insert(front.update.end(), diagonal, diagonal + size - j);
            }
        } else {
            for (std::size_t j = 0; j < size; ++j) {
                const int column = front.update_rows[j] - interior;
                for (std::size_t i = j; i < size; ++i) {
                    const int row = front.update_rows[i] - interior;
                    schur[std::size_t(column) * boundary + row] +=
                        panel[std::size_t(width + j) * order + width + i];
                }
            }
        }
        for (int j = front.first; j < front.end; ++j) {
            position[j] = -1;
        }
        for (const int row : front.update_rows) {
            position[row] = -1;
        }
    }
    for (std::size_t j = 0; j < boundary; ++j) {
        for (std::size_t i = j + 1; i < boundary; ++i) {
            schur[i * boundary + j] = schur[j * boundary + i];
        }
    }
}

void InteriorFactor::solve(Complex* rhs) const
{
    if (real_inverse_diagonal_.empty()) {
        solve_columns(rhs, values_, inverse_diagonal_);
        return;
    }
    const auto size = real_inverse_diagonal_.size();
    std::vector<double> real(size), imag(size);
    for (std::size_t i = 0; i < size; ++i) {
        real[i] = rhs[i].real();
        imag[i] = rhs[i].imag();
    }
    solve_columns(real.data(), real_values_, real_inverse_diagonal_);
    solve_columns(imag.data(), real_values_, real_inverse_diagonal_);
    for (std::size_t i = 0; i < size; ++i) {
        rhs[i] = {real[i], imag[i]};
    }
}

template<class Scalar>
void InteriorFactor::solve_columns(Scalar* rhs, const std::vector<Scalar>& stored,
                                   const std::vector<Scalar>& inverse_diagonal) const
{
    thread_local std::vector<Scalar> work;
    const Scalar minus_one{-1}, one{1}, zero{};
    const auto apply = [&](const Panel& p, bool transpose) {
        auto* x = rhs + p.first;
        const auto* values = stored.data();
        if (p.width == 1) {
            for (int i = 0; i < p.rows; ++i) {
                auto& y = rhs[rows_[p.row_offset + i]];
                const auto value = values[p.value_offset + i];
                if (transpose) {
                    *x -= value * y;
                } else {
                    y -= value * *x;
                }
            }
            return;
        }
        const auto* diagonal = values + p.value_offset;
        const auto* update = diagonal + std::size_t(p.width) * (p.width + 1) / 2;
        if (!transpose) {
            if constexpr (std::is_same_v<Scalar, double>) {
                cblas_dtpsv(CblasColMajor, CblasLower, CblasNoTrans, CblasUnit, p.width, diagonal, x, 1);
            } else {
                cblas_ztpsv(CblasColMajor, CblasLower, CblasNoTrans, CblasUnit, p.width, diagonal, x, 1);
            }
        }
        if (p.rows) {
            work.resize(p.rows);
            if (transpose) {
                for (int i = 0; i < p.rows; ++i) {
                    work[i] = rhs[rows_[p.row_offset + i]];
                }
                if constexpr (std::is_same_v<Scalar, double>) {
                    cblas_dgemv(CblasColMajor, CblasTrans, p.rows, p.width,
                           minus_one, update, p.rows, work.data(), 1, one, x, 1);
                } else {
                    cblas_zgemv(CblasColMajor, CblasTrans, p.rows, p.width,
                           &minus_one, update, p.rows, work.data(), 1, &one, x, 1);
                }
            } else {
                if constexpr (std::is_same_v<Scalar, double>) {
                    cblas_dgemv(CblasColMajor, CblasNoTrans, p.rows, p.width,
                           one, update, p.rows, x, 1, zero, work.data(), 1);
                } else {
                    cblas_zgemv(CblasColMajor, CblasNoTrans, p.rows, p.width,
                           &one, update, p.rows, x, 1, &zero, work.data(), 1);
                }
                for (int i = 0; i < p.rows; ++i) {
                    rhs[rows_[p.row_offset + i]] -= work[i];
                }
            }
        }
        if (transpose) {
            if constexpr (std::is_same_v<Scalar, double>) {
                cblas_dtpsv(CblasColMajor, CblasLower, CblasTrans, CblasUnit, p.width, diagonal, x, 1);
            } else {
                cblas_ztpsv(CblasColMajor, CblasLower, CblasTrans, CblasUnit, p.width, diagonal, x, 1);
            }
        }
    };
    for (const auto& panel : panels_) {
        apply(panel, false);
    }
    for (std::size_t j = 0; j < inverse_diagonal.size(); ++j) {
        if constexpr (std::is_same_v<Scalar, double>) {
            rhs[j] *= inverse_diagonal[j];
        } else {
            rhs[j] = multiply_components(rhs[j], inverse_diagonal[j]);
        }
    }
    for (auto it = panels_.rbegin(); it != panels_.rend(); ++it) {
        apply(*it, true);
    }
}

} // namespace radia::hddm::detail
