#include "dense_factor.hpp"

#include "mkl_triangle.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace radia::hddm::detail {
namespace {

constexpr int factor_block = 48;
constexpr int packed_block = 64;
const Complex one{1};
const Complex minus_one{-1};

} // namespace

void dense_ldlt(int order, int width, Complex* matrix, int stride,
                Complex* inverse_diagonal, const Executor* executor)
{
    std::vector<double> original_diagonal(width);
    std::vector<Complex> unscaled;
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
            const Complex inverse = 1.0 / column[j];
            if (!std::isfinite(inverse.real()) || !std::isfinite(inverse.imag())) {
                throw std::runtime_error("nonfinite inverse pivot");
            }
            inverse_diagonal[j] = inverse;
            for (int k = j + 1; k < end; ++k) {
                const Complex multiplier = multiply_components(column[k], inverse);
                auto* target = matrix + std::size_t(k) * stride;
                for (int i = k; i < end; ++i) {
                    target[i] -= multiply_components(column[i], multiplier);
                }
            }
            for (int i = j + 1; i < end; ++i) {
                column[i] = multiply_components(column[i], inverse);
            }
        }
        if (trailing == 0) {
            continue;
        }
        auto* panel = matrix + std::size_t(first) * stride + end;
        cblas_ztrsm(CblasColMajor, CblasRight, CblasLower, CblasTrans,
                    CblasUnit, trailing, count, &one,
                    matrix + std::size_t(first) * stride + first, stride, panel, stride);
        unscaled.resize(std::size_t(trailing) * count);
        for (int j = 0; j < count; ++j) {
            auto* column = panel + std::size_t(j) * stride;
            std::copy_n(column, trailing, unscaled.data() + std::size_t(j) * trailing);
            for (int i = 0; i < trailing; ++i) {
                column[i] = multiply_components(column[i], inverse_diagonal[first + j]);
            }
        }
        if (executor && executor->workers() > 1 && trailing >= 512) {
            constexpr int strip_width = 128;
            executor->for_each((trailing + strip_width - 1) / strip_width,
                [&](std::size_t strip, std::size_t) {
                    const int column = static_cast<int>(strip) * strip_width;
                    const int columns = std::min(strip_width, trailing - column);
                    const int previous = mkl_set_num_threads_local(1);
                    cblas_zgemm(CblasColMajor, CblasNoTrans, CblasTrans,
                        trailing - column, columns, count, &minus_one, panel + column,
                        stride, unscaled.data() + column, trailing, &one,
                        matrix + std::size_t(end + column) * stride + end + column, stride);
                    mkl_set_num_threads_local(previous);
                });
            continue;
        }
        hddm_zgemmt(CblasColMajor, CblasLower, CblasNoTrans, CblasTrans,
                     trailing, count, &minus_one, panel, stride,
                     unscaled.data(), trailing, &one,
                     matrix + std::size_t(end) * stride + end, stride);
    }
}

std::size_t packed_lower_size(int order)
{
    std::size_t size = 0;
    for (int first = 0; first < order; first += packed_block) {
        const int rows = order - first;
        size += std::size_t(rows) * std::min(packed_block, rows);
    }
    return size;
}

void pack_lower(int order, const Complex* matrix, int stride, Complex* packed)
{
    for (int first = 0; first < order; first += packed_block) {
        const int rows = order - first;
        const int columns = std::min(packed_block, rows);
        for (int j = 0; j < columns; ++j) {
            std::copy_n(matrix + std::size_t(first + j) * stride + first,
                        rows, packed + std::size_t(j) * rows);
        }
        packed += std::size_t(rows) * columns;
    }
}

void solve_lower(int order, const Complex* packed, Complex* rhs)
{
    for (int first = 0; first < order; first += packed_block) {
        const int rows = order - first;
        const int columns = std::min(packed_block, rows);
        cblas_ztrsv(CblasColMajor, CblasLower, CblasNoTrans, CblasUnit,
                    columns, packed, rows, rhs + first, 1);
        if (rows > columns) {
            cblas_zgemv(CblasColMajor, CblasNoTrans, rows - columns, columns,
                        &minus_one, packed + columns, rows, rhs + first, 1,
                        &one, rhs + first + columns, 1);
        }
        packed += std::size_t(rows) * columns;
    }
}

void solve_lower_transpose(int order, const Complex* packed, Complex* rhs)
{
    if (order == 0) {
        return;
    }
    packed += packed_lower_size(order);
    for (int first = (order - 1) / packed_block * packed_block;
         first >= 0; first -= packed_block) {
        const int rows = order - first;
        const int columns = std::min(packed_block, rows);
        packed -= std::size_t(rows) * columns;
        if (rows > columns) {
            cblas_zgemv(CblasColMajor, CblasTrans, rows - columns, columns,
                        &minus_one, packed + columns, rows, rhs + first + columns, 1,
                        &one, rhs + first, 1);
        }
        cblas_ztrsv(CblasColMajor, CblasLower, CblasTrans, CblasUnit,
                    columns, packed, rows, rhs + first, 1);
    }
}

// The same panels as solve_lower and solve_lower_transpose, for several right-hand sides at once.
void solve_lower(int order, const Complex* packed, Complex* rhs, int columns, int stride)
{
    for (int first = 0; first < order; first += packed_block) {
        const int rows = order - first;
        const int width = std::min(packed_block, rows);
        cblas_ztrsm(CblasColMajor, CblasLeft, CblasLower, CblasNoTrans, CblasUnit,
                    width, columns, &one, packed, rows, rhs + first, stride);
        if (rows > width) {
            cblas_zgemm(CblasColMajor, CblasNoTrans, CblasNoTrans, rows - width, columns, width,
                        &minus_one, packed + width, rows, rhs + first, stride,
                        &one, rhs + first + width, stride);
        }
        packed += std::size_t(rows) * width;
    }
}

void solve_lower_transpose(int order, const Complex* packed, Complex* rhs, int columns, int stride)
{
    if (order == 0) {
        return;
    }
    packed += packed_lower_size(order);
    for (int first = (order - 1) / packed_block * packed_block;
         first >= 0; first -= packed_block) {
        const int rows = order - first;
        const int width = std::min(packed_block, rows);
        packed -= std::size_t(rows) * width;
        if (rows > width) {
            cblas_zgemm(CblasColMajor, CblasTrans, CblasNoTrans, width, columns, rows - width,
                        &minus_one, packed + width, rows, rhs + first + width, stride,
                        &one, rhs + first, stride);
        }
        cblas_ztrsm(CblasColMajor, CblasLeft, CblasLower, CblasTrans, CblasUnit,
                    width, columns, &one, packed, rows, rhs + first, stride);
    }
}

} // namespace radia::hddm::detail
