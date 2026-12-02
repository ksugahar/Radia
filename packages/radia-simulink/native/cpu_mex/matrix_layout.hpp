#pragma once

#include "mex.h"

#include <cstddef>
#include <utility>
#include <vector>

namespace radia::matlab {

inline void transpose_square_in_place(mxArray* matrix)
{
    const auto size = mxGetM(matrix);
    auto* data = mxGetDoubles(matrix);
    for (std::size_t row = 1; row < size; ++row)
        for (std::size_t column = 0; column < row; ++column)
            std::swap(data[row * size + column], data[column * size + row]);
}

inline std::vector<double> read_row_major(const mxArray* matrix)
{
    const auto rows = mxGetM(matrix);
    const auto columns = mxGetN(matrix);
    const auto* data = mxGetDoubles(matrix);
    std::vector<double> result(mxGetNumberOfElements(matrix));
    for (std::size_t row = 0; row < rows; ++row)
        for (std::size_t column = 0; column < columns; ++column)
            result[row * columns + column] = data[column * rows + row];
    return result;
}

inline void write_row_major(const double* source, mxArray* matrix)
{
    const auto rows = mxGetM(matrix);
    const auto columns = mxGetN(matrix);
    auto* data = mxGetDoubles(matrix);
    for (std::size_t row = 0; row < rows; ++row)
        for (std::size_t column = 0; column < columns; ++column)
            data[column * rows + row] = source[row * columns + column];
}

inline void write_row_major(const std::vector<double>& source, mxArray* matrix)
{
    write_row_major(source.data(), matrix);
}

inline void write_interleaved_vector_pairs(const double* source, mxArray* first, mxArray* second)
{
    const auto rows = mxGetM(first);
    auto* left = mxGetDoubles(first);
    auto* right = mxGetDoubles(second);
    for (std::size_t column = 0; column < 3; ++column)
        for (std::size_t row = 0; row < rows; ++row) {
            left[column * rows + row] = source[6 * row + column];
            right[column * rows + row] = source[6 * row + 3 + column];
        }
}

}
