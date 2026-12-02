#pragma once

#include "mex.h"

#include <cstddef>
#include <vector>

namespace radia::matlab {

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

inline void write_row_major(const std::vector<double>& source, mxArray* matrix)
{
    const auto rows = mxGetM(matrix);
    const auto columns = mxGetN(matrix);
    auto* data = mxGetDoubles(matrix);
    for (std::size_t row = 0; row < rows; ++row)
        for (std::size_t column = 0; column < columns; ++column)
            data[column * rows + row] = source[row * columns + column];
}

}
