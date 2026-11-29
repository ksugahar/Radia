#include "mex.h"
#include <core/taskmanager.hpp>

#include "rad_biot_savart_filaments.h"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <vector>

namespace {

void require_matrix(const mxArray* value, const char* message)
{
    if (!mxIsDouble(value) || mxIsSparse(value) || mxIsComplex(value)
        || mxGetNumberOfDimensions(value) != 2) {
        throw std::invalid_argument(message);
    }
}

int bounded_count(mwSize size)
{
    if (size > static_cast<mwSize>(std::numeric_limits<int>::max())) {
        throw std::invalid_argument("Input exceeds the native index range.");
    }
    return static_cast<int>(size);
}

std::vector<double> row_major(const mxArray* matrix)
{
    const auto rows = mxGetM(matrix);
    const auto cols = mxGetN(matrix);
    const auto* data = mxGetDoubles(matrix);
    std::vector<double> result(mxGetNumberOfElements(matrix));
    for (mwSize row = 0; row < rows; ++row) {
        for (mwSize col = 0; col < cols; ++col) {
            result[row * cols + col] = data[col * rows + row];
        }
    }
    return result;
}

void copy_field(const std::vector<double>& source, mxArray* output, mwSize rows)
{
    auto* data = mxGetDoubles(output);
    for (mwSize row = 0; row < rows; ++row) {
        for (mwSize col = 0; col < 3; ++col) {
            data[col * rows + row] = source[row * 3 + col];
        }
    }
}

void evaluate(int outputs, mxArray* out[], int inputs, const mxArray* in[])
{
    if (outputs != 2 || (inputs != 4 && inputs != 5)) {
        throw std::invalid_argument(
            "Expected [Hre,Him] = radia_mex(command, backend, segments, obs, Ire, Iim [, threads]).");
    }

    require_matrix(in[0], "Segments must be a full real double N-by-6 matrix.");
    require_matrix(in[1], "Observations must be a full real double M-by-3 matrix.");
    require_matrix(in[2], "Real currents must be a full real double vector.");
    require_matrix(in[3], "Imaginary currents must be a full real double vector.");
    if (mxGetN(in[0]) != 6 || mxGetN(in[1]) != 3) {
        throw std::invalid_argument("Expected six segment columns and three observation columns.");
    }
    const int segments = bounded_count(mxGetM(in[0]));
    const int observations = bounded_count(mxGetM(in[1]));
    for (int index = 2; index < 4; ++index) {
        if (mxGetNumberOfElements(in[index]) != static_cast<mwSize>(segments)
            || (segments != 0 && mxGetM(in[index]) != 1 && mxGetN(in[index]) != 1)) {
            throw std::invalid_argument("Provide one real and imaginary current per segment.");
        }
    }

    int threads = 1;
    if (inputs == 5) {
        require_matrix(in[4], "Threads must be a positive integer double scalar.");
        if (mxGetNumberOfElements(in[4]) != 1) {
            throw std::invalid_argument("Threads must be a positive integer double scalar.");
        }
        const double value = mxGetScalar(in[4]);
        if (!mxIsFinite(value) || std::floor(value) != value || value < 1
            || value > std::numeric_limits<int>::max()) {
            throw std::invalid_argument("Threads must be a positive integer double scalar.");
        }
        threads = static_cast<int>(value);
    }

    const auto segment_data = row_major(in[0]);
    const auto points = row_major(in[1]);
    std::vector<double> real(points.size()), imaginary(points.size());
    {
        if (ngcore::GetTaskManager()) {
            throw std::runtime_error("CPU MEX requires ownership of its TaskManager region.");
        }
        ngcore::RegionTaskManager region(threads);
        if (segments != 0 && observations != 0) {
            radia::bs::HFromSegmentsComplex(
                segment_data.data(), segments, points.data(), observations,
                mxGetDoubles(in[2]), mxGetDoubles(in[3]), real.data(), imaginary.data(), threads);
        }
    }

    out[0] = mxCreateDoubleMatrix(observations, 3, mxREAL);
    out[1] = mxCreateDoubleMatrix(observations, 3, mxREAL);
    copy_field(real, out[0], observations);
    copy_field(imaginary, out[1], observations);
}

}

void dispatch_field(int outputs, mxArray** out, int inputs, const mxArray** in)
{
    evaluate(outputs, out, inputs, in);
}
