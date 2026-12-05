#include "mex.h"
#include "matrix_layout.hpp"
#include <core/taskmanager.hpp>

#include "rad_biot_savart_filaments.h"
#define ALPHA_NONE
#include "radentry.h"
#undef ALPHA_NONE

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string_view>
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

    const auto segment_data = radia::matlab::read_row_major(in[0]);
    const auto points = radia::matlab::read_row_major(in[1]);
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
    radia::matlab::write_row_major(real, out[0]);
    radia::matlab::write_row_major(imaginary, out[1]);
}

}

void dispatch_field(int outputs, mxArray** out, int inputs, const mxArray** in)
{
    evaluate(outputs, out, inputs, in);
}

namespace {

struct BoxObjects {
    std::vector<int> handles;
    ~BoxObjects()
    {
        for (auto it = handles.rbegin(); it != handles.rend(); ++it) {
            int removed = 0;
            RadUtiDel(&removed, *it);
        }
    }
};

void require_finite(const std::vector<double>& values)
{
    if (std::any_of(values.begin(), values.end(), [](double value) { return !mxIsFinite(value); })) {
        throw std::invalid_argument("Fld requires finite coordinates and magnetization.");
    }
}

int create_box(const double* box)
{
    constexpr int signs[8][3] = {
        {-1,-1,-1}, {1,-1,-1}, {1,1,-1}, {-1,1,-1},
        {-1,-1,1}, {1,-1,1}, {1,1,1}, {-1,1,1}
    };
    int faces[] = {1,2,3,4, 2,6,7,3, 1,5,6,2, 1,4,8,5, 3,7,8,4, 5,8,7,6};
    int lengths[] = {4,4,4,4,4,4};
    double vertices[24];
    for (int vertex = 0; vertex < 8; ++vertex) {
        for (int axis = 0; axis < 3; ++axis) {
            vertices[3 * vertex + axis] = box[axis] + signs[vertex][axis] * (box[3 + axis] / 2);
        }
    }
    double magnetization[] = {box[6], box[7], box[8]};
    double magnetization_gradient[9] = {};
    double current[3] = {};
    double current_gradient[9] = {};
    int handle = 0;
    if (RadObjPolyhdr(&handle, vertices, 8, faces, lengths, 6,
                    magnetization, magnetization_gradient, current, current_gradient) != 0) {
        throw std::runtime_error("Failed to construct a fixed-magnetization cuboid.");
    }
    return handle;
}

}

void dispatch_cuboid_field(int outputs, mxArray** out, int inputs, const mxArray** in)
{
    if (outputs != 1 || inputs != 2) {
        throw std::invalid_argument("Fld expects one output, a cuboid matrix and an observation matrix.");
    }
    require_matrix(in[0], "Cuboids must be a full real double matrix.");
    require_matrix(in[1], "Observations must be a full real double matrix.");
    const int box_count = bounded_count(mxGetM(in[0]));
    const int point_count = bounded_count(mxGetM(in[1]));
    if (box_count < 1 || point_count < 1 || mxGetN(in[0]) != 9 || mxGetN(in[1]) != 3) {
        throw std::invalid_argument("Fld requires N-by-9 cuboids and M-by-3 observation coordinates.");
    }
    const auto boxes = radia::matlab::read_row_major(in[0]);
    auto points = radia::matlab::read_row_major(in[1]);
    require_finite(boxes);
    require_finite(points);
    for (int index = 0; index < box_count; ++index) {
        const auto* box = &boxes[9 * index];
        if (std::any_of(box + 3, box + 6, [](double length) { return length <= 0; })) {
            throw std::invalid_argument("Cuboid lengths must be positive.");
        }
        for (int point = 0; point < point_count; ++point) {
            const auto* position = &points[3 * point];
            if (std::abs(position[0]-box[0]) <= box[3]/2
                && std::abs(position[1]-box[1]) <= box[4]/2
                && std::abs(position[2]-box[2]) <= box[5]/2) {
                throw std::invalid_argument("Fld observations must be strictly exterior to every cuboid.");
            }
        }
    }
    if (ngcore::GetTaskManager()) {
        throw std::runtime_error("CPU MEX requires ownership of its TaskManager region.");
    }
    ngcore::RegionTaskManager region(1);
    BoxObjects objects;
    objects.handles.reserve(static_cast<size_t>(box_count) + 1);
    for (int index = 0; index < box_count; ++index) {
        objects.handles.push_back(create_box(&boxes[9 * index]));
    }
    int model = objects.handles.front();
    if (box_count > 1) {
        if (RadObjCnt(&model, objects.handles.data(), box_count) != 0) {
            throw std::runtime_error("Failed to construct the Fld cuboid group.");
        }
        objects.handles.push_back(model);
    }
    std::vector<double> field(points.size()), unused_h(points.size());
    if (RadFldBatch(field.data(), unused_h.data(), point_count, points.data(), model) != 0) {
        throw std::runtime_error("RadFldBatch failed.");
    }
    out[0] = mxCreateDoubleMatrix(point_count, 3, mxREAL);
    radia::matlab::write_row_major(field, out[0]);
}

void dispatch_uti_ver(int outputs, mxArray** out, int inputs)
{
    if (outputs != 1 || inputs != 0) {
        throw std::invalid_argument("UtiVer expects one output and no arguments.");
    }
    double version = 0.0;
    if (RadUtiVer(&version) != 0) {
        throw std::runtime_error("Radia failed to report its core API version.");
    }
    out[0] = mxCreateDoubleScalar(version);
}

void dispatch_field_control(std::string_view command, int outputs, int inputs,
                            const mxArray** in)
{
    if (outputs != 0) {
        throw std::invalid_argument("Field controls accept no outputs.");
    }
    const auto scalar = [](const mxArray* value) {
        require_matrix(value, "Expected a finite double scalar.");
        if (mxGetNumberOfElements(value) != 1 || !std::isfinite(mxGetScalar(value))) {
            throw std::invalid_argument("Expected a finite double scalar.");
        }
        return mxGetScalar(value);
    };
    int result = 0;
    int status = 0;
    if (command == "radia.FldCmpCrt" && inputs == 6) {
        status = RadFldCmpCrt(&result, scalar(in[0]), scalar(in[1]), scalar(in[2]),
                              scalar(in[3]), scalar(in[4]), scalar(in[5]));
    } else if (command == "radia.FldLenTol" && (inputs == 2 || inputs == 3)) {
        status = RadFldLenTol(&result, scalar(in[0]), scalar(in[1]),
                              inputs == 3 ? scalar(in[2]) : 0.0);
    } else if ((command == "radia.FldCmpPrc" || command == "radia.FldLenRndSw")
               && inputs == 1) {
        if (!mxIsChar(in[0]) || mxGetM(in[0]) != 1) {
            throw std::invalid_argument("Expected a character row.");
        }
        const auto length = mxGetNumberOfElements(in[0]);
        if (command == "radia.FldLenRndSw" && length > 15) {
            throw std::invalid_argument("Expected a short on/off option.");
        }
        std::vector<char> text(length + 1);
        if (mxGetString(in[0], text.data(), text.size()) != 0) {
            throw std::invalid_argument("Cannot read field-control options.");
        }
        status = command == "radia.FldCmpPrc"
            ? RadFldCmpPrc(&result, text.data())
            : RadFldLenRndSw(&result, text.data());
    } else {
        throw std::invalid_argument("Wrong number of field-control arguments.");
    }
    if (status != 0) {
        throw std::runtime_error("Radia rejected the field control.");
    }
}
