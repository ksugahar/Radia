#include "motion_adapter.hpp"

#include <cmath>
#include <memory>
#include <stdexcept>

namespace radia_mex::motion {
namespace {

std::uint64_t handle(const mxArray* value)
{
    if (!mxIsUint64(value) || mxIsSparse(value) || mxGetNumberOfElements(value) != 1) {
        throw std::invalid_argument("Expected a scalar uint64 motion handle.");
    }
    const auto id = *mxGetUint64s(value);
    if (id == 0) {
        throw std::invalid_argument("Motion handle must be nonzero.");
    }
    return id;
}

std::vector<double> vector(const mxArray* value)
{
    if (!mxIsDouble(value) || mxIsComplex(value) || mxIsSparse(value)
        || mxGetNumberOfDimensions(value) != 2
        || (mxGetM(value) != 1 && mxGetN(value) != 1)
        || mxGetNumberOfElements(value) == 0) {
        throw std::invalid_argument("Expected a nonempty real double vector.");
    }
    const double* begin = mxGetDoubles(value);
    const double* end = begin + mxGetNumberOfElements(value);
    for (const double* item = begin; item != end; ++item) {
        if (!std::isfinite(*item)) {
            throw std::invalid_argument("Motion input must be finite.");
        }
    }
    return {begin, end};
}

std::string path(const mxArray* value)
{
    if (!mxIsChar(value) || mxGetM(value) != 1 || mxGetN(value) == 0) {
        throw std::invalid_argument("Expected a nonempty HDF5 path character row.");
    }
    const auto* chars = mxGetChars(value);
    for (mwSize i = 0; i < mxGetN(value); ++i) {
        if (chars[i] == 0) {
            throw std::invalid_argument("HDF5 path contains a null character.");
        }
    }
    const std::unique_ptr<char, decltype(&mxFree)> text(mxArrayToUTF8String(value), &mxFree);
    if (!text) {
        throw std::invalid_argument("Cannot convert the HDF5 path to UTF-8.");
    }
    return text.get();
}

void arity(int outputs, int inputs, int expected_outputs, int expected_inputs)
{
    if (outputs != expected_outputs || inputs != expected_inputs) {
        throw std::invalid_argument("Wrong number of motion command inputs or outputs.");
    }
}

mxArray* result(const StepResult& step)
{
    const char* fields[] = {"observations", "relative_residual"};
    auto* record = mxCreateStructMatrix(1, 1, 2, fields);
    auto* data = mxCreateDoubleMatrix(step.observations.size(), 1, mxREAL);
    auto* destination = mxGetDoubles(data);
    for (double value : step.observations) {
        *destination++ = value;
    }
    mxSetField(record, 0, "observations", data);
    mxSetField(record, 0, "relative_residual", mxCreateDoubleScalar(step.residual));
    return record;
}

}

bool dispatch(CpuBackend& backend, std::string_view command, int nl, mxArray** out,
              int nr, const mxArray** in)
{
    constexpr std::string_view age = "age.";
    constexpr std::string_view pitch = "periodic_step.";
    Route route;
    if (command.substr(0, age.size()) == age) {
        route = Route::age;
        command.remove_prefix(age.size());
    } else if (command.substr(0, pitch.size()) == pitch) {
        route = Route::pitch;
        command.remove_prefix(pitch.size());
    } else {
        return false;
    }

    if (command == "setup") {
        arity(nl, nr, 1, 1);
        const auto id = backend.setup(route, path(in[0]));
        if (id == 0) {
            throw std::runtime_error("Native motion setup returned an invalid handle.");
        }
        out[0] = mxCreateNumericMatrix(1, 1, mxUINT64_CLASS, mxREAL);
        *mxGetUint64s(out[0]) = id;
    } else if (command == "step" && route == Route::age) {
        arity(nl, nr, 1, 3);
        const auto angle = vector(in[1]);
        if (angle.size() != 1) {
            throw std::invalid_argument("AGE angle must be scalar radians.");
        }
        out[0] = result(backend.step_age(handle(in[0]), angle[0], vector(in[2])));
    } else if (command == "step") {
        arity(nl, nr, 1, 2);
        out[0] = result(backend.step_pitch(handle(in[0]), vector(in[1])));
    } else if (command == "reset" || command == "release") {
        arity(nl, nr, 0, 1);
        const auto id = handle(in[0]);
        if (command == "reset") {
            backend.reset(route, id);
        } else {
            backend.release(route, id);
        }
    } else {
        throw std::invalid_argument("Unknown motion command.");
    }
    return true;
}

}
