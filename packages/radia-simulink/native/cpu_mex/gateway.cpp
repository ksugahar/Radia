#include "../mex_error_boundary.hpp"
#include <core/taskmanager.hpp>

#include <stdexcept>
#include <string>

void dispatch_field(int outputs, mxArray** out, int inputs, const mxArray** in);
#ifdef RADIA_MEX_SHARED_GATEWAY
void dispatchCsr(int outputs, mxArray** out, int inputs, const mxArray** in);
#endif

namespace {

std::string read_token(const mxArray* value)
{
    char token[64] = {};
    if (!mxIsChar(value) || mxGetM(value) != 1
        || mxGetString(value, token, sizeof(token)) != 0) {
        throw std::invalid_argument("Command and backend must be short character rows.");
    }
    return token;
}

void dispatch(int outputs, mxArray** out, int inputs, const mxArray** in)
{
    if (inputs < 2) {
        throw std::invalid_argument("Expected command and explicit backend (cpu or gpu).");
    }
    const auto command = read_token(in[0]);
    const auto backend = read_token(in[1]);
    if (backend != "cpu" && backend != "gpu") {
        throw std::invalid_argument("Backend must be cpu or gpu.");
    }
    if (command == "biot_savart.h_segments_complex" && backend == "cpu") {
        dispatch_field(outputs, out, inputs - 2, in + 2);
        return;
    }
#ifdef RADIA_MEX_SHARED_GATEWAY
    if (command == "csr.pcg" && inputs == 9) {
        const mxArray* arguments[8] = {
            in[2], in[3], in[4], in[5], in[6], in[7], in[8], in[1],
        };
        if (backend == "cpu") {
            if (ngcore::GetTaskManager()) {
                throw std::runtime_error("CPU MEX requires ownership of its TaskManager region.");
            }
            ngcore::RegionTaskManager region(1);
            dispatchCsr(outputs, out, 8, arguments);
        } else {
            dispatchCsr(outputs, out, 8, arguments);
        }
        return;
    }
#endif
    throw std::invalid_argument("Command is unavailable for the selected backend or arity.");
}

}

void mexFunction(int outputs, mxArray** out, int inputs, const mxArray** in)
{
    char message[2048] = {};
    if (!radia_mex::checked(dispatch, outputs, out, inputs, in, message, sizeof(message))) {
        mexErrMsgIdAndTxt("radia:mex:DispatchFailed", "%s", message);
    }
}
