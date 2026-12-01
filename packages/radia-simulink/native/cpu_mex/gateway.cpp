#include "../mex_error_boundary.hpp"
#include <core/taskmanager.hpp>

#include <stdexcept>
#include <string>
#include <vector>

bool dispatch_ngsolve(const std::string& command, int outputs, mxArray** out,
                      int inputs, const mxArray** in);

mxArray* ngsolve_gateway_commands();
mxArray* ngsolve_gateway_info();

void dispatch_fld(int outputs, mxArray** out, int inputs, const mxArray** in);
void dispatch_field(int outputs, mxArray** out, int inputs, const mxArray** in);
#ifdef RADIA_MEX_SHARED_GATEWAY
void dispatchCsr(int outputs, mxArray** out, int inputs, const mxArray** in);
void dispatchCudaAms(int outputs, mxArray** out, int inputs, const mxArray** in);
void dispatchCudaField(int outputs, mxArray** out, int inputs, const mxArray** in);
void dispatchCudaFmm(int outputs, mxArray** out, int inputs, const mxArray** in);
void dispatchCudaIc(int outputs, mxArray** out, int inputs, const mxArray** in);
void dispatchCudaIh(int outputs, mxArray** out, int inputs, const mxArray** in);
void dispatchCudaProjection(int outputs, mxArray** out, int inputs, const mxArray** in);
#endif

namespace {

std::string read_token(const mxArray* value)
{
    char token[128] = {};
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
    if (backend == "cpu" && inputs == 2 && outputs == 1) {
        if (command == "api.commands") {
            out[0] = ngsolve_gateway_commands();
            return;
        }
        if (command == "api.info") {
            out[0] = ngsolve_gateway_info();
            return;
        }
    }
    if (backend == "cpu" && (command.compare(0, 8, "ngsolve.") == 0
                            || command.compare(0, 11, "sparsesolv.") == 0
                            || command.compare(0, 7, "hacapk.") == 0)) {
        std::vector<const mxArray*> arguments{in[0]};
        arguments.insert(arguments.end(), in + 2, in + inputs);
        if (dispatch_ngsolve(command, outputs, out, inputs - 1, arguments.data())) {
            return;
        }
    }
    if (command == "radia.Fld" && backend == "cpu") {
        dispatch_fld(outputs, out, inputs - 2, in + 2);
        return;
    }
    if (command == "biot_savart.h_segments_complex" && backend == "cpu") {
        dispatch_field(outputs, out, inputs - 2, in + 2);
        return;
    }
#ifdef RADIA_MEX_SHARED_GATEWAY
    if (backend == "gpu") {
        using Entry = void (*)(int, mxArray**, int, const mxArray**);
        struct Route { const char* command; Entry entry; };
        constexpr Route routes[] = {
            {"cuda.ams", dispatchCudaAms},
            {"cuda.field", dispatchCudaField},
            {"cuda.fmm", dispatchCudaFmm},
            {"cuda.ic", dispatchCudaIc},
            {"cuda.ih", dispatchCudaIh},
            {"cuda.projection", dispatchCudaProjection}
        };
        for (const auto& route : routes) {
            if (command == route.command) {
                route.entry(outputs, out, inputs - 2, in + 2);
                return;
            }
        }
    }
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

void mexFunction(int nl, mxArray** out, int nr, const mxArray** in)
{
    char errorMessage[2048] = {0};
    if (!radia_mex::checked(dispatch, nl, out, nr, in, errorMessage, sizeof(errorMessage))) {
        mexErrMsgIdAndTxt("radia:mex:Exception", "%s", errorMessage);
    }
}
