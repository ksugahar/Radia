#include "../mex_error_boundary.hpp"
#ifndef RADIA_MEX_MINIMAL_CPU
#include <core/taskmanager.hpp>
#endif

#include <charconv>
#include <cstdlib>
#include <stdexcept>
#include <string_view>
#include <string>
#include <vector>

bool dispatch_ngsolve(const std::string& command, int outputs, mxArray** out,
                      int inputs, const mxArray** in);

mxArray* ngsolve_gateway_commands();
mxArray* ngsolve_gateway_info(int shared_cpu_threads);

void dispatch_uti_ver(int outputs, mxArray** out, int inputs);
void dispatch_field_control(std::string_view command, int outputs, int inputs, const mxArray** in);
void dispatch_cuboid_field(int outputs, mxArray** out, int inputs, const mxArray** in);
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

#ifndef RADIA_MEX_MINIMAL_CPU
int shared_cpu_threads()
{
    const char* configured = std::getenv("RADIA_NUM_THREADS");
    if (!configured) {
        return 1;
    }
    const std::string_view value(configured);
    int threads = 0;
    const auto result = std::from_chars(value.data(), value.data() + value.size(), threads);
    if (result.ec != std::errc{} || result.ptr != value.data() + value.size()
        || threads < 1) {
        throw std::invalid_argument("RADIA_NUM_THREADS must be a positive integer.");
    }
    return threads;
}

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

#ifndef RADIA_MEX_MINIMAL_CPU
class SharedCpuThreadScope {
public:
    explicit SharedCpuThreadScope(int threads)
        : previous_(ngcore::TaskManager::GetMaxThreads())
    {
        if (ngcore::GetTaskManager()) {
            throw std::runtime_error("Cannot configure CPU threads inside an active TaskManager region.");
        }
        ngcore::TaskManager::SetNumThreads(threads);
    }

    ~SharedCpuThreadScope() { ngcore::TaskManager::SetNumThreads(previous_); }

    SharedCpuThreadScope(const SharedCpuThreadScope&) = delete;
    SharedCpuThreadScope& operator=(const SharedCpuThreadScope&) = delete;

private:
    int previous_;
};

#endif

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
    if (command == "radia.cuboidField" && backend == "cpu") {
        dispatch_cuboid_field(outputs, out, inputs - 2, in + 2);
        return;
    }
    if (command == "biot_savart.h_segments_complex" && backend == "cpu") {
        dispatch_field(outputs, out, inputs - 2, in + 2);
        return;
    }
#ifndef RADIA_MEX_MINIMAL_CPU
    if (backend == "cpu" && inputs == 2 && outputs == 1) {
        if (command == "api.commands") {
            out[0] = ngsolve_gateway_commands();
            return;
        }
        if (command == "api.info") {
            out[0] = ngsolve_gateway_info(shared_cpu_threads());
            return;
        }
    }
    if (backend == "cpu" && (command.compare(0, 8, "ngsolve.") == 0
                            || command.compare(0, 11, "sparsesolv.") == 0
                            || command.compare(0, 21, "simulink.state_space.") == 0)) {
        std::vector<const mxArray*> arguments{in[0]};
        arguments.insert(arguments.end(), in + 2, in + inputs);
        if (dispatch_ngsolve(command, outputs, out, inputs - 1, arguments.data())) {
            return;
        }
    }
    if (backend == "cpu" && (command.compare(0, 7, "hacapk.") == 0
                            || command.compare(0, 11, "hybrid_vim.") == 0
                            || command.compare(0, 4, "bem.") == 0
                            || command.compare(0, 12, "biot_savart.") == 0
                            || command.compare(0, 12, "equivalence.") == 0
                            || command.compare(0, 5, "evrs.") == 0
                            || command.compare(0, 7, "stream.") == 0
                            || command.compare(0, 12, "energy_stop.") == 0
                            || command.compare(0, 5, "beam.") == 0
                            || command.compare(0, 5, "hdiv.") == 0
                            || (command.compare(0, 6, "radia.") == 0 && command != "radia.UtiVer"))) {
        const SharedCpuThreadScope threads(shared_cpu_threads());
        std::vector<const mxArray*> arguments{in[0]};
        arguments.insert(arguments.end(), in + 2, in + inputs);
        if (dispatch_ngsolve(command, outputs, out, inputs - 1, arguments.data())) {
            return;
        }
    }
    if (command == "radia.UtiVer" && backend == "cpu") {
        dispatch_uti_ver(outputs, out, inputs - 2);
        return;
    }
    if (backend == "cpu" && (command == "radia.FldCmpCrt"
                            || command == "radia.FldCmpPrc"
                            || command == "radia.FldLenRndSw"
                            || command == "radia.FldLenTol")) {
        dispatch_field_control(command, outputs, inputs - 2, in + 2);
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
            ngcore::RegionTaskManager region(shared_cpu_threads());
            dispatchCsr(outputs, out, 8, arguments);
        } else {
            dispatchCsr(outputs, out, 8, arguments);
        }
        return;
    }
#endif
#endif
    throw std::invalid_argument("Command is unavailable for the selected backend or arity.");
}

}

void mexFunction(int nl, mxArray** out, int nr, const mxArray** in)
{
    char errorMessage[2048] = {0};
    const char* identifier = "radia:mex:Exception";
    if (!radia_mex::checked(dispatch, nl, out, nr, in, errorMessage, sizeof(errorMessage), &identifier)) {
        mexErrMsgIdAndTxt(identifier, "%s", errorMessage);
    }
}
