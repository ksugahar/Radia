#pragma once

#include "mex.h"

#include <cstdint>
#include <string>
#include <string_view>
#include <vector>

namespace radia_mex::motion {

enum class Route { age, pitch };

struct StepResult {
    double residual;
    std::vector<double> observations;
};

// Native provider owns the registry, enforces route/backend identity and
// commits state only after a successful solve. No MATLAB API in the provider.
class CpuBackend {
public:
    virtual ~CpuBackend() = default;
    virtual std::uint64_t setup(Route route, const std::string& hdf5_path) = 0;
    virtual StepResult step_age(std::uint64_t handle, double angle,
                                const std::vector<double>& excitation) = 0;
    virtual StepResult step_pitch(std::uint64_t handle, const std::vector<double>& load) = 0;
    virtual void reset(Route route, std::uint64_t handle) = 0;
    virtual void release(Route route, std::uint64_t handle) = 0;
};

// The gateway selects the CPU backend and passes arguments after its command
// and backend tokens. Unknown commands return false.
bool dispatch(CpuBackend& backend, std::string_view command, int output_count,
              mxArray** output, int input_count, const mxArray** input);

}
